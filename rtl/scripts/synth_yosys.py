#!/usr/bin/env python3
"""Synthesise the estimator for Xilinx 7-series with Yosys, VERIFY the netlist, count resources.

    pip install yowasp-yosys==0.72.0.0.post1310        # portable Yosys 0.72, no root needed
    python3 rtl/scripts/synth_yosys.py --cfg 64:16:16 --blocks
    python3 rtl/scripts/synth_yosys.py --cfg 16:16:16 64:16:16 256:16:16 --csv out.csv

Each --cfg is N:W:T or N:W:T:G (G = GATE_IDLE, default 0).  For every configuration:

1. synth_xilinx -family xc7 -flatten on rtl/src (out of context: no I/O buffers);
2. the mapped netlist (LUT, CARRY4, FDRE, SRL16E, RAM32M, DSP48E1 models of the
   Yosys library) replaces the RTL in rtl/tb/tb_bartlett_psd_r4mdc.v and must
   reproduce every FFT beat and PSD bin of the golden vectors (Verilator, or
   Icarus Verilog if Verilator is missing);
3. only then the primitives are counted.  --blocks repeats the synthesis with the
   block boundaries kept and attributes the primitives to the blocks.

Why step 2 is not optional.  The DSP packing pass of Yosys (seen in 0.33 and 0.72)
absorbs the output adder and register of the last butterfly into the pre-adder of
the squaring DSP48E1 and leaves the B operand of the multiplier undefined: a
DSP48E1 cannot square its pre-adder output.  The script marks the butterfly output
registers with `keep` so that the pass leaves them in fabric flip-flops.  Yosys
0.33 (Ubuntu 24.04) additionally breaks the shift-register extraction; use 0.72.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TB = "tb_bartlett_psd_r4mdc"
KEEP = " ".join(f"w:*u_bf.x{i}" for i in range(4)) + " w:fft_y w:*u_acc.y w:*chain"
BLOCK_MODULES = "*r4mdc_stage* *r4_butterfly* *delay_commutator* *bartlett_accumulator* *delay_line*"


def find_yosys() -> str:
    for cand in (os.environ.get("YOSYS"), "yowasp-yosys", "yosys"):
        if cand and shutil.which(cand):
            return cand
    raise SystemExit("Yosys not found: pip install yowasp-yosys==0.72.0.0.post1310 (or set YOSYS)")


def yosys_version(exe: str) -> str:
    out = subprocess.run([exe, "-V"], capture_output=True, text=True).stdout
    return re.search(r"Yosys (\S+)", out).group(1)


def cells_sim(exe: str) -> Path:
    """Simulation models of the 7-series primitives that belong to this Yosys."""
    if "yowasp" in Path(exe).name:
        r = subprocess.run([shutil.which(exe), "-V"], capture_output=True)   # makes sure it is installed
        assert r.returncode == 0
        py = Path(shutil.which(exe)).resolve().read_text(errors="ignore").splitlines()[0].lstrip("#!").strip().strip('"')
        loc = subprocess.run([py, "-c", "import yowasp_yosys, pathlib; print(pathlib.Path(yowasp_yosys.__file__).parent)"],
                             capture_output=True, text=True, check=True).stdout.strip()
        return Path(loc) / "share" / "xilinx" / "cells_sim.v"
    for base in (Path(shutil.which(exe)).resolve().parents[1] / "share" / "yosys", Path("/usr/share/yosys")):
        if (base / "xilinx" / "cells_sim.v").exists():
            return base / "xilinx" / "cells_sim.v"
    raise SystemExit("xilinx/cells_sim.v of this Yosys not found")


def ports(log4n: int, w: int) -> tuple[str, str]:
    ln, aw = 2 * log4n, 2 * w + 2 * log4n
    decl = (f"input wire clk, input wire rst, input wire in_valid, input wire signed [{w - 1}:0] in_re, "
            f"input wire signed [{w - 1}:0] in_im, output wire out_valid, output wire out_last, "
            f"output wire [{4 * ln - 1}:0] out_bin, output wire [{4 * aw - 1}:0] out_psd, "
            f"output wire [{8 * w - 1}:0] fft_y, output wire fft_valid, output wire [{ln - 3}:0] fft_tau")
    names = re.findall(r"(\w+)(?=,|$)", decl)
    return decl, ", ".join(f".{n}({n})" for n in names)


def prepare(n: int, w: int, t: int, gate: int, tag: str) -> Path:
    log4n = round(math.log(n, 4))
    run = ROOT / "build" / "synth" / tag
    shutil.rmtree(run, ignore_errors=True)
    (run / "src").mkdir(parents=True)
    vec = ROOT / "build" / "vectors" / f"N{n}_W{w}_T{t}"
    if not (vec / "meta.json").exists():
        subprocess.run([sys.executable, str(ROOT / "python/scripts/gen_vectors.py"), "--cfg", f"{n}:{w}:{t}"], check=True,
                       capture_output=True)
    for f in ("in.mem", "exp_fft.mem", "exp_psd.mem", "exp_bin.mem"):
        shutil.copy(vec / f, run / f)
    shutil.copy(vec / f"tw_N{n}_T{t}.mem", run / "twiddle.mem")
    for f in (ROOT / "rtl" / "src").glob("*.v"):
        shutil.copy(f, run / "src" / f.name)
    decl, conn = ports(log4n, w)
    (run / "top.v").write_text(
        f"module synth_top ({decl});\n  bartlett_psd_r4mdc #(.LOG4N({log4n}), .W({w}), .T({t}), .TW_FILE(\"twiddle.mem\"), "
        f".GATE_IDLE({gate})) dut ({conn});\nendmodule\n")
    # stands in for the RTL top inside the unchanged test bench
    (run / "shim.v").write_text(
        "module bartlett_psd_r4mdc #(parameter integer LOG4N = 0, parameter integer W = 0, parameter integer T = 0, "
        f"parameter TW_FILE = \"\", parameter integer GATE_IDLE = 0) ({decl});\n  synth_top g ({conn});\nendmodule\n")
    return run


def synthesise(exe: str, run: Path, blocks: bool) -> dict:
    """Run Yosys; returns the JSON netlist."""
    out = "blocks" if blocks else "netlist"
    opts = "-family xc7 -flatten -noiopad -noclkbuf"
    keep_h = f"setattr -mod -set keep_hierarchy 1 {BLOCK_MODULES}\n" if blocks else ""
    (run / f"{out}.ys").write_text(
        "read_verilog -defer src/*.v\nread_verilog top.v\nhierarchy -top synth_top\n" + keep_h
        + f"synth_xilinx {opts} -run begin:map_dsp\nsetattr -set keep 1 {KEEP}\n"
        + f"synth_xilinx {opts} -run map_dsp:\nwrite_json {out}.json\nwrite_verilog -noattr {out}.v\n")
    r = subprocess.run([exe, "-ql", f"{out}.log", f"{out}.ys"], cwd=run, capture_output=True, text=True)
    if r.returncode:
        raise SystemExit(f"Yosys failed in {run}:\n{r.stderr[-1500:]}")
    return json.loads((run / f"{out}.json").read_text())


def gate_level_check(exe: str, run: Path, n: int, w: int, t: int) -> tuple[bool, str]:
    """Run the self-checking bench on the netlist; (passed, simulator)."""
    log4n = round(math.log(n, 4))
    meta = json.loads((ROOT / "build" / "vectors" / f"N{n}_W{w}_T{t}" / "meta.json").read_text())
    lib = str(cells_sim(exe))
    src = ["shim.v", "netlist.v", lib, str(ROOT / "rtl" / "tb" / f"{TB}.v")]
    par = dict(LOG4N=log4n, W=w, T=t, NEST=meta["n_estimates"], GAPS=1)
    if shutil.which("verilator"):
        sim = "Verilator"
        cmd = (["verilator", "--binary", "--timing", "-j", "2", "-O3", "-Wno-fatal", "-Wno-lint", "-Wno-style",
                "-Wno-TIMESCALEMOD", "-Wno-UNOPTFLAT", "-Wno-MULTIDRIVEN", "--top-module", TB, "-Mdir", "vobj"]
               + [f"-G{k}={v}" for k, v in par.items()] + src)
        exe_sim = [f"./vobj/V{TB}"]
    elif shutil.which("iverilog"):
        sim = "Icarus Verilog"
        cmd = ["iverilog", "-g2012", "-o", "gate.vvp", "-s", TB] + [f"-P{TB}.{k}={v}" for k, v in par.items()] + src
        exe_sim = ["vvp", "-n", "gate.vvp"]
    else:
        raise SystemExit("gate-level check needs Verilator or Icarus Verilog")
    b = subprocess.run(cmd, cwd=run, capture_output=True, text=True)
    if b.returncode:
        raise SystemExit(f"gate-level build failed:\n{b.stderr[-1500:]}")
    s = subprocess.run(exe_sim, cwd=run, capture_output=True, text=True)
    (run / "gate_sim.log").write_text(s.stdout)
    return any(line.startswith("PASS") for line in s.stdout.splitlines()), sim


def count(netlist: dict, module: str = "synth_top") -> dict[str, int]:
    """Primitive counts of a module, hierarchy expanded."""
    total: dict[str, int] = {}
    for c in netlist["modules"][module]["cells"].values():
        typ = c["type"]
        if typ in netlist["modules"] and not int(netlist["modules"][typ]["attributes"].get("blackbox", "0"), 2):
            for k, v in count(netlist, typ).items():
                total[k] = total.get(k, 0) + v
        else:
            total[typ] = total.get(typ, 0) + 1
    return total


def summary(cells: dict[str, int]) -> dict[str, int]:
    """7-series resource classes (before slice packing)."""
    lut = sum(v for k, v in cells.items() if re.fullmatch(r"LUT\d", k)) + cells.get("INV", 0)
    srl = cells.get("SRL16E", 0) + cells.get("SRLC32E", 0)
    ram = 4 * (cells.get("RAM32M", 0) + cells.get("RAM64M", 0)) + cells.get("RAM64X1D", 0) * 2
    ff = sum(cells.get(k, 0) for k in ("FDRE", "FDSE", "FDCE", "FDPE"))
    return {"LUT_logic": lut, "LUT_SRL": srl, "LUT_RAM": ram, "LUT_total": lut + srl + ram, "FF": ff,
            "CARRY4": cells.get("CARRY4", 0), "DSP48E1": cells.get("DSP48E1", 0),
            "RAMB18E1": cells.get("RAMB18E1", 0), "RAMB36E1": cells.get("RAMB36E1", 0)}


def block_table(netlist: dict) -> list[tuple[str, dict[str, int]]]:
    """Resources per functional block from the hierarchy-preserving run."""
    mods = netlist["modules"]

    def short(typ: str) -> str:
        return re.sub(r"^\$paramod(?:\$[0-9a-f]+)?\\|\\.*$", "", typ)

    rows: dict[str, dict[str, int]] = {}

    def add(name: str, cells: dict[str, int]) -> None:
        d = rows.setdefault(name, {})
        for k, v in cells.items():
            d[k] = d.get(k, 0) + v

    top_own: dict[str, int] = {}
    for iname, c in mods["synth_top"]["cells"].items():
        typ = c["type"]
        if typ not in mods or int(mods[typ]["attributes"].get("blackbox", "0"), 2):
            top_own[typ] = top_own.get(typ, 0) + 1
            continue
        m = re.search(r"g_stage\[(\d+)\]", iname)
        if m is None:
            add("|Y|² + accumulator", count(netlist, typ))
            continue
        s = int(m.group(1))
        for sub, sc in mods[typ]["cells"].items():
            st = sc["type"]
            if st in mods and not int(mods[st]["attributes"].get("blackbox", "0"), 2):
                nm = short(st)
                if "butterfly" in nm:
                    add(f"stage {s}: butterfly", count(netlist, st))
                elif "commutator" in nm:
                    add(f"stage {s}: delay commutator", count(netlist, st))
                else:
                    add(f"stage {s}: tapped delay line", count(netlist, st))
            else:
                add(f"stage {s}: twiddle unit, phase counters", {st: 1})
    add("input register, frame counters", top_own)
    order = sorted(rows, key=lambda r: (0 if r.startswith("input") else 2 if r.startswith("|Y") else 1, r[:8],
                                        "butterfly" in r and 1 or ("twiddle" in r and 2 or 0)))
    return [(r, rows[r]) for r in order]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cfg", nargs="*", default=["64:16:16"], help="N:W:T[:GATE_IDLE]")
    ap.add_argument("--blocks", action="store_true", help="also attribute the primitives to the functional blocks")
    ap.add_argument("--no-check", action="store_true", help="skip the gate-level bench (counts are then unverified)")
    ap.add_argument("--csv", default="", help="write the summary table to this file")
    ap.add_argument("--blocks-csv", default="", help="write the per-block table to this file")
    a = ap.parse_args()
    exe = find_yosys()
    ver = yosys_version(exe)
    print(f"Yosys {ver} ({exe}), synth_xilinx -family xc7")
    rows, brows, bad = [], [], 0
    for spec in a.cfg:
        v = [int(x) for x in spec.split(":")]
        n, w, t, gate = v + [0] * (4 - len(v))
        tag = f"N{n}_W{w}_T{t}" + ("_gated" if gate else "")
        run = prepare(n, w, t, gate, tag)
        res = summary(count(synthesise(exe, run, blocks=False)))
        verdict = "unchecked"
        if not a.no_check:
            ok, sim = gate_level_check(exe, run, n, w, t)
            verdict = "PASS" if ok else "FAIL"
            bad += 0 if ok else 1
        rows.append({"N": n, "W": w, "T": t, "GATE_IDLE": gate, **res, "gate_level": verdict, "yosys": ver})
        print(f"{tag:22s} " + "  ".join(f"{k}={v}" for k, v in res.items()) + f"  gate-level bench: {verdict}", flush=True)
        if a.blocks:
            nl = synthesise(exe, run, blocks=True)
            for name, cells in block_table(nl):
                s = summary(cells)
                brows.append({"N": n, "W": w, "T": t, "GATE_IDLE": gate, "block": name, **s})
                print(f"    {name:38s} " + "  ".join(f"{k}={s[k]}" for k in ("LUT_logic", "LUT_SRL", "LUT_RAM", "FF", "DSP48E1")))
    for path, data in ((a.csv, rows), (a.blocks_csv, brows)):
        if path and data:
            Path(path).parent.mkdir(parents=True, exist_ok=True)
            with open(path, "w", newline="", encoding="utf-8") as fh:
                wr = csv.DictWriter(fh, fieldnames=list(data[0]))
                wr.writeheader()
                wr.writerows(data)
            print(f"wrote {path}")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
