#!/usr/bin/env python3
"""Place and route the estimator on an Artix-7 XC7A100T-1 with open-source tools.

    python3 rtl/scripts/pnr_xc7a100t.py --cfg 64:16:16 --seeds 1 2 3 --csv out.csv

SCOPE.  nextpnr-xilinx has no delays for the DSP48E1: a register - DSP - register
path is not timed at all.  The reported frequency therefore covers the fabric
paths only (LUT, carry, SRL, distributed RAM, flip-flop, routing), and the DSP
blocks are used as plain multipliers because the tool cannot place clocked ones.
Use rtl/vivado/synth_artix7.tcl for timing closure; use this script to see how
the fabric paths scale and which one is critical.

Tools
  Yosys             as for synth_yosys.py
  nextpnr-xilinx    conda package of the litex-hub channel (linux-64):
                      micromamba create -p env -c conda-forge "python=3.7" "boost=1.73" "boost-cpp=1.73"
                      curl -LO https://conda.anaconda.org/litex-hub/linux-64/\\
nextpnr-xilinx-v0.0_2841_gcd8b15db-20220221_020327_py37.tar.bz2     (unpack into npx/)
                    export NEXTPNR_XILINX=npx/bin/nextpnr-xilinx NEXTPNR_ENV=env
                    export NEXTPNR_CHIPDB=npx/share/nextpnr-xilinx/xc7a100tcsg324-1.bin

The estimator sits in a small harness: a shift register feeds the input ports, the
output ports are registered and folded into one signature bit, so five package pins
are enough and no path ends at a pad.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from synth_yosys import KEEP, ROOT, find_yosys, prepare, yosys_version  # noqa: E402

DSP_MAP = ("memory_dff\ntechmap -map +/mul2dsp.v -map +/xilinx/xc7_dsp_map.v -D DSP_A_MAXWIDTH=25 -D DSP_B_MAXWIDTH=18 "
           "-D DSP_A_MAXWIDTH_PARTIAL=18 -D DSP_A_MINWIDTH=2 -D DSP_B_MINWIDTH=2 -D DSP_Y_MINWIDTH=9 -D DSP_SIGNEDONLY=1 "
           "-D DSP_NAME=$__MUL25X18\nselect a:mul2dsp\nsetattr -unset mul2dsp\nopt_expr -fine\nwreduce\nselect -clear\n"
           "chtype -set $mul t:$__soft_mul\n")
PINS = {"clk": "E3", "rst": "C2", "en": "A8", "sdi": "C11", "sig": "H5"}


def harness(n: int, w: int, t: int, gate: int) -> str:
    log4n = round(math.log(n, 4))
    ln, aw = 2 * log4n, 2 * w + 2 * log4n
    ob = 4 * ln + 4 * aw + 2
    n1 = (ob + 5) // 6
    n2 = (n1 + 5) // 6
    return f"""module pnr_top (input wire clk, input wire rst, input wire en, input wire sdi, output reg sig);
    reg rst_q, en_q, sdi_q;
    reg [{2 * w - 1}:0] sr;
    always @(posedge clk) begin
        rst_q <= rst; en_q <= en; sdi_q <= sdi;
        // same enable as the design: nextpnr-xilinx packs shift registers with
        // different enables into one slice and then cannot route them
        if (en_q) sr <= {{sr[{2 * w - 2}:0], sdi_q ^ sr[{2 * w - 1}]}};
    end
    wire v, l;
    wire [{4 * ln - 1}:0] b;
    wire [{4 * aw - 1}:0] p;
    bartlett_psd_r4mdc #(.LOG4N({log4n}), .W({w}), .T({t}), .TW_FILE("twiddle.mem"), .GATE_IDLE({gate})) dut (
        .clk(clk), .rst(rst_q), .in_valid(en_q), .in_re(sr[{2 * w - 1}:{w}]), .in_im(sr[{w - 1}:0]),
        .out_valid(v), .out_last(l), .out_bin(b), .out_psd(p), .fft_y(), .fft_valid(), .fft_tau());
    reg [{ob - 1}:0] oq;
    reg [{n1 - 1}:0] x1;
    reg [{n2 - 1}:0] x2;
    integer i;
    always @(posedge clk) begin
        oq <= {{v, l, b, p}};
        for (i = 0; i < {n1}; i = i + 1) x1[i] <= ^((oq >> (6*i)) & 6'h3f);
        for (i = 0; i < {n2}; i = i + 1) x2[i] <= ^((x1 >> (6*i)) & 6'h3f);
        sig <= ^x2;
    end
endmodule
"""


def adapt_netlist(path: Path) -> None:
    """Two rewrites for features that nextpnr-xilinx lacks; the function stays the same.

    1. The tied-off cascade, clock-enable and reset ports of the DSP cells are dropped.
       Recent Yosys versions write them out as constants, and the router then tries to
       take ground to dedicated cascade pins, which fabric cannot reach.
    2. Delays above 32 words cascade two SRLC32E through the dedicated output Q31, which
       has no routing in this tool.  With the address set to 31 the normal output Q
       delivers the same bit; it uses general routing, so the timing gets no better.
    """
    keep = {"A", "ACIN", "ALUMODE", "B", "BCIN", "C", "CARRYIN", "CARRYINSEL", "D", "INMODE", "OPMODE", "P", "PCIN"}
    d = json.loads(path.read_text())
    cells = d["modules"]["pnr_top"]["cells"]
    used = {b for c in cells.values() for k, v in c["connections"].items() if c["port_directions"].get(k) == "input" for b in v}
    for c in cells.values():
        con = c["connections"]
        if c["type"] == "DSP48E1":
            for key in ("connections", "port_directions"):
                c[key] = {k: v for k, v in c[key].items() if k in keep}
        elif c["type"] == "SRLC32E" and con.get("Q31") and con["Q31"][0] in used:
            assert not con.get("Q") or con["Q"][0] not in used, "cascaded SRLC32E with both outputs in use"
            con["Q"], con["A"] = con.pop("Q31"), ["1"] * 5
            c["port_directions"].pop("Q31")
            c["port_directions"]["Q"] = "output"
    path.write_text(json.dumps(d))


UNITS = [(r"u_bf\.", "butterfly adders"), (r"u_rom\d\.|u_mul\d\.w[ri]\b", "twiddle address and ROM"),
         (r"u_mul\d\.y\b", "product sum, round, saturate"), (r"u_mul\d\.", "product registers"),
         (r"\bn3\b|\bn_idx\b|\bt_bf\b|\bt_dc\b", "phase counter"),
         (r"u_tw\.", "W^0 bypass"), (r"u_dc\.", "delay commutator"), (r"\btap\d|u_tap", "tapped delay line"),
         (r"g_lane\[\d\]\.(pw|sq_)", "power unit"), (r"u_acc\.", "accumulator"), (r"pos|warm", "start-up counter")]


def critical_path(log: str, netlist: Path) -> dict[str, object]:
    """Unit of the register at the end of the last critical path, and its delay split."""
    rep = log[log.rindex("Critical path report"):].split("Max frequency")[0]
    end = re.findall(r"Setup (\S+)\.(\w+)", rep)[-1][0]
    logic, routing = re.findall(r"([\d.]+) ns logic, ([\d.]+) ns routing", rep)[0]
    mod = json.loads(netlist.read_text())["modules"]["pnr_top"]
    cell = mod["cells"].get(end)
    unit, stage = "unnamed register " + end, ""
    if cell:
        bit = (cell["connections"].get("Q") or cell["connections"].get("O") or [None])[0]
        names = " ".join(n for n, v in mod["netnames"].items() if bit in v["bits"])
        m = re.search(r"g_stage\[(\d)\]", names)
        stage = f"stage {m.group(1)} " if m else ""
        # UNITS is ordered: the last butterfly's output registers are also the accumulator's input port
        unit = next((u for pat, u in UNITS if re.search(pat, names)), unit)
    return {"critical_unit": (stage + unit).strip(), "logic_ns": float(logic), "routing_ns": float(routing)}


def synthesise(run: Path, exe: str, n: int, w: int, t: int, gate: int) -> None:
    (run / "pnr_top.v").write_text(harness(n, w, t, gate))
    (run / "top.xdc").write_text("".join(
        f"set_property LOC {pin} [get_ports {p}]\nset_property IOSTANDARD LVCMOS33 [get_ports {p}]\n" for p, pin in PINS.items()))
    opts = "-family xc7 -flatten"
    (run / "pnr.ys").write_text(
        f"read_verilog -defer src/*.v\nread_verilog pnr_top.v\nhierarchy -top pnr_top\nsynth_xilinx {opts} -run begin:map_dsp\n"
        f"setattr -set keep 1 {KEEP}\n{DSP_MAP}synth_xilinx {opts} -run coarse:\ndelete t:$scopeinfo\nwrite_json pnr.json\n")
    r = subprocess.run([exe, "-ql", "yosys.log", "pnr.ys"], cwd=run, capture_output=True, text=True)
    if r.returncode:
        raise SystemExit(r.stderr[-1500:])
    adapt_netlist(run / "pnr.json")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cfg", nargs="*", default=["64:16:16"])
    ap.add_argument("--seeds", nargs="*", type=int, default=[1, 2, 3])
    ap.add_argument("--freq", type=float, default=125.0, help="target frequency in MHz")
    ap.add_argument("--csv", default="")
    ap.add_argument("--reuse", action="store_true", help="read the logs of an earlier run in build/synth instead of running the tools")
    a = ap.parse_args()
    exe = find_yosys()
    npr, chipdb, env_dir = (os.environ.get(k, "") for k in ("NEXTPNR_XILINX", "NEXTPNR_CHIPDB", "NEXTPNR_ENV"))
    if not a.reuse and not (npr and chipdb and Path(npr).exists() and Path(chipdb).exists()):
        print(__doc__)
        return 3
    env = dict(os.environ)
    if env_dir:
        env.update(LD_LIBRARY_PATH=str(Path(env_dir).resolve() / "lib"), PYTHONHOME=str(Path(env_dir).resolve()))
    rows = []
    for spec in a.cfg:
        v = [int(x) for x in spec.split(":")]
        n, w, t, gate = v + [0] * (4 - len(v))
        name = f"pnr_N{n}_W{w}_T{t}" + ("_gated" if gate else "")
        run = ROOT / "build" / "synth" / name if a.reuse else prepare(n, w, t, gate, name)
        if not a.reuse:
            synthesise(run, exe, n, w, t, gate)
        for seed in a.seeds:
            log = run / f"pnr_seed{seed}.log"
            if not a.reuse:
                r = subprocess.run([str(Path(npr).resolve()), "--chipdb", str(Path(chipdb).resolve()), "--xdc", "top.xdc",
                                    "--json", "pnr.json", "--freq", str(a.freq), "--seed", str(seed), "--timing-allow-fail",
                                    "-q", "-l", log.name], cwd=run, env=env, capture_output=True, text=True, timeout=3000)
                if r.returncode:
                    raise SystemExit(log.read_text(errors="replace")[-1500:])
            text = log.read_text(errors="replace")
            fmax = float(re.findall(r"Max frequency for clock '[^']*': ([\d.]+) MHz", text)[-1])
            cp = critical_path(text, run / "pnr.json")
            rows.append({"N": n, "W": w, "T": t, "GATE_IDLE": gate, "seed": seed, "target_MHz": a.freq,
                         "fabric_fmax_MHz": fmax, **cp, "yosys": yosys_version(exe)})
            print(f"N={n} W={w} T={t} gate={gate} seed={seed}: fabric Fmax {fmax:.1f} MHz, ends in {cp['critical_unit']} "
                  f"({cp['logic_ns']} ns logic + {cp['routing_ns']} ns routing)", flush=True)
    if a.csv:
        Path(a.csv).parent.mkdir(parents=True, exist_ok=True)
        with open(a.csv, "w", newline="", encoding="utf-8") as fh:
            wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
            wr.writeheader()
            wr.writerows(rows)
        print(f"wrote {a.csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
