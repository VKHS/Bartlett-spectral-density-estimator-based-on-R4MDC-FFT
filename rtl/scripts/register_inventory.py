#!/usr/bin/env python3
"""Storage of the estimator, unit by unit: closed formulas, checked against the RTL.

    python3 rtl/scripts/register_inventory.py                    # table for N = 64, W = T = 16
    python3 rtl/scripts/register_inventory.py --cfg 256:16:16
    python3 rtl/scripts/register_inventory.py --check            # compare with the elaborated Verilog (Yosys)

--check elaborates rtl/src for several configurations, removes dead objects and
demands that flip-flop, RAM and ROM bits equal the formulas exactly.
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from synth_yosys import find_yosys, prepare, yosys_version  # noqa: E402


def inventory(n: int, w: int, t: int) -> list[tuple[str, str, int]]:
    """(unit, formula, flip-flop bits); RAM and ROM are listed by memories()."""
    s, lg = round(math.log(n, 4)), round(math.log2(n))
    aw = 2 * w + lg
    d = [n >> (2 * k + 2) for k in range(s)]
    tw = 1 + 4 * w + 6 * t + 3 * (4 * (w + t) + 4 * w + 1)
    return [
        ("input register", "2W", 2 * w),
        ("tapped delay line", "3(N/4)·2W", 3 * d[0] * 2 * w),
        ("delay commutators", "Σ(12 D_s + 4)·2W", sum((12 * x + 4) * 2 * w for x in d[1:])),
        ("butterfly output registers", "S·8W", s * 8 * w),
        ("twiddle units", "(S−1)(12(W+T) + 16W + 6T + 4)", (s - 1) * tw),
        # one phase per stage 0, two per later stage, minus the butterfly phase of the last
        # stage, which nothing reads unless GATE_IDLE = 1; output phase; start-up counter
        ("phase and start-up counters", "(2S−2) L + 2L + 1", (2 * s - 2) * lg + 2 * lg + 1),
        ("3n counters of the twiddle units", "Σ (2 + log2 D_s), s ≤ S−2", sum(2 + round(math.log2(x)) for x in d[:-1])),
        ("squares, power words", "4·6W", 24 * w),
        ("accumulator read and output registers", "4(2 AW + L)", 4 * (2 * aw + lg)),
        ("accumulator control", "3L + 4", lg + 6 + 2 * (lg - 2) + 2),
    ]


def memories(n: int, w: int, t: int) -> list[tuple[str, str, int]]:
    s, lg = round(math.log(n, 4)), round(math.log2(n))
    return [("accumulator RAM", "4 banks of N/4 words, N·AW", n * (2 * w + lg)),
            ("twiddle ROM as written", "3(S−1) tables of N words, 3(S−1)·N·2T", 3 * (s - 1) * n * 2 * t),
            ("twiddle ROM actually addressed", "3 Σ D_s · 2T", 3 * sum(n >> (2 * k + 2) for k in range(s - 1)) * 2 * t)]


def elaborated(exe: str, n: int, w: int, t: int) -> tuple[int, int, int]:
    """(flip-flop bits, RAM bits, ROM bits) of the elaborated RTL without dead objects."""
    run = prepare(n, w, t, 0, f"inv_N{n}_W{w}_T{t}")
    (run / "inv.ys").write_text("read_verilog -defer src/*.v\nread_verilog top.v\nhierarchy -top synth_top\nproc -noopt\nflatten\n"
                                "opt_expr -mux_undef -undriven\nmemory_collect\nopt_clean -purge\nwrite_json inv.json\n")
    r = subprocess.run([exe, "-q", "inv.ys"], cwd=run, capture_output=True, text=True)
    if r.returncode:
        raise SystemExit(r.stderr[-1500:])
    ff = ram = rom = 0
    for c in json.loads((run / "inv.json").read_text())["modules"]["synth_top"]["cells"].values():
        p = c["parameters"]
        if c["type"] in ("$dff", "$dffe", "$sdff", "$sdffe", "$sdffce"):
            ff += int(p["WIDTH"], 2)
        elif c["type"].startswith("$mem"):
            bits = int(p["WIDTH"], 2) * int(p["SIZE"], 2)
            if int(p["WR_PORTS"], 2):
                ram += bits
            else:
                rom += bits
    return ff, ram, rom


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cfg", default="64:16:16", help="N:W:T")
    ap.add_argument("--check", action="store_true", help="compare the formulas with the elaborated RTL")
    a = ap.parse_args()
    n, w, t = (int(v) for v in a.cfg.split(":"))
    rows = inventory(n, w, t)
    print(f"N = {n}, W = {w}, T = {t}   (S = log4 N, L = log2 N, AW = 2W + L, D_s = N/4^(s+1))")
    for name, f, bits in rows:
        print(f"  {name:40s} {f:36s} {bits:7d} bits")
    print(f"  {'flip-flops and shift registers':40s} {'':36s} {sum(r[2] for r in rows):7d} bits")
    for name, f, bits in memories(n, w, t):
        print(f"  {name:40s} {f:36s} {bits:7d} bits")
    if not a.check:
        return 0
    exe = find_yosys()
    print(f"check against the elaborated RTL (Yosys {yosys_version(exe)})")
    bad = 0
    for cfg in ((16, 16, 16), (64, 16, 16), (64, 10, 12), (256, 16, 16), (256, 12, 14)):
        want = (sum(r[2] for r in inventory(*cfg)), memories(*cfg)[0][2], memories(*cfg)[1][2])
        got = elaborated(exe, *cfg)
        bad += got != want
        print(f"  {'ok  ' if got == want else 'FAIL'} N = {cfg[0]:3d}, W = {cfg[1]}, T = {cfg[2]}: "
              f"{got[0]} flip-flop bits, {got[1]} RAM bits, {got[2]} ROM bits" + ("" if got == want else f"; formulas give {want}"))
    print("PASS" if not bad else "FAIL")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
