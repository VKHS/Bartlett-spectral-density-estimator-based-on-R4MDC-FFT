#!/usr/bin/env python3
"""E8 -- FPGA resources and fabric timing.

Question  What does the RTL cost on an Artix-7, how does the cost scale with N and
          W, and which path limits the clock?
Method    rtl/scripts/synth_yosys.py (Yosys, 7-series primitives) on nine
          configurations; every netlist is simulated against the golden vectors
          before it is counted.  rtl/scripts/pnr_xc7a100t.py (nextpnr-xilinx,
          XC7A100T-1, target 125 MHz) with five placement seeds.
          e08_timing_before.csv holds the same placements for release 1.0.0 of the RTL.
Checks    DSP blocks, shift-register LUTs and LUT RAM follow closed formulas exactly.
Limits    Open-source flow, not Vivado.  nextpnr-xilinx has no delays for the DSP
          blocks, so the frequency covers fabric paths only and the DSP registers
          stay outside the blocks.

    python3 experiments/e08_resources.py           synthesis again (about 15 min); place and route
                                                   too if NEXTPNR_XILINX is set (about 40 min)
    python3 experiments/e08_resources.py --quick   check the stored tables against the formulas
"""

from __future__ import annotations

import math
import os
import subprocess
import sys

import numpy as np

from common import INK, INK2, PAL, RESULTS, ROOT, check, plt, read_csv, run, save_figure

SYNTH = ["16:16:16", "64:8:8", "64:10:10", "64:12:12", "64:14:14", "64:16:16", "64:18:18", "64:16:16:1", "256:16:16"]
PNR = ["16:16:16", "64:8:8", "64:12:12", "64:16:16", "256:16:16"]


def srl_per_bit(depth: int) -> int:
    """Shift-register LUTs for one bit (SRL16E / SRLC32E); up to two stages stay flip-flops."""
    return 0 if depth < 3 else math.ceil(depth / 32)


def formulas(n: int, w: int) -> dict[str, int]:
    s, aw = round(math.log(n, 4)), 2 * w + round(math.log2(n))
    d = [n >> (2 * k + 2) for k in range(s)]
    lines = 3 * srl_per_bit(d[0]) + sum(2 * (srl_per_bit(x) + srl_per_bit(2 * x) + srl_per_bit(3 * x)) for x in d[1:])
    return {"DSP48E1": 12 * (s - 1) + 8,
            # the scaler drops the two low bits of every component, so they are not stored
            "LUT_SRL": (2 * w - 4) * lines,
            # four banks of N/4 words, 6 (depth <= 32) or 3 (depth 64) bits per group of four LUTs
            "LUT_RAM": 4 * 4 * math.ceil(aw / (6 if n // 4 <= 32 else 3))}


def compute(quick: bool) -> None:
    if not quick:
        py, sc = sys.executable, ROOT / "rtl" / "scripts"
        subprocess.run([py, str(sc / "synth_yosys.py"), "--cfg", *SYNTH, "--blocks", "--csv", str(RESULTS / "e08_synthesis.csv"),
                        "--blocks-csv", str(RESULTS / "e08_blocks.csv")], check=True)
        if os.environ.get("NEXTPNR_XILINX"):
            subprocess.run([py, str(sc / "pnr_xc7a100t.py"), "--cfg", *PNR, "--seeds", *"12345", "--csv",
                            str(RESULTS / "e08_timing.csv")], check=True)
        else:
            print("    NEXTPNR_XILINX not set: stored place-and-route results kept")
    rows = read_csv("e08_synthesis.csv")
    for r in rows:
        f = formulas(int(r["N"]), int(r["W"]))
        assert all(int(r[k]) == v for k, v in f.items()), (r, f)
    check(True, f"DSP, shift-register and LUT-RAM counts of {len(rows)} netlists equal the formulas")
    check(all(r["gate_level"] == "PASS" for r in rows), "every counted netlist passed the gate-level test bench")
    check(all(r["RAMB18E1"] == r["RAMB36E1"] == 0 for r in rows), "no block RAM up to N = 256")


KIND = [("storage", ("delay line", "delay commutator", "input register"), "aqua"), ("butterflies", ("butterfly",), "yellow"),
        ("twiddle units", ("twiddle",), "violet"), ("power and accumulator", ("accumulator",), "orange")]


def figure() -> None:
    syn, blk = read_csv("e08_synthesis.csv"), read_csv("e08_blocks.csv")
    tim, old = read_csv("e08_timing.csv"), read_csv("e08_timing_before.csv")
    fig, ax = plt.subplots(1, 3, figsize=(10.5, 4.2), layout="constrained", gridspec_kw=dict(width_ratios=[1, 1, 1.35]))
    # (a) LUTs by unit against N
    ns = [16, 64, 256]
    for i, n in enumerate(ns):
        base = 0
        q = [r for r in blk if (r["N"], r["W"], r["GATE_IDLE"]) == (n, 16, 0)]
        for name, keys, col in KIND:
            v = sum(r["LUT_total"] for r in q if any(k in r["block"] for k in keys))
            ax[0].bar(i, v, 0.62, bottom=base, color=PAL[col], edgecolor="white", lw=1.2, label=name if i == 0 else None)
            base += v
        tot = next(r for r in syn if (r["N"], r["W"], r["GATE_IDLE"]) == (n, 16, 0))
        ax[0].text(i, base + 70, f"{tot['FF']:.0f} FF\n{tot['DSP48E1']:.0f} DSP", ha="center", va="bottom", fontsize=9)
    ax[0].set_xticks(range(3), [f"N = {n}" for n in ns])
    ax[0].grid(axis="x", visible=False)
    ax[0].set(ylabel="LUTs", ylim=(0, 6300))
    ax[0].set_title("(a) scaling with N, W = 16", loc="left")
    ax[0].legend(loc="upper left", handlelength=1.2)
    # (b) against W
    q = [r for r in syn if r["N"] == 64 and r["GATE_IDLE"] == 0]
    w = [r["W"] for r in q]
    for key, col, mk, name in (("LUT_total", PAL["blue"], "o", "LUTs"), ("FF", PAL["orange"], "s", "flip-flops")):
        ax[1].plot(w, [r[key] for r in q], color=col, marker=mk, ms=6, mec="white", mew=0.6, label=name)
    slope = np.polyfit(w, [r["LUT_total"] for r in q], 1)[0]
    ax[1].text(18, 330, f"{slope:.0f} LUTs per bit\n32 DSP at every W", ha="right", fontsize=9, color=INK)
    ax[1].set(xlabel="word length W = T (bits)", ylabel="count", ylim=(0, 3300), xticks=w)
    ax[1].set_title("(b) scaling with W, N = 64", loc="left")
    ax[1].legend(loc="upper left")
    # (c) fabric frequency
    cfgs = [(16, 16), (64, 8), (64, 12), (64, 16), (256, 16)]
    for i, (n, wl) in enumerate(cfgs):
        for data, dx, col, mk, name in ((old, -0.16, PAL["orange"], "s", "release 1.0.0"),
                                        (tim, 0.16, PAL["blue"], "o", "release 1.1.0, control reworked")):
            f = [r["fabric_fmax_MHz"] for r in data if (r["N"], r["W"], r["GATE_IDLE"]) == (n, wl, 0)]
            if f:
                ax[2].plot([i + dx] * len(f), f, mk, color=col, ms=5.5, mec="white", mew=0.6, alpha=0.9, label=name if i == 1 else None)
                ax[2].plot([i + dx - 0.12, i + dx + 0.12], [np.median(f)] * 2, color=INK, lw=1.8)
    ax[2].axhline(125, color=INK2, lw=1.1, ls="--")
    ax[2].text(-0.42, 121, "target 125 MHz", fontsize=9, color=INK2, va="top")
    ax[2].set_xticks(range(len(cfgs)), [f"N = {n}\nW = {wl}" for n, wl in cfgs])
    ax[2].grid(axis="x", visible=False)
    ax[2].set(ylabel="fabric frequency (MHz)", xlim=(-0.5, len(cfgs) - 0.5), ylim=(60, 245))
    ax[2].set_title("(c) five placements each, median marked", loc="left")
    ax[2].legend(loc="upper left", handlelength=1.0)
    save_figure(fig, "fig19_resources")


if __name__ == "__main__":
    raise SystemExit(run(__doc__, "E8 FPGA resources and fabric timing", compute, figure))
