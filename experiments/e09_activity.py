#!/usr/bin/env python3
"""E9 -- utilisation of the R4MDC and what idle gating saves.

Question  The butterflies and multipliers of an R4MDC have work in one cycle out of
          four.  What do they do in the other three, and what does switching them
          off (GATE_IDLE = 1) change?
Method    RTL simulation (Icarus Verilog) of the N = 64, W = T = 16 estimator with
          full-scale noise plus a tone, GATE_IDLE = 0 and 1.  A VCD of 24 frames is
          reduced to toggles: the number of register bits that change per clock
          edge, grouped by unit, averaged over 16 frames in steady state.
          The same runs compare every output beat with the golden vectors, so the
          two versions are also shown to be bit-identical.
Limits    Toggles of registered values at RTL.  They rank the units and show the
          effect of gating; they are not a power figure (no capacitances, no
          glitches, no clock tree).
"""

from __future__ import annotations

import re
import shutil
import subprocess
from pathlib import Path

import numpy as np

from common import PAL, ROOT, check, plt, read_csv, run, save_figure, write_csv

N, W, T = 64, 16, 16
FIRST, FRAMES = 8, 16                                              # steady-state window (frames)
S = r"u_fft\.g_stage\[(\d)\]\.g_\w+\.u_stage\."
UNITS = [                                                         # (unit, regular expression on the register name)
    ("input register", r"u_fft\.x_q$"),
    ("butterfly outputs", S + r"u_bf\.x[0-3]$"),
    ("twiddle ROM outputs", S + r"(g_twiddle\.)?u_tw\.u_rom\d\.q$"),
    ("products (DSP outputs)", S + r"(g_twiddle\.)?u_tw\.u_mul\d\.p_(rr|ii|ri|ir)$"),
    ("rounded products", S + r"(g_twiddle\.)?u_tw\.(u_mul\d\.y|l0_d2)$"),
    ("bypass and lane-0 delays", S + r"(g_twiddle\.)?u_tw\.(u_mul\d\.x_d|l0_d1)$"),
    ("commutator switches", S + r"u_dc\.s[0-3]$"),
    ("squares |Re|², |Im|²", r"u_acc\.g_lane\[\d\]\.sq_[ri]$"),
    ("power words |Y|²", r"u_acc\.g_lane\[\d\]\.pw$"),
    ("accumulator output registers", r"u_acc\.g_lane\[\d\]\.psd_q$"),
]


def simulate(gate: int) -> Path:
    """Self-checking bench with a VCD of the first frames; returns the VCD."""
    d = ROOT / "build" / "e09" / f"gate{gate}"
    shutil.rmtree(d, ignore_errors=True)
    d.mkdir(parents=True)
    tag = f"N{N}_W{W}_T{T}"
    vec = ROOT / "build" / "vectors" / tag
    if not (vec / "meta.json").exists():
        subprocess.run(["python3", str(ROOT / "python/scripts/gen_vectors.py"), "--cfg", f"{N}:{W}:{T}"], check=True, capture_output=True)
    for f in ("in.mem", "exp_fft.mem", "exp_psd.mem", "exp_bin.mem"):
        shutil.copy(vec / f, d / f)
    shutil.copy(vec / f"tw_N{N}_T{T}.mem", d / "twiddle.mem")
    import json
    nest = json.loads((vec / "meta.json").read_text())["n_estimates"]
    tb = "tb_bartlett_psd_r4mdc"
    par = dict(LOG4N=3, W=W, T=T, NEST=nest, GAPS=0, GATE_IDLE=gate)
    subprocess.run(["iverilog", "-g2005", "-DDUMP_VCD", f"-DDUMP_STOP={(FIRST + FRAMES + 2) * N}", "-o", str(d / "sim.vvp"), "-s", tb]
                   + [f"-P{tb}.{k}={v}" for k, v in par.items()] + [str(p) for p in sorted((ROOT / "rtl/src").glob("*.v"))]
                   + [str(ROOT / "rtl/tb" / f"{tb}.v")], check=True)
    out = subprocess.run(["vvp", "-n", "sim.vvp"], cwd=d, check=True, capture_output=True, text=True).stdout
    check("PASS" in out, f"GATE_IDLE = {gate}: every FFT beat and PSD bin equals the golden vectors")
    return d / f"{tb}.vcd"


def toggles(vcd: Path) -> tuple[dict[str, np.ndarray], dict[str, int]]:
    """Bit toggles per clock (cycles of the window, phase 0 = frame start) and register bits, by unit."""
    names, bits_of, scope = {}, {}, []
    fh = vcd.open()
    for line in fh:
        p = line.split()
        if not p:
            continue
        if p[0] == "$scope":
            scope.append(p[2])
        elif p[0] == "$upscope":
            scope.pop()
        elif p[0] == "$var" and p[1] == "reg":
            full = ".".join(scope[1:] + [p[4]])
            for u, pat in UNITS:
                if re.search(r"dut\." + pat, full):
                    names.setdefault(p[3], u)
                    bits_of[u] = bits_of.get(u, 0) + int(p[2])
                    break
        elif p[0] == "$enddefinitions":
            break
    period, edge0 = 8000, None                                      # clock period in ps (timescale of the bench)
    first, count = FIRST * N, FRAMES * N
    acc = {u: np.zeros(count, dtype=np.int64) for u in bits_of}
    val: dict[str, int] = {}
    now = 0
    # clock edges are recovered from the register changes themselves: all of them happen on rising edges
    for line in fh:
        c = line[0]
        if c == "#":
            now = int(line[1:])
        elif c == "b":
            v, k = line[1:].split()
            if k not in names:
                continue
            new = int(v.replace("x", "0").replace("z", "0"), 2)
            old = val.get(k)
            val[k] = new
            if old is None or "x" in v:
                continue
            if edge0 is None:
                edge0 = now
            cyc = (now - edge0) // period - first
            if 0 <= cyc < count:
                acc[names[k]][cyc] += bin(old ^ new).count("1")
    return acc, bits_of


def compute(quick: bool) -> None:
    if shutil.which("iverilog") is None:
        raise SystemExit("  needs Icarus Verilog")
    res = {g: toggles(simulate(g)) for g in (0, 1)}
    rows, prof = [], []
    for u, _ in UNITS:
        a, b, bits = res[0][0][u], res[1][0][u], res[0][1][u]
        rows.append({"unit": u, "register_bits": bits, "toggles_per_clock": a.mean(), "toggles_per_clock_gated": b.mean(),
                     "activity_pct": 100 * a.mean() / bits, "activity_gated_pct": 100 * b.mean() / bits,
                     "ratio": b.mean() / a.mean() if a.mean() else 1.0})
        for g, x in ((0, a), (1, b)):
            m = x.reshape(FRAMES, N).mean(axis=0)
            prof += [{"unit": u, "gate_idle": g, "phase": i, "toggles": m[i]} for i in range(N)]
        print(f"    {u:30s} {bits:5d} bits  {a.mean():7.1f} → {b.mean():7.1f} toggles per clock  ({100 * (b.mean() / max(a.mean(), 1e-9) - 1):+5.0f} %)")
    tot = [sum(r[k] for r in rows) for k in ("toggles_per_clock", "toggles_per_clock_gated")]
    arith = {"butterfly outputs", "twiddle ROM outputs", "products (DSP outputs)"}
    ar = [sum(r[k] for r in rows if r["unit"] in arith) for k in ("toggles_per_clock", "toggles_per_clock_gated")]
    print(f"    all listed registers: {tot[0]:.0f} → {tot[1]:.0f} toggles per clock ({100 * (tot[1] / tot[0] - 1):+.0f} %)")
    check(0.2 < ar[1] / ar[0] < 0.35, f"gated arithmetic toggles at {ar[1] / ar[0]:.2f} of the ungated rate (utilisation of an R4MDC: 0.25)")
    if not quick:
        write_csv("e09_activity.csv", rows)
        write_csv("e09_profile.csv", prof)


def figure() -> None:
    rows, prof = read_csv("e09_activity.csv"), read_csv("e09_profile.csv")
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.3), layout="constrained", gridspec_kw=dict(width_ratios=[1.25, 1]))
    y = np.arange(len(rows))[::-1]
    ax[0].barh(y + 0.19, [r["toggles_per_clock"] for r in rows], 0.36, color=PAL["orange"], label="GATE_IDLE = 0")
    ax[0].barh(y - 0.19, [r["toggles_per_clock_gated"] for r in rows], 0.36, color=PAL["blue"], hatch="///", edgecolor="white",
               lw=0, label="GATE_IDLE = 1")
    top = max(r["toggles_per_clock"] for r in rows)
    for yy, r in zip(y, rows):
        d = 100 * (r["ratio"] - 1)
        ax[0].text(max(r["toggles_per_clock"], r["toggles_per_clock_gated"]) + 0.015 * top, yy,
                   "unchanged" if abs(d) < 0.5 else f"{d:+.0f} %".replace("-", "−"), va="center", fontsize=9)
    ax[0].set_yticks(y, [r["unit"] for r in rows])
    ax[0].grid(axis="y", visible=False)
    ax[0].set(xlabel="register bits toggling per clock (N = 64, W = T = 16)", xlim=(0, 1.2 * top))
    ax[0].set_title("(a) switching activity by unit", loc="left")
    ax[0].legend(loc="lower right", handlelength=1.4)

    for unit, col in (("products (DSP outputs)", PAL["violet"]), ("butterfly outputs", PAL["aqua"])):
        for g, ls in ((0, ":"), (1, "-")):
            q = [r for r in prof if r["unit"] == unit and r["gate_idle"] == g]
            ax[1].step([r["phase"] for r in q], [r["toggles"] for r in q], where="mid", color=col, ls=ls, lw=1.7,
                       label=unit.replace(" (DSP outputs)", "") + (", gated" if g else ""))
    ax[1].set(xlabel="clock cycle within a frame", ylabel="register bits toggling per clock", xlim=(0, N - 1), xticks=range(0, 65, 16))
    lo, hi = ax[1].get_ylim()
    ax[1].set_ylim(0, 1.32 * hi)
    ax[1].set_title("(b) the same over one frame", loc="left")
    ax[1].legend(loc="upper right", ncols=2, handlelength=1.8, columnspacing=1.2)
    save_figure(fig, "fig20_activity")


if __name__ == "__main__":
    raise SystemExit(run(__doc__, "E9 utilisation and switching activity", compute, figure))
