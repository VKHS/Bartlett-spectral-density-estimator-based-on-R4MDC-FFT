"""Structural figures: module tree with measured resources, and the word formats of the datapath."""

from __future__ import annotations

import csv
from pathlib import Path

from figlib import GRID, INK, INK2, PAL, block, canvas, label, line, rect, save, shade, tint

ROOT = Path(__file__).resolve().parents[2]


def _blocks(n: int = 64, w: int = 16) -> dict[str, dict[str, int]]:
    """Resources per unit of the N, W = T configuration (experiment E8)."""
    out = {}
    with (ROOT / "experiments" / "results" / "e08_blocks.csv").open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if (r["N"], r["W"], r["T"], r["GATE_IDLE"]) == (str(n), str(w), str(w), "0"):
                out[r["block"]] = {k: int(r[k]) for k in ("LUT_total", "FF", "DSP48E1")}
    return out


def fig_hierarchy(out):
    b = _blocks()

    def res(*names):
        t = [sum(b[n][k] for n in names) for k in ("LUT_total", "FF", "DSP48E1")]
        return " · ".join(f"{v} {u}" for v, u in zip(t, ("LUT", "FF", "DSP")) if v)

    fig, ax = canvas(10.5, 7.35, (0, 21.0), (0.0, 14.7))
    H = 0.98
    X = [0.15, 4.15, 8.15, 13.15]
    Wd = [3.35, 3.35, 4.35, 7.65]

    def node(col, y, name, text, color, res_text=""):
        x, w = X[col], Wd[col]
        block(ax, x, y - H / 2, w, H, "", color=color, lw=1.2)
        two = bool(res_text)
        label(ax, x + 0.16, y + 0.2, name, fs=9.2, color=INK, ha="left", weight="bold")
        label(ax, x + 0.16, y - 0.21, text, fs=8.5, color=INK2, ha="left")
        if two:
            label(ax, x + w - 0.14, y + 0.2, res_text, fs=8.5, color=shade(color, 0.42), ha="right")
        return x, y, w

    def link(a, c):
        xa, ya, wa = a
        xc, yc, _ = c
        xm = xa + wa + 0.32
        line(ax, [xa + wa, xm, xm, xc], [ya, ya, yc, yc], color=INK2, lw=1.0)

    top = node(0, 7.2, "bartlett_psd_r4mdc", "top level, N = 4ˢ", "blue")
    fft = node(1, 8.9, "r4mdc_fft", "stage chain, y_valid", "blue", "")
    acc = node(1, 0.95, "bartlett_accumulator", "4 lanes, K = N frames", "orange", "")
    st0 = node(2, 12.05, "r4mdc_stage0", "stage 0, phase t − B₀", "blue")
    st1 = node(2, 7.55, "r4mdc_stage", "stage 1, phases t − T₁, t − B₁", "blue")
    st2 = node(2, 3.55, "r4mdc_stage", "stage 2 (last), no twiddles", "blue")
    for a, c in ((top, fft), (top, acc), (fft, st0), (fft, st1), (fft, st2)):
        link(a, c)
    leaves = [
        (st0, 13.95, "delay_line × 3", "tapped input line, 3 · N/4 words", "aqua", "stage 0: tapped delay line"),
        (st0, 12.75, "r4_butterfly", "÷4 and 16 adders", "yellow", "stage 0: butterfly"),
        (st0, 11.0, "r4_twiddle_stage", "3 × twiddle_rom, 3 × cmul_twiddle, bypass", "violet", "stage 0: twiddle unit, phase counters"),
        (st1, 9.05, "delay_commutator", "6 × delay_line, 4 × 4 switch, D = 4", "aqua", "stage 1: delay commutator"),
        (st1, 7.85, "r4_butterfly", "÷4 and 16 adders", "yellow", "stage 1: butterfly"),
        (st1, 6.1, "r4_twiddle_stage", "3 × twiddle_rom, 3 × cmul_twiddle, bypass", "violet", "stage 1: twiddle unit, phase counters"),
        (st2, 4.15, "delay_commutator", "6 × delay_line, 4 × 4 switch, D = 1", "aqua", "stage 2: delay commutator"),
        (st2, 2.95, "r4_butterfly", "÷4 and 16 adders", "yellow", "stage 2: butterfly"),
    ]
    for parent, y, name, text, col, key in leaves:
        link(parent, node(3, y, name, text, col, res(key)))
    link(acc, node(3, 0.95, "4 accumulating lanes", "each: 2 squarers, 2 adders, N/4-word RAM", "orange", res("|Y|² + accumulator")))
    label(ax, X[3] + 0.16, 10.14, "counts include the lane-0 delay and the phase counters", fs=8.2, ha="left")
    label(ax, X[3] + 0.16, 5.24, "same unit, N/16 coefficients per multiplier", fs=8.2, ha="left")
    label(ax, 0.15, 14.25, "Module tree for N = 64, S = 3 stages", fs=10.5, color=INK, ha="left", weight="bold")
    label(ax, 0.15, 13.72, "Right column: 7-series primitives at W = T = 16", fs=9, ha="left")
    label(ax, 0.15, 13.24, "(Yosys 0.72, netlist simulated)", fs=9, ha="left")
    for i, (col, txt) in enumerate((("blue", "control and wiring"), ("aqua", "storage and reordering"), ("yellow", "adders"), ("violet", "multipliers and ROMs"),
                                    ("orange", "power and averaging"))):
        rect(ax, 0.2, 12.5 - 0.5 * i, 0.34, 0.28, tint(col, 0.6), ec=PAL[col], lw=1.0)
        label(ax, 0.7, 12.64 - 0.5 * i, txt, fs=8.8, ha="left")
    return save(fig, out, "fig21_hierarchy", ("svg",))


def fig_word_formats(out):
    """Bit weights along the datapath, W = T = 16, N = 64."""
    W = T = 16
    rows = [  # name, module, MSB weight, LSB weight, kind, discarded bits (from, to), note
        ("input sample x", "r4mdc_fft", 0, -(W - 1), "signed", None, "Q1.15, one sign bit"),
        ("operand ÷ 4", "r4_butterfly", -2, -(W - 1), "signed", (-W, -W - 1), "two bits cut off: always rounds down"),
        ("butterfly output", "r4_butterfly", 0, -(W - 1), "signed", None, "sum of four operands, cannot overflow"),
        ("twiddle factor", "twiddle_rom", 0, -(T - 1), "signed", None, "rounded cosine and sine"),
        ("product", "cmul_twiddle", 1, -(W + T - 2), "signed", None, "exact"),
        ("sum of two products", "cmul_twiddle", 2, -(W + T - 2), "signed", None, "exact"),
        ("rounded, saturated", "cmul_twiddle", 0, -(W - 1), "signed", (-W, -(W + T - 2)), "half up, then clamp"),
        ("square Re², Im²", "accumulator", 1, -(2 * W - 2), "unsigned", None, "exact"),
        ("power |Y|²", "accumulator", 1, -(2 * W - 2), "unsigned", None, "exact, never exceeds 2"),
        ("PSD accumulator", "accumulator", 7, -(2 * W - 2), "unsigned", None, "6 more bits for 64 frames"),
    ]
    dy = 1.0
    fig, ax = canvas(10.5, 5.6, (-12.4, 53.6), (-2.3, len(rows) * dy + 1.0))
    ax.set_aspect("auto")
    x = lambda weight: 7 - weight                                      # noqa: E731   MSB side on the left
    for e in range(7, -33, -1):
        major = e % 5 == 0
        if major:
            line(ax, [x(e) + 0.5] * 2, [-0.35, len(rows) * dy], color=GRID, lw=0.8, zorder=0)
            label(ax, x(e) + 0.5, -0.72, f"$2^{{{e}}}$", fs=9)
    label(ax, 20, -1.65, "weight of the bit", fs=9.5, color=INK)
    line(ax, [x(-1)] * 2, [-0.35, len(rows) * dy + 0.25], color=INK, lw=1.4, zorder=5)
    label(ax, x(-1), len(rows) * dy + 0.55, "binary point", fs=9, color=INK)
    col = {"r4mdc_fft": "blue", "r4_butterfly": "yellow", "twiddle_rom": "violet", "cmul_twiddle": "violet", "accumulator": "orange"}
    for i, (name, mod, hi, lo, kind, cut, note) in enumerate(rows):
        y = (len(rows) - 1 - i) * dy
        c = col[mod]
        label(ax, -0.4, y + 0.36, name, fs=9.2, color=INK, ha="right")
        for e in range(hi, lo - 1, -1):
            sign = kind == "signed" and e == hi
            rect(ax, x(e), y + 0.06, 1, 0.6, tint(c, 0.25 if sign else 0.7), ec="white", lw=0.9, zorder=2)
        if cut:
            for e in range(cut[0], cut[1] - 1, -1):
                rect(ax, x(e), y + 0.06, 1, 0.6, "white", ec=PAL["red"], lw=0.7, zorder=2, hatch="////")
        bits = hi - lo + 1
        label(ax, 40.2, y + 0.36, f"{bits} bits", fs=9.2, color=INK, ha="left", weight="bold")
        label(ax, 44.2, y + 0.36, note, fs=8.6, ha="left")
    for i, (txt, fc, ec, hatch) in enumerate((("sign bit", tint("blue", 0.25), "white", None), ("value bit", tint("blue", 0.7), "white", None),
                                              ("discarded", "white", PAL["red"], "////"))):
        rect(ax, 27.6 + 6.0 * i, -1.95, 1, 0.6, fc, ec=ec, lw=0.8, hatch=hatch, zorder=2)
        label(ax, 28.9 + 6.0 * i, -1.65, txt, fs=8.8, ha="left")
    return save(fig, out, "fig22_word_formats", ("svg",))


ALL = [fig_hierarchy, fig_word_formats]
