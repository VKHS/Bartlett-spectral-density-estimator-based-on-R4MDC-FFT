"""Explanation figures drawn from a register trace of the RTL (N = 16).

Every number, window and waveform in these figures is read from the registers of
rtl/src while Icarus Verilog runs rtl/tb/tb_trace_n16.v; the golden Python model is
used only to recognise which frame a register value belongs to.  Without Icarus
Verilog the functions print a note and leave the stored files untouched.
"""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

import numpy as np
from matplotlib.patches import Polygon

from figlib import GRID, INK, INK2, PAL, arrow, canvas, label, line, path, rect, save, shade, tint

ROOT = Path(__file__).resolve().parents[2]
for p in (ROOT / "python", ROOT / "rtl" / "scripts"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from bartlett_r4mdc import R4MDCConfig, r4_fft_safe  # noqa: E402
from trace_n16 import dcm, run_trace  # noqa: E402

FRAME = [PAL["blue"], PAL["orange"], PAL["aqua"], PAL["violet"], PAL["yellow"]]


def _have_simulator() -> bool:
    if shutil.which("iverilog"):
        return True
    print("  RTL views need Icarus Verilog; stored figures kept")
    return False


def _minus(v: int) -> str:
    return f"{v}".replace("-", "−")


# --------------------------------------------------------------- walk-through
def walkthrough_data(w: int = 12, t: int = 12) -> dict:
    """Trace of two complex tones (bins 3 and 9): register contents of frame 0."""
    n = np.arange(16 * 18)
    x = 0.6 * np.exp(2j * np.pi * 3 * n / 16) + 0.25 * np.exp(2j * np.pi * 9 * n / 16)
    xr, xi = (np.round(v * 2 ** (w - 1)).astype(np.int64) for v in (x.real, x.imag))
    tr = run_trace(xr, xi, w=w, t=t, n_clk=16 * 17 + 14, tag="walkthrough")

    def grid(names, start):                                       # 4 lanes x 4 cycles
        return [[dcm(tr[nm][start + c], w) for c in range(4)] for nm in names]

    # butterfly inputs of stage 0 are the ends of the taps and the input register
    ops0 = [[dcm(tr[nm][13 + c], w) for c in range(4)] for nm in ("tap3_3", "tap2_3", "tap1_3", "x_q")]
    g = {
        "ops0": ops0,
        "bf0": grid(("bf0_0", "bf0_1", "bf0_2", "bf0_3"), 14),
        "tw": grid(("tw_0", "tw_1", "tw_2", "tw_3"), 16),
        "ops1": grid(("out0_2", "out1_1", "out2_0", "sw_3"), 20),
        "y": grid(("bf1_0", "bf1_1", "bf1_2", "bf1_3"), 21),
    }
    g["pw"] = [[tr[f"pw_{q}"][23 + c] for c in range(4)] for q in range(4)]
    beats = [i for i, v in enumerate(tr["out_valid"]) if v == 1]
    psd = np.zeros(16, dtype=np.int64)
    for i in beats[:4]:
        for q in range(4):
            psd[(tr["out_bin"][i] >> (4 * q)) & 15] = tr[f"psd_{q}"][i]
    g["psd"], g["psd_clock"], g["w"] = psd, beats[0], w
    # the trace must agree with the golden model
    cfg = R4MDCConfig(log4n=2, w=w, t=t)
    yr, yi = r4_fft_safe(xr[:16], xi[:16], cfg)
    assert all(g["y"][q][c] == (yr[0, 4 * c + q], yi[0, 4 * c + q]) for q in range(4) for c in range(4))
    return g


def fig_walkthrough(out):
    if not _have_simulator():
        return []
    g = walkthrough_data()
    w = g["w"]
    full = 2 ** (w - 1)
    cw, ch, gx, gy = 1.42, 0.86, 2.55, 2.35                        # cell size, gaps
    fig, ax = canvas(10.5, 6.5, (-1.6, 22.95), (-1.85, 11.85))
    ax.set_aspect("auto")

    def table(ix, iy, title, sub, rows, cols, cells, power=False):
        x0, y0 = ix * (4 * cw + gx), (1 - iy) * (4 * ch + gy) + 1.0
        label(ax, x0 - 0.05, y0 + 4 * ch + 1.02, title, fs=9.6, color=INK, ha="left", weight="bold")
        label(ax, x0 - 0.05, y0 + 4 * ch + 0.62, sub, fs=8.8, ha="left")
        for c in range(4):
            label(ax, x0 + (c + 0.5) * cw, y0 + 4 * ch + 0.2, cols[c], fs=8.6)
            for r in range(4):
                v = cells[r][c]
                mag = np.sqrt(v) / full if power else np.hypot(*v) / full
                y = y0 + (3 - r) * ch
                col = "orange" if power else "blue"
                rect(ax, x0 + c * cw, y, cw, ch, fc=tint(col, 1 - 0.75 * min(mag / 0.62, 1.0) ** 0.8), ec="white", lw=1.6, zorder=2)
                if power:
                    label(ax, x0 + (c + 0.5) * cw, y + ch / 2, f"{v:,}".replace(",", " "), fs=8.4, color=INK)
                else:
                    label(ax, x0 + (c + 0.5) * cw, y + 0.61 * ch + 0.02, _minus(v[0]), fs=8.8, color=INK)
                    im = f"+ {v[1]}j" if v[1] >= 0 else f"− {-v[1]}j"
                    label(ax, x0 + (c + 0.5) * cw, y + 0.27 * ch, im, fs=8.8, color=INK)
        for r in range(4):
            label(ax, x0 - 0.14, y0 + (3.5 - r) * ch, rows[r], fs=8.6, ha="right")
        return x0, y0

    lanes = [f"lane {q}" for q in range(4)]
    a = table(0, 0, "1  Butterfly operands", "cycles 13–16: the tapped line holds x[n], n = 0…3",
              ["a: x[n]", "x[n+4]", "x[n+8]", "x[n+12]"], [f"n = {c}" for c in range(4)], g["ops0"])
    b = table(1, 0, "2  After the first butterfly", "cycles 14–17: operands ÷ 4, then sums", lanes, [f"n = {c}" for c in range(4)], g["bf0"])
    c = table(2, 0, "3  After the twiddle multipliers", r"cycles 16–19: lane m times $W_{16}^{\,nm}$, rounded", lanes, [f"n = {c}" for c in range(4)], g["tw"])
    d = table(0, 1, "4  After the delay commutator", "cycles 20–23: rows and columns exchanged", ["n = 0", "n = 1", "n = 2", "n = 3"],
              [f"lane {c}" for c in range(4)], g["ops1"])
    e = table(1, 1, "5  FFT output Y = X / 16", "cycles 21–24: bin k = 4 · lane + beat", lanes, [f"beat {c}" for c in range(4)], g["y"])
    f = table(2, 1, "6  Power |Y|²", "cycles 23–26: one number per bin", lanes, [f"beat {c}" for c in range(4)], g["pw"], power=True)
    for p, q, txt in ((a, b, "÷4, +"), (b, c, "×W"), (d, e, "÷4, +"), (e, f, "| · |²")):
        ym = p[1] + 2 * ch
        arrow(ax, p[0] + 4 * cw + 0.15, ym, q[0] - 1.12, ym, color=INK, lw=1.5, ms=12)
        label(ax, (p[0] + 4 * cw + q[0] - 0.97) / 2, ym + 0.3, txt, fs=9, color=INK)
    # wrap from table 3 to table 4
    yl = d[1] + 4 * ch + 1.62
    path(ax, [(c[0] + 4 * cw + 0.12, c[1] + 2 * ch), (c[0] + 4 * cw + 0.5, c[1] + 2 * ch), (c[0] + 4 * cw + 0.5, yl), (-1.38, yl),
              (-1.38, d[1] + 2 * ch), (-1.1, d[1] + 2 * ch)], color=INK, lw=1.5, ms=12)
    # result line
    bins = [int(k) for k in np.argsort(g["psd"])[-2:][::-1]]
    lsb = 2.0 ** -(2 * w - 2)
    p1, p2 = (g["psd"][k] * lsb for k in bins)
    num = lambda k: f"{g['psd'][k]:,}".replace(",", " ")                      # noqa: E731
    y0 = g["y"][0][0]
    for i, (txt, col) in enumerate((
            (f"After 16 frames the accumulator delivers the PSD:  P[{bins[0]}] = {num(bins[0])} × 2⁻²² = {p1:.3f}  (theory 16 · 0.60² = 5.760),", INK),
            (f"P[{bins[1]}] = {num(bins[1])} × 2⁻²² = {p2:.3f}  (theory 16 · 0.25² = 1.000).", INK),
            (f"Bin 0 holds {_minus(y0[0])} {'−' if y0[1] < 0 else '+'} {abs(y0[1])}j although the input has no DC part: the ÷4 scaler always rounds down, "
             "and these offsets collect in the lowest bins.", INK),
            ("Input: x[n] = 0.60 exp(j2π·3n/16) + 0.25 exp(j2π·9n/16), W = T = 12 bits.  Values in units of 2⁻¹¹, colour = magnitude, "
             "read from the RTL registers.", INK2))):
        label(ax, -1.45, 0.25 - 0.56 * i, txt, fs=9.2, color=col, ha="left")
    return save(fig, out, "fig23_walkthrough", ("svg",))


# ---------------------------------------------------------- reservation table
def fig_reservation(out):
    if not _have_simulator():
        return []
    frames, w = 4, 16
    rng = np.random.default_rng(23)
    x = rng.integers(-23000, 23000, size=(2, 16 * frames))
    n_clk = 16 * frames + 12
    tr = run_trace(x[0], x[1], w=w, t=16, n_clk=n_clk, tag="reservation")
    cfg = R4MDCConfig(log4n=2, w=w, t=16)
    stages: list = []
    yr, yi = r4_fft_safe(x[0].reshape(frames, 16), x[1].reshape(frames, 16), cfg, trace=stages)

    def tags(re, im):                                             # value -> frame
        return {(int(a), int(b)): f for f in range(frames) for a, b in zip(np.ravel(re[f]), np.ravel(im[f]))}

    from bartlett_r4mdc.fft_r4mdc import r4_butterfly_safe
    v = [(x[0].reshape(frames, 4, 4)[:, m], x[1].reshape(frames, 4, 4)[:, m]) for m in range(4)]
    bf = r4_butterfly_safe(*v)
    t_x = tags(x[0].reshape(frames, 16), x[1].reshape(frames, 16))
    t_bf = tags(np.stack([o[0] for o in bf], 1), np.stack([o[1] for o in bf], 1))
    t_tw = tags(stages[0][1], stages[0][2])
    t_y = tags(yr, yi)
    pw = {int(a) ** 2 + int(b) ** 2: f for f in range(frames) for a, b in zip(yr[f], yi[f])}

    def find(col, table, power=False):
        return [None if val is None else (table.get(val) if power else table.get(dcm(val, w))) for val in tr[col]]

    rows = [
        ("input register", [find("x_q", t_x)]),
        ("tapped delay line", [find(f"tap{i}_{j}", t_x) for i in (1, 2, 3) for j in range(4)]),
        ("butterfly 0", [find(f"bf0_{q}", t_bf) for q in range(4)]),
        ("products", [find(f"m_{q}", t_bf) for q in range(4)]),
        ("rounded products", [find(f"tw_{q}", t_tw) for q in range(4)]),
        ("delay commutator", [find(nm, t_tw) for nm in ("in1_0", "in2_0", "in2_1", "in3_0", "in3_1", "in3_2", "sw_0", "sw_1", "sw_2", "sw_3",
                                                       "out0_0", "out0_1", "out0_2", "out1_0", "out1_1", "out2_0")]),
        ("butterfly 1 = FFT output", [find(f"bf1_{q}", t_y) for q in range(4)]),
        ("power words", [find(f"pw_{q}", pw, True) for q in range(4)]),
    ]
    # ---- liveness: a word counts while it still has to be used
    cyc = np.arange(n_clk)

    def live_taps(t):
        cnt = 0
        for i in (1, 2, 3):
            for j in range(4):
                val = tr[f"tap{i}_{j}"][t]
                key = None if val is None else dcm(val, w)
                if key in t_x:
                    f, k = t_x[key], [n for n in range(16) if (int(x[0][16 * t_x[key] + n]), int(x[1][16 * t_x[key] + n])) == key][0]
                    cnt += t <= 13 + (k % 4) + 16 * f                    # last use: butterfly input cycle
        return cnt

    def live_dc(t):
        cnt = 0
        for nm in ("in1_0", "in2_0", "in2_1", "in3_0", "in3_1", "in3_2", "sw_0", "sw_1", "sw_2", "sw_3",
                   "out0_0", "out0_1", "out0_2", "out1_0", "out1_1", "out2_0"):
            val = tr[nm][t]
            cnt += val is not None and dcm(val, w) in t_tw
        return cnt

    taps, dc = [live_taps(int(t)) for t in cyc], [live_dc(int(t)) for t in cyc]
    import matplotlib.pyplot as plt
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(10.5, 5.9), sharex=True, layout="constrained", gridspec_kw=dict(height_ratios=[2.35, 1]))
    show = 58
    for i, (name, cols) in enumerate(rows):
        y = len(rows) - 1 - i
        h = 0.78 / len(cols)
        for j, col in enumerate(cols):
            y0 = y + 0.39 - (j + 1) * h
            for t in range(show):
                f = col[t]
                ax.add_patch(plt.Rectangle((t, y0), 1, h, fc=FRAME[f % 5] if f is not None else "#eeeeec", ec="white",
                                           lw=0.5 if len(cols) <= 4 else 0.25))
    for f in range(3):
        t0 = 16 * f + 1
        ax.text(t0 + 8, len(rows) - 0.36, f"frame {f} enters", ha="center", va="bottom", fontsize=9, color=shade(FRAME[f], 0.3))
    ax.set(xlim=(0, show), ylim=(-0.55, len(rows) + 0.05))
    ax.set_yticks(range(len(rows))[::-1], [r[0] for r in rows])
    ax.grid(False)
    ax.set_title("(a) which frame each register holds (one row per word; grey: a value nobody reads)", loc="left")
    for s in ("left", "bottom"):
        ax.spines[s].set_visible(False)
    bx.fill_between(cyc[:show], taps[:show], step="post", color=PAL["aqua"], alpha=0.35, lw=0)
    bx.step(cyc[:show], taps[:show], where="post", color=shade("aqua", 0.2), lw=1.6, label="tapped delay line, 12 words")
    bx.step(cyc[:show], dc[:show], where="post", color=PAL["violet"], lw=1.6, ls="--", label="delay commutator, 16 words")
    bx.axhline(12, color=GRID, lw=1.2)
    bx.set(xlabel="clock cycle (one sample per cycle, no gaps)", ylabel="words in use", ylim=(0, 21.5), yticks=[0, 4, 8, 12, 16], xlim=(0, show),
           xticks=range(0, show + 1, 8))
    bx.set_title("(b) storage that still waits to be used", loc="left")
    bx.legend(loc="upper left", ncols=2, handlelength=2.0)
    steady = slice(16, 48)
    print(f"  words in use, frames 1-2: tapped line {np.mean(taps[steady]):.2f} of 12, commutator {np.mean(dc[steady]):.2f} of 16")
    return save(fig, out, "fig24_reservation", ("svg",))


# -------------------------------------------------------------- control signals
def fig_control(out):
    if not _have_simulator():
        return []
    rng = np.random.default_rng(24)
    x = rng.integers(-20000, 20000, size=(2, 80))
    tr = run_trace(x[0], x[1], w=16, t=16, n_clk=52, idle_at=26, idle_len=3, tag="control")
    n = 48
    act0 = [int(v is not None and v < 4) for v in tr["bf_ph0"]]
    act1 = [int(v is not None and v < 4) for v in tr["bf_ph1"]]
    sig = [
        ("in_valid", "bit", tr["in_valid"], "input valid = clock enable", "blue"),
        ("t", "bus", tr["t"], "sample presented in this cycle", "blue"),
        ("t − B₀ mod 16", "bus", tr["bf_ph0"], "stage 0: butterfly phase", "aqua"),
        ("window 0", "bit", act0, "operand slot of butterfly 0", "aqua"),
        ("bypass", "bit", tr["bypass0"], "coefficient is W⁰: skip the multiplier", "aqua"),
        ("sel", "bus", tr["sel"], "stage 1: position of the 4 × 4 switch", "violet"),
        ("t − B₁ mod 16", "bus", tr["bf_ph1"], "stage 1: butterfly phase", "violet"),
        ("window 1", "bit", act1, "operand slot of butterfly 1", "violet"),
        ("fft_valid", "bit", tr["y_valid"], "FFT output beat", "orange"),
        ("fft_tau", "bus", tr["y_tau"], "beat number, gives the bin index", "orange"),
        ("frame", "bus", tr["frame"], "frames accumulated so far", "orange"),
    ]
    dy, h = 1.0, 0.62
    fig, ax = canvas(10.5, 5.55, (-15.6, n + 0.4), (-2.35, len(sig) * dy + 1.05))
    ax.set_aspect("auto")
    gap = [i for i in range(n) if tr["in_valid"][i] == 0]
    rect(ax, gap[0], -0.55, len(gap), len(sig) * dy + 0.55, fc="#f1f0ec", zorder=0)
    label(ax, gap[0] + len(gap) / 2, len(sig) * dy + 0.28, "input gap:\neverything holds", fs=8.8)
    for i in range(0, n + 1, 8):
        line(ax, [i, i], [-0.45, len(sig) * dy], color=GRID, lw=0.8, zorder=0)
        label(ax, i, -0.8, str(i), fs=8.8)
    label(ax, n / 2, -1.45, "clock cycle after reset (N = 16)", fs=9.2, color=INK)
    for r, (name, kind, vals, text, col) in enumerate(sig):
        y = (len(sig) - 1 - r) * dy
        label(ax, -0.5, y + 0.44, name, fs=9.2, color=INK, ha="right", weight="bold")
        label(ax, -0.5, y + 0.08, text, fs=8.2, ha="right")
        c = PAL[col]
        if kind == "bit":
            xs, ys = [], []
            for i in range(n):
                v = vals[i] or 0
                xs += [i, i + 1]
                ys += [y + v * h, y + v * h]
                if v:
                    rect(ax, i, y, 1, h, fc=tint(c, 0.72), zorder=1)
            ax.plot(xs, ys, color=shade(c, 0.12), lw=1.5, zorder=3, solid_joinstyle="miter")
        else:
            i = 0
            while i < n:
                j = i
                while j + 1 < n and vals[j + 1] == vals[i]:
                    j += 1
                e = 0.16
                pts = [(i, y + h / 2), (i + e, y + h), (j + 1 - e, y + h), (j + 1, y + h / 2), (j + 1 - e, y), (i + e, y)]
                ax.add_patch(Polygon(pts, closed=True, fc=tint(c, 0.86), ec=shade(c, 0.12), lw=1.0, zorder=2))
                if vals[i] is not None:
                    label(ax, (i + j + 1) / 2, y + h / 2 - 0.01, str(vals[i]), fs=7.6 if vals[i] > 9 else 8.4, color=INK)
                i = j + 1
    return save(fig, out, "fig25_control", ("svg",))


ALL = [fig_walkthrough, fig_reservation, fig_control]
