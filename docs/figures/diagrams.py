"""Block diagrams of the R4MDC Bartlett PSD estimator (vector graphics)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "python"))

from bartlett_r4mdc import R4MDCConfig, schedule  # noqa: E402
from figlib import (GRAY, INK, INK2, PAL, arrow, block, canvas, delay, dot,  # noqa: E402
                    label, line, op_circle, path, rect, save, shade, tint, trapezoid)


# =========================================================================
# Fig. 1 -- system overview
# =========================================================================
def fig_system(out):
    fig, ax = canvas(16.0, 6.9, (0, 32.5), (-0.2, 13.6))
    lanes = [8.75, 7.65, 6.55, 5.45]

    # ---- input
    label(ax, 0.95, 7.0, "x[n]", fs=11, color=INK, weight="bold")
    label(ax, 0.95, 6.25, "W-bit complex\nQ1.(W−1)\n1 sample / clock", fs=7.5)
    arrow(ax, 0.2, lanes[3], 2.35, lanes[3], color=INK, lw=1.6)

    # ---- FFT engine container
    block(ax, 1.9, 3.15, 19.6, 8.25, color="blue", fill=tint("blue", 0.95), lw=1.4, rounding=0.35,
          zorder=1)
    label(ax, 11.7, 10.95, "R4MDC FFT engine with modified safe scaling", fs=10.5, color=shade("blue", 0.35),
          weight="bold")
    label(ax, 11.7, 10.4, r"every butterfly divides its inputs by 4   $\Rightarrow$   $Y_i[k] = X_i[k]\,/\,N$",
          fs=8.8, color=INK2)

    # stage 0: tapped delay line (input at the bottom, taps at the lane heights)
    block(ax, 2.35, 4.75, 2.25, 4.65, "", color="aqua")
    label(ax, 3.47, 9.75, "tapped delay line", fs=8.2, color=INK, weight="bold")
    cx = 3.05
    dot(ax, cx, lanes[3], zorder=6)
    line(ax, [2.35, cx], [lanes[3], lanes[3]], color=INK, lw=1.4, zorder=4)
    for k in range(3):
        ya, yb = lanes[3 - k], lanes[2 - k]
        ym = (ya + yb) / 2
        line(ax, [cx, cx], [ya, ym - 0.24], color=INK2, zorder=4)
        delay(ax, cx, ym, 1.05, 0.48, r"$z^{-N/4}$", fs=7.6, zorder=5)
        line(ax, [cx, cx], [ym + 0.24, yb], color=INK2, zorder=4)
        dot(ax, cx, yb, zorder=6)
    for yy in lanes:
        line(ax, [cx, 4.6], [yy, yy], color=INK2, zorder=4)
    for yy, nm in zip(lanes, ("a", "b", "c", "d")):
        label(ax, 4.3, yy + 0.2, nm, fs=6.8)
    label(ax, 3.47, 4.95, r"3$\times$N/4 words", fs=7.0)

    def stage(x0, has_mult, name):
        # x0 = left edge; returns right edge
        # safe scaler
        for yy in lanes:
            block(ax, x0, yy - 0.24, 0.62, 0.48, "÷4", color="red", fs=7.6, rounding=0.06)
        # butterfly
        block(ax, x0 + 0.85, 4.95, 0.95, 4.2, "", color="blue")
        label(ax, x0 + 1.325, 7.1, "BF4", fs=9, color=INK, weight="bold", rotation=90)
        for yy in lanes:
            line(ax, [x0 + 0.62, x0 + 0.85], [yy, yy], color=INK2)
        xr = x0 + 1.8
        if has_mult:
            line(ax, [xr, xr + 0.95], [lanes[0], lanes[0]], color=INK2)
            for yy in lanes[1:]:
                line(ax, [xr, xr + 0.25], [yy, yy], color=INK2)
                op_circle(ax, xr + 0.5, yy, "×", r=0.25, color="violet", fs=9)
                line(ax, [xr + 0.75, xr + 0.95], [yy, yy], color=INK2)
            block(ax, xr + 0.12, 4.15, 0.76, 0.55, "ROM", color="violet", fs=7, rounding=0.06)
            line(ax, [xr + 0.5, xr + 0.5], [4.7, lanes[3] - 0.25], color=PAL["violet"], lw=0.9)
            xr += 0.95
        label(ax, (x0 + xr) / 2, 4.55 if not has_mult else 3.75, name, fs=7.8, color=INK2)
        return xr

    def lanes_between(xa, xb):
        for yy in lanes:
            line(ax, [xa, xb], [yy, yy], color=INK2)

    xs0 = 5.0
    for yy in lanes:
        line(ax, [4.6, xs0], [yy, yy], color=INK2)
    x = stage(xs0, True, "stage 0")
    # delay commutator 1
    lanes_between(x, x + 0.35)
    block(ax, x + 0.35, 4.95, 1.75, 4.2, "", color="aqua")
    label(ax, x + 1.22, 7.55, "delay\ncommu-\ntator", fs=8, color=INK, weight="bold")
    label(ax, x + 1.22, 5.6, r"$D_1=N/16$", fs=7.6)
    x += 2.1
    lanes_between(x, x + 0.3)
    x = stage(x + 0.3, True, "stage 1")
    lanes_between(x, x + 0.5)
    label(ax, x + 0.95, 7.1, "· · ·", fs=16, color=INK2)
    x += 1.4
    lanes_between(x, x + 0.3)
    block(ax, x + 0.3, 4.95, 1.75, 4.2, "", color="aqua")
    label(ax, x + 1.17, 7.55, "delay\ncommu-\ntator", fs=8, color=INK, weight="bold")
    label(ax, x + 1.17, 5.6, r"$D_{S-1}=1$", fs=7.6)
    x += 2.05
    lanes_between(x, x + 0.3)
    x = stage(x + 0.3, False, "stage S−1")
    xo = 21.5
    lanes_between(x, xo)
    label(ax, (x + xo) / 2 + 0.1, 9.25, "4 lanes", fs=7.6)

    # ---- added unit 1: |.|^2
    block(ax, 21.95, 4.65, 1.75, 4.6, color="orange", fill=tint("orange", 0.93), lw=1.2, rounding=0.2,
          zorder=1)
    for yy in lanes:
        line(ax, [xo, 22.25], [yy, yy], color=INK2)
        block(ax, 22.25, yy - 0.27, 1.15, 0.54, r"$|\cdot|^2$", color="orange", fs=8.5, rounding=0.06)
    label(ax, 22.82, 9.65, "① power unit", fs=8.4, color=shade("orange", 0.3), weight="bold")
    label(ax, 22.82, 4.25, r"$Y_r^2+Y_i^2$" + "\n2W bits", fs=7.4)

    # ---- added unit 2: accumulator
    block(ax, 24.25, 4.65, 3.9, 4.6, color="orange", fill=tint("orange", 0.93), lw=1.2, rounding=0.2,
          zorder=1)
    label(ax, 26.2, 9.65, "② accumulator", fs=8.4, color=shade("orange", 0.3), weight="bold")
    for q, yy in enumerate(lanes):
        line(ax, [23.4, 24.55], [yy, yy], color=INK2)
        op_circle(ax, 24.85, yy, "+", r=0.22, color="orange", fs=9)
        line(ax, [25.07, 25.4], [yy, yy], color=INK2)
        block(ax, 25.4, yy - 0.3, 2.45, 0.6, f"bank {q}:  N/4 words", color="yellow", fs=7.3, rounding=0.06)
    label(ax, 26.2, 4.25, "first frame overwrites,\nlast frame streams out", fs=7.4)
    # ---- output
    for yy in lanes:
        line(ax, [27.85, 28.4], [yy, yy], color=INK2)
    block(ax, 28.4, 5.0, 0.5, 4.1, "", color="gray", fill=tint("#8a8a8a", 0.8), edge=GRAY, rounding=0.06)
    label(ax, 28.65, 7.05, "out reg", fs=7, rotation=90, color=INK)
    arrow(ax, 28.9, 7.1, 30.0, 7.1, color=INK, lw=1.6)
    label(ax, 31.1, 7.75, r"$\hat P_B[k]$", fs=11.5, color=INK, weight="bold")
    label(ax, 31.1, 6.75, "4 bins / beat\nN/4 beats per estimate\none estimate per N² samples", fs=7.3)

    # ---- control
    block(ax, 2.35, 0.25, 25.8, 1.45, "", color="gray", fill=tint("#8a8a8a", 0.9), edge=GRAY, rounding=0.2)
    label(ax, 15.25, 1.2, "control:  sample counter  t mod N   ·   start-up counter (latency N + 4S − 3)"
          "   ·   frame counter  f = 0 … K−1   (K = N)", fs=8.4, color=INK)
    label(ax, 15.25, 0.62, r"switch state $c=\lfloor (t-T_s)/D_s\rfloor$ mod 4     twiddle index "
          r"$n=(t-B_s)$ mod $D_s$     first $=(f=0)$, last $=(f=K-1)$", fs=7.7, color=INK2)
    for xc in (8.45 + 0.75, 16.0):
        line(ax, [xc, xc], [1.7, 4.95], color=GRAY, lw=0.9, ls=(0, (3, 2)))
    for xc in (7.6 + 0.0, 12.3):
        line(ax, [xc, xc], [1.7, 4.15], color=GRAY, lw=0.9, ls=(0, (3, 2)))
    line(ax, [26.2, 26.2], [1.7, 4.65], color=GRAY, lw=0.9, ls=(0, (3, 2)))

    # ---- equations
    block(ax, 21.95, 11.05, 10.3, 2.3, "", color="orange", fill="white", lw=1.0, rounding=0.2)
    label(ax, 27.1, 12.65, "the Bartlett normalisation comes for free when K = N", fs=8.4,
          color=shade("orange", 0.35), weight="bold")
    label(ax, 27.1, 11.75,
          r"$\sum_{i=0}^{K-1}|Y_i[k]|^2=\frac{1}{N^2}\sum_{i}|X_i[k]|^2=\frac{1}{KN}\sum_{i}|X_i[k]|^2=\hat P_B[k]$",
          fs=10, color=INK)
    block(ax, 1.9, 11.8, 11.0, 1.55, "", color="blue", fill="white", lw=1.0, rounding=0.2)
    label(ax, 7.4, 12.85, "radix-4 multi-path delay commutator", fs=8.4, color=shade("blue", 0.35),
          weight="bold")
    label(ax, 7.4, 12.25, r"$S=\log_4 N$ stages,  $3(S-1)$ complex multipliers,  25 % utilisation,  "
          r"$\frac{7N}{4}-4$ delay words", fs=8.2, color=INK)
    return save(fig, out, "fig01_system_overview")


# =========================================================================
# Fig. 2 -- detailed R4MDC datapath for N = 64
# =========================================================================
def fig_datapath(out):
    fig, ax = canvas(19.0, 8.3, (-0.4, 31.0), (-0.7, 12.6))
    L = [9.6, 7.8, 6.0, 4.2]               # lane y
    names = ["a", "b", "c", "d"]

    def lanes(xa, xb, which=(0, 1, 2, 3)):
        for q in which:
            line(ax, [xa, xb], [L[q], L[q]], color=INK2)

    # ---- tapped delay line (stage 0)
    label(ax, 0.1, L[3] + 0.38, "x[t]", fs=10, color=INK, weight="bold", ha="left")
    line(ax, [-0.3, 1.6], [L[3], L[3]], color=INK, lw=1.4)
    dot(ax, 1.6, L[3])
    for k in range(3):
        y0, y1 = L[3 - k], L[2 - k]
        line(ax, [1.6, 1.6], [y0, y0 + 0.45], color=INK2)
        delay(ax, 1.6, (y0 + y1) / 2, 1.1, 0.62, r"$z^{-16}$", fs=8.6)
        line(ax, [1.6, 1.6], [y1 - 0.45, y1], color=INK2)
        dot(ax, 1.6, y1)
    taps = [r"$x[t-48]$", r"$x[t-32]$", r"$x[t-16]$", r"$x[t]$"]
    for q in range(4):
        lanes(1.6, 3.05, (q,))
        label(ax, 2.35, L[q] + 0.3, taps[q], fs=7.4)

    def scaler(x):
        for q in range(4):
            block(ax, x, L[q] - 0.25, 0.6, 0.5, "÷4", color="red", fs=7.6, rounding=0.06)

    def bf(x, title):
        block(ax, x, L[3] - 0.65, 1.05, L[0] - L[3] + 1.3, "", color="blue")
        label(ax, x + 0.525, (L[0] + L[3]) / 2, title, fs=9.5, color=INK, weight="bold", rotation=90)
        for q in range(4):
            label(ax, x + 0.16, L[q] + 0.22, names[q] if title == "BF4" else "", fs=6.5)

    def twiddles(x, exps):
        line(ax, [x, x + 0.45], [L[0], L[0]], color=INK2)
        delay(ax, x + 0.85, L[0], 0.8, 0.5, r"$z^{-2}$", color="gray", fs=7.6)
        line(ax, [x + 1.25, x + 1.7], [L[0], L[0]], color=INK2)
        for q in (1, 2, 3):
            line(ax, [x, x + 0.6], [L[q], L[q]], color=INK2)
            op_circle(ax, x + 0.85, L[q], "×", r=0.25, color="violet", fs=9.5)
            line(ax, [x + 1.1, x + 1.7], [L[q], L[q]], color=INK2)
            block(ax, x + 0.2, L[q] - 1.17, 1.3, 0.55, exps[q - 1], color="violet", fs=8, rounding=0.06)
            line(ax, [x + 0.85, x + 0.85], [L[q] - 0.62, L[q] - 0.25], color=PAL["violet"], lw=0.9)
        return x + 1.7

    def commutator(x, d):
        din = [None, d, 2 * d, 3 * d]
        dout = [3 * d, 2 * d, d, None]
        for q in range(4):
            if din[q]:
                line(ax, [x, x + 0.25], [L[q], L[q]], color=INK2)
                delay(ax, x + 0.85, L[q], 1.2, 0.55, rf"$z^{{-{din[q]}}}$", fs=8.2)
                line(ax, [x + 1.45, x + 1.75], [L[q], L[q]], color=INK2)
            else:
                line(ax, [x, x + 1.75], [L[q], L[q]], color=INK2)
        sx = x + 1.75
        block(ax, sx, L[3] - 0.65, 1.35, L[0] - L[3] + 1.3, "", color="yellow")
        label(ax, sx + 0.675, L[0] + 0.42, "4×4 switch", fs=7.6, color=INK, weight="bold")
        # wiring of one switch state (c = 1) drawn inside the box
        for q in range(4):
            p = (1 - q) % 4
            ax.plot([sx + 0.1, sx + 1.25], [L[p], L[q]], color=shade("yellow", 0.45), lw=1.0, zorder=5,
                    alpha=0.85, solid_capstyle="butt")
        label(ax, sx + 0.675, L[3] - 0.38, "c = 1 shown", fs=6.4, color=INK2)
        ox = sx + 1.35
        for q in range(4):
            if dout[q]:
                line(ax, [ox, ox + 0.25], [L[q], L[q]], color=INK2)
                delay(ax, ox + 0.85, L[q], 1.2, 0.55, rf"$z^{{-{dout[q]}}}$", fs=8.2)
                line(ax, [ox + 1.45, ox + 1.75], [L[q], L[q]], color=INK2)
            else:
                line(ax, [ox, ox + 1.75], [L[q], L[q]], color=INK2)
        return ox + 1.75, sx

    x = 3.05
    scaler(x)
    lanes(x + 0.6, x + 0.85)
    bf(x + 0.85, "BF4")
    tw0_x = x + 1.9
    x = twiddles(x + 1.9, [r"$W_{64}^{\,n}$", r"$W_{64}^{\,2n}$", r"$W_{64}^{\,3n}$"])
    s0_end = x
    lanes(x, x + 0.35)
    x, sw1 = commutator(x + 0.35, 4)
    dc1 = (s0_end + 0.35, x)
    scaler(x)
    lanes(x + 0.6, x + 0.85)
    bf(x + 0.85, "BF4")
    s1_start = dc1[1]
    tw1_x = x + 1.9
    x = twiddles(x + 1.9, [r"$W_{64}^{\,4n}$", r"$W_{64}^{\,8n}$", r"$W_{64}^{\,12n}$"])
    s1_end = x
    lanes(x, x + 0.35)
    x, sw2 = commutator(x + 0.35, 1)
    dc2 = (s1_end + 0.35, x)
    scaler(x)
    lanes(x + 0.6, x + 0.85)
    bf(x + 0.85, "BF4")
    x += 1.9
    for q in range(4):
        arrow(ax, x, L[q], x + 0.9, L[q], color=INK, lw=1.3)
        label(ax, x + 1.05, L[q] + 0.0, rf"lane {q}:  $k={16 * q}+\mathrm{{rev}}_4(\tau)$", fs=8.3,
              color=INK, ha="left")

    # ---- headers
    hy = 11.25
    def header(xa, xb, text, sub, color):
        block(ax, xa, hy - 0.42, xb - xa, 0.84, "", color=color, fill=tint(color, 0.9), lw=1.0, rounding=0.15)
        label(ax, (xa + xb) / 2, hy + 0.12, text, fs=8.8, color=shade(color, 0.35), weight="bold")
        label(ax, (xa + xb) / 2, hy - 0.22, sub, fs=7.3, color=INK2)
    header(0.6, s0_end, "stage 0", r"tapped line $3\times16$, $N_0=64$, $D_0=16$", "blue")
    header(dc1[0], dc1[1], "delay commutator 1", r"$D_1=4$: delays 0,4,8,12 | 12,8,4,0", "aqua")
    header(dc1[1] + 0.02, s1_end, "stage 1", r"$N_1=16$, $D_1=4$", "blue")
    header(dc2[0], dc2[1], "delay commutator 2", r"$D_2=1$: delays 0,1,2,3 | 3,2,1,0", "aqua")
    header(dc2[1] + 0.02, dc2[1] + 2.0, "stage 2", r"$N_2=4$", "blue")

    # ---- control bus
    by = 1.55
    line(ax, [0.6, 26.6], [by, by], color=GRAY, lw=2.2)
    label(ax, 0.6, by - 0.42, r"cnt $=t$ mod 64", fs=8, color=INK2, ha="left")
    for sx in (sw1, sw2):
        line(ax, [sx + 0.675, sx + 0.675], [by, L[3] - 0.65], color=GRAY, lw=0.9, ls=(0, (3, 2)))
        label(ax, sx + 0.675, by + 0.55, r"sel $c$", fs=7.3, color=INK2, bbox=dict(fc="white", ec="none", pad=0.5))
    for xm, tag in ((tw0_x + 0.85, r"$n=(t-B_0)$ mod 16"), (tw1_x + 0.85, r"$n=(t-B_1)$ mod 4")):
        line(ax, [xm, xm], [by, L[3] - 1.17], color=GRAY, lw=0.9, ls=(0, (3, 2)))
        label(ax, xm, by + 0.55, tag, fs=7.0, color=INK2, bbox=dict(fc="white", ec="none", pad=0.5))
    label(ax, 13.5, -0.15, "pipeline registers: input, every butterfly output, two inside every multiplier"
          " (lane 0 matched by $z^{-2}$), every switch output  →  first output N + 4S − 3 = 73 cycles"
          " after sample 0", fs=8.0, color=INK2)
    label(ax, 13.5, 0.45,
          r"storage $3\cdot16+12\cdot4+12\cdot1=108=\frac{7N}{4}-4$ complex words   ·   "
          r"$3(\log_4N-1)=6$ complex multipliers   ·   $\log_4N=3$ butterflies, each busy N/4 of N cycles",
          fs=8.4, color=INK)
    return save(fig, out, "fig02_r4mdc_datapath_n64")


# =========================================================================
# Fig. 3 -- arithmetic units: safe-scaled butterfly and twiddle multiplier
# =========================================================================
def fig_units(out):
    fig, ax = canvas(17.0, 6.6, (-0.3, 33.6), (-0.4, 12.6))
    # ------------------------------------------------ (a) butterfly
    label(ax, 0.0, 12.15, "(a) safe-scaled radix-4 butterfly", fs=10.5, color=INK, weight="bold", ha="left")
    Y = [10.2, 7.6, 5.0, 2.4]
    ins = ["a", "b", "c", "d"]
    for q in range(4):
        label(ax, 0.2, Y[q], ins[q], fs=11, color=INK, weight="bold")
        line(ax, [0.5, 1.2], [Y[q], Y[q]], color=INK2)
        block(ax, 1.2, Y[q] - 0.35, 1.25, 0.7, r"$\gg 2$", color="red", fs=9, rounding=0.08)
    label(ax, 1.82, 11.25, "safe scaler\n(÷4, wiring)", fs=7.6)
    # level 1: (a, c) and (b, d)
    s1 = {0: (Y[0], "+"), 1: (Y[1], "−"), 2: (Y[2], "+"), 3: (Y[3], "−")}
    # map: node 0 = a+c, node 1 = a-c, node 2 = b+d, node 3 = b-d
    node1 = [Y[0], Y[1], Y[2], Y[3]]
    pairs1 = [(0, 2, 0, "+"), (0, 2, 1, "−"), (1, 3, 2, "+"), (1, 3, 3, "−")]
    x1 = 5.2
    for (ia, ib, node, sgn) in pairs1:
        for src in (ia, ib):
            line(ax, [2.45, x1 - 0.3], [Y[src], node1[node]], color=INK2, lw=0.9)
        op_circle(ax, x1, node1[node], "+", r=0.3, color="blue", fs=10)
        if sgn == "−":
            label(ax, x1 - 0.55, node1[node] - 0.45, "−", fs=10, color=PAL["red"], weight="bold")
    tlabels = [r"$t_0=a'+c'$", r"$t_1=a'-c'$", r"$t_2=b'+d'$", r"$t_3=b'-d'$"]
    for k in range(4):
        label(ax, x1 + 0.75, node1[k] + 0.55, tlabels[k], fs=7.6, color=INK, ha="left")
    # -j on t3
    line(ax, [x1 + 0.3, 6.6], [node1[3], node1[3]], color=INK2)
    block(ax, 6.6, node1[3] - 0.35, 1.0, 0.7, r"$-j$", color="violet", fs=9, rounding=0.08)
    label(ax, 7.1, node1[3] - 0.75, "swap re/im,\nnegate", fs=6.8)
    for k in range(3):
        line(ax, [x1 + 0.3, 7.6], [node1[k], node1[k]], color=INK2)
    # level 2: (t0, t2) and (t1, -j t3)
    x2 = 10.2
    outs = [(0, 2, "+", Y[0], r"$X_0$"), (1, 3, "+", Y[1], r"$X_1$"), (0, 2, "−", Y[2], r"$X_2$"),
            (1, 3, "−", Y[3], r"$X_3$")]
    for (ia, ib, sgn, yo, nm) in outs:
        for src in (ia, ib):
            line(ax, [7.6, x2 - 0.3], [node1[src], yo], color=INK2, lw=0.9)
        op_circle(ax, x2, yo, "+", r=0.3, color="blue", fs=10)
        if sgn == "−":
            label(ax, x2 - 0.55, yo - 0.45, "−", fs=10, color=PAL["red"], weight="bold")
        line(ax, [x2 + 0.3, 11.3], [yo, yo], color=INK2)
    block(ax, 11.3, Y[3] - 0.6, 0.55, Y[0] - Y[3] + 1.2, "", color="gray", fill=tint("#8a8a8a", 0.8),
          edge=GRAY, rounding=0.06)
    label(ax, 11.575, (Y[0] + Y[3]) / 2, "reg", fs=7.4, rotation=90, color=INK)
    eq = [r"$X_0=t_0+t_2$", r"$X_1=t_1-j\,t_3$", r"$X_2=t_0-t_2$", r"$X_3=t_1+j\,t_3$"]
    for q in range(4):
        arrow(ax, 11.85, Y[q], 12.6, Y[q], color=INK, lw=1.2)
        label(ax, 12.7, Y[q], eq[q], fs=8.4, color=INK, ha="left")
    # ranges
    block(ax, 0.1, -0.25, 15.2, 1.45, "", color="red", fill="white", lw=0.9, rounding=0.15)
    label(ax, 7.7, 0.82, r"after $\gg2$: every component in $[-2^{W-3},\,2^{W-3}-1]$;  each output component"
          r" sums four of them with at most two negations", fs=7.9, color=INK)
    label(ax, 7.7, 0.18, r"$\Rightarrow$ outputs stay in $[-2^{W-1},\,2^{W-1}-2]$: W-bit adders, no guard bits,"
          r" no overflow — for any input", fs=7.9, color=INK, weight="bold")

    # ------------------------------------------------ (b) twiddle multiplier
    ox = 17.4
    label(ax, ox, 12.15, "(b) twiddle multiplier, 2-cycle pipeline", fs=10.5, color=INK, weight="bold", ha="left")
    # cycle bands
    rect(ax, ox + 2.0, 1.6, 5.2, 9.9, tint("blue", 0.94))
    rect(ax, ox + 7.4, 1.6, 8.3, 9.9, tint("violet", 0.95))
    label(ax, ox + 4.6, 11.15, "cycle 1", fs=8.2, color=INK2, weight="bold")
    label(ax, ox + 11.55, 11.15, "cycle 2", fs=8.2, color=INK2, weight="bold")
    yin = [9.9, 8.3, 5.9, 4.3]
    nm = [r"$x_r$", r"$x_i$", r"$w_r$", r"$w_i$"]
    for k in range(4):
        label(ax, ox + 0.35, yin[k], nm[k], fs=10, color=INK)
    label(ax, ox + 0.55, 7.1, "W bits", fs=7, color=INK2)
    label(ax, ox + 0.55, 3.55, "T bits (ROM)", fs=7, color=INK2)
    prods = [(9.6, r"$x_r w_r$", 0, 2), (8.0, r"$x_i w_i$", 1, 3), (6.4, r"$x_r w_i$", 0, 3), (4.8, r"$x_i w_r$", 1, 2)]
    for (yy, t, a, b) in prods:
        for src in (a, b):
            line(ax, [ox + 0.8, ox + 2.6], [yin[src], yy], color=GRAY, lw=0.7)
        op_circle(ax, ox + 2.95, yy, "×", r=0.32, color="violet", fs=10)
        line(ax, [ox + 3.27, ox + 4.6], [yy, yy], color=INK2)
        label(ax, ox + 3.95, yy + 0.3, t, fs=7.4)
    label(ax, ox + 2.95, 3.6, "4 × DSP", fs=7.4, color=INK2)
    block(ax, ox + 4.6, 4.3, 0.45, 5.8, "", color="gray", fill=tint("#8a8a8a", 0.8), edge=GRAY, rounding=0.05)
    label(ax, ox + 5.6, 10.45, "W+T", fs=7.2, color=INK2)
    # sums
    for (ya, yb, yo, sgn, t) in ((9.6, 8.0, 8.8, "−", r"$s_r$"), (6.4, 4.8, 5.6, "+", r"$s_i$")):
        line(ax, [ox + 5.05, ox + 7.75], [ya, yo], color=INK2, lw=0.9)
        line(ax, [ox + 5.05, ox + 7.75], [yb, yo], color=INK2, lw=0.9)
        op_circle(ax, ox + 8.05, yo, "+", r=0.3, color="blue", fs=10)
        if sgn == "−":
            label(ax, ox + 7.5, yo - 0.5, "−", fs=10, color=PAL["red"], weight="bold")
        line(ax, [ox + 8.35, ox + 8.7], [yo, yo], color=INK2)
        block(ax, ox + 8.7, yo - 0.4, 2.5, 0.8, r"$+2^{T-2},\ \gg\!\!>(T\!-\!1)$", color="blue", fs=7.6,
              rounding=0.06)
        line(ax, [ox + 11.2, ox + 11.45], [yo, yo], color=INK2)
        block(ax, ox + 11.45, yo - 0.4, 1.7, 0.8, "sat W", color="red", fs=7.8, rounding=0.06)
        line(ax, [ox + 13.15, ox + 13.55], [yo, yo], color=INK2)
    label(ax, ox + 9.95, 9.65, "round half up", fs=7.2, color=INK2)
    label(ax, ox + 9.95, 4.75, "W+T+1 → W+2 bits", fs=7.2, color=INK2)
    trapezoid(ax, ox + 14.0, 7.2, 0.9, 4.6, "", color="yellow")
    label(ax, ox + 14.0, 7.2, "mux", fs=7.4, rotation=90, color=INK)
    path(ax, [(ox + 0.8, 2.6), (ox + 13.8, 2.6), (ox + 13.8, 4.95)], color=GRAY, lw=0.9)
    label(ax, ox + 7.4, 2.25, r"bypass $x$ (delayed) when $n=0$  ($W^0=1$ is not representable in Q1.(T−1))",
          fs=7.4, color=INK2)
    arrow(ax, ox + 14.45, 7.2, ox + 15.3, 7.2, color=INK, lw=1.3)
    label(ax, ox + 15.35, 7.75, r"$y$", fs=11, color=INK, ha="left")
    block(ax, ox + 2.0, -0.25, 13.7, 1.45, "", color="violet", fill="white", lw=0.9, rounding=0.15)
    label(ax, ox + 8.85, 0.82, r"exact products and sums; one rounding per multiplication;"
          r" saturation guards inputs outside the unit circle", fs=7.9, color=INK)
    label(ax, ox + 8.85, 0.18, r"($|W|=1$ keeps unit-circle data inside; in tests no product saturates for $|x|\leq0.99$)",
          fs=7.9, color=INK2)
    return save(fig, out, "fig03_arithmetic_units")


# =========================================================================
# Fig. 4 -- delay commutator: structure, switch states, data transposition
# =========================================================================
def fig_commutator(out):
    fig, ax = canvas(17.0, 10.4, (-0.4, 33.6), (-1.2, 19.4))
    sub_colors = [PAL["blue"], PAL["orange"], PAL["aqua"], PAL["violet"]]
    top = 18.9

    # ---------------- (a) structure
    label(ax, 0.0, top, "(a) structure", fs=10.5, color=INK, weight="bold", ha="left")
    L = [17.2, 15.8, 14.4, 13.0]
    for q in range(4):
        label(ax, 0.4, L[q], f"in{q}", fs=8.5, color=INK)
        if q:
            line(ax, [0.9, 1.4], [L[q], L[q]], color=INK2)
            delay(ax, 2.05, L[q], 1.3, 0.6, f"{q}D", fs=8.4)
            line(ax, [2.7, 3.4], [L[q], L[q]], color=INK2)
        else:
            line(ax, [0.9, 3.4], [L[q], L[q]], color=INK2)
    block(ax, 3.4, 12.4, 1.8, 5.4, "", color="yellow")
    label(ax, 4.3, 15.1, "4×4\nrotating\nswitch\n+ reg", fs=8, color=INK)
    for q in range(4):
        d_out = 3 - q
        if d_out:
            line(ax, [5.2, 5.6], [L[q], L[q]], color=INK2)
            delay(ax, 6.25, L[q], 1.3, 0.6, f"{d_out}D", fs=8.4)
            line(ax, [6.9, 7.6], [L[q], L[q]], color=INK2)
        else:
            line(ax, [5.2, 7.6], [L[q], L[q]], color=INK2)
        arrow(ax, 7.6, L[q], 8.1, L[q], color=INK, lw=1.1)
        label(ax, 8.65, L[q], f"out{q}", fs=8.5, color=INK)
    label(ax, 4.6, 11.6, r"output $q\ \leftarrow$ input $(c-q)$ mod 4", fs=8.6, color=INK)
    label(ax, 4.6, 10.95, r"$c=\lfloor (t-T_s)/D\rfloor$ mod 4", fs=8.6, color=INK)
    label(ax, 4.6, 10.3, "every path: 3D + 1 cycles,  12D words", fs=8, color=INK2)

    # ---------------- (b) switch states
    label(ax, 10.6, top, "(b) the four switch states", fs=10.5, color=INK, weight="bold", ha="left")
    cs = 0.55
    for c in range(4):
        gx, gy = 11.2 + c * 3.0, 13.0
        label(ax, gx + 2 * cs, gy + 4 * cs + 0.55, f"c = {c}", fs=8.6, color=INK, weight="bold")
        for q in range(4):
            for pp in range(4):
                on = pp == (c - q) % 4
                rect(ax, gx + pp * cs, gy + (3 - q) * cs, cs * 0.92, cs * 0.92,
                     sub_colors[pp] if on else "#f3f3f3", zorder=2)
        if c == 0:
            label(ax, gx - 0.45, gy + 2 * cs, "out q", fs=7, color=INK2, rotation=90)
        label(ax, gx + 2 * cs, gy - 0.4, "in p", fs=7, color=INK2)
    label(ax, 16.9, 11.6, "a cyclic permutation; c advances every D cycles", fs=8.4, color=INK2)

    # ---------------- (c) transposition of 4x4 chunk blocks
    label(ax, 23.0, top, "(c) what it does", fs=10.5, color=INK, weight="bold", ha="left")
    label(ax, 23.0, 18.2, "lane p carries sub-transform p (colour); numbers = chunk\n"
          "index c; a chunk is D consecutive samples", fs=8, color=INK2, ha="left", va="top")
    cw, ch = 0.9, 0.7

    def chunk(x, y, pp, c):
        rect(ax, x, y, cw * 0.94, ch * 0.9, tint(sub_colors[pp], 0.25), zorder=2)
        label(ax, x + cw * 0.47, y + ch * 0.45, f"{c}", fs=8, color=INK)
    ix, iy = 23.4, 12.6
    label(ax, ix + 2 * cw, iy + 4 * ch + 0.45, "input (time →)", fs=8, color=INK2)
    for pp in range(4):
        label(ax, ix - 0.4, iy + (3 - pp) * ch + ch * 0.45, f"{pp}", fs=7.5, color=INK2)
        for c in range(4):
            chunk(ix + c * cw, iy + (3 - pp) * ch, pp, c)
    arrow(ax, ix + 4 * cw + 0.25, iy + 2 * ch, ix + 4 * cw + 1.25, iy + 2 * ch, color=INK, lw=1.3)
    label(ax, ix + 4 * cw + 0.75, iy + 2 * ch + 0.4, "DC", fs=8, color=INK, weight="bold")
    ox = ix + 4 * cw + 1.5
    label(ax, ox + 2 * cw, iy + 4 * ch + 0.45, "output, 3D + 1 later", fs=8, color=INK2)
    for q in range(4):
        label(ax, ox + 4 * cw + 0.35, iy + (3 - q) * ch + ch * 0.45, f"{q}", fs=7.5, color=INK2)
        for slot in range(4):
            chunk(ox + slot * cw, iy + (3 - q) * ch, slot, q)
    label(ax, 27.3, 11.6, "every output slot holds chunks 0,1,2,3 of ONE sub-transform", fs=8.4, color=INK)
    label(ax, 27.3, 10.95, r"$\Rightarrow$ butterfly inputs $n,\ n+D,\ n+2D,\ n+3D$ arrive together", fs=8.4,
          color=INK)

    # ---------------- (d) cycle-level view, D = 2
    label(ax, 0.0, 9.35, "(d) cycle-level view for D = 2 (one 4D-sample group): input lanes, after the input "
          "delays, and at the outputs", fs=10.5, color=INK, weight="bold", ha="left")
    D, cell, rowh, nt = 2, 0.66, 0.5, 26
    t0 = 3.6
    groups = {"input": 8.2, "after delays 0, D, 2D, 3D": 5.0, "outputs (butterfly inputs)": 1.75}
    lane_y = {name: [y0 - k * rowh for k in range(4)] for name, y0 in groups.items()}
    for name, y0 in groups.items():
        label(ax, 0.0, y0 + 0.62, name, fs=8.2, color=INK, ha="left", weight="bold")
        for lane in range(4):
            y = lane_y[name][lane]
            label(ax, t0 - 0.25, y + rowh * 0.42, f"{lane}", fs=6.8, color=INK2, ha="right")
            for t in range(nt):
                rect(ax, t0 + t * cell, y, cell * 0.94, rowh * 0.84, "#f4f4f4", zorder=1)

    def cellbox(name, lane, t, pp, j):
        y = lane_y[name][lane]
        rect(ax, t0 + t * cell, y, cell * 0.94, rowh * 0.84, tint(sub_colors[pp], 0.25), zorder=2)
        label(ax, t0 + t * cell + cell * 0.47, y + rowh * 0.42, f"{j}", fs=6.2, color=INK)

    for pp in range(4):
        for j in range(4 * D):
            cellbox("input", pp, j, pp, j)
            cellbox("after delays 0, D, 2D, 3D", pp, j + pp * D, pp, j)
            to = 3 * D + 1 + pp * D + (j % D)
            cellbox("outputs (butterfly inputs)", j // D, to, pp, j)
    # switch-state strip between the "after delays" rows and the outputs
    ys = lane_y["after delays 0, D, 2D, 3D"][3] - 0.48
    label(ax, t0 - 0.25, ys + 0.15, "c", fs=7, color=INK2, ha="right")
    for t in range(nt):
        c = (t // D) % 4
        rect(ax, t0 + t * cell, ys, cell * 0.94, 0.32, tint("yellow", 0.1 if c % 2 == 0 else 0.55), zorder=2)
        label(ax, t0 + t * cell + cell * 0.47, ys + 0.16, f"{c}", fs=5.8, color=INK)
    for t in range(nt):
        label(ax, t0 + t * cell + cell * 0.47, -0.55, f"{t}", fs=6.3, color=INK2)
    label(ax, t0 - 0.25, -0.55, "t", fs=7, color=INK2, ha="right")
    tx = t0 + nt * cell + 0.35
    label(ax, tx, 7.4, "numbers = sample index j inside\nthe 4D-sample sub-transform;\n"
          "colour = sub-transform p", fs=8, color=INK2, ha="left")
    label(ax, tx, 4.2, "lane p is delayed by pD;\nthe switch state c steps\nevery D cycles", fs=8,
          color=INK2, ha="left")
    label(ax, tx, 1.0, "lanes 0..3 hold j = n, n+D, n+2D, n+3D\nof sub-transform p at cycle\n"
          "3D + 1 + pD + n  (n = 0 .. D−1)", fs=8, color=INK, ha="left")
    return save(fig, out, "fig04_delay_commutator")


# =========================================================================
# Fig. 5 -- 16-point radix-4 DIF signal-flow graph
# =========================================================================
def fig_sfg16(out):
    fig, ax = canvas(12.5, 9.4, (-1.8, 22.5), (-1.6, 16.8))
    ys = [15.0 - r for r in range(16)]
    xs = [0.0, 6.0, 7.5, 13.5, 15.0]
    cols = [PAL["blue"], PAL["orange"], PAL["aqua"], PAL["violet"]]
    for r in range(16):
        label(ax, -0.5, ys[r], f"x[{r}]", fs=8.4, color=INK, ha="right")
        dot(ax, xs[0], ys[r], r=0.09, color=INK)
    # stage 1: BF on rows n, n+4, n+8, n+12, n = 0..3
    for n in range(4):
        rows = [n + 4 * m for m in range(4)]
        for a in rows:
            for b in rows:
                line(ax, [xs[0] + 0.9, xs[1] - 0.9], [ys[a], ys[b]], color=cols[n], lw=0.8, alpha=0.65)
        for r in rows:
            block(ax, xs[0] + 0.25, ys[r] - 0.22, 0.6, 0.44, "", color="red", rounding=0.05, lw=0.8)
            label(ax, xs[0] + 0.55, ys[r], "÷4", fs=5.8, color=INK)
            line(ax, [xs[0], xs[0] + 0.25], [ys[r], ys[r]], color=INK2, lw=0.8)
    # twiddles after stage 1
    for n in range(4):
        for m in range(4):
            r = n + 4 * m
            dot(ax, xs[1] - 0.9, ys[r], r=0.07, color=cols[n])
            line(ax, [xs[1] - 0.9, xs[2]], [ys[r], ys[r]], color=INK2, lw=0.8)
            if n * m:
                block(ax, xs[1] - 0.45, ys[r] - 0.26, 1.45, 0.52, "", color="violet", rounding=0.05, lw=0.8)
                label(ax, xs[1] + 0.27, ys[r], rf"$W_{{16}}^{{{n * m}}}$", fs=7.6, color=INK)
    # stage 2: BF on rows 4g..4g+3
    for g in range(4):
        rows = [4 * g + m for m in range(4)]
        for a in rows:
            for b in rows:
                line(ax, [xs[2] + 0.9, xs[3] - 0.9], [ys[a], ys[b]], color=cols[g], lw=0.8, alpha=0.65)
        for r in rows:
            block(ax, xs[2] + 0.25, ys[r] - 0.22, 0.6, 0.44, "", color="red", rounding=0.05, lw=0.8)
            label(ax, xs[2] + 0.55, ys[r], "÷4", fs=5.8, color=INK)
            dot(ax, xs[3] - 0.9, ys[r], r=0.07, color=cols[g])
            line(ax, [xs[3] - 0.9, xs[3]], [ys[r], ys[r]], color=INK2, lw=0.8)
    # outputs, digit reversed
    for r in range(16):
        g, m = divmod(r, 4)
        k = 4 * m + g
        dot(ax, xs[3], ys[r], r=0.09, color=INK)
        label(ax, xs[3] + 0.4, ys[r], f"X[{k}]/16", fs=8.4, color=INK, ha="left")
        label(ax, xs[3] + 2.6, ys[r], f"pos {r:2d} = 4·{r // 4}+{r % 4}", fs=7, color=INK2, ha="left")
    label(ax, 3.0, 16.15, "stage 0: butterflies on x[n], x[n+4], x[n+8], x[n+12]", fs=8.4, color=INK)
    label(ax, 10.5, 16.15, "stage 1: butterflies on 4 consecutive rows", fs=8.4, color=INK)
    label(ax, 6.75, -0.85, r"twiddles $W_{16}^{nm}$ on output m of butterfly n (none for n = 0 or m = 0);"
          r" outputs in base-4 digit-reversed order", fs=8.2, color=INK2)
    label(ax, 6.75, -1.4, "the R4MDC emits position 4τ + q on lane q in beat τ, i.e. exactly this order",
          fs=8.2, color=INK2)
    return save(fig, out, "fig05_sfg_16point_radix4_dif")


# =========================================================================
# Fig. 6 -- pipeline timing
# =========================================================================
def fig_timing(out):
    import matplotlib.pyplot as plt
    from figlib import SERIES
    cfg = R4MDCConfig(log4n=2, w=16, t=16)
    n, q = cfg.n, cfg.n // 4
    sch = schedule(cfg, "rtl")
    fig = plt.figure(figsize=(15.5, 7.2))
    ax = fig.add_axes([0.11, 0.42, 0.87, 0.53])
    nfr = 5
    tmax = nfr * n + sch[-1].o_ref + 2
    rows = []
    rows.append(("input samples x[t]", [(f * n, (f + 1) * n, f) for f in range(nfr)], "frame"))
    for st in sch:
        if st.stage > 0:
            rows.append((f"delay commutator {st.stage} (D={st.d})",
                         [(st.t_ref + f * n, st.t_ref + f * n + q + 3 * st.d + 1, f) for f in range(nfr)], "dc"))
        rows.append((f"stage {st.stage} butterfly inputs", [(st.b_ref + f * n, st.b_ref + f * n + q, f)
                                                           for f in range(nfr)], "bf"))
    o = sch[-1].o_ref
    rows.append(("FFT output beats (4 bins each)", [(o + f * n, o + f * n + q, f) for f in range(nfr)], "out"))
    rows.append(("accumulator write", [(o + 2 + f * n, o + 2 + f * n + q, f) for f in range(nfr)], "acc"))
    for i, (name, spans, kind) in enumerate(rows):
        y = len(rows) - 1 - i
        for (a, b, f) in spans:
            if a > tmax:
                continue
            col = SERIES[f % len(SERIES)]
            alpha = 0.28 if kind in ("frame", "dc") else 0.95
            ax.add_patch(plt.Rectangle((a, y - 0.32), min(b, tmax) - a, 0.64, fc=col, ec="white", lw=1.0,
                                       alpha=alpha))
            if kind == "frame":
                ax.text((a + b) / 2, y, f"frame {f}", ha="center", va="center", fontsize=8, color=INK)
            if kind in ("bf", "out") and b - a >= 3:
                ax.text((a + b) / 2, y, f"f{f}", ha="center", va="center", fontsize=7.4, color="white",
                        weight="bold")
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r[0] for r in rows][::-1], fontsize=8.6)
    ax.set_xlim(0, tmax)
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.set_xlabel("clock-enabled cycle t", fontsize=9)
    ax.grid(axis="y", visible=False)
    for f in range(nfr + 1):
        ax.axvline(f * n, color="#d0d0d0", lw=0.8, zorder=0)
    ya = len(rows) - 1.52
    ax.annotate("", xy=(o, ya), xytext=(0, ya), arrowprops=dict(arrowstyle="<->", color=INK, lw=1.1))
    ax.text(0.4, ya - 0.22, f"latency N + 4S − 3 = {o} cycles (sample 0 → first output beat)", ha="left",
            va="top", fontsize=8.2, color=INK)
    ax.set_title(f"(a) cycle-level schedule of the RTL, N = {n} (S = {cfg.stages}): every unit is busy N/4 of "
                 "every N cycles; frames stream back to back", loc="left", fontsize=10)

    # (b) estimate-level
    ax2 = fig.add_axes([0.11, 0.08, 0.87, 0.2])
    k = cfg.k
    for e in range(3):
        for f in range(k):
            fr = e * k + f
            col = SERIES[e]
            if f == 0:
                fc, lab = col, "write"
            elif f == k - 1:
                fc, lab = col, "out"
            else:
                fc, lab = col, ""
            ax2.add_patch(plt.Rectangle((fr, 0.15), 0.92, 0.7, fc=fc, ec="white", lw=0.6,
                                        alpha=1.0 if f in (0, k - 1) else 0.35))
        ax2.text(e * k + 0.46, 0.02, "write", ha="center", va="top", fontsize=6.8, color=INK2)
        ax2.text(e * k + k - 0.54, 0.02, "PSD out", ha="center", va="top", fontsize=6.8, color=INK2)
        ax2.text(e * k + k / 2, 1.2, f"estimate {e}: frames {e * k}–{e * k + k - 1} → PSD of N bins "
                 f"in N/4 beats", ha="center", fontsize=8.2, color=INK)
    ax2.set_xlim(0, 3 * k)
    ax2.set_ylim(-0.35, 1.6)
    ax2.set_yticks([])
    ax2.set_xlabel("FFT frame index (N samples each)", fontsize=9)
    ax2.grid(False)
    ax2.set_title("(b) estimate-level schedule (K = N = 16 frames per estimate): dark = first frame "
                  "(overwrite) and last frame (PSD out); no clear phase, no dead time", loc="left", fontsize=10)
    return save(fig, out, "fig06_pipeline_timing")


ALL = [fig_system, fig_datapath, fig_units, fig_commutator, fig_sfg16, fig_timing]
