#!/usr/bin/env python3
"""Animated header of the README and the preview picture for shared links.

    python3 docs/figures/hero.py          writes docs/figures/hero.gif and docs/figures/social_preview.png

Upper part: the registers of the N = 16 RTL, played back from docs/demo/trace_n16.js, which was
recorded from a Verilog simulation.  Lower part: the running Bartlett average of the bit-accurate
model for N = 64 and W = 16 with its 95 % interval, from 2 to 64 frames.
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyBboxPatch
from PIL import Image
from scipy import signal as sps
from scipy import stats

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for p in (HERE, ROOT / "python"):
    sys.path.insert(0, str(p))

from bartlett_r4mdc import R4MDCConfig, position_to_natural, r4_fft_safe  # noqa: E402
from bartlett_r4mdc.fixed import quantize  # noqa: E402
from figlib import INK, INK2, tint  # noqa: E402

COL = ["#257de0", "#e4611f", "#009f80", "#6a4ce2"]
IDLE, USED, WIRE = "#f0efec", "#dddbd6", "#b9b7b1"
LANE = [86, 156, 226, 296]                                  # y of the four lanes (pixels, downwards)
Q, G, TX, SX = 34, 39, 30, 592                              # cell size, pitch, x of the delay line, x of the switch


def trace() -> dict:
    return json.loads((ROOT / "docs/demo/trace_n16.js").read_text().split("= ", 1)[1].rstrip(";\n"))


def running_average(frames: int = 64):
    """Running Bartlett estimate of a two-resonance process, bit-accurate model, N = 64, W = 16."""
    cfg = R4MDCConfig(log4n=3, w=16, t=16)
    poles = [0.86 * np.exp(2j * np.pi * 0.11), 0.88 * np.exp(2j * np.pi * 0.31)]
    a = np.real(np.poly(np.r_[poles, np.conj(poles)]))
    rng = np.random.default_rng(3)
    x = sps.lfilter([1.0], a, rng.normal(size=frames * cfg.n + 2000))[2000:]
    f = np.arange(cfg.n) / cfg.n
    true = np.abs(sps.freqz([1.0], a, worN=2 * np.pi * f)[1]) ** 2
    g = 0.2 / np.sqrt(true.mean())
    xr = quantize(g * x, 16).reshape(frames, cfg.n)
    yr, yi = r4_fft_safe(xr, np.zeros_like(xr), cfg)
    p = position_to_natural(yr.astype(float) ** 2 + yi.astype(float) ** 2, cfg) * cfg.n / 2.0 ** 30
    k = np.arange(1, cfg.n // 2)
    mean = np.cumsum(p, axis=0) / np.arange(1, frames + 1)[:, None]
    return f[k], g ** 2 * true[k], mean[:, cfg.n - k]        # real input: mirrored bins


class Pipeline:
    """Draws the register picture in pixel coordinates (x right, y down)."""

    def __init__(self, ax, dx: float = 0.0, dy: float = 0.0):
        self.ax, self.dx, self.dy = ax, dx, dy

    def box(self, x, y, w, h, fc, ec="none", lw=0.0, r=5.0, z=3):
        self.ax.add_patch(FancyBboxPatch((x + self.dx + r, y + self.dy + r), w - 2 * r, h - 2 * r, boxstyle=f"round,pad={r}",
                                         fc=fc, ec=ec, lw=lw, zorder=z))

    def text(self, x, y, s, size=9.5, color=INK, weight="normal", ha="center", z=5):
        self.ax.text(x + self.dx, y + self.dy, s, fontsize=size, color=color, weight=weight, ha=ha, va="center_baseline", zorder=z)

    def wire(self, *pts):
        self.ax.plot([p[0] + self.dx for p in pts], [p[1] + self.dy for p in pts], color=WIRE, lw=1.3, zorder=1, solid_joinstyle="miter")

    def cell(self, x, y, code):
        if code < 0:
            self.box(x, y - Q / 2, Q, Q, IDLE)
            return
        used, code = code >= 10000, code % 10000
        f, v = divmod(code, 64)
        c, name = (v & 3, v) if v < 16 else ((v - 16) >> 2, f"{(v - 16) >> 2}{(v - 16) & 3}") if v < 32 else ((v - 32) & 3, v - 32)
        if used:
            self.box(x, y - Q / 2, Q, Q, USED)
            self.text(x + Q / 2, y, name, color="#8d8b86")
        elif f & 1:
            self.box(x, y - Q / 2, Q, Q, tint(COL[c], 0.78), COL[c], 1.6)
            self.text(x + Q / 2, y, name, weight="bold")
        else:
            self.box(x, y - Q / 2, Q, Q, COL[c])
            self.text(x + Q / 2, y, name, color="white", weight="bold")

    def draw(self, d: dict, t: int):
        c, nx = d["cells"], min(t + 1, d["clocks"] - 1)
        xe = TX + 4 * G
        self.wire((4, LANE[3]), (222, LANE[3]))
        self.text(4, LANE[3] - 17, "x[t]", 10, weight="bold", ha="left")
        for r in range(3):
            a, b = LANE[3 - r], LANE[2 - r]
            self.wire((xe - 5, a), (xe + 8, a), (xe + 8, a - 35), (TX - 10, a - 35), (TX - 10, b), (222, b))
            for i in range(4):
                self.cell(TX + i * G, b, c[f"tap{r + 1}"][t][i])
        self.cell(TX + 3 * G, LANE[3], c["in"][t][0])
        for q, y in enumerate(LANE):
            self.wire((280, y), (1240, y))
            for g, x in (("bf0", 291), ("mul", 348), ("rnd", 387), ("sw", SX + 68), ("bf1", 962), ("pw", 1031)):
                self.cell(x, y, c[g][t][q])
            if q:
                self.text(337, y - 24, "×", 13, COL[3], "bold")
        for g, q, m in (("in1", 1, 1), ("in2", 2, 2), ("in3", 3, 3)):
            for i in range(m):
                self.cell(SX - 12 - (m - i) * G, LANE[q], c[g][t][i])
        for g, q, m in (("out0", 0, 3), ("out1", 1, 2), ("out2", 2, 1)):
            for i in range(m):
                self.cell(840 - (m - 1 - i) * G, LANE[q], c[g][t][i])
        for x, name, on in ((222, "BF 0", any(v >= 0 for v in c["bf0"][nx])), (893, "BF 1", any(v >= 0 for v in c["bf1"][nx]))):
            self.box(x, 58, 58, 266, "white", COL[0] if on else "#8d8b86", 3.2 if on else 1.4, 8, 4)
            self.text(x + 29, 184, "÷4", 10.5, weight="bold", z=6)
            self.text(x + 29, 202, name, 10.5, weight="bold", z=6)
        self.box(SX, 58, 58, 266, "white", "#8d8b86", 1.4, 8, 4)
        sel = d["control"]["sel"][t]
        for q in range(4):
            p = (sel - q) % 4
            busy = c["sw"][nx][q] >= 0
            self.ax.plot([SX + 5 + self.dx, SX + 53 + self.dx], [LANE[p] + self.dy, LANE[q] + self.dy], color=COL[p] if busy else "#e2e1dd",
                         lw=2.4, zorder=5 if busy else 4.5, solid_capstyle="round")
        for q, y in enumerate(LANE):
            for i in range(4):
                k, x = 4 * q + i, 1085 + 37 * i
                self.box(x, y - 17, 32, 34, IDLE, r=4)
                self.text(x + 16, y, k, 9, INK2)
        for x, a, b in ((108, "tapped delay line", "12 words"), (367, "twiddle factors", ""), (660, "delay commutator", "turns lanes into time slots"),
                        (984, "FFT output", "bins k"), (1158, "accumulator", "one word per bin")):
            self.text(x, 26, a, 11, weight="bold")
            self.text(x, 43, b, 9, INK2)


def psd_axes(fig, rect):
    ax = fig.add_axes(rect)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#c2c2c2")
    ax.tick_params(labelsize=9, colors=INK2, length=3)
    ax.set(xlim=(0, 0.5), ylim=(-36, 2), yticks=[-30, -20, -10, 0])
    ax.set_yticklabels(["−30", "−20", "−10", "0 dB"])
    ax.grid(axis="y", color="#ecebe8", lw=0.8)
    return ax


def draw_psd(ax, f, true, est, k, size=9.5):
    db = lambda v: 10 * np.log10(v)                                       # noqa: E731
    lo, hi = 2 * k / stats.chi2.ppf([0.975, 0.025], 2 * k)
    ax.fill_between(f, db(est * lo), db(est * hi), color=COL[0], alpha=0.16, lw=0, label="95 % interval")
    ax.plot(f, db(true), color=INK, lw=1.6, ls=(0, (1.5, 2)), label="true spectrum")
    ax.plot(f, db(est), color=COL[0], lw=2.2, label="hardware estimate")
    ax.legend(loc="lower left", fontsize=size, frameon=False, handlelength=1.8, borderaxespad=0.1, labelspacing=0.35)


def gif_frames(d, scale=1.0):
    f, true, mean = running_average()
    for i in range(32):
        t = 32 + i                                                         # two frames in steady state: a seamless loop
        fig = plt.figure(figsize=(12.4, 6.0), dpi=100 * scale)
        ax = fig.add_axes([0, 0, 1, 1])
        ax.set(xlim=(0, 1240), ylim=(600, 0))
        ax.axis("off")
        Pipeline(ax, 2, 2).draw(d, t)
        k = 2 * (i + 1)
        ax.text(34, 408, "One sample enters per clock.", fontsize=14.5, color=INK, weight="bold", va="center")
        ax.text(34, 440, "Words of the same colour meet in the next butterfly.", fontsize=12, color=INK2, va="center")
        ax.text(34, 464, "Registers of the Verilog design, N = 16.", fontsize=12, color=INK2, va="center")
        ax.text(34, 520, "The average becomes the spectrum.", fontsize=14.5, color=INK, weight="bold", va="center")
        ax.text(34, 552, f"{k} of 64 frames averaged  (N = 64, W = 16 bits)", fontsize=12, color=INK2, va="center")
        bar = 420
        ax.add_patch(plt.Rectangle((34, 570), bar, 6, fc=IDLE))
        ax.add_patch(plt.Rectangle((34, 570), bar * k / 64, 6, fc=COL[0]))
        pa = psd_axes(fig, [0.455, 0.075, 0.525, 0.29])
        draw_psd(pa, f, true, mean[k - 1], k)
        pa.set_xticks([0, 0.1, 0.2, 0.3, 0.4, 0.5])
        fig.canvas.draw()
        yield Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3].copy())
        plt.close(fig)


def social_preview(d, path: Path) -> None:
    f, true, mean = running_average()
    fig = plt.figure(figsize=(12.8, 6.4), dpi=100)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, 1280), ylim=(640, 0))
    ax.axis("off")
    ax.text(40, 62, "Bartlett PSD estimator on a radix-4 MDC FFT", fontsize=30, weight="bold", color=INK, va="center")
    ax.text(40, 112, "Streaming FPGA core: Verilog RTL · Vitis HLS · bit-exact Python, MATLAB and browser models", fontsize=15.5, color=INK2, va="center")
    Pipeline(ax, 20, 128).draw(d, 35)
    with (ROOT / "experiments/results/e08_synthesis.csv").open(newline="") as fh:
        r = next(q for q in csv.DictReader(fh) if (q["N"], q["W"], q["GATE_IDLE"]) == ("64", "16", "0"))
    lut = f"{int(r['LUT_total']):,}".replace(",", " ")
    for x, big, small in ((40, "1 sample per clock", "no divider, no overflow"),
                          (290, f"{lut} LUT, {r['DSP48E1']} DSP", "N = 64, 16 bits, no block RAM"),
                          (548, "Bit for bit", "RTL = HLS = Python = MATLAB")):
        ax.text(x, 522, big, fontsize=15.5, weight="bold", color=COL[0], va="center")
        ax.text(x, 551, small, fontsize=11.5, color=INK2, va="center")
    pa = psd_axes(fig, [0.665, 0.055, 0.315, 0.225])
    draw_psd(pa, f, true, mean[-1], 64, 8.5)
    pa.set_xticks([])
    fig.savefig(path, dpi=100, facecolor="white")
    plt.close(fig)


def main() -> int:
    plt.rcParams.update({"font.family": "DejaVu Sans"})
    d = trace()
    frames = list(gif_frames(d))
    # one common palette without dithering keeps flat areas flat and the file small
    sheet = Image.new("RGB", (frames[0].width, frames[0].height * 4))
    for i in range(4):
        sheet.paste(frames[8 * i], (0, i * frames[0].height))
    pal = sheet.quantize(colors=128, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
    out = [fr.quantize(palette=pal, dither=Image.Dither.NONE) for fr in frames]
    white = out[0].getpixel((5, out[0].height - 5))                       # background index -> exactly white
    colours = out[0].getpalette()
    colours[3 * white:3 * white + 3] = [255, 255, 255]
    for fr in out:
        fr.putpalette(colours)
    path = HERE / "hero.gif"
    out[0].save(path, save_all=True, append_images=out[1:], duration=[260] * 31 + [900], loop=0, optimize=False)
    print(f"wrote {path.relative_to(ROOT)} ({path.stat().st_size / 1e6:.2f} MB, {len(out)} frames, {out[0].width} x {out[0].height})")
    social_preview(d, HERE / "social_preview.png")
    print("wrote docs/figures/social_preview.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
