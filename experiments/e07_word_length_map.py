#!/usr/bin/env python3
"""E7 -- data word length against twiddle word length.

Question  How many twiddle bits T does a W-bit data path need?
Method    FFT output SQNR of the bit-accurate model for busy inputs (uniform in the
          disc |x| <= 0.95), W = 8 ... 18, T = 5 ... 18, for N = 64 and N = 256.  The
          rounded coefficients are the only error that T controls, so for every W the
          SQNR saturates; T* is the smallest T within 0.5 dB of the T = 22 value.
          The coefficient error is a fixed pattern, not noise: its own SQNR limit
          (double-precision data path, T-bit coefficients) is measured as well.
"""

from __future__ import annotations

import numpy as np

from common import INK, INK2, PAL, WL_COLOR, WL_MARK, check, config, hw_fft, plt, read_csv, run, save_figure, write_csv
from bartlett_r4mdc import sqnr_db
from bartlett_r4mdc.fixed import quantize
from bartlett_r4mdc.signals import random_disc
from bartlett_r4mdc.twiddle import twiddle_table

WS, TS, TREF, TOL = (8, 10, 12, 14, 16, 18), tuple(range(5, 19)), 22, 0.5


def stimulus(n: int, w: int, frames: int, seed: int):
    x = random_disc(frames * n, np.random.default_rng(seed), 0.95).reshape(frames, n)
    return quantize(x.real, w), quantize(x.imag, w)


def split_db(ref: np.ndarray, y: np.ndarray) -> float:
    return sqnr_db(np.r_[ref.real.ravel(), ref.imag.ravel()], np.r_[y.real.ravel(), y.imag.ravel()])


def coefficient_limit(n: int, t: int, frames: int, seed: int) -> float:
    """SQNR of a floating-point radix-4 FFT that uses the T-bit twiddle ROM."""
    twr, twi = twiddle_table(n, t)
    tw = (twr + 1j * twi) / 2.0 ** (t - 1)
    tw[0] = 1.0                                                   # n = 0 bypasses the multiplier
    x = random_disc(frames * n, np.random.default_rng(seed), 0.95).reshape(frames, n)
    d, stages = x.copy(), int(round(np.log(n) / np.log(4)))
    for s in range(stages):
        q, b = n >> (2 * s + 2), 1 << (2 * s)
        v = d.reshape(frames, b, 4, q)
        a, b_, c, e = (v[:, :, m] for m in range(4))
        y = [a + b_ + c + e, a - 1j * b_ - c + 1j * e, a - b_ + c - e, a + 1j * b_ - c - 1j * e]
        i = np.arange(q)
        d = np.stack([y[m] * (tw[(i * m) << (2 * s)] if s < stages - 1 else 1.0) for m in range(4)], axis=2).reshape(frames, n) / 4
    from bartlett_r4mdc import position_to_natural
    return split_db(np.fft.fft(x, axis=1) / n, position_to_natural(d, config(n, 16, t)))


def compute(quick: bool) -> None:
    rows, need = [], []
    frames = 150 if quick else 1500
    for n in (64,) if quick else (64, 256):
        for w in (8, 12) if quick else WS:
            xr, xi = stimulus(n, w, frames, 700 + w)
            ref = np.fft.fft(xr + 1j * xi, axis=1) / n
            sq = {t: split_db(ref, hw_fft(xr, xi, config(n, w, t))) for t in (*TS, TREF)}
            t_star = min(t for t in TS if all(sq[TREF] - sq[u] < TOL for u in TS if u >= t))
            need.append({"N": n, "W": w, "T_needed": t_star, "SQNR_limit_dB": sq[TREF], "loss_at_T_equal_W_minus_5_dB":
                         sq[TREF] - sq[max(w - 5, 5)]})
            rows += [{"N": n, "W": w, "T": t, "SQNR_dB": sq[t], "loss_dB": sq[TREF] - sq[t]} for t in TS]
    for r in need:
        print(f"    N = {r['N']:3d}  W = {r['W']:2d}: limit {r['SQNR_limit_dB']:5.1f} dB, reached with T = {r['T_needed']} (W - {r['W'] - r['T_needed']})")
    check(all(r["T_needed"] <= r["W"] - 3 for r in need), "T = W - 3 bits are always enough (loss below 0.5 dB)")
    if quick:
        return
    lim = [{"N": n, "T": t, "SQNR_dB": coefficient_limit(n, t, 1500, 77)} for n in (64, 256) for t in TS]
    slope = np.polyfit(TS, [r["SQNR_dB"] for r in lim if r["N"] == 64], 1)[0]
    check(5.0 < slope < 7.0, f"coefficient-only limit rises by {slope:.2f} dB per twiddle bit (expected about 6)")
    write_csv("e07_sqnr_map.csv", rows)
    write_csv("e07_twiddle_bits_needed.csv", need)
    write_csv("e07_coefficient_limit.csv", lim)


def figure() -> None:
    rows, need, lim = read_csv("e07_sqnr_map.csv"), read_csv("e07_twiddle_bits_needed.csv"), read_csv("e07_coefficient_limit.csv")
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.2), layout="constrained", gridspec_kw=dict(width_ratios=[1, 1.25]))
    q = [r for r in lim if r["N"] == 64]
    ax[0].plot([r["T"] for r in q], [r["SQNR_dB"] for r in q], color=INK2, lw=1.4, ls="--")
    ax[0].text(10.6, 73.5, "rounded coefficients,\nexact data path", color=INK2, fontsize=9, ha="right", va="bottom")
    for w in WS:
        q = [r for r in rows if r["N"] == 64 and r["W"] == w]
        ax[0].plot([r["T"] for r in q], [r["SQNR_dB"] for r in q], color=WL_COLOR[w], marker=WL_MARK[w], ms=4.8, mec="white",
                   mew=0.5, lw=1.6)
        ax[0].text(18.35, q[-1]["SQNR_dB"], f"W = {w}", color=INK, fontsize=9, va="center")
    ax[0].set(xlabel="twiddle word length T (bits)", ylabel="FFT output SQNR (dB)", xlim=(4.6, 21), ylim=(8, 84),
              xticks=[6, 8, 10, 12, 14, 16, 18])
    ax[0].set_title("(a) saturation with T, N = 64", loc="left")

    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("loss", ["#ffffff", "#ffe3d2", PAL["orange"], "#8f2f07"])
    g = np.array([[next(r["loss_dB"] for r in rows if r["N"] == 64 and r["W"] == w and r["T"] == t) for t in TS] for w in WS])
    ax[1].imshow(np.sqrt(np.maximum(g, 0)), cmap=cmap, aspect="auto", origin="lower", vmin=0, vmax=np.sqrt(40))
    for i, w in enumerate(WS):
        for j, t in enumerate(TS):
            v = g[i, j]
            txt = "0" if v < 0.05 else f"{v:.1f}" if v < 9.95 else f"{v:.0f}"
            ax[1].text(j, i, txt, ha="center", va="center", fontsize=9, color="white" if v > 14 else INK)
        t64 = next(r["T_needed"] for r in need if r["N"] == 64 and r["W"] == w)
        j = TS.index(int(t64))
        ax[1].add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec=PAL["blue"], lw=2.4))
    ax[1].set_xticks(range(len(TS)), TS)
    ax[1].set_yticks(range(len(WS)), WS)
    ax[1].grid(False)
    ax[1].set(xlabel="twiddle word length T (bits)", ylabel="data word length W (bits)")
    ax[1].set_title("(b) SQNR lost to T bits (dB); blue frame: first T within 0.5 dB", loc="left")
    save_figure(fig, "fig18_word_length_map")


if __name__ == "__main__":
    raise SystemExit(run(__doc__, "E7 data and twiddle word lengths", compute, figure))
