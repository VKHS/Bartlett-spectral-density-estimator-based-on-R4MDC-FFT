#!/usr/bin/env python3
"""E3 -- detection of a weak tone in noise.

Question  What does the Bartlett average buy when a tone has to be detected in
          white noise, and how much sensitivity does a short word length cost?
Theory    N = K = 64, complex tone of power A^2 at a bin centre, noise PSD P0.
          2K P_B / P0 is chi^2 with 2K degrees of freedom (noise only) and
          non-central chi^2 with non-centrality 2K N A^2 / P0 (tone present).
          The arithmetic noise floor of E1 adds to P0, so the detector loses
          10 log10(1 + floor / P0) dB.  The floor model assumes a busy signal, i.e.
          an output level of about 1 LSB or more.
Method    Monte Carlo through the bit-accurate model; the threshold of every
          configuration is the 99 % quantile of its own noise-only output
          (false-alarm probability 1 %).
          (a) detection probability against SNR at a noise level of -20 dBFS;
          (b) sensitivity loss at 90 % detection against the noise level.
"""

from __future__ import annotations

import numpy as np
from scipy import stats

from common import (INK, INK2, WL_COLOR, WL_MARK, check, circular_noise, config, dark, hw_psd, plt, read_csv, run,
                    save_figure, write_csv)
from bartlett_r4mdc import bartlett_psd_float
from bartlett_r4mdc.noise_model import psd_floor

N, BIN, PFA = 64, 20, 0.01


def pd_theory(snr_db, k: int, extra: float = 0.0):
    """Detection probability of the average of k periodograms; extra = floor / P0."""
    thr = stats.chi2.ppf(1 - PFA, 2 * k)
    lam = 2 * k * N * 10 ** (np.asarray(snr_db) / 10) / (1 + extra)
    return stats.ncx2.sf(thr, 2 * k, lam)


def snr_at(pd: float, k: int, extra: float = 0.0) -> float:
    grid = np.linspace(-40, 10, 5001)
    return float(np.interp(pd, pd_theory(grid, k, extra), grid))


def estimate(x: np.ndarray, w: int | None) -> np.ndarray:
    """PSD (trials, N) of x (trials, N*N); w = None means double precision."""
    return bartlett_psd_float(x.ravel(), N) if w is None else hw_psd(x.ravel(), config(N, w, 16))


def threshold(w, p0: float, trials: int, rng) -> float:
    p = estimate(circular_noise((trials, N * N), p0, rng), w)
    return float(np.quantile(p[:, N // 4:], 1 - PFA))           # 48 bins without systematic offset


def detect(w, p0: float, snr_db: float, thr: float, trials: int, rng) -> int:
    x = circular_noise((trials, N * N), p0, rng)
    amp = np.sqrt(p0 * 10 ** (snr_db / 10))
    ph = rng.uniform(0, 2 * np.pi, (trials, 1))
    x += amp * np.exp(1j * (2 * np.pi * BIN / N * np.arange(N * N) + ph))
    return int(np.sum(estimate(x, w)[:, BIN] > thr))


def compute(quick: bool) -> None:
    rng = np.random.default_rng(303)
    trials = 200 if quick else 2000
    # ---------------------------------------------------- (a) Pd against SNR
    rows = []
    p0 = 0.01                                                   # -20 dBFS
    snrs = (-26.0, -24.0) if quick else (-32.0, -30.0, -28.0, -27.0, -26.0, -25.0, -24.0, -22.0, -20.0)
    for w in (None, 16, 10, 8):
        thr = threshold(w, p0, trials, rng)
        extra = 0.0 if w is None else psd_floor(config(N, w, 16))[BIN] / p0
        for s in snrs:
            hits = detect(w, p0, s, thr, trials, rng)
            pd = hits / trials
            rows.append({"W": "double" if w is None else w, "noise_dBFS": -20.0, "SNR_dB": s, "trials": trials, "Pd": pd,
                         "std_error": np.sqrt(max(pd * (1 - pd), 1 / trials) / trials), "Pd_model": float(pd_theory(s, N, extra)),
                         "threshold_over_noise": thr / p0})
    worst = max(abs(r["Pd"] - r["Pd_model"]) / np.hypot(r["std_error"], 0.02) for r in rows)
    check(worst < 4, f"detection probability follows the non-central chi-square model (worst {worst:.1f} standard errors)")

    # --------------------------------------------- (b) loss against noise level
    loss = []
    if not quick:
        trials = 1200
        for w in (8, 10, 12):
            for lvl in (-10.0, -20.0, -25.0, -30.0, -35.0):
                p0 = 10 ** (lvl / 10)
                extra = psd_floor(config(N, w, 16))[BIN] / p0
                level = np.sqrt(p0 / N) * 2 ** (w - 1)          # RMS |Y| of the noise in LSB
                centre = snr_at(0.9, N, extra)
                thr = threshold(w, p0, trials, rng)
                pts = centre + np.array([-1.0, -0.5, 0.0, 0.5, 1.0])
                hits = np.array([detect(w, p0, s, thr, trials, rng) for s in pts])
                pr = np.clip(hits / trials, 0.5 / trials, 1 - 0.5 / trials)
                y, se = stats.norm.ppf(pr), np.sqrt(pr * (1 - pr) / trials) / stats.norm.pdf(stats.norm.ppf(pr))
                (b1, b0), cov = np.polyfit(pts - centre, y, 1, w=1 / se, cov="unscaled")
                shift = (stats.norm.ppf(0.9) - b0) / b1
                err = np.sqrt(cov[1, 1] + shift ** 2 * cov[0, 0] + 2 * shift * cov[0, 1]) / b1
                ref = snr_at(0.9, N)
                loss.append({"W": w, "noise_dBFS": lvl, "output_level_LSB": level, "SNR90_dB": centre + shift, "loss_dB": centre + shift - ref,
                             "std_error_dB": err, "loss_model_dB": 10 * np.log10(1 + extra)})
        dev = max(abs(r["loss_dB"] - r["loss_model_dB"]) / np.hypot(r["std_error_dB"], 0.05) for r in loss
                  if r["output_level_LSB"] >= 1)
        check(dev < 4, f"loss follows 10 log10(1 + floor/P0) at output levels >= 1 LSB (worst {dev:.1f} standard errors)")
        write_csv("e03_detection.csv", rows)
        write_csv("e03_sensitivity_loss.csv", loss)
    print(f"    SNR for 90 % detection: periodogram {snr_at(0.9, 1):.1f} dB, Bartlett K = 64 {snr_at(0.9, N):.1f} dB (theory)")


def figure() -> None:
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.9))
    s = np.linspace(-34, 0, 500)
    ax[0].plot(s, 100 * pd_theory(s, 1), color=INK2, lw=1.4, ls="--")
    ax[0].plot(s, 100 * pd_theory(s, N), color=INK, lw=1.4)
    ax[0].text(-8.9, 40, "one periodogram\n(theory)", fontsize=9, color=INK2, ha="left")
    ax[0].text(-33.5, 73, "average of\nK = 64 (theory)", fontsize=9, color=INK, ha="left")
    rows = read_csv("e03_detection.csv")
    for w in ("double", 16.0, 10.0, 8.0):
        q = [r for r in rows if r["W"] == w]
        x, y = [r["SNR_dB"] for r in q], [100 * r["Pd"] for r in q]
        e = [196 * r["std_error"] for r in q]
        if w == "double":
            ax[0].errorbar(x, y, yerr=e, fmt="+", color=INK, ms=11, mew=1.4, elinewidth=0.9, label="double precision")
        else:
            wi = int(w)
            ax[0].errorbar(x, y, yerr=e, fmt=WL_MARK[wi], color=WL_COLOR[wi], ms=5.5, mec="white", mew=0.6, elinewidth=1.0,
                           label=f"R4MDC model, W = {wi}")
    p0 = 0.01
    ax[0].plot(s, 100 * pd_theory(s, N, psd_floor(config(N, 8, 16))[BIN] / p0), color=WL_COLOR[8], lw=1.1)
    ax[0].set(xlabel="signal-to-noise ratio per sample (dB)", ylabel="detection probability (%)", xlim=(-34, 0), ylim=(-4, 106))
    ax[0].set_title("(a) noise at −20 dBFS, 1 % false alarms", loc="left")
    ax[0].legend(loc="lower right", handlelength=1.2)

    loss = read_csv("e03_sensitivity_loss.csv")
    lv = np.linspace(-37, -8, 200)
    where = {8: (-26.6, 5.0, "left"), 10: (-33.0, 2.0, "left"), 12: (-36.4, 0.75, "left")}
    for w in (8, 10, 12):
        ax[1].plot(lv, 10 * np.log10(1 + psd_floor(config(N, w, 16))[BIN] / 10 ** (lv / 10)), color=WL_COLOR[w], lw=1.5)
        q = [r for r in loss if r["W"] == w]
        for r in q:                                             # open marker: output below 1 LSB
            low = r["output_level_LSB"] < 1
            ax[1].errorbar(r["noise_dBFS"], r["loss_dB"], yerr=1.96 * r["std_error_dB"], fmt=WL_MARK[w], color=WL_COLOR[w],
                           ms=6, mfc="white" if low else WL_COLOR[w], mec=WL_COLOR[w] if low else "white",
                           mew=1.4 if low else 0.6, elinewidth=1.0, capsize=2)
        x_, y_, ha = where[w]
        ax[1].text(x_, y_, f"W = {w}", color=dark(WL_COLOR[w]), fontsize=10, ha=ha)
    ax[1].plot([], [], color=INK2, lw=1.5, label="model  10 log₁₀(1 + floor / P₀)")
    ax[1].plot([], [], "o", color=INK2, ms=6, label="measured, 95 % interval")
    ax[1].plot([], [], "o", color=INK2, mfc="white", mew=1.4, ms=6, label="same, output below 1 LSB")
    ax[1].set(xlabel="noise level at the input (dBFS)", ylabel="sensitivity loss (dB)", xlim=(-37, -8), ylim=(-0.5, 11.5))
    ax[1].set_title("(b) price of the word length at 90 % detection", loc="left")
    ax[1].legend(loc="upper right", handlelength=1.6)
    fig.tight_layout(w_pad=2.0)
    save_figure(fig, "fig14_detection")


if __name__ == "__main__":
    raise SystemExit(run(__doc__, "E3 detection of a weak tone", compute, figure))
