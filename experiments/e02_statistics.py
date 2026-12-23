#!/usr/bin/env python3
"""E2 -- statistics of the hardware estimate.

Question  Does the output of the W-bit hardware follow the textbook law of the
          Bartlett estimate, so that confidence intervals may be attached to it?
Theory    For circular Gaussian noise of PSD P the average of K independent
          periodograms obeys  2 K P_B / P ~ chi^2 with 2K degrees of freedom, so
          [2K P_B / q(0.975), 2K P_B / q(0.025)] is a 95 % interval for P.
Method    White noise through the bit-accurate model, K = N.
          (a) empirical density of P_B / P against the chi^2 law, W = 16;
          (b) coverage of the nominal 95 % interval against the output level in
              LSB, for bins without (k >= N/4) and with (N/16 <= k < N/4) the
              systematic offset of E1.
"""

from __future__ import annotations

import numpy as np
from scipy import stats

from common import (INK, PAL, WL_COLOR, WL_MARK, check, circular_noise, config, hw_psd, plt, read_csv, run,
                    save_figure, write_csv)
from bartlett_r4mdc.noise_model import leading_zero_digits

NS = (16, 64, 256)


def wilson(hits: int, n: int, conf: float = 0.95) -> tuple[float, float]:
    """Wilson interval of a proportion."""
    z = stats.norm.ppf(0.5 + conf / 2)
    p = hits / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return c - h, c + h


def covered(p: np.ndarray, sigma2: float, k: int) -> np.ndarray:
    lo, hi = stats.chi2.ppf([0.025, 0.975], 2 * k)
    u = 2 * k * p / sigma2
    return (u >= lo) & (u <= hi)


def compute(quick: bool) -> None:
    rng = np.random.default_rng(202)
    # --------------------------------------------------------- (a) distribution
    rows, dens = [], []
    for n in NS:
        cfg = config(n, 16, 16)
        sigma2 = 0.02
        est = (2_000_000 if quick else 24_000_000) // n ** 2
        p = hw_psd(circular_noise(est * n * n, sigma2, rng), cfg).ravel() / sigma2
        ks = stats.kstest(2 * n * p, stats.chi2(2 * n).cdf)
        hit = covered(p * sigma2, sigma2, n)
        lo, hi = wilson(int(hit.sum()), hit.size)
        rows.append({"N": n, "K": n, "W": 16, "estimates": est, "values": p.size, "mean": p.mean(), "std": p.std(ddof=1),
                     "std_theory": 1 / np.sqrt(n), "KS_distance": ks.statistic, "KS_p_value": ks.pvalue,
                     "coverage_95": hit.mean(), "coverage_lo": lo, "coverage_hi": hi})
        hist, edges = np.histogram(p, bins=60, range=(max(0, 1 - 4.5 / np.sqrt(n)), 1 + 5 / np.sqrt(n)), density=True)
        dens += [{"N": n, "x": 0.5 * (u + v), "density": h} for h, u, v in zip(hist, edges[:-1], edges[1:])]
        check(abs(p.std(ddof=1) * np.sqrt(n) - 1) < (0.03 if quick else 0.015), f"N=K={n}: std/mean = {p.std(ddof=1):.4f}, "
              f"theory {1 / np.sqrt(n):.4f}; KS p-value {ks.pvalue:.2f}")
        check(ks.pvalue > 1e-3, f"N=K={n}: chi-square law with {2 * n} degrees of freedom not rejected")

    # ------------------------------------------------- (b) coverage against level
    cov = []
    n = 64
    cfg0 = config(n)
    z = leading_zero_digits(np.arange(n), cfg0.stages)
    for w in (8, 12):
        cfg = config(n, w, 16)
        for lv in (2.0, 3.0, 5.0, 8.0, 12.0, 20.0, 32.0, 64.0):
            sigma2 = n * (lv / 2 ** (w - 1)) ** 2
            if sigma2 > 0.06:
                continue
            est = 400 if quick else 3000
            p = hw_psd(circular_noise(est * n * n, sigma2, rng), cfg)
            for zz in (0, 1):
                hit = covered(p[:, z == zz], sigma2, n)
                lo, hi = wilson(int(hit.sum()), hit.size)
                cov.append({"N": n, "W": w, "level_LSB": lv, "z": zz, "values": hit.size, "coverage_95": hit.mean(),
                            "coverage_lo": lo, "coverage_hi": hi})
    top = [c for c in cov if c["z"] == 0 and c["level_LSB"] >= 12]
    check(all(abs(c["coverage_95"] - 0.95) < 0.02 for c in top), "nominal coverage for k >= N/4 at 12 LSB and above")
    if not quick:
        write_csv("e02_distribution.csv", rows)
        write_csv("e02_density.csv", dens)
        write_csv("e02_coverage.csv", cov)


def figure() -> None:
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.9))
    col = {16: PAL["orange"], 64: PAL["blue"], 256: PAL["aqua"]}
    mk = {16: "^", 64: "o", 256: "D"}
    dens = read_csv("e02_density.csv")
    for n in NS:
        x = np.linspace(max(0.01, 1 - 4.5 / np.sqrt(n)), 1 + 5 / np.sqrt(n), 400)
        ax[0].plot(x, 2 * n * stats.chi2(2 * n).pdf(2 * n * x), color=INK, lw=1.1)
        d = [r for r in dens if r["N"] == n]
        ax[0].plot([r["x"] for r in d], [r["density"] for r in d], mk[n], color=col[n], ms=4.6, mec="white", mew=0.5,
                   label=f"R4MDC model, N = K = {n}")
    ax[0].plot([], [], color=INK, lw=1.1, label="χ² law, 2K degrees of freedom")
    ax[0].set(xlabel="estimate / true PSD", ylabel="probability density", xlim=(0, 2.3), ylim=(0, 7.6))
    ax[0].set_title("(a) distribution of one bin, W = 16", loc="left")
    ax[0].legend(loc="upper right", handlelength=1.4)

    cov = read_csv("e02_coverage.csv")
    ax[1].axhline(95, color=INK, lw=1.0)
    ax[1].text(1.85, 96.5, "nominal 95 %", ha="left", va="bottom", fontsize=9)
    for zz, name, ls in ((0, "k ≥ N/4", "-"), (1, "N/16 ≤ k < N/4", "--")):
        for w in (8, 12):
            q = [r for r in cov if r["W"] == w and r["z"] == zz]
            x = np.array([r["level_LSB"] for r in q])
            y = 100 * np.array([r["coverage_95"] for r in q])
            e = 100 * np.array([[r["coverage_95"] - r["coverage_lo"], r["coverage_hi"] - r["coverage_95"]] for r in q]).T
            # the two word lengths coincide: W = 8 as large open squares behind the W = 12 diamonds
            look = dict(ms=10, mfc="none", mec=WL_COLOR[w], mew=1.5) if w == 8 else dict(ms=5, mec="white", mew=0.5)
            ax[1].errorbar(x, y, yerr=e, color=WL_COLOR[w], ls=ls, lw=1.4, marker=WL_MARK[w], capsize=2,
                           label=f"W = {w},  {name}", **look)
    ax[1].set_xscale("log")
    ax[1].set_xticks([2, 3, 5, 10, 20, 32], ["2", "3", "5", "10", "20", "32"])
    ax[1].minorticks_off()
    ax[1].set(xlabel="output level, RMS |Y| (LSB)", ylabel="intervals that contain the true PSD (%)", ylim=(-4, 108),
              xlim=(1.75, 37))
    ax[1].set_title("(b) coverage of the 95 % interval, N = K = 64", loc="left")
    ax[1].legend(loc="lower right", handlelength=2.2)
    fig.tight_layout(w_pad=2.0)
    save_figure(fig, "fig13_statistics")


if __name__ == "__main__":
    raise SystemExit(run(__doc__, "E2 statistics of the hardware estimate", compute, figure))
