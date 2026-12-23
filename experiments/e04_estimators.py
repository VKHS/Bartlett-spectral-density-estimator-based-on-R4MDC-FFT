#!/usr/bin/env python3
"""E4 -- the estimator against its alternatives at equal record length.

Question  With 4096 samples to spend, how does the 64 x 64 Bartlett average of the
          design compare with other classical estimators, and does the fixed-point
          hardware change the ranking?
Signals   Two autoregressive processes with known spectra, the examples of
          Percival & Walden, "Spectral Analysis for Physical Applications" (1993):
            AR(2)  x[t] = 0.75 x[t-1] - 0.5 x[t-2] + e[t]           14 dB range
            AR(4)  x[t] = 2.7607 x[t-1] - 3.8106 x[t-2] + 2.6535 x[t-3]
                          - 0.9238 x[t-4] + e[t]                    65 dB range
          scaled to an RMS level of 0.22 (-13 dBFS, full scale at 4.5 sigma).
Method    400 independent records per process.  Every estimator is evaluated at the
          same 31 frequencies f = 1/64 ... 31/64; the hardware model is read at the
          mirrored bins 64 - k (real input: P[N-k] = P[k], and those bins carry no
          systematic offset, see E1).  One entry puts a Hann window (one real
          coefficient per sample) in front of the unchanged hardware.
Measures  bias^2, variance and mean-square error of P^/P averaged over frequency;
          log-spectral distance sqrt(mean (10 log10 P^/P)^2) in dB.
"""

from __future__ import annotations

import numpy as np

from common import (INK, PAL, WL_COLOR, check, config, dark, db, hw_psd, plt, read_csv, run, save_figure, write_csv)
from bartlett_r4mdc.signals import ar_true_psd

L, N = 4096, 64
BINS = np.arange(1, N // 2)
LEVEL = 0.22
PROCESSES = {"AR(2)": np.array([1.0, -0.75, 0.5]), "AR(4)": np.array([1.0, -2.7607, 3.8106, -2.6535, 0.9238])}


def ar_records(a: np.ndarray, runs: int, rng) -> np.ndarray:
    """(runs, L) stationary records, generated in parallel after a burn-in."""
    from scipy.signal import lfilter
    burn = 3000
    return lfilter([1.0], a, rng.normal(size=(runs, L + burn)), axis=1)[:, burn:]


def averaged(x: np.ndarray, n: int, hop: int, window: np.ndarray) -> np.ndarray:
    """Averaged modified periodogram (runs, n); hop = n and a flat window give Bartlett."""
    k = (x.shape[1] - n) // hop + 1
    seg = np.lib.stride_tricks.sliding_window_view(x, n, axis=1)[:, ::hop][:, :k]
    return np.mean(np.abs(np.fft.fft(seg * window, axis=2)) ** 2, axis=1) / np.sum(window ** 2)


def estimators() -> dict[str, tuple]:
    hann = lambda n: 0.5 - 0.5 * np.cos(2 * np.pi * np.arange(n) / n)     # noqa: E731
    hw = lambda w: (lambda x: hw_psd(x.ravel(), config(N, w, w))[:, N - BINS])   # noqa: E731
    return {
        "periodogram, 4096 points": (1, lambda x: averaged(x, L, L, np.ones(L))[:, BINS * (L // N)]),
        "Bartlett 256 × 16": (16, lambda x: averaged(x, 256, 256, np.ones(256))[:, BINS * 4]),
        "Welch, Hann 64, 50 % overlap": (127, lambda x: averaged(x, N, N // 2, hann(N))[:, BINS]),
        "Hann window + R4MDC, W = 16": (64, lambda x: hw(16)(x * np.tile(hann(N), L // N)) / np.mean(hann(N) ** 2)),
        "Bartlett 64 × 64, double": (64, lambda x: averaged(x, N, N, np.ones(N))[:, BINS]),
        "R4MDC model, W = 16": (64, hw(16)),
        "R4MDC model, W = 12": (64, hw(12)),
        "R4MDC model, W = 10": (64, hw(10)),
    }


def compute(quick: bool) -> None:
    rng = np.random.default_rng(404)
    runs = 60 if quick else 400
    rows, curves = [], []
    for name, a in PROCESSES.items():
        true = ar_true_psd(a, 1.0, N)
        gain = LEVEL / np.sqrt(np.mean(ar_true_psd(a, 1.0, 4096)))
        x, ref = gain * ar_records(a, runs, rng), gain ** 2 * true[BINS]
        for est, (k, f) in estimators().items():
            p = f(x) / ref
            m, d = p.mean(axis=0), np.sqrt(np.mean(db(p) ** 2, axis=1))
            var = p.var(axis=0, ddof=1)
            bias2 = (m - 1) ** 2 - var / runs                      # unbiased for the squared bias
            rows.append({"process": name, "estimator": est, "segments": k, "runs": runs, "bias2": max(bias2.mean(), 0.0),
                         "variance": var.mean(), "mse": bias2.mean() + var.mean(), "lsd_dB": d.mean(),
                         "lsd_std_error_dB": d.std(ddof=1) / np.sqrt(runs), "max_bias_dB": db(m)[np.argmax(np.abs(db(m)))]})
            for i, b in enumerate(BINS):
                curves.append({"process": name, "estimator": est, "bin": int(b), "true_dB": db(ref[i]), "mean_dB": db(m[i] * ref[i]),
                               "one_record_dB": db(p[0, i] * ref[i])})
    get = {(r["process"], r["estimator"]): r for r in rows}
    for r in rows:
        print(f"    {r['process']}  {r['estimator']:30s} bias² {r['bias2']:8.4f}  var {r['variance']:7.4f}  "
              f"log-spectral distance {r['lsd_dB']:5.2f} ± {1.96 * r['lsd_std_error_dB']:.2f} dB")
    ref, hw = get["AR(2)", "Bartlett 64 × 64, double"], get["AR(2)", "R4MDC model, W = 16"]
    check(abs(hw["lsd_dB"] - ref["lsd_dB"]) < 0.01, "AR(2): W = 16 model and double precision agree within 0.01 dB")
    check(get["AR(2)", "periodogram, 4096 points"]["lsd_dB"] > 5 * ref["lsd_dB"], "AR(2): averaging beats the plain periodogram by more than 5x")
    check(get["AR(4)", "R4MDC model, W = 16"]["lsd_dB"] > 5 * get["AR(4)", "Hann window + R4MDC, W = 16"]["lsd_dB"],
          "AR(4): the leakage of the rectangular window dominates; a Hann window in front of the hardware removes it")
    if not quick:
        write_csv("e04_estimators.csv", rows)
        write_csv("e04_spectra.csv", curves)


ROWS = {"periodogram, 4096 points": "periodogram,\n4096 points", "Bartlett 256 × 16": "Bartlett 256 × 16",
        "Bartlett 64 × 64, double": "Bartlett 64 × 64,\ndouble precision", "R4MDC model, W = 16": "R4MDC model, W = 16",
        "R4MDC model, W = 12": "R4MDC model, W = 12", "R4MDC model, W = 10": "R4MDC model, W = 10",
        "Hann window + R4MDC, W = 16": "Hann window +\nR4MDC, W = 16", "Welch, Hann 64, 50 % overlap": "Welch, Hann 64,\n50 % overlap"}


def figure() -> None:
    rows, cur = read_csv("e04_estimators.csv"), read_csv("e04_spectra.csv")
    fig, ax = plt.subplots(1, 3, figsize=(10.5, 4.2), layout="constrained", gridspec_kw=dict(width_ratios=[1.1, 1.1, 1]))

    def curve(proc, est, field):
        q = [r for r in cur if r["process"] == proc and r["estimator"] == est]
        return np.array([r["bin"] for r in q]) / N, np.array([r[field] for r in q])

    f, true = curve("AR(2)", "Bartlett 64 × 64, double", "true_dB")
    ax[0].plot(f, curve("AR(2)", "periodogram, 4096 points", "one_record_dB")[1], color="#a9a9a3", lw=1.1, marker=".", ms=4,
               label="periodogram, 4096 points")
    ax[0].plot(f, true, color=INK, lw=2.0, label="true spectrum")
    ax[0].plot(f, curve("AR(2)", "R4MDC model, W = 16", "one_record_dB")[1], color=WL_COLOR[16], lw=1.6, marker="o", ms=4,
               mec="white", mew=0.5, label="R4MDC model, W = 16")
    lo, hi = ax[0].get_ylim()
    ax[0].set(xlabel="frequency (cycles per sample)", ylabel="PSD (dB re full scale²)", ylim=(lo, hi + 9))
    ax[0].set_title("(a) AR(2), one record", loc="left")
    ax[0].legend(loc="upper right", handlelength=1.8, borderaxespad=0.2)

    f, true = curve("AR(4)", "Bartlett 64 × 64, double", "true_dB")
    ax[1].plot(f, true, color=INK, lw=2.0, label="true spectrum")
    for est, color, ls, text in (("R4MDC model, W = 10", WL_COLOR[10], "-", "R4MDC, W = 10"),
                                 ("R4MDC model, W = 16", WL_COLOR[16], "-", "R4MDC, W = 16"),
                                 ("Hann window + R4MDC, W = 16", PAL["orange"], "--", "Hann + R4MDC, W = 16")):
        ax[1].plot(f, curve("AR(4)", est, "mean_dB")[1], color=color, ls=ls, lw=1.8, label=text)
    lo, hi = ax[1].get_ylim()
    ax[1].set(xlabel="frequency (cycles per sample)", ylabel="PSD (dB re full scale²)", ylim=(lo, hi + 21))
    ax[1].set_title("(b) AR(4), mean estimate", loc="left")
    ax[1].legend(loc="upper right", handlelength=1.8, borderaxespad=0.2)

    names = list(ROWS)
    y = np.arange(len(names))[::-1] * 1.0
    for off, proc, mk, col in ((0.17, "AR(2)", "o", PAL["blue"]), (-0.17, "AR(4)", "s", PAL["orange"])):
        q = {r["estimator"]: r for r in rows if r["process"] == proc}
        v = np.array([q[e]["lsd_dB"] for e in names])
        ax[2].errorbar(v, y + off, xerr=[1.96 * q[e]["lsd_std_error_dB"] for e in names], fmt=mk, color=col, ms=6.5, mec="white",
                       mew=0.6, elinewidth=1.2, label=proc)
        for yy, vv in zip(y + off, v):
            ax[2].text(vv * 1.12, yy, f"{vv:.2f}" if vv < 10 else f"{vv:.1f}", va="center", fontsize=9, color=dark(col))
    ax[2].set_yticks(y, list(ROWS.values()))
    ax[2].set_xscale("log")
    ax[2].set(xlabel="log-spectral distance (dB)", xlim=(0.33, 45), ylim=(-0.6, len(names) - 0.1))
    ax[2].set_xticks([0.5, 1, 2, 5, 10, 20], ["0.5", "1", "2", "5", "10", "20"])
    ax[2].minorticks_off()
    ax[2].set_title("(c) error, 400 records each", loc="left")
    ax[2].legend(loc="lower right", handlelength=1.0, borderaxespad=0.2)
    save_figure(fig, "fig15_estimators")


if __name__ == "__main__":
    raise SystemExit(run(__doc__, "E4 estimators at equal record length", compute, figure))
