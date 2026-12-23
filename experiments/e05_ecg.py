#!/usr/bin/env python3
"""E5 -- a real signal: electrocardiogram.

Question  Does the estimator work on a recorded signal whose power sits almost
          entirely in the lowest bins, and which word length does it need?
Signal    MIT-BIH Arrhythmia Database, record 208, lead MLII, five minutes at
          360 Hz, 11-bit ADC (experiments/data/README.md: source, licence).
          The ADC code minus its zero level is the input word, left-aligned in W
          bits; nothing else is done to the signal.
Method    N = 64 gives 26 consecutive estimates of 4096 samples (11.4 s) with
          5.6 Hz per bin.  Reference: double-precision Bartlett estimate of the
          same ADC codes.  The input is real, so P[N-k] = P[k] and every
          frequency can be read from two bins.  Bins k < N/4 carry the
          systematic truncation offset (E1), their mirror images do not.
Measure   log-spectral distance to the reference over k = 1 ... 31; excess of the
          power above 40 Hz (k = 8 ... 31), the weakest part of the spectrum,
          against the arithmetic noise floor that the model of E1 predicts.
"""

from __future__ import annotations

import numpy as np

from common import (INK, INK2, PAL, ROOT, WL_COLOR, WL_MARK, check, config, db, hw_psd, plt, read_csv, run, save_figure,
                    write_csv)
from bartlett_r4mdc import bartlett_psd_float
from bartlett_r4mdc.noise_model import psd_floor

N, WS = 64, (6, 7, 8, 9, 10, 11, 12, 13, 14, 16)
K = np.arange(1, N // 2)


def load():
    d = np.load(ROOT / "experiments" / "data" / "mitdb_208_mlii.npz")
    return d["adc"].astype(np.int64) - int(d["adc_zero"]), float(d["fs_hz"]), float(d["adu_per_mv"])


def compute(quick: bool) -> None:
    adc, fs, gain = load()
    x = adc / 1024.0                                                      # 11-bit two's complement, Q1.10
    fs_mv = 1024 / gain                                                   # full scale in mV
    ref = bartlett_psd_float(x, N)
    n_est = len(ref)
    check(n_est == 26 and len(adc) == 108000, f"{n_est} estimates of {N * N / fs:.1f} s from {len(adc) / fs:.0f} s of ECG")
    unit = 2 * fs_mv ** 2 / fs                                            # full scale^2 -> one-sided mV^2/Hz
    rows, spec, water = [], [], []
    hi = K[K * fs / N > 40]
    for w in (8, 12) if quick else WS:
        p = hw_psd(x, config(N, w, w))[:n_est]
        for reading, b in (("k", K), ("N-k", N - K)):
            r = p[:, b] / ref[:, K]
            lsd = np.sqrt(np.mean(db(r) ** 2, axis=1))
            weak = ref[:, hi].sum(axis=1).mean()
            rows.append({"N": N, "W": w, "read_at": reading, "estimates": n_est, "lsd_dB": lsd.mean(), "lsd_min_dB": lsd.min(),
                         "lsd_max_dB": lsd.max(),
                         "excess_above_40Hz_pct": 100 * (p[:, b][:, hi - 1].sum(axis=1).mean() / weak - 1),
                         "excess_model_pct": 100 * psd_floor(config(N, w, w))[b][hi - 1].sum() / weak})
        for i, k in enumerate(K):
            spec.append({"W": w, "bin": int(k), "f_Hz": k * fs / N, "hw_at_k": p[:, k].mean() * unit,
                         "hw_at_N_minus_k": p[:, N - k].mean() * unit, "double": ref[:, k].mean() * unit})
        if w == 12:
            for e in range(n_est):
                water += [{"estimate": e, "t_start_s": e * N * N / fs, "bin": int(k), "f_Hz": k * fs / N,
                           "psd_mV2_per_Hz": p[e, N - k] * unit, "double_mV2_per_Hz": ref[e, k] * unit} for k in K]
    get = {(r["W"], r["read_at"]): r for r in rows}
    for r in rows:
        print(f"    W = {r['W']:2d}, read at {r['read_at']:3s}: log-spectral distance {r['lsd_dB']:6.3f} dB, "
              f"power above 40 Hz {r['excess_above_40Hz_pct']:+9.2f} % (noise model {r['excess_model_pct']:+9.2f} %)")
    check(all(get[w, "N-k"]["lsd_dB"] < get[w, "k"]["lsd_dB"] for w in {r["W"] for r in rows}), "the mirrored bins are the better ones at every W")
    r = get[12, "k"]["excess_above_40Hz_pct"] / get[12, "N-k"]["excess_above_40Hz_pct"]
    m = get[12, "k"]["excess_model_pct"] / get[12, "N-k"]["excess_model_pct"]
    check(abs(r / m - 1) < 0.25, f"W = 12: excess power {r:.2f} times larger at the direct bins (noise model {m:.2f})")
    if not quick:
        check(abs(np.sum(ref[0]) / N - np.mean(x[:N * N] ** 2)) < 1e-12, "the PSD averages to the signal power (Parseval)")
        write_csv("e05_ecg_error.csv", rows)
        write_csv("e05_ecg_spectrum.csv", spec)
        write_csv("e05_ecg_waterfall.csv", water)


def figure() -> None:
    rows, spec, water = read_csv("e05_ecg_error.csv"), read_csv("e05_ecg_spectrum.csv"), read_csv("e05_ecg_waterfall.csv")
    adc, fs, gain = load()
    fig = plt.figure(figsize=(10.5, 6.6), layout="constrained")
    ax = fig.subplot_mosaic([["ecg", "ecg"], ["psd", "err"], ["fall", "err"]], height_ratios=[0.75, 1.55, 1.25], width_ratios=[1.45, 1])
    t0, sec = 60.0, 8.0
    i = np.arange(int(t0 * fs), int((t0 + sec) * fs))
    ax["ecg"].plot(i / fs, adc[i] / gain, color=INK, lw=0.9)
    ax["ecg"].set(xlabel="time (s)", ylabel="ECG (mV)", xlim=(t0, t0 + sec))
    ax["ecg"].set_title("(a) eight of the 300 seconds (MIT-BIH record 208, lead MLII)", loc="left")

    f = np.array([r["f_Hz"] for r in spec if r["W"] == 16])
    ax["psd"].semilogy(f, [r["double"] for r in spec if r["W"] == 16], color=INK, lw=2.4, label="double precision")
    for w in (8, 10, 12):
        ax["psd"].semilogy(f, [r["hw_at_N_minus_k"] for r in spec if r["W"] == w], color=WL_COLOR[w], marker=WL_MARK[w], ms=4.5,
                           mec="white", mew=0.5, lw=1.5, label=f"W = {w}, read at N − k")
    ax["psd"].semilogy(f, [r["hw_at_k"] for r in spec if r["W"] == 10], color=WL_COLOR[10], ls=":", lw=1.8,
                       label="W = 10, read at k")
    ax["psd"].set(ylabel="PSD (mV²/Hz)", xlim=(0, 180), ylim=(4e-6, 0.25))
    ax["psd"].set_title("(b) mean of 26 estimates, N = 64", loc="left")
    ax["psd"].legend(loc="upper right", handlelength=2.0, ncols=2)
    ax["psd"].tick_params(labelbottom=False)

    e, k = int(max(r["estimate"] for r in water)) + 1, len(K)
    z = np.array([r["psd_mV2_per_Hz"] for r in water]).reshape(e, k)
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("blue", ["#ffffff", "#cfe3fa", PAL["blue"], "#0b2a52"])
    df = fs / N
    im = ax["fall"].imshow(db(z), aspect="auto", origin="lower", cmap=cmap, extent=(K[0] * df - df / 2, K[-1] * df + df / 2, 0, e * N * N / fs))
    ax["fall"].set(xlabel="frequency (Hz)", ylabel="time (s)", xlim=(0, 180))
    ax["fall"].grid(False)
    ax["fall"].set_title("(c) the 26 estimates, W = 12", loc="left")
    cb = fig.colorbar(im, ax=ax["fall"], pad=0.01, aspect=14)
    cb.set_label("dB re 1 mV²/Hz")
    cb.outline.set_visible(False)

    for reading, col, mk, text in (("k", PAL["orange"], "s", "read at bin k"), ("N-k", PAL["blue"], "o", "read at bin N − k")):
        q = [r for r in rows if r["read_at"] == reading]
        x = np.array([r["W"] for r in q])
        ax["err"].fill_between(x, [r["lsd_min_dB"] for r in q], [r["lsd_max_dB"] for r in q], color=col, alpha=0.16, lw=0)
        ax["err"].plot(x, [r["lsd_dB"] for r in q], color=col, marker=mk, ms=5.5, mec="white", mew=0.6, lw=1.7, label=text)
    ax["err"].plot([], [], color=INK2, lw=7, alpha=0.2, label="range of the 26 estimates")
    ax["err"].set_yscale("log")
    ax["err"].set(xlabel="word length W = T (bits)", ylabel="log-spectral distance to double precision (dB)", ylim=(0.004, 60))
    ax["err"].set_yticks([0.01, 0.1, 1, 10], ["0.01", "0.1", "1", "10"])
    ax["err"].set_xticks([6, 8, 10, 12, 14, 16])
    ax["err"].set_title("(d) error against word length", loc="left")
    ax["err"].legend(loc="upper right")
    save_figure(fig, "fig16_ecg")


if __name__ == "__main__":
    raise SystemExit(run(__doc__, "E5 electrocardiogram", compute, figure))
