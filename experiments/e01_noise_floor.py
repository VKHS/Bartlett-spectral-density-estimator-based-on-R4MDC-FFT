#!/usr/bin/env python3
"""E1 -- arithmetic noise floor and dynamic range.

Question  Where does the arithmetic noise of the safe-scaled FFT go, bin by bin,
          and which input level does a W-bit data path need?
Method    (a) mean and variance of Y_hw[k] - X[k]/N over many frames of a busy
              random input against bartlett_r4mdc/noise_model.py;
          (b) bias of the Bartlett PSD of white noise against the output level in
              LSB: one curve per class of bins, whatever N and W are;
          (c) level sweep of a bin-centred complex tone: displayed level against
              true level, noise floor, usable range (error below 1 dB).
"""

from __future__ import annotations

import numpy as np

from common import (INK, INK2, PAL, WL_COLOR, WL_MARK, check, circular_noise, config, dark, db, hw_fft, hw_psd, plt,
                    read_csv, run, save_figure, write_csv)
from bartlett_r4mdc.fixed import quantize
from bartlett_r4mdc.noise_model import leading_zero_digits, offset_lsb, psd_floor, random_variance_lsb2
from bartlett_r4mdc.signals import random_disc

TONE_BIN = 20            # z = 0: no systematic offset


def per_bin_error(n: int, w: int, samples: int, rng) -> tuple[np.ndarray, np.ndarray]:
    """Mean error per bin (complex, LSB) and random variance per component (LSB^2)."""
    cfg = config(n, w, 16)
    f = samples // n
    x = random_disc(f * n, rng, 0.9)
    xr, xi = quantize(x.real, w).reshape(f, n), quantize(x.imag, w).reshape(f, n)
    err = hw_fft(xr, xi, cfg) - np.fft.fft(xr + 1j * xi, axis=-1) / n
    m = err.mean(axis=0)
    return m, np.mean(np.abs(err - m) ** 2, axis=0) / 2.0


def compute(quick: bool) -> None:
    rng = np.random.default_rng(101)
    # -------------------------------------------------------------- (a) per bin
    rows, stairs = [], []
    for n in (16, 64, 256):
        cfg = config(n)
        m, v = per_bin_error(n, 16, 400_000 if quick else 6_000_000, rng)
        o, c = offset_lsb(cfg), random_variance_lsb2(cfg)
        stairs += [{"N": n, "k": k, "offset_model": o[k], "offset_re": m[k].real, "offset_im": m[k].imag,
                    "random_variance": v[k]} for k in range(n)]
        total = np.mean(np.abs(m) ** 2) / 2 + v.mean()
        dev = max(np.abs(m.real - o).max(), np.abs(m.imag - o).max())
        rows.append({"N": n, "W": 16, "random_variance_model": c, "random_variance_measured": v.mean(),
                     "offset_power_model": np.mean(o ** 2), "offset_power_measured": np.mean(np.abs(m) ** 2) / 2,
                     "max_offset_deviation_LSB": dev, "total_model": c + np.mean(o ** 2), "total_measured": total})
        check(dev < 0.08, f"N={n}: offset staircase -1.5 z(k) LSB in every bin (largest deviation {dev:.3f} LSB)")
        check(abs(total / (c + np.mean(o ** 2)) - 1) < 0.03, f"N={n}: total noise {total:.3f} LSB^2 per component")

    # ------------------------------------------------ (b) PSD bias against level
    bias = []
    for n, w in ((16, 12), (64, 8), (64, 12), (256, 12)):
        cfg = config(n, w, 16)
        z = leading_zero_digits(np.arange(n), cfg.stages)
        for lv in (2.0, 3.0, 5.0, 8.0, 12.0, 20.0, 32.0):       # RMS |Y| in LSB
            sigma2 = n * (lv / 2 ** (w - 1)) ** 2
            if sigma2 > 0.05:                                   # keep 6 sigma inside the range
                continue
            est = (2_000_000 if quick else 16_000_000) // n ** 2
            p = hw_psd(circular_noise(est * n * n, sigma2, rng), cfg)
            for zz in (0, 1, 2):
                sel = p[:, z == zz]
                pred = 2 * (random_variance_lsb2(cfg) + (1.5 * zz) ** 2) / lv ** 2
                bias.append({"N": n, "W": w, "level_LSB": lv, "z": zz, "bias_measured": sel.mean() / sigma2 - 1,
                             "std_error": sel.std() / np.sqrt(sel.size) / sigma2, "bias_model": pred})
    busy = [b for b in bias if b["level_LSB"] >= 3]
    dev = [(abs(b["bias_measured"] - b["bias_model"]) - 0.05 * b["bias_model"]) / b["std_error"] for b in busy]
    check(max(dev) < 4, f"PSD bias follows 2(c + o^2)/level^2 within 5 % and 4 standard errors ({len(busy)} points)")

    # ------------------------------------------------------ (c) tone level sweep
    n, k0 = 64, TONE_BIN
    amps_db = np.arange(0, -101, -10 if quick else -2.5)
    sweep, dyn = [], []
    t = np.arange(n * n)
    for w in (8, 10, 12, 16):
        cfg = config(n, w, 16)
        shown = []
        for adb in amps_db:
            ph = rng.uniform(0, 2 * np.pi, 4 if quick else 24)
            x = 0.999 * 10 ** (adb / 20) * np.exp(1j * (2 * np.pi * k0 / n * t + ph[:, None]))
            p = hw_psd(x.ravel(), cfg).mean(axis=0) / n
            others = np.delete(p, k0)
            shown.append(p[k0])
            sweep.append({"W": w, "tone_dBFS": float(adb), "displayed_dBFS": float(db(p[k0])),
                          "mean_other_bins_dBFS": float(db(others.mean())), "bin0_dBFS": float(db(p[0])),
                          "largest_bin_except_0_dBFS": float(db(others[1:].max()))})
        err = np.abs(db(np.array(shown)) - (amps_db + db(0.999 ** 2)))
        usable = amps_db[: np.argmax(err > 1.0)] if np.any(err > 1.0) else amps_db
        top = next(s for s in sweep if s["W"] == w and s["tone_dBFS"] == 0.0)
        dyn.append({"W": w, "lowest_level_with_error_below_1dB_dBFS": float(usable[-1]),
                    "random_floor_model_dBFS": float(db(psd_floor(cfg)[k0] / n)),
                    "bin0_model_dBFS": float(db(psd_floor(cfg)[0] / n)), "bin0_at_full_scale_dBFS": top["bin0_dBFS"],
                    "largest_bin_except_0_at_full_scale_dBFS": top["largest_bin_except_0_dBFS"]})
        print("   ", {k: round(v, 1) for k, v in dyn[-1].items()})
    low = [d["lowest_level_with_error_below_1dB_dBFS"] for d in dyn]
    check(low[0] <= -25 and all(x > y for x, y in zip(low, low[1:])), "usable range below 1 dB error grows with W")
    if not quick:
        write_csv("e01_offset_per_bin.csv", stairs)
        write_csv("e01_noise_per_component.csv", rows)
        write_csv("e01_psd_bias.csv", bias)
        write_csv("e01_tone_sweep.csv", sweep)
        write_csv("e01_dynamic_range.csv", dyn)


def figure() -> None:
    fig, ax = plt.subplots(1, 3, figsize=(11.0, 3.9))
    s = [r for r in read_csv("e01_offset_per_bin.csv") if r["N"] == 64]
    k = np.array([r["k"] for r in s])
    ax[0].step(k, [r["offset_model"] for r in s], where="mid", color=INK, lw=1.6, label="model  −1.5 z(k)")
    ax[0].plot(k, [r["offset_re"] for r in s], "o", color=PAL["blue"], ms=5, mec="white", mew=0.6, label="measured, real part")
    ax[0].plot(k, [r["offset_im"] for r in s], "x", color=PAL["orange"], ms=4.5, mew=1.3, label="measured, imaginary part")
    ax[0].set(xlabel="bin k", ylabel="mean output error (LSB)", ylim=(-5.0, 1.9), xlim=(-2, 65), xticks=[0, 16, 32, 48, 63])
    ax[0].set_title("(a) offset per bin, N = 64", loc="left")
    ax[0].legend(loc="upper right", handlelength=1.4)

    bias = read_csv("e01_psd_bias.csv")
    zcol = {0: PAL["blue"], 1: PAL["orange"], 2: PAL["violet"]}
    zname = {0: "k ≥ N/4", 1: "N/16 ≤ k < N/4", 2: "N/64 ≤ k < N/16"}
    marks = {(16, 12): "^", (64, 8): "s", (64, 12): "o", (256, 12): "D"}
    lv = np.geomspace(1.8, 42, 60)
    c = random_variance_lsb2(config(64))
    for zz in (2, 1, 0):
        level = 200 * (c + (1.5 * zz) ** 2)
        ax[1].plot(lv, level / lv ** 2, color=zcol[zz], lw=1.5, label=zname[zz])
        for b in bias:
            if b["z"] == zz and b["bias_measured"] > 3 * b["std_error"]:
                ax[1].plot(b["level_LSB"], 100 * b["bias_measured"], marks[(b["N"], b["W"])], color=zcol[zz], ms=5.5,
                           mec="white", mew=0.7)
    ax[1].add_artist(ax[1].legend(loc="upper right", handlelength=1.2, borderaxespad=0.2))
    marker_keys = [ax[1].plot([], [], mk, color=INK2, ms=5.5, label=f"N = {n_}, W = {w_}")[0]
                   for (n_, w_), mk in marks.items()]
    ax[1].set_xscale("log")
    ax[1].set_yscale("log")
    ax[1].set_xticks([2, 5, 10, 20, 40], ["2", "5", "10", "20", "40"])
    ax[1].set_yticks([0.1, 1, 10, 100, 1000], ["0.1", "1", "10", "100", "1000"])
    ax[1].minorticks_off()
    ax[1].set(ylim=(0.02, 1200), xlabel="output level, RMS |Y| (LSB)", ylabel="PSD bias (%)")
    ax[1].set_title("(b) PSD bias of white noise", loc="left")
    ax[1].legend(handles=marker_keys, loc="lower left", handlelength=1.0, borderaxespad=0.2)

    sweep = read_csv("e01_tone_sweep.csv")
    ax[2].plot([-100, 0], [-100, 0], color=INK2, lw=1.0)
    pos = {8: (-49.5, -34, "right"), 10: (-62, -46.5, "right"), 12: (-72, -58, "right"), 16: (-88, -77, "center")}
    for w in (16, 12, 10, 8):
        q = [r for r in sweep if r["W"] == w and r["displayed_dBFS"] > -150]
        ax[2].plot([r["tone_dBFS"] for r in q], [r["displayed_dBFS"] for r in q], color=WL_COLOR[w], marker=WL_MARK[w],
                   ms=4.0, mec="white", mew=0.4, lw=1.3)
        x_, y_, ha = pos[w]
        ax[2].text(x_, y_, f"W = {w}", fontsize=9, color=dark(WL_COLOR[w]), va="center", ha=ha)
    ax[2].set(xlabel="true tone level (dBFS)", ylabel="displayed level (dBFS)", xlim=(-102, 3), ylim=(-103, 4))
    ax[2].set_title("(c) one tone, N = 64", loc="left")
    fig.tight_layout(w_pad=1.6)
    save_figure(fig, "fig12_noise_floor")


if __name__ == "__main__":
    raise SystemExit(run(__doc__, "E1 arithmetic noise floor and dynamic range", compute, figure))
