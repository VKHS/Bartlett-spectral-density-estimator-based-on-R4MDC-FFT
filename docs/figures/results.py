"""Result figures computed with the bit-accurate models of this repository."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "python"))

import matplotlib.pyplot as plt  # noqa: E402

from bartlett_r4mdc import (R4MDCConfig, bartlett_psd_fixed, bartlett_psd_float,  # noqa: E402
                            fixed_to_float, periodogram, position_to_natural, r4_fft_safe, sqnr_db)
from bartlett_r4mdc.fixed import quantize  # noqa: E402
from bartlett_r4mdc.signals import (AR2_COEFFS, AR4_COEFFS, ar_process, ar_true_psd,  # noqa: E402
                                    random_disc, scale_to_range)
from figlib import INK, INK2, PAL, SERIES, save  # noqa: E402

FS_CLOCK = 125e6   # clock rate reported in the paper (Artix-7)


def _cfg(n, w=16, t=16):
    return R4MDCConfig(log4n=int(round(np.log(n) / np.log(4))), w=w, t=t)


def _hw_psd(x_real, cfg):
    """Fixed-point Bartlett PSD (natural order, float units) of a real signal in [-1, 1)."""
    xr = quantize(x_real, cfg.w)
    xi = np.zeros_like(xr)
    return fixed_to_float(bartlett_psd_fixed(xr, xi, cfg, natural_order=True), cfg)


def _db(p, floor=1e-14):
    return 10 * np.log10(np.maximum(p, floor))


# =========================================================================
# Fig. 7 -- PSD estimation with the bit-accurate model
# =========================================================================
def fig_psd_demo(out):
    rng = np.random.default_rng(2019)
    fig, axs = plt.subplots(1, 3, figsize=(16.5, 4.9), gridspec_kw=dict(width_ratios=[1, 1, 0.9]))
    for ax, n in zip(axs[:2], (64, 256)):
        cfg = _cfg(n)
        x = ar_process(cfg.samples_per_psd, AR4_COEFFS, rng)
        x, g = scale_to_range(x, 0.95)
        p_true = ar_true_psd(AR4_COEFFS, 1.0, n, g)
        p_fl = bartlett_psd_float(x, n)[0]
        p_hw = _hw_psd(x, cfg)[0]
        p_one = periodogram(x, n)
        f = np.arange(n // 2 + 1) / n
        h = slice(0, n // 2 + 1)
        ax.plot(f, _db(p_one[h]), color="#bdbdbd", lw=1.2, label="single periodogram (K = 1)")
        ax.plot(f, _db(p_true[h]), color=INK, lw=2.0, label="true AR(4) PSD")
        ax.plot(f, _db(p_fl[h]), color=PAL["blue"], lw=2.0, label="Bartlett, double precision")
        ax.plot(f, _db(p_hw[h]), "o", color=PAL["orange"], ms=4.2 if n == 64 else 2.6,
                mec="white", mew=0.6, label=f"Bartlett, R4MDC model W = {cfg.w}")
        ax.set_xlim(0, 0.5)
        ax.set_ylim(_db(p_true).max() - 85, _db(p_true).max() + 12)
        ax.set_xlabel("normalised frequency (cycles / sample)")
        ax.set_ylabel("PSD (dB)")
        ax.set_title(f"({'a' if n == 64 else 'b'}) N = {n}, K = N = {n}  ({n * n:,} samples)", loc="left")
        if n == 64:
            ax.legend(loc="lower left")
    # (c) model deviation from double precision vs word length
    ax = axs[2]
    n = 64
    x = ar_process(64 * 64, AR4_COEFFS, np.random.default_rng(7))
    x, g = scale_to_range(x, 0.95)
    f = np.arange(n // 2 + 1) / n
    for i, w in enumerate((16, 12, 10, 8)):
        cfg = _cfg(n, w, max(w, 12))
        p_hw = _hw_psd(x, cfg)[0]
        p_fl = bartlett_psd_float(quantize(x, w) / 2 ** (w - 1), n)[0]
        ax.plot(f, _db(np.abs(p_hw - p_fl)[: n // 2 + 1]) - _db(p_fl.max()), color=SERIES[i], lw=1.6,
                label=f"W = {w}, T = {cfg.t}")
    p_ref = bartlett_psd_float(x, n)[0]
    ax.plot(f, _db(p_ref[: n // 2 + 1]) - _db(p_ref.max()), color=INK, lw=2.0, label="PSD itself")
    ax.set_xlim(0, 0.5)
    ax.set_ylim(-95, 5)
    ax.set_xlabel("normalised frequency (cycles / sample)")
    ax.set_ylabel("dB relative to the PSD peak")
    ax.set_title("(c) |model − double| on the same samples", loc="left")
    ax.legend(loc="upper right", ncol=1)
    fig.tight_layout(w_pad=2.2)
    return save(fig, out, "fig07_psd_estimation", formats=("png",))


# =========================================================================
# Fig. 8 -- word length
# =========================================================================
def fig_word_length(out):
    fig, axs = plt.subplots(1, 3, figsize=(16.5, 4.9), gridspec_kw=dict(width_ratios=[1.15, 1, 1]))
    # (a) PSD of a random signal for several word lengths
    ax = axs[0]
    n = 64
    rng = np.random.default_rng(11)
    x = ar_process(n * n, AR2_COEFFS, rng)
    tt = np.arange(n * n)
    x = x + 3.0 * np.cos(2 * np.pi * 0.3125 * tt + 0.4)
    x, _ = scale_to_range(x, 0.95)
    f = np.arange(n // 2 + 1) / n
    ref = bartlett_psd_float(x, n)[0]
    ax.plot(f, _db(ref[: n // 2 + 1]), color=INK, lw=2.2, label="double precision")
    for i, w in enumerate((16, 12, 10, 8, 6)):
        p = _hw_psd(x, _cfg(n, w, max(w, 8)))[0]
        ax.plot(f, _db(p[: n // 2 + 1], 1e-9), color=SERIES[i], lw=1.5, label=f"W = {w}")
    ax.set_xlim(0, 0.5)
    ax.set_ylim(-34, 8)
    ax.set_xlabel("normalised frequency (cycles / sample)")
    ax.set_ylabel("PSD (dB)")
    ax.set_title("(a) PSD of a random signal (AR(2) + tone), N = 64", loc="left")
    ax.legend(loc="lower left", ncol=2)

    # (b) FFT-output SQNR vs W for every N ; (c) PSD SQNR vs W
    ws = np.arange(6, 19)
    rng = np.random.default_rng(3)
    for j, n in enumerate((16, 64, 256, 1024)):
        s_fft, s_psd = [], []
        for w in ws:
            cfg = _cfg(n, int(w), int(max(w, 8)))
            frames = max(16, 4096 // n)
            xs = random_disc(frames * n, rng, 0.95)
            xr, xi = quantize(xs.real, cfg.w), quantize(xs.imag, cfg.w)
            yr, yi = r4_fft_safe(xr.reshape(frames, n), xi.reshape(frames, n), cfg)
            y = position_to_natural(yr + 1j * yi, cfg) / 2 ** (cfg.w - 1)
            ref = np.fft.fft((xr + 1j * xi).reshape(frames, n) / 2 ** (cfg.w - 1), axis=-1) / n
            s_fft.append(sqnr_db(np.r_[ref.real.ravel(), ref.imag.ravel()], np.r_[y.real.ravel(), y.imag.ravel()]))
            if n <= 256:
                xs = random_disc(n * n, rng, 0.95)
                xr, xi = quantize(xs.real, cfg.w), quantize(xs.imag, cfg.w)
                hw = fixed_to_float(bartlett_psd_fixed(xr, xi, cfg, natural_order=True), cfg)[0]
                fl = bartlett_psd_float((xr + 1j * xi) / 2 ** (cfg.w - 1), n)[0]
                s_psd.append(sqnr_db(fl, hw))
        axs[1].plot(ws, s_fft, "o-", color=SERIES[j], ms=5, mec="white", mew=0.8, label=f"N = {n}")
        if s_psd:
            axs[2].plot(ws, s_psd, "o-", color=SERIES[j], ms=5, mec="white", mew=0.8, label=f"N = {n}")
    for ax, t in ((axs[1], "(b) FFT output SQNR vs data word length"),
                  (axs[2], "(c) PSD estimate SQNR vs data word length")):
        ax.set_xlabel("data word length W (bits)")
        ax.set_ylabel("SQNR (dB)")
        ax.set_title(t, loc="left")
        ax.set_xticks(ws[::2])
        ax.legend(loc="upper left")
    axs[1].text(17.8, 8, "≈ 6 dB per bit,\n≈ 6 dB lost per radix-4 stage\n(white input, |x| ≤ 0.95)",
                ha="right", va="bottom", fontsize=8.2, color=INK2)
    axs[2].text(17.8, 8, "PSD error relative to the double-precision\nBartlett estimate of the same samples",
                ha="right", va="bottom", fontsize=8.2, color=INK2)
    fig.tight_layout(w_pad=2.2)
    return save(fig, out, "fig08_word_length", formats=("png",))


# =========================================================================
# Fig. 9 -- variance and resolution
# =========================================================================
def fig_variance_resolution(out):
    fig, axs = plt.subplots(1, 2, figsize=(14.5, 4.9), gridspec_kw=dict(width_ratios=[1, 1.25]))
    ax = axs[0]
    rng = np.random.default_rng(5)
    n = 64
    ks = np.array([1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024])
    rel = []
    for k in ks:
        x = (rng.normal(size=(40, k * n)) + 1j * rng.normal(size=(40, k * n))) / np.sqrt(2)
        p = np.abs(np.fft.fft(x.reshape(40, k, n), axis=-1)) ** 2 / n
        pb = p.mean(axis=1)
        rel.append(pb.std() / pb.mean())
    ax.loglog(ks, 1 / np.sqrt(ks), color=INK, lw=1.8, label=r"theory $1/\sqrt{K}$")
    ax.loglog(ks, rel, "o", color=PAL["blue"], ms=6, mec="white", mew=0.8, label="Monte Carlo, double")
    for j, nn in enumerate((16, 64, 256, 1024)):
        cfg = _cfg(nn)
        xs = random_disc(cfg.samples_per_psd, rng, 0.95)
        xr, xi = quantize(xs.real, cfg.w), quantize(xs.imag, cfg.w)
        p = fixed_to_float(bartlett_psd_fixed(xr, xi, cfg), cfg)[0]
        ax.loglog([nn], [p.std() / p.mean()], "D", color=SERIES[j + 1], ms=8, mec="white", mew=0.8,
                  label=f"R4MDC model, K = N = {nn}")
    ax.set_xlabel("number of averaged segments K")
    ax.set_ylabel(r"std$\{\hat P_B\}$ / mean$\{\hat P_B\}$")
    ax.set_title("(a) variance reduction of the Bartlett average (white noise)", loc="left")
    ax.legend(loc="lower left")
    ax.grid(True, which="both", color="#efefef")

    ax = axs[1]
    f1, f2 = 0.200, 0.200 + 1.6 / 64
    for j, nn in enumerate((16, 64, 256)):
        cfg = _cfg(nn)
        t = np.arange(cfg.samples_per_psd)
        rng = np.random.default_rng(9 + j)
        x = 0.42 * np.cos(2 * np.pi * f1 * t) + 0.42 * np.cos(2 * np.pi * f2 * t + 1.0) + 0.02 * rng.normal(size=t.size)
        p = _hw_psd(x, cfg)[0]
        p = p / p.max()
        f = np.arange(nn // 2 + 1) / nn
        ax.plot(f, _db(p[: nn // 2 + 1]), "-", color=SERIES[j + 1], lw=1.6,
                marker="o" if nn <= 64 else None, ms=3.5, label=f"N = K = {nn}  (Δf = 1/N = {1 / nn:.4f})")
    for ff in (f1, f2):
        ax.axvline(ff, color=INK2, lw=0.8, ls=(0, (2, 2)))
    ax.set_xlim(0.12, 0.31)
    ax.set_ylim(-48, 4)
    ax.set_xlabel("normalised frequency (cycles / sample)")
    ax.set_ylabel("PSD (dB re. peak)")
    ax.set_title(f"(b) resolution: two tones {f2 - f1:.4f} apart, R4MDC model W = 16", loc="left")
    ax.legend(loc="lower left")
    fig.tight_layout(w_pad=2.5)
    return save(fig, out, "fig09_variance_resolution", formats=("png",))


# =========================================================================
# Fig. 10 -- safe scaling: signal and noise through the stages
# =========================================================================
def fig_scaling(out):
    fig, axs = plt.subplots(1, 3, figsize=(16.5, 4.8), gridspec_kw=dict(width_ratios=[1.1, 1, 1]))
    n, w = 256, 16
    cfg = _cfg(n, w)
    rng = np.random.default_rng(21)
    frames = 256
    xs = random_disc(frames * n, rng, 0.99)
    xr, xi = quantize(xs.real, w), quantize(xs.imag, w)
    trace = []
    r4_fft_safe(xr.reshape(frames, n), xi.reshape(frames, n), cfg, trace=trace)
    fs = 2.0 ** (w - 1)
    levels_rms = [20 * np.log10(np.sqrt(np.mean(xr.astype(float) ** 2 + xi.astype(float) ** 2) / 2) / fs)]
    levels_pk = [20 * np.log10(max(np.abs(xr).max(), np.abs(xi).max()) / fs)]
    for (s, tr, ti) in trace:
        levels_rms.append(20 * np.log10(np.sqrt(np.mean(tr.astype(float) ** 2 + ti.astype(float) ** 2) / 2) / fs))
        levels_pk.append(20 * np.log10(max(np.abs(tr).max(), np.abs(ti).max()) / fs))
    stages = np.arange(len(levels_rms))
    ax = axs[0]
    ax.plot(stages, levels_pk, "o-", color=PAL["orange"], ms=6, mec="white", mew=0.8, label="peak |component|")
    ax.plot(stages, levels_rms, "o-", color=PAL["blue"], ms=6, mec="white", mew=0.8, label="RMS component")
    unscaled = [levels_rms[0] + 20 * np.log10(2.0) * s for s in stages]
    ax.plot(stages, unscaled, "--", color=INK2, lw=1.2, label="RMS without scaling (+6 dB / stage)")
    lsb = 20 * np.log10(1 / np.sqrt(12) / fs)
    ax.axhline(lsb, color=PAL["red"], lw=1.2, label="quantisation step, 1 LSB / √12")
    ax.axhline(0, color=INK, lw=1.0)
    ax.text(3.9, 1.2, "full scale (0 dBFS)", ha="right", fontsize=8, color=INK2)
    ax.set_xticks(stages)
    ax.set_xticklabels(["input"] + [f"stage {s}" for s in range(len(trace))])
    ax.annotate("", xy=(4, lsb + 1), xytext=(4, levels_rms[-1] - 1),
                arrowprops=dict(arrowstyle="<->", color=INK2, lw=1.0))
    ax.text(3.92, (lsb + levels_rms[-1]) / 2, "SNR margin\nshrinks 6 dB\nper stage", ha="right",
            va="center", fontsize=8, color=INK2)
    ax.set_ylabel("level (dBFS)")
    ax.set_ylim(-110, 32)
    ax.set_xlabel("signal after")
    ax.set_title(f"(a) word growth through the stages, N = {n}, W = {w}", loc="left")
    ax.legend(loc="center left", fontsize=8)

    # (b) relative error of the PSD bins
    ax = axs[1]
    n = 64
    for i, w in enumerate((16, 12, 10)):
        cfg = _cfg(n, w, max(w, 12))
        errs = []
        for rep in range(20):
            xs = random_disc(cfg.samples_per_psd, rng, 0.95)
            xr, xi = quantize(xs.real, w), quantize(xs.imag, w)
            hw = fixed_to_float(bartlett_psd_fixed(xr, xi, cfg, natural_order=True), cfg)[0]
            fl = bartlett_psd_float((xr + 1j * xi) / 2 ** (w - 1), n)[0]
            errs.append((hw - fl) / fl)
        e = np.abs(np.concatenate(errs)) * 100
        bins = np.logspace(-6, 2, 70)
        ax.hist(e, bins=bins, histtype="stepfilled", alpha=0.35, color=SERIES[i], edgecolor=SERIES[i], lw=1.2,
                label=f"W = {w}: median {np.median(e):.2g} %, max {e.max():.2g} %")
    ax.set_xscale("log")
    ax.set_xlabel("|relative error| of a PSD bin (%)")
    ax.set_ylabel("bins (20 estimates × 64)")
    ax.set_title("(b) PSD error vs double (same samples), N = 64", loc="left")
    ax.legend(loc="upper left", fontsize=8)

    # (c) the cost of safe scaling: SQNR vs N at W = 16
    ax = axs[2]
    ns = [16, 64, 256, 1024]
    for i, w in enumerate((16, 12)):
        s_fft = []
        for nn in ns:
            cfg = _cfg(nn, w, max(w, 12))
            frames = max(8, 8192 // nn)
            xs = random_disc(frames * nn, rng, 0.95)
            xr, xi = quantize(xs.real, w), quantize(xs.imag, w)
            yr, yi = r4_fft_safe(xr.reshape(frames, nn), xi.reshape(frames, nn), cfg)
            y = position_to_natural(yr + 1j * yi, cfg) / 2 ** (w - 1)
            ref = np.fft.fft((xr + 1j * xi).reshape(frames, nn) / 2 ** (w - 1), axis=-1) / nn
            s_fft.append(sqnr_db(np.r_[ref.real.ravel(), ref.imag.ravel()], np.r_[y.real.ravel(), y.imag.ravel()]))
        ax.plot(range(len(ns)), s_fft, "o-", color=SERIES[i], ms=6, mec="white", mew=0.8, label=f"W = {w}")
    ax.set_xticks(range(len(ns)))
    ax.set_xticklabels([f"N = {nn}\n(S = {int(np.log(nn) / np.log(4))})" for nn in ns])
    ax.set_ylabel("FFT output SQNR (dB)")
    ax.set_title("(c) price of overflow-free scaling: ≈ 6 dB per stage", loc="left")
    ax.legend(loc="upper right")
    fig.tight_layout(w_pad=2.2)
    return save(fig, out, "fig10_safe_scaling", formats=("png",))


# =========================================================================
# Fig. 11 -- architecture cost and rates (closed-form, this implementation)
# =========================================================================
def fig_cost(out):
    fig, axs = plt.subplots(1, 3, figsize=(16.5, 4.6))
    for ax in axs:
        ax.grid(axis="x", visible=False)
    ns = np.array([16, 64, 256, 1024])
    s = np.log(ns) / np.log(4)
    w = 16
    x = np.arange(len(ns))
    labels = [f"{n}" for n in ns]
    # (a) arithmetic
    ax = axs[0]
    bw = 0.26
    cm = 3 * (s - 1)
    rm = 4 * cm + 8
    ra = 16 * s + 12 * (s - 1) + 8
    ax.bar(x - bw, cm, bw * 0.92, color=PAL["violet"], label="complex twiddle multipliers  3(S−1)")
    ax.bar(x, rm, bw * 0.92, color=PAL["blue"], label="real multipliers  12(S−1) + 8  (|·|²: 8)")
    ax.bar(x + bw, ra, bw * 0.92, color=PAL["aqua"], label="real adders  16S + 12(S−1) + 8")
    for xi, v1, v2 in zip(x, rm, ra):
        ax.text(xi, v1 + 1.5, f"{int(v1)}", ha="center", fontsize=8, color=INK)
        ax.text(xi + bw, v2 + 1.5, f"{int(v2)}", ha="center", fontsize=8, color=INK)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_xlabel("FFT length N  (S = log₄N stages)")
    ax.set_title("(a) arithmetic units of this implementation", loc="left")
    ax.legend(loc="upper left", fontsize=7.8)
    ax.set_ylim(0, 165)
    # (b) storage in kbit
    ax = axs[1]
    d_tap = (7 * ns / 4 - 4) * 2 * w / 1024
    d_cls = (5 * ns / 2 - 4) * 2 * w / 1024
    acc = ns * (2 * w + 2 * s) / 1024
    ax.bar(x - bw / 2, d_tap, bw * 0.92, color=PAL["aqua"], label="FFT delay lines, this design (7N/4 − 4 words)")
    ax.bar(x - bw / 2, acc, bw * 0.92, bottom=d_tap, color=PAL["orange"], label="accumulator banks N·(2W + log₂N)")
    ax.bar(x + bw / 2, d_cls, bw * 0.92, color="#c9c9c9", label="FFT delay lines, classic input commutator (5N/2 − 4)")
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_xlabel("FFT length N")
    ax.set_ylabel("kbit (W = 16)")
    ax.set_title("(b) storage", loc="left")
    ax.legend(loc="upper left", fontsize=7.8)
    ax.set_ylim(0.3, 300)
    # (c) rates at the paper's clock
    ax = axs[2]
    upd = FS_CLOCK / ns ** 2
    lat = (ns + 4 * s - 3) / FS_CLOCK * 1e6
    ax.bar(x, upd / 1e3, 0.5, color=PAL["blue"])
    for xi, v, l in zip(x, upd / 1e3, lat):
        ax.text(xi, v * 1.15, f"{v:,.2f} k/s\nFFT latency {l:.2f} µs", ha="center", fontsize=7.8, color=INK)
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_xlabel("FFT length N")
    ax.set_ylabel("PSD estimates per second (×1000)")
    ax.set_ylim(0.05, 5000)
    ax.set_title("(c) estimate rate, 1 sample / clock at f_clk = 125 MHz", loc="left")
    fig.tight_layout(w_pad=2.2)
    return save(fig, out, "fig11_cost_and_rates", formats=("png",))


ALL = [fig_psd_demo, fig_word_length, fig_variance_resolution, fig_scaling, fig_cost]
