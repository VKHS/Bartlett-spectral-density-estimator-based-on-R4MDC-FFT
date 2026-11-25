"""Golden test-vector generation for the RTL, HLS and MATLAB test benches.

Directory layout written by :func:`write_vector_set` (one per configuration)::

    in.mem        {re[W-1:0], im[W-1:0]} per sample            ($readmemh)
    exp_fft.mem   one FFT beat per line, lane q at [q*2W +: 2W]  ($readmemh)
    exp_psd.mem   one PSD beat per line, lane q at [q*AW +: AW]  ($readmemh)
    exp_bin.mem   bin index of every lane of the N/4 beats       ($readmemh)
    in.txt        "re im" per sample (signed decimal)
    exp_fft.txt   "frame tau lane re im"
    exp_psd.txt   "estimate tau lane bin psd"
    meta.json     parameters, sizes, latencies, provenance
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from .bartlett import bartlett_psd_fixed
from .config import R4MDCConfig
from .fft_r4mdc import hw_bin_order, r4_fft_safe
from .fixed import quantize, to_unsigned
from .signals import random_disc


def make_stimulus(cfg: R4MDCConfig, n_est: int = 2, seed: int = 2019,
                  kind: str = "mixed") -> tuple[np.ndarray, np.ndarray]:
    """W-bit complex stimulus of n_est * N * N samples.

    kind="mixed": estimate 0 is a random complex signal inside the unit disc
    (|x| <= 0.99, the safe-scaling operating range); estimate 1 alternates
    blocks of full-scale corner values (|x| up to sqrt(2)) that drive the
    twiddle multipliers into saturation, so every implementation must agree on
    the saturation logic as well.
    """
    rng = np.random.default_rng(seed)
    total = n_est * cfg.samples_per_psd
    x = random_disc(total, rng)
    xr, xi = quantize(x.real, cfg.w), quantize(x.imag, cfg.w)
    if kind == "mixed" and n_est >= 2:
        lo, hi = -(1 << (cfg.w - 1)), (1 << (cfg.w - 1)) - 1
        seg = slice(cfg.samples_per_psd, 2 * cfg.samples_per_psd)
        m = cfg.samples_per_psd
        corners = rng.integers(0, 4, size=m)
        cr = np.where(corners & 1, hi, lo)
        ci = np.where(corners & 2, hi, lo)
        sel = rng.uniform(size=m) < 0.5            # half of the samples at the corners
        xr[seg] = np.where(sel, cr, xr[seg])
        xi[seg] = np.where(sel, ci, xi[seg])
    return xr.astype(np.int64), xi.astype(np.int64)


def _hex_words(values: list[int], bits: int) -> list[str]:
    digits = (bits + 3) // 4
    return [f"{v:0{digits}x}" for v in values]


def write_vector_set(out_dir: str | Path, cfg: R4MDCConfig, n_est: int = 2,
                     seed: int = 2019, kind: str = "mixed") -> dict:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    xr, xi = make_stimulus(cfg, n_est=n_est, seed=seed, kind=kind)
    n, q, w, aw = cfg.n, cfg.n // 4, cfg.w, cfg.acc_bits

    # ---- inputs
    ur, ui = to_unsigned(xr, w), to_unsigned(xi, w)
    words = [(int(a) << w) | int(b) for a, b in zip(ur, ui)]
    (out / "in.mem").write_text("\n".join(_hex_words(words, 2 * w)) + "\n")
    (out / "in.txt").write_text("\n".join(f"{int(a)} {int(b)}" for a, b in zip(xr, xi)) + "\n")

    # ---- FFT outputs in hardware beat order (position order)
    frames_r = xr.reshape(-1, n)
    frames_i = xi.reshape(-1, n)
    yr, yi = r4_fft_safe(frames_r, frames_i, cfg)
    fft_words, fft_txt = [], []
    for f in range(yr.shape[0]):
        for tau in range(q):
            word = 0
            for lane in range(4):
                p = 4 * tau + lane
                lr, li = int(yr[f, p]), int(yi[f, p])
                word |= ((int(to_unsigned(lr, w)) << w) | int(to_unsigned(li, w))) << (lane * 2 * w)
                fft_txt.append(f"{f} {tau} {lane} {lr} {li}")
            fft_words.append(word)
    (out / "exp_fft.mem").write_text("\n".join(_hex_words(fft_words, 8 * w)) + "\n")
    (out / "exp_fft.txt").write_text("\n".join(fft_txt) + "\n")

    # ---- PSD beats
    acc = bartlett_psd_fixed(xr, xi, cfg)            # (n_est, N), position order
    bins = hw_bin_order(cfg)                         # (N/4, 4)
    psd_words, psd_txt = [], []
    for e in range(acc.shape[0]):
        for tau in range(q):
            word = 0
            for lane in range(4):
                v = int(acc[e, 4 * tau + lane])
                word |= v << (lane * aw)
                psd_txt.append(f"{e} {tau} {lane} {int(bins[tau, lane])} {v}")
            psd_words.append(word)
    (out / "exp_psd.mem").write_text("\n".join(_hex_words(psd_words, 4 * aw)) + "\n")
    (out / "exp_psd.txt").write_text("\n".join(psd_txt) + "\n")
    bin_words = []
    for tau in range(q):
        word = 0
        for lane in range(4):
            word |= int(bins[tau, lane]) << (lane * cfg.log2n)
        bin_words.append(word)
    (out / "exp_bin.mem").write_text("\n".join(_hex_words(bin_words, 4 * cfg.log2n)) + "\n")

    meta = {
        "N": n, "LOG4N": cfg.log4n, "W": w, "T": cfg.t, "K": cfg.k,
        "acc_bits": aw, "psd_frac_bits": cfg.psd_frac_bits,
        "n_estimates": int(acc.shape[0]), "n_samples": int(xr.size),
        "n_fft_frames": int(yr.shape[0]), "n_fft_beats": len(fft_words),
        "n_psd_beats": len(psd_words), "rtl_fft_latency": cfg.rtl_latency,
        "seed": seed, "stimulus": kind,
        "samples_outside_unit_disc": int(np.sum(xr * xr + xi * xi > (1 << (2 * w - 2)))),
    }
    (out / "meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    return meta
