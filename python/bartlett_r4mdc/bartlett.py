"""Bartlett power-spectral-density estimation: hardware model and references.

Bartlett's method splits x[0 .. K*N-1] into K non-overlapping segments of
length N, takes the periodogram of each and averages them:

    P_B[k] = (1/K) * sum_i (1/N) |X_i[k]|^2 = 1/(K N) * sum_i |X_i[k]|^2 .

The safe-scaled radix-4 FFT returns Y_i[k] = X_i[k] / N, so the accumulator
holds A[k] = sum_i |Y_i[k]|^2 = 1/N^2 * sum_i |X_i[k]|^2.  With K = N the two
normalisations coincide and A[k] = P_B[k] exactly (up to quantisation): the
"modified safe scaling" of the paper delivers the Bartlett PSD with only two
added units, a |.|^2 unit and an accumulator, and no divider or rescaler.

Units.  Samples are Q1.(W-1) numbers in [-1, 1); P_B is in the same units as
|x|^2 (for white noise of variance sigma^2, E{P_B[k]} = sigma^2).  The integer
accumulator word has 2W - 2 fractional bits.
"""

from __future__ import annotations

import numpy as np

from .config import R4MDCConfig
from .fft_r4mdc import position_to_natural, r4_fft_safe


def split_frames(x: np.ndarray, n: int, k: int) -> tuple[np.ndarray, int]:
    """Reshape a 1-D signal into (n_est * k, n) frames; drop the tail."""
    x = np.asarray(x)
    n_est = x.shape[-1] // (k * n)
    if n_est == 0:
        raise ValueError(f"need at least K*N = {k * n} samples per estimate")
    return x[: n_est * k * n].reshape(n_est * k, n), n_est


def bartlett_psd_fixed(xr: np.ndarray, xi: np.ndarray, cfg: R4MDCConfig,
                       natural_order: bool = False) -> np.ndarray:
    """Integer Bartlett accumulator exactly as the hardware computes it.

    xr, xi : 1-D int arrays of W-bit samples (length >= N*N).
    Returns uint-valued int64 array (n_est, N); position (hardware) order by
    default, natural bin order if `natural_order`.
    """
    fr, n_est = split_frames(xr, cfg.n, cfg.k)
    fi, _ = split_frames(xi, cfg.n, cfg.k)
    yr, yi = r4_fft_safe(fr, fi, cfg)
    p = yr * yr + yi * yi                          # 2W-bit power words
    acc = p.reshape(n_est, cfg.k, cfg.n).sum(axis=1)
    if acc.max(initial=0) >= (1 << cfg.acc_bits):
        raise OverflowError("accumulator exceeded its word length")
    return position_to_natural(acc, cfg) if natural_order else acc


def fixed_to_float(acc: np.ndarray, cfg: R4MDCConfig) -> np.ndarray:
    """Accumulator integer -> PSD value (LSB weight 2**-(2W-2))."""
    return np.asarray(acc, dtype=np.float64) / float(1 << cfg.psd_frac_bits)


def bartlett_psd_float(x: np.ndarray, n: int, k: int | None = None) -> np.ndarray:
    """Floating-point Bartlett estimate, natural order, shape (n_est, n).

    x is complex or real, in the same units as the fixed-point input
    (i.e. integer samples divided by 2**(W-1)).
    """
    k = n if k is None else k
    frames, n_est = split_frames(np.asarray(x, dtype=np.complex128), n, k)
    pxx = np.abs(np.fft.fft(frames, axis=-1)) ** 2 / n          # periodograms
    return pxx.reshape(n_est, k, n).mean(axis=1)


def periodogram(x: np.ndarray, n: int) -> np.ndarray:
    """Single-segment periodogram (1/N)|X[k]|^2 of the first N samples."""
    seg = np.asarray(x[:n], dtype=np.complex128)
    return np.abs(np.fft.fft(seg)) ** 2 / n


def sqnr_db(reference: np.ndarray, estimate: np.ndarray) -> float:
    """Signal-to-quantisation-noise ratio of `estimate` w.r.t. `reference`."""
    reference = np.asarray(reference, dtype=np.float64)
    err = np.asarray(estimate, dtype=np.float64) - reference
    num = float(np.sum(reference ** 2))
    den = float(np.sum(err ** 2))
    return float("inf") if den == 0.0 else 10.0 * np.log10(num / den)
