"""Closed-form model of the arithmetic noise of the safe-scaled R4MDC FFT.

Units: 1 LSB = 2**-(W-1).  Let e[k] = Y_hw[k] - X[k]/N be the error of an FFT
output bin.  For an input that exercises the low-order bits ("busy": a few LSB
or more), e[k] has a deterministic and a random part.

Deterministic part.  floor(a/4) of the safe scaler has errors 0, -1/4, -1/2,
-3/4 LSB with mean -3/8.  In output X0 of a butterfly the four means add to
-3/2 LSB; in X1, X2, X3 they cancel.  An offset that reaches the next stage is
constant over the sub-transform, so it survives only through X0 again.  Bin k
leaves stage s through output m = (digit s of k in base 4), and stage 0
produces the lowest digit; the offset of bin k is therefore

    o[k] = -3/2 * z(k)   LSB   in the real AND in the imaginary part,

with z(k) the number of leading zero digits of k written with S base-4 digits.
z = 0 for k >= N/4, z = 1 for N/16 <= k < N/4, ..., z(0) = S.

Random part.  The scaler error has variance 5/64 LSB^2 and four of them meet in
every output: 5/16 per stage.  The twiddle product adds 1/12 on three of four
lanes, except for n = 0 (bypass).  Every later stage divides noise power by
four, hence

    c_rand = 5/16 * sum_{j=0}^{S-1} 4^-j
             + sum_{s=0}^{S-2} (1/16) (1 - 1/D_s) 4^-(S-1-s)      (LSB^2 per component).

Bias of the PSD.  E|Y|^2 grows by 2 (c_rand + o[k]^2) LSB^2, and the accumulator
adds K = N frames:

    floor[k] = N * 2 (c_rand + o[k]^2) * 2**-(2W-2)      in |x|^2 units.

experiments/e01_noise_floor.py checks each formula against the bit-accurate model.
"""

from __future__ import annotations

import numpy as np

from .config import R4MDCConfig


def leading_zero_digits(k: np.ndarray, stages: int) -> np.ndarray:
    """z(k): leading zero base-4 digits of k written with `stages` digits."""
    k = np.asarray(k, dtype=np.int64)
    z = np.zeros_like(k)
    for j in range(1, stages + 1):
        z += k < 4 ** (stages - j)
    return z


def offset_lsb(cfg: R4MDCConfig) -> np.ndarray:
    """Deterministic offset o[k] (LSB, per component), natural bin order."""
    return -1.5 * leading_zero_digits(np.arange(cfg.n), cfg.stages)


def random_variance_lsb2(cfg: R4MDCConfig) -> float:
    """Variance of the random output error per component (LSB^2)."""
    s_tot = cfg.stages
    scaler = 5.0 / 16.0 * sum(4.0 ** -j for j in range(s_tot))
    mult = sum((1.0 / 16.0) * (1.0 - 1.0 / cfg.stage_delay(s)) * 4.0 ** -(s_tot - 1 - s) for s in range(s_tot - 1))
    return scaler + mult


def psd_floor(cfg: R4MDCConfig) -> np.ndarray:
    """Expected PSD bias per bin (|x|^2 units, natural order) for a busy input."""
    return cfg.n * 2.0 * (random_variance_lsb2(cfg) + offset_lsb(cfg) ** 2) / float(1 << cfg.psd_frac_bits)


def required_output_level_lsb(bias: float, z: int, cfg: R4MDCConfig) -> float:
    """RMS level of |Y| (LSB) at which the PSD of a bin with z leading zeros is off by `bias`."""
    return float(np.sqrt(2.0 * (random_variance_lsb2(cfg) + (1.5 * z) ** 2) / bias))
