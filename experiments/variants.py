"""Variants of the safe-scaled radix-4 FFT for the ablation study (E6).

fft_variant() is the golden model with four design decisions made selectable:

scaler   "floor_in"   divide each butterfly input by 4, truncate      (the design)
         "carry_in"   as floor_in, plus a carry-in of 1 on the last adder of output X0
         "round_in"   divide each input by 4, round half up, saturate the outputs
         "floor_out"  add with two more bits, divide the outputs by 4, truncate
         "round_out"  same, round half up, saturate
         "none"       no scaling, W-bit adders wrap around
product  "round" (the design) or "trunc"
bypass   True (the design): n = 0 skips the multiplier;  False: multiply by the
         stored W^0 = 1 - 2^-(T-1)

The default arguments reproduce bartlett_r4mdc.r4_fft_safe bit for bit
(checked at the start of E6).
"""

from __future__ import annotations

import numpy as np

from bartlett_r4mdc.config import R4MDCConfig
from bartlett_r4mdc.fixed import round_shift, saturate, wrap
from bartlett_r4mdc.twiddle import twiddle_table

SCALERS = ("floor_in", "round_in", "floor_out", "round_out", "carry_in")


def butterfly(v: list[tuple[np.ndarray, np.ndarray]], w: int, scaler: str) -> list[tuple[np.ndarray, np.ndarray]]:
    if scaler in ("floor_in", "carry_in"):
        v = [(re >> 2, im >> 2) for re, im in v]
    elif scaler == "round_in":
        v = [((re + 2) >> 2, (im + 2) >> 2) for re, im in v]
    (ar, ai), (br, bi), (cr, ci), (dr, di) = v
    y = [(ar + br + cr + dr, ai + bi + ci + di), (ar + bi - cr - di, ai - br - ci + dr),
         (ar - br + cr - dr, ai - bi + ci - di), (ar - bi - cr + di, ai + br - ci - dr)]
    if scaler == "carry_in":                     # X0 <= 4 (2^(W-3) - 1) + 1 = 2^(W-1) - 3: still no overflow
        y[0] = (y[0][0] + 1, y[0][1] + 1)
    if scaler == "floor_out":
        y = [(re >> 2, im >> 2) for re, im in y]
    elif scaler == "round_out":
        y = [((re + 2) >> 2, (im + 2) >> 2) for re, im in y]
    if scaler in ("round_in", "round_out"):
        y = [(saturate(re, w), saturate(im, w)) for re, im in y]
    if scaler == "none":
        y = [(wrap(re, w), wrap(im, w)) for re, im in y]
    return y


def fft_variant(xr, xi, cfg: R4MDCConfig, scaler: str = "floor_in", product: str = "round",
                bypass: bool = True) -> tuple[np.ndarray, np.ndarray]:
    """Position-order FFT output (integers), frames in rows."""
    n, s_tot, w, t = cfg.n, cfg.stages, cfg.w, cfg.t
    twr, twi = twiddle_table(n, t)
    dr, di = np.atleast_2d(np.asarray(xr, np.int64)).copy(), np.atleast_2d(np.asarray(xi, np.int64)).copy()
    f = dr.shape[0]
    for s in range(s_tot):
        d, blocks = n >> (2 * s + 2), 1 << (2 * s)
        vr, vi = dr.reshape(f, blocks, 4, d), di.reshape(f, blocks, 4, d)
        out = butterfly([(vr[:, :, m], vi[:, :, m]) for m in range(4)], w, scaler)
        nr, ni = np.empty_like(vr), np.empty_like(vi)
        idx = np.arange(d)
        for m, (yr, yi) in enumerate(out):
            if m and s < s_tot - 1:
                e = (idx * m) << (2 * s)
                sr, si = yr * twr[e] - yi * twi[e], yr * twi[e] + yi * twr[e]
                if product == "round":
                    qr, qi = round_shift(sr, t - 1), round_shift(si, t - 1)
                else:
                    qr, qi = sr >> (t - 1), si >> (t - 1)
                qr, qi = saturate(qr, w), saturate(qi, w)
                if bypass:
                    qr, qi = np.where(idx == 0, yr, qr), np.where(idx == 0, yi, qi)
                yr, yi = qr, qi
            nr[:, :, m], ni[:, :, m] = yr, yi
        dr, di = nr.reshape(f, n), ni.reshape(f, n)
    return dr, di
