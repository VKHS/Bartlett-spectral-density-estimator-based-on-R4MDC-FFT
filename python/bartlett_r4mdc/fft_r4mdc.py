"""Bit-accurate radix-4 DIF FFT with safe scaling -- the golden model.

This is the arithmetic of the R4MDC engine, vectorised over frames.  It is the
reference that the Verilog RTL, the Vitis HLS kernel and the MATLAB model are
checked against, bit for bit.

Arithmetic of one stage (S = log4 N stages, stage s works on sub-transforms of
size N_s = N / 4**s with butterfly span D_s = N_s / 4):

1. safe scaler     a' = a >> 2 (arithmetic, i.e. floor(a / 4)) on all four inputs
2. radix-4 BF      X0 = a'+b'+c'+d'        X1 = (a'-c') - j(b'-d')
                   X2 = (a'+c')-(b'+d')    X3 = (a'-c') + j(b'-d')
3. twiddles        lane m = 1, 2, 3 (stages 0 .. S-2):  X_m * W_N^(n m 4^s),
                   product rounded half up to W bits and saturated;
                   bypassed when n = 0 (W^0 = 1).

The butterfly can never overflow: after the safe scaler every component lies
in [-2^(W-3), 2^(W-3) - 1] and each output component is a signed sum of four
such terms with at most two negations, so it stays inside
[-2^(W-1), 2^(W-1) - 2].  Only the twiddle product can leave the range: a
rotation grows one component by up to sqrt(2) when |x| > 1 (and quantised
twiddles may exceed unit magnitude by a fraction of an LSB); the saturation
handles both.

Output order.  The in-place DIF leaves X[k] at position i = digitrev4(k).  The
R4MDC emits position i = 4 * tau + q on lane q during output beat tau, so the
position order *is* the hardware beat order:
    beat tau, lane q  ->  bin k = q * N/4 + digitrev4_{S-1}(tau).
"""

from __future__ import annotations

import numpy as np

from .config import R4MDCConfig
from .fixed import round_shift, saturate
from .twiddle import twiddle_table


# --------------------------------------------------------------------------
# index helpers
# --------------------------------------------------------------------------
def digit_reverse4(i: np.ndarray | int, ndigits: int) -> np.ndarray:
    """Reverse the base-4 digits of i (ndigits digits)."""
    i = np.asarray(i, dtype=np.int64)
    out = np.zeros_like(i)
    v = i.copy()
    for _ in range(ndigits):
        out = (out << 2) | (v & 3)
        v >>= 2
    return out


def hw_bin_order(cfg: R4MDCConfig) -> np.ndarray:
    """Bin index k carried by every (beat, lane) of the hardware output.

    Returns an int array of shape (N/4, 4): [tau, q] -> k.
    """
    pos = np.arange(cfg.n, dtype=np.int64)
    return digit_reverse4(pos, cfg.stages).reshape(cfg.n // 4, 4)


def position_to_natural(data: np.ndarray, cfg: R4MDCConfig) -> np.ndarray:
    """Reorder the last axis from position (hardware) order to natural k order."""
    perm = digit_reverse4(np.arange(cfg.n), cfg.stages)  # involution
    return data[..., perm]


# --------------------------------------------------------------------------
# arithmetic units
# --------------------------------------------------------------------------
def r4_butterfly_safe(a, b, c, d):
    """Safe-scaled radix-4 DIF butterfly on (re, im) tuples of int64 arrays.

    Returns the four outputs (X0, X1, X2, X3) as (re, im) tuples.
    """
    ar, ai = a[0] >> 2, a[1] >> 2
    br, bi = b[0] >> 2, b[1] >> 2
    cr, ci = c[0] >> 2, c[1] >> 2
    dr, di = d[0] >> 2, d[1] >> 2
    t0r, t0i = ar + cr, ai + ci          # a + c
    t1r, t1i = ar - cr, ai - ci          # a - c
    t2r, t2i = br + dr, bi + di          # b + d
    t3r, t3i = br - dr, bi - di          # b - d
    x0 = (t0r + t2r, t0i + t2i)          # a + b + c + d
    x2 = (t0r - t2r, t0i - t2i)          # a - b + c - d
    x1 = (t1r + t3i, t1i - t3r)          # (a - c) - j (b - d)
    x3 = (t1r - t3i, t1i + t3r)          # (a - c) + j (b - d)
    return x0, x1, x2, x3


def cmul_twiddle(x, wr, wi, bypass, w: int, t: int):
    """(xr + j xi)(wr + j wi): exact products, round half up, saturate to w bits.

    Verilog: p = x * w (W+T bits) -> s = p_rr - p_ii (W+T+1 bits)
             -> (s + 2^(T-2)) >>> (T-1) -> saturate(W).
    """
    xr, xi = x
    sr = xr * wr - xi * wi
    si = xr * wi + xi * wr
    yr = saturate(round_shift(sr, t - 1), w)
    yi = saturate(round_shift(si, t - 1), w)
    return np.where(bypass, xr, yr), np.where(bypass, xi, yi)


# --------------------------------------------------------------------------
# the FFT
# --------------------------------------------------------------------------
def r4_fft_safe(xr: np.ndarray, xi: np.ndarray, cfg: R4MDCConfig,
                trace: list | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Bit-accurate safe-scaled radix-4 DIF FFT.

    Parameters
    ----------
    xr, xi : int arrays of shape (F, N) -- F frames of W-bit samples.
    cfg    : design parameters.
    trace  : optional list; receives (stage, re, im) after every stage, in
             position order, for word-growth / headroom analysis.

    Returns
    -------
    (yr, yi) : int64 arrays (F, N) in *position* (= hardware) order.
               Y = X / N up to quantisation (X = unscaled DFT).
    """
    n, s_tot = cfg.n, cfg.stages
    xr = np.atleast_2d(np.asarray(xr, dtype=np.int64))
    xi = np.atleast_2d(np.asarray(xi, dtype=np.int64))
    if xr.shape[-1] != n or xi.shape != xr.shape:
        raise ValueError(f"expected frames of length {n}")
    lo, hi = -(1 << (cfg.w - 1)), (1 << (cfg.w - 1)) - 1
    if xr.min(initial=0) < lo or xr.max(initial=0) > hi or xi.min(initial=0) < lo or xi.max(initial=0) > hi:
        raise ValueError(f"input exceeds the {cfg.w}-bit two's-complement range")

    twr, twi = twiddle_table(n, cfg.t)
    f = xr.shape[0]
    dr, di = xr.copy(), xi.copy()
    for s in range(s_tot):
        ns = n >> (2 * s)              # sub-transform size N_s
        d = ns >> 2                    # butterfly span D_s
        blocks = 1 << (2 * s)          # number of sub-transforms 4^s
        vr = dr.reshape(f, blocks, 4, d)
        vi = di.reshape(f, blocks, 4, d)
        outs = r4_butterfly_safe((vr[:, :, 0], vi[:, :, 0]), (vr[:, :, 1], vi[:, :, 1]),
                                 (vr[:, :, 2], vi[:, :, 2]), (vr[:, :, 3], vi[:, :, 3]))
        nr = np.empty_like(vr)
        ni = np.empty_like(vi)
        nidx = np.arange(d, dtype=np.int64)
        for m in range(4):
            yr, yi = outs[m]
            if m > 0 and s < s_tot - 1:
                e = (nidx * m) << (2 * s)                # e = n * m * 4^s  (< 3N/4)
                yr, yi = cmul_twiddle((yr, yi), twr[e], twi[e], nidx == 0, cfg.w, cfg.t)
            nr[:, :, m] = yr
            ni[:, :, m] = yi
        dr = nr.reshape(f, n)
        di = ni.reshape(f, n)
        if trace is not None:
            trace.append((s, dr.copy(), di.copy()))
    return dr, di


def fft_float_reference(x: np.ndarray) -> np.ndarray:
    """Unscaled DFT X[k] = sum_n x[n] exp(-j 2 pi n k / N) (numpy, natural order)."""
    return np.fft.fft(np.asarray(x), axis=-1)
