"""Golden FFT: accuracy, overflow freedom, ordering, twiddle ROM."""

import itertools

import numpy as np
import pytest

from bartlett_r4mdc import (R4MDCConfig, digit_reverse4, hw_bin_order, position_to_natural,
                            r4_fft_safe, sqnr_db, twiddle_table)
from bartlett_r4mdc.fft_r4mdc import cmul_twiddle, r4_butterfly_safe
from bartlett_r4mdc.fixed import quantize
from bartlett_r4mdc.signals import random_disc


def _rand_frames(cfg, frames, seed=0, radius=0.99):
    rng = np.random.default_rng(seed)
    x = random_disc(frames * cfg.n, rng, radius)
    xr, xi = quantize(x.real, cfg.w), quantize(x.imag, cfg.w)
    return xr.reshape(frames, cfg.n), xi.reshape(frames, cfg.n)


@pytest.mark.parametrize("log4n,min_sqnr", [(2, 66.0), (3, 60.0), (4, 54.0), (5, 48.0)])
def test_fft_matches_dft_over_n(log4n, min_sqnr):
    cfg = R4MDCConfig(log4n=log4n, w=16, t=16)
    xr, xi = _rand_frames(cfg, 16, seed=log4n)
    yr, yi = r4_fft_safe(xr, xi, cfg)
    y = position_to_natural(yr + 1j * yi, cfg) / 2 ** (cfg.w - 1)
    ref = np.fft.fft((xr + 1j * xi) / 2 ** (cfg.w - 1), axis=-1) / cfg.n
    s = sqnr_db(np.r_[ref.real.ravel(), ref.imag.ravel()], np.r_[y.real.ravel(), y.imag.ravel()])
    assert s > min_sqnr


def test_butterfly_never_overflows():
    """Exhaustive over the four extreme values of every component."""
    w = 8
    lo, hi = -(1 << (w - 1)), (1 << (w - 1)) - 1
    vals = np.array([lo, lo + 1, -1, 0, 1, hi - 1, hi], dtype=np.int64)
    worst_lo, worst_hi = 0, 0
    for combo in itertools.product(vals, repeat=4):
        a = (np.int64(combo[0]), np.int64(combo[1]))
        b = (np.int64(combo[2]), np.int64(combo[3]))
        for c, d in ((a, b), (b, a)):
            outs = r4_butterfly_safe(a, b, c, d)
            comps = [v for o in outs for v in o]
            worst_lo = min(worst_lo, min(comps))
            worst_hi = max(worst_hi, max(comps))
    rng = np.random.default_rng(1)
    big = rng.integers(lo, hi + 1, size=(8, 200000))
    outs = r4_butterfly_safe((big[0], big[1]), (big[2], big[3]), (big[4], big[5]), (big[6], big[7]))
    comps = np.concatenate([np.r_[o[0], o[1]] for o in outs])
    # bound of the docstring: [-2^(W-1), 2^(W-1) - 2], and both ends are reached
    assert min(worst_lo, comps.min()) == lo
    assert max(worst_hi, comps.max()) == hi - 1


def test_cmul_saturates_outside_unit_circle():
    w, t = 12, 12
    wr, wi = twiddle_table(64, t)
    e = 8                                    # 45 degrees
    hi = (1 << (w - 1)) - 1
    yr, yi = cmul_twiddle((np.int64(hi), np.int64(hi)), wr[e], wi[e], False, w, t)
    assert yr == hi                          # sqrt(2) * full scale saturates
    yr, yi = cmul_twiddle((np.int64(100), np.int64(-7)), wr[e], wi[e], True, w, t)
    assert (yr, yi) == (100, -7)             # bypass is exact


def test_orders_are_permutations():
    for log4n in (2, 3, 4, 5):
        cfg = R4MDCConfig(log4n=log4n)
        p = digit_reverse4(np.arange(cfg.n), log4n)
        assert np.array_equal(np.sort(p), np.arange(cfg.n))
        assert np.array_equal(digit_reverse4(p, log4n), np.arange(cfg.n))
        bins = hw_bin_order(cfg)
        assert np.array_equal(np.sort(bins.ravel()), np.arange(cfg.n))
        q = cfg.n // 4
        assert np.array_equal(bins[:, 1] - bins[:, 0], np.full(q, q))   # lane q -> + q N/4


@pytest.mark.parametrize("t", [8, 12, 16, 18])
def test_twiddle_rom(t):
    wr, wi = twiddle_table(256, t)
    e = np.arange(256)
    scale = 2 ** (t - 1)
    xr_ = np.cos(2 * np.pi * e / 256) * scale
    xi_ = -np.sin(2 * np.pi * e / 256) * scale
    err_r, err_i = np.abs(wr - xr_), np.abs(wi - xi_)
    # Q1.(T-1) cannot hold +1: entries that round to +2^(T-1) clip by < 1 LSB
    clip_r = np.floor(xr_ + 0.5) >= scale
    clip_i = np.floor(xi_ + 0.5) >= scale
    assert wr[0] == scale - 1 and wi[192] == scale - 1   # W^0 (bypassed) and W^(3N/4) (unused)
    assert np.all(err_r[~clip_r] <= 0.5 + 1e-9) and np.all(err_r[clip_r] < 1.0 + 1e-9)
    assert np.all(err_i[~clip_i] <= 0.5 + 1e-9) and np.all(err_i[clip_i] < 1.0 + 1e-9)
    used = set()
    for s in range(3):                       # every address any multiplier can issue (N = 256)
        d = 256 >> (2 * s + 2)
        for m in (1, 2, 3):
            used |= {int(n * m) << (2 * s) for n in range(1, d)}
    assert 0 not in used and 192 not in used


def test_input_range_is_checked():
    cfg = R4MDCConfig(log4n=2, w=8)
    with pytest.raises(ValueError):
        r4_fft_safe(np.full((1, 16), 128), np.zeros((1, 16), dtype=np.int64), cfg)
