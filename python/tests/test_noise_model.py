"""Closed-form noise model and the input-range facts used in the documentation."""

import numpy as np
import pytest

from bartlett_r4mdc import (R4MDCConfig, bartlett_psd_fixed, bartlett_psd_float, fixed_to_float,
                            position_to_natural, r4_fft_safe)
from bartlett_r4mdc.fixed import quantize
from bartlett_r4mdc.noise_model import (leading_zero_digits, offset_lsb, psd_floor, random_variance_lsb2,
                                        required_output_level_lsb)
from bartlett_r4mdc.signals import random_disc


def test_leading_zero_digits():
    # N = 64: three base-4 digits
    k = np.array([0, 1, 3, 4, 15, 16, 47, 63])
    assert leading_zero_digits(k, 3).tolist() == [3, 2, 2, 1, 1, 0, 0, 0]


@pytest.mark.parametrize("stages", [2, 3])
def test_offset_and_variance_match_the_bit_accurate_model(stages):
    cfg = R4MDCConfig(log4n=stages, w=14, t=16)
    n, frames = cfg.n, 480_000 // cfg.n
    x = random_disc(frames * n, np.random.default_rng(12), 0.9).reshape(frames, n)
    xr, xi = quantize(x.real, cfg.w), quantize(x.imag, cfg.w)
    yr, yi = r4_fft_safe(xr, xi, cfg)
    err = position_to_natural(yr + 1j * yi, cfg) - np.fft.fft(xr + 1j * xi, axis=1) / n
    mean = err.mean(axis=0)
    tol = 6 * np.sqrt(random_variance_lsb2(cfg) / frames)
    assert np.max(np.abs(mean.real - offset_lsb(cfg))) < tol + 0.01
    assert np.max(np.abs(mean.imag - offset_lsb(cfg))) < tol + 0.01
    var = np.mean(np.abs(err - mean) ** 2) / 2
    assert var == pytest.approx(random_variance_lsb2(cfg), rel=0.02)


def test_psd_floor_predicts_the_bias():
    cfg = R4MDCConfig(log4n=3, w=10, t=16)
    x = random_disc(60 * cfg.samples_per_psd, np.random.default_rng(4), 0.3)
    xr, xi = quantize(x.real, cfg.w), quantize(x.imag, cfg.w)
    hw = fixed_to_float(bartlett_psd_fixed(xr, xi, cfg, natural_order=True), cfg).mean(axis=0)
    ref = bartlett_psd_float((xr + 1j * xi) / 2 ** (cfg.w - 1), cfg.n).mean(axis=0)
    low, high = slice(1, 4), slice(16, 64)
    assert np.mean(hw[low] - ref[low]) == pytest.approx(np.mean(psd_floor(cfg)[low]), rel=0.1)
    assert np.mean(hw[high] - ref[high]) == pytest.approx(np.mean(psd_floor(cfg)[high]), rel=0.25)


def test_required_level_inverts_the_bias_formula():
    cfg = R4MDCConfig(log4n=3, w=16, t=16)
    assert required_output_level_lsb(0.01, 0, cfg) == pytest.approx(9.23, abs=0.01)
    assert required_output_level_lsb(0.01, 3, cfg) == pytest.approx(64.3, abs=0.1)


@pytest.mark.parametrize("stages,w,t", [(2, 8, 8), (3, 16, 16), (4, 12, 14)])
def test_two_lsbs_of_the_input_are_ignored(stages, w, t):
    cfg = R4MDCConfig(log4n=stages, w=w, t=t)
    rng = np.random.default_rng(9)
    xr, xi = rng.integers(-(1 << (w - 1)), 1 << (w - 1), size=(2, 50, cfg.n))
    a, b = r4_fft_safe(xr, xi, cfg), r4_fft_safe(xr & ~3, xi & ~3, cfg)
    assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])
    c = r4_fft_safe(xr & ~7, xi & ~7, cfg)                      # the third bit does matter
    assert not np.array_equal(a[0], c[0])


def test_mirrored_bins_are_better_for_real_input():
    cfg = R4MDCConfig(log4n=3, w=10, t=10)
    x = 0.02 * np.random.default_rng(8).normal(size=40 * cfg.samples_per_psd)
    xq = quantize(x, cfg.w)
    hw = fixed_to_float(bartlett_psd_fixed(xq, np.zeros_like(xq), cfg, natural_order=True), cfg).mean(axis=0)
    ref = bartlett_psd_float(xq / 2 ** (cfg.w - 1), cfg.n).mean(axis=0)
    k = np.arange(1, 16)
    assert np.sum(hw[64 - k] - ref[k]) < 0.5 * np.sum(hw[k] - ref[k])
