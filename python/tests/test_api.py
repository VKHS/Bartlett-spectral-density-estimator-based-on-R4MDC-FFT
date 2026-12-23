"""hardware_psd() against scipy.signal.welch, which it imitates."""

import numpy as np
import pytest
from scipy import signal as sps

from bartlett_r4mdc import hardware_psd


@pytest.mark.parametrize("n", [16, 64, 256])
def test_real_input_matches_welch(n):
    x = 1.7 * np.random.default_rng(1).normal(size=3 * n * n + 5)
    f, p = hardware_psd(x, fs=360.0, nperseg=n, w=20, full_scale=10.0)
    fr, pr = sps.welch(x[: 3 * n * n], 360.0, "boxcar", n, 0, detrend=False)
    assert np.allclose(f, fr)
    assert np.allclose(p[1:], pr[1:], rtol=2e-3)


def test_complex_input_matches_welch():
    rng = np.random.default_rng(2)
    x = 0.1 * (rng.normal(size=8192) + 1j * rng.normal(size=8192)) + 0.3 * np.exp(2j * np.pi * 0.25 * np.arange(8192))
    f, p = hardware_psd(x, fs=2.0, nperseg=64, w=20)
    fr, pr = sps.welch(x, 2.0, "boxcar", 64, 0, detrend=False, return_onesided=False)
    assert np.allclose(f, fr)
    assert np.allclose(p[4:], pr[4:], rtol=2e-3)


def test_window_and_single_estimates():
    x = 0.2 * np.random.default_rng(3).normal(size=4 * 4096)
    win = sps.get_window("hann", 64)
    f, p = hardware_psd(x, nperseg=64, w=20, window=win, average=False)
    assert p.shape == (4, 33)
    _, pr = sps.welch(x, 1.0, win, 64, 0, detrend=False)
    assert np.allclose(p.mean(axis=0)[1:], pr[1:], rtol=2e-3)


def test_bad_arguments():
    with pytest.raises(ValueError):
        hardware_psd(np.zeros(5000), nperseg=128)
    with pytest.raises(ValueError):
        hardware_psd(np.zeros(100), nperseg=64)
