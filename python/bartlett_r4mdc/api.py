"""One-call interface: what the hardware would report for a signal, in physical units."""

from __future__ import annotations

import numpy as np

from .bartlett import bartlett_psd_fixed, fixed_to_float
from .config import R4MDCConfig
from .fixed import quantize


def hardware_psd(x, fs: float = 1.0, nperseg: int = 64, w: int = 16, t: int | None = None, full_scale: float = 1.0,
                 window=None, average: bool = True) -> tuple[np.ndarray, np.ndarray]:
    """Power spectral density as the W-bit hardware estimates it.

    Same conventions as ``scipy.signal.welch(x, fs, "boxcar", nperseg, noverlap=0, detrend=False)``:
    real input gives the one-sided density for f = 0 ... fs/2, complex input the two-sided density in
    FFT order.  The unit is (unit of x)^2 / Hz.

    Parameters
    ----------
    x          : real or complex samples; ``nperseg**2`` of them make one estimate, a rest is dropped.
    nperseg    : transform length N = 16, 64, 256 or 1024 (also the number of averaged segments).
    w, t       : data and twiddle word length in bits (t = None: same as w).
    full_scale : value of x that corresponds to the digital value 1.0; larger samples saturate.
    window     : None, or N window values that multiply every segment before the converter
                 (outside the estimator, see docs/experiments.md, E4).
    average    : True returns the mean of all estimates, False one row per estimate.
    """
    stages = int(round(np.log(nperseg) / np.log(4)))
    if 4 ** stages != nperseg:
        raise ValueError("nperseg must be a power of four")
    cfg = R4MDCConfig(log4n=stages, w=w, t=w if t is None else t)
    x = np.asarray(x)
    est = x.size // cfg.samples_per_psd
    if x.ndim != 1 or est == 0:
        raise ValueError(f"need a 1-D signal of at least {cfg.samples_per_psd} samples for nperseg = {nperseg}")
    v = x[: est * cfg.samples_per_psd] / full_scale
    gain = 1.0
    if window is not None:
        win = np.asarray(window, dtype=float)
        if win.shape != (cfg.n,):
            raise ValueError("window must have nperseg values")
        v = (v.reshape(-1, cfg.n) * win).ravel()
        gain = np.mean(win ** 2)
    acc = bartlett_psd_fixed(quantize(v.real, w), quantize(np.imag(v) * np.ones(v.size), w), cfg, natural_order=True)
    p = fixed_to_float(acc, cfg) * full_scale ** 2 / (fs * gain)
    if average:
        p = p.mean(axis=0)
    if np.iscomplexobj(x):
        return np.fft.fftfreq(cfg.n, 1.0 / fs), p
    k = np.arange(cfg.n // 2 + 1)
    # real input: P[N-k] = P[k], and the mirrored bins carry no truncation offset
    one_sided = p[..., (cfg.n - k) % cfg.n] * np.where((k == 0) | (k == cfg.n // 2), 1.0, 2.0)
    return k * fs / cfg.n, one_sided
