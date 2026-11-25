"""Test signals with known spectra (all scaled into the Q1.(W-1) range)."""

from __future__ import annotations

import numpy as np
from scipy import signal as sps

# Narrow-band AR(4) process of Percival & Walden (1993): poles close to the unit
# circle give two sharp peaks -- a demanding test for leakage and variance.
AR4_COEFFS = np.array([1.0, -2.7607, 3.8106, -2.6535, 0.9238])
# Broad-band AR(2) process (one smooth resonance), typical of physiological noise.
AR2_COEFFS = np.array([1.0, -0.9, 0.5])


def ar_process(n: int, a: np.ndarray, rng: np.random.Generator,
               sigma: float = 1.0, burn_in: int = 4096) -> np.ndarray:
    """Real AR process x[n] = -sum a_k x[n-k] + e[n], e ~ N(0, sigma^2)."""
    e = rng.normal(0.0, sigma, n + burn_in)
    return sps.lfilter([1.0], a, e)[burn_in:]


def ar_true_psd(a: np.ndarray, sigma: float, n_freq: int, scale: float = 1.0) -> np.ndarray:
    """Two-sided PSD sigma^2 / |A(e^jw)|^2 on the N-point FFT grid (times scale^2)."""
    w = 2.0 * np.pi * np.arange(n_freq) / n_freq
    _, h = sps.freqz([1.0], a, worN=w)
    return (scale ** 2) * sigma ** 2 * np.abs(h) ** 2


def scale_to_range(x: np.ndarray, peak: float = 0.95) -> tuple[np.ndarray, float]:
    """Scale a signal so max |x| = peak; returns (scaled signal, factor)."""
    m = float(np.max(np.abs(x)))
    g = peak / m if m > 0 else 1.0
    return x * g, g


def tones_in_noise(n: int, freqs: list[float], amps: list[float], noise_rms: float,
                   rng: np.random.Generator, complex_valued: bool = False) -> np.ndarray:
    """Sum of sinusoids (normalised frequencies, cycles/sample) plus white noise."""
    t = np.arange(n)
    x = np.zeros(n, dtype=np.complex128 if complex_valued else np.float64)
    for f, a in zip(freqs, amps):
        ph = rng.uniform(0, 2 * np.pi)
        x = x + (a * np.exp(1j * (2 * np.pi * f * t + ph)) if complex_valued
                 else a * np.cos(2 * np.pi * f * t + ph))
    if complex_valued:
        x = x + noise_rms / np.sqrt(2) * (rng.normal(size=n) + 1j * rng.normal(size=n))
    else:
        x = x + noise_rms * rng.normal(size=n)
    return x


def random_disc(n: int, rng: np.random.Generator, radius: float = 0.99) -> np.ndarray:
    """Complex samples uniformly distributed in the disc |x| <= radius."""
    r = radius * np.sqrt(rng.uniform(size=n))
    th = rng.uniform(0, 2 * np.pi, size=n)
    return r * np.exp(1j * th)
