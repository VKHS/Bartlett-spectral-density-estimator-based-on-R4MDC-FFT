"""Bartlett accumulator: the K = N identity, statistics, streaming model, vectors."""

import json

import numpy as np
import pytest

from bartlett_r4mdc import (R4MDCConfig, R4MDCStream, bartlett_psd_fixed, bartlett_psd_float,
                            fixed_to_float, hw_bin_order, output_latency, r4_fft_safe, schedule)
from bartlett_r4mdc.fixed import quantize
from bartlett_r4mdc.signals import ar_process, ar_true_psd, AR2_COEFFS, random_disc, scale_to_range
from bartlett_r4mdc.vectors import make_stimulus, write_vector_set


def _signal(cfg, n_est=1, seed=3):
    rng = np.random.default_rng(seed)
    x = random_disc(n_est * cfg.samples_per_psd, rng, 0.95)
    return quantize(x.real, cfg.w), quantize(x.imag, cfg.w)


@pytest.mark.parametrize("log4n", [2, 3, 4])
def test_accumulator_equals_bartlett_psd(log4n):
    """With K = N the safe-scaled accumulator IS the Bartlett estimate."""
    cfg = R4MDCConfig(log4n=log4n, w=16, t=16)
    xr, xi = _signal(cfg)
    hw = fixed_to_float(bartlett_psd_fixed(xr, xi, cfg, natural_order=True), cfg)[0]
    ref = bartlett_psd_float((xr + 1j * xi) / 2 ** (cfg.w - 1), cfg.n)[0]
    rel = np.abs(hw - ref) / ref.mean()
    assert rel.max() < 2e-3


def test_white_noise_level():
    """E{P_B} = sigma^2 for white noise: uniform disc of radius r has sigma^2 = r^2/2."""
    cfg = R4MDCConfig(log4n=3, w=16, t=16)
    xr, xi = _signal(cfg, n_est=4, seed=11)
    p = fixed_to_float(bartlett_psd_fixed(xr, xi, cfg), cfg)
    assert abs(p.mean() / (0.95 ** 2 / 2) - 1) < 0.02
    # Bartlett variance ~ P^2 / K: normalised spread close to 1/sqrt(K)
    assert 0.7 / np.sqrt(cfg.k) < p.std() / p.mean() < 1.3 / np.sqrt(cfg.k)


def test_ar_process_shape():
    cfg = R4MDCConfig(log4n=3, w=16, t=16)
    rng = np.random.default_rng(5)
    x = ar_process(cfg.samples_per_psd, AR2_COEFFS, rng)
    x, g = scale_to_range(x, 0.9)
    xr = quantize(x, cfg.w)
    xi = np.zeros_like(xr)
    hw = fixed_to_float(bartlett_psd_fixed(xr, xi, cfg, natural_order=True), cfg)[0]
    true = ar_true_psd(AR2_COEFFS, 1.0, cfg.n, g)
    ratio_db = 10 * np.log10(hw / true)
    assert np.median(np.abs(ratio_db)) < 1.0


def test_worst_case_word_length():
    """Full-scale DC: every |Y|^2 at its bound, accumulator still fits."""
    cfg = R4MDCConfig(log4n=2, w=8, t=8)
    xr = np.full(cfg.samples_per_psd, (1 << (cfg.w - 1)) - 1, dtype=np.int64)
    xi = np.full(cfg.samples_per_psd, -(1 << (cfg.w - 1)), dtype=np.int64)
    acc = bartlett_psd_fixed(xr, xi, cfg)
    assert acc.max() < (1 << cfg.acc_bits)


@pytest.mark.parametrize("log4n", [2, 3])
def test_stream_model_matches_golden(log4n):
    cfg = R4MDCConfig(log4n=log4n, w=12, t=12)
    xr, xi = make_stimulus(cfg, n_est=2, seed=9)
    pad = cfg.n + 8
    st = R4MDCStream(cfg).run(np.r_[xr, np.zeros(pad, dtype=np.int64)],
                              np.r_[xi, np.zeros(pad, dtype=np.int64)])
    yr, yi = r4_fft_safe(xr.reshape(-1, cfg.n), xi.reshape(-1, cfg.n), cfg)
    n_frames = yr.shape[0]
    beats = [b for b in st.fft_beats if b[0] < n_frames]
    assert len(beats) == n_frames * cfg.n // 4
    for f, tau, lanes in beats:
        for q in range(4):
            assert lanes[q] == (yr[f, 4 * tau + q], yi[f, 4 * tau + q])
    acc = bartlett_psd_fixed(xr, xi, cfg)
    bins = hw_bin_order(cfg)
    assert len(st.psd_beats) == 2 * cfg.n // 4
    for e, tau, b, v in st.psd_beats:
        assert list(b) == list(bins[tau])
        assert v == [int(acc[e, 4 * tau + q]) for q in range(4)]


def test_schedules():
    for log4n in (2, 3, 4, 5):
        cfg = R4MDCConfig(log4n=log4n)
        assert output_latency(cfg, "rtl") == cfg.n + 4 * log4n - 3 == cfg.rtl_latency
        assert output_latency(cfg, "zero") == cfg.n - 1
        for kind in ("rtl", "zero"):
            sch = schedule(cfg, kind)
            for s in range(1, log4n):
                assert sch[s].t_ref == sch[s - 1].o_ref           # commutator fed by stage s-1
        assert cfg.delay_words_tapped == 3 * cfg.n // 4 + sum(12 * cfg.stage_delay(s) for s in range(1, log4n))


def test_vector_files_roundtrip(tmp_path):
    cfg = R4MDCConfig(log4n=2, w=10, t=12)
    meta = write_vector_set(tmp_path, cfg, n_est=2, seed=4)
    assert json.loads((tmp_path / "meta.json").read_text())["n_psd_beats"] == meta["n_psd_beats"] == 8
    xr, xi = make_stimulus(cfg, n_est=2, seed=4)
    words = [int(s, 16) for s in (tmp_path / "in.mem").read_text().split()]
    m = (1 << cfg.w) - 1
    got_r = np.array([(v >> cfg.w) & m for v in words])
    assert np.array_equal(np.where(got_r >= 1 << (cfg.w - 1), got_r - (1 << cfg.w), got_r), xr)
    acc = bartlett_psd_fixed(xr, xi, cfg)
    psd_words = [int(s, 16) for s in (tmp_path / "exp_psd.mem").read_text().split()]
    aw = cfg.acc_bits
    for beat, word in enumerate(psd_words):
        e, tau = divmod(beat, cfg.n // 4)
        for q in range(4):
            assert (word >> (q * aw)) & ((1 << aw) - 1) == acc[e, 4 * tau + q]
