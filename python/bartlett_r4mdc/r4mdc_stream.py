"""Sample-by-sample model of the R4MDC dataflow (delay lines + commutators).

The vectorised golden model (:mod:`fft_r4mdc`) computes *what* the engine
outputs; this module reproduces *how*: one input sample per call, a tapped
delay line in front of stage 0, a delay-commutator in front of every later
stage, and a 4-bank accumulator behind the last stage.  It follows the
untimed ("zero") schedule of :mod:`timing` and is the executable specification
of the HLS kernel; the Verilog adds pipeline registers but moves data through
exactly the same delays and switch states.
"""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass, field

import numpy as np

from .config import R4MDCConfig
from .fft_r4mdc import digit_reverse4
from .timing import schedule
from .twiddle import twiddle_table


class DelayLine:
    """FIFO of fixed depth: push(v) returns the value pushed `depth` calls ago."""

    def __init__(self, depth: int):
        self.depth = depth
        self.buf = deque([(0, 0)] * depth, maxlen=depth) if depth else None

    def push(self, v):
        if not self.depth:
            return v
        out = self.buf[0]
        self.buf.append(v)
        return out


def _bf(a, b, c, d):
    ar, ai, br, bi = a[0] >> 2, a[1] >> 2, b[0] >> 2, b[1] >> 2
    cr, ci, dr, di = c[0] >> 2, c[1] >> 2, d[0] >> 2, d[1] >> 2
    t0r, t0i, t1r, t1i = ar + cr, ai + ci, ar - cr, ai - ci
    t2r, t2i, t3r, t3i = br + dr, bi + di, br - dr, bi - di
    return [(t0r + t2r, t0i + t2i), (t1r + t3i, t1i - t3r),
            (t0r - t2r, t0i - t2i), (t1r - t3i, t1i + t3r)]


def _cmul(x, wr, wi, w, t):
    lo, hi = -(1 << (w - 1)), (1 << (w - 1)) - 1
    rnd = 1 << (t - 2)
    yr = (x[0] * wr - x[1] * wi + rnd) >> (t - 1)
    yi = (x[0] * wi + x[1] * wr + rnd) >> (t - 1)
    return (min(max(yr, lo), hi), min(max(yi, lo), hi))


@dataclass
class StreamOutput:
    fft_beats: list = field(default_factory=list)   # (frame, tau, [(re, im)] * 4)
    psd_beats: list = field(default_factory=list)   # (estimate, tau, [bin] * 4, [psd] * 4)
    switch_log: list = field(default_factory=list)  # (t, stage, c) when logging


class R4MDCStream:
    """Streaming R4MDC FFT + Bartlett accumulator (K = N)."""

    def __init__(self, cfg: R4MDCConfig, log_switch: bool = False):
        self.cfg = cfg
        n = cfg.n
        self.q = n // 4
        self.sched = schedule(cfg, "zero")
        self.taps = [DelayLine(self.q) for _ in range(3)]
        self.dc_in, self.dc_out = [], []
        for s in range(1, cfg.stages):
            d = cfg.stage_delay(s)
            self.dc_in.append([DelayLine(p * d) for p in range(4)])
            self.dc_out.append([DelayLine((3 - q) * d) for q in range(4)])
        twr, twi = twiddle_table(n, cfg.t)
        self.twr, self.twi = [int(v) for v in twr], [int(v) for v in twi]
        self.acc = [[0] * self.q for _ in range(4)]
        self.bins = digit_reverse4(np.arange(n), cfg.stages).reshape(self.q, 4)
        self.t = 0
        self.frame = 0           # FFT frame index inside the running average
        self.n_frames = 0        # FFT frames delivered so far
        self.log_switch = log_switch
        self.out = StreamOutput()

    def _twiddle(self, lanes, s, n_idx):
        if s == self.cfg.stages - 1 or n_idx == 0:
            return lanes
        res = [lanes[0]]
        for m in (1, 2, 3):
            e = (n_idx * m) << (2 * s)
            res.append(_cmul(lanes[m], self.twr[e], self.twi[e], self.cfg.w, self.cfg.t))
        return res

    def step(self, xr: int, xi: int) -> None:
        cfg, t, sch = self.cfg, self.t, self.sched
        x = (int(xr), int(xi))
        # ---- stage 0: tapped delay line x[t-3N/4], x[t-N/2], x[t-N/4], x[t]
        t1 = self.taps[0].push(x)
        t2 = self.taps[1].push(t1)
        t3 = self.taps[2].push(t2)
        lanes = _bf(t3, t2, t1, x)
        lanes = self._twiddle(lanes, 0, (t - sch[0].b_ref) % sch[0].d)
        # ---- stages 1 .. S-1: delay commutator + butterfly + twiddles
        for s in range(1, cfg.stages):
            d = sch[s].d
            dl = [self.dc_in[s - 1][p].push(lanes[p]) for p in range(4)]
            c = ((t - sch[s].t_ref) // d) % 4
            if self.log_switch:
                self.out.switch_log.append((t, s, c))
            sw = [dl[(c - q) % 4] for q in range(4)]
            dc = [self.dc_out[s - 1][q].push(sw[q]) for q in range(4)]
            lanes = _bf(dc[0], dc[1], dc[2], dc[3])
            lanes = self._twiddle(lanes, s, (t - sch[s].b_ref) % d)
        # ---- output side: frame windows of N/4 beats, 4 lanes each
        o = sch[-1].o_ref
        if t >= o and (t - o) % cfg.n < self.q:
            tau = (t - o) % cfg.n
            self.out.fft_beats.append((self.n_frames, tau, lanes))
            pw = [v[0] * v[0] + v[1] * v[1] for v in lanes]
            for q in range(4):
                self.acc[q][tau] = pw[q] if self.frame == 0 else self.acc[q][tau] + pw[q]
            if self.frame == cfg.k - 1:
                est = self.n_frames // cfg.k
                self.out.psd_beats.append((est, tau, [int(b) for b in self.bins[tau]],
                                           [self.acc[q][tau] for q in range(4)]))
            if tau == self.q - 1:
                self.frame = (self.frame + 1) % cfg.k
                self.n_frames += 1
        self.t += 1

    def run(self, xr, xi) -> StreamOutput:
        for a, b in zip(xr, xi):
            self.step(a, b)
        return self.out
