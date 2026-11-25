"""Closed-form schedule of the R4MDC pipeline.

Two schedules are provided:

* ``rtl``  -- the Verilog microarchitecture: input register, registered
  butterflies, two-cycle twiddle multipliers, a registered commutator switch.
* ``zero`` -- the untimed streaming model used by the HLS kernel and by
  :mod:`bartlett_r4mdc.r4mdc_stream` (every unit is combinational inside one
  sample period; only the delay lines delay).

Cycle t counts clock-enabled cycles from reset; sample x[t] is presented in
cycle t.  For stage s (D_s = N / 4**(s+1)):

    rtl : B_s = N - D_s + 4 s + 1    butterfly inputs of frame 0, n = 0
          T_s = N - 4 D_s + 4 s      delay-commutator reference (s >= 1)
          O   = N + 4 S - 3          first FFT output beat
    zero: B_s = N - D_s,  T_s = N - 4 D_s,  O = N - 1

The delay-commutator before stage s selects state
    c(t) = floor((t - T_s) / D_s) mod 4,   output q <- input (c - q) mod 4,
and the twiddle index of stage s is n(t) = (t - B_s) mod D_s.
Frame f leaves the last stage in cycles [O + f N, O + f N + N/4).
"""

from __future__ import annotations

from dataclasses import dataclass

from .config import R4MDCConfig


@dataclass(frozen=True)
class StageTiming:
    stage: int
    d: int          # butterfly span / delay unit D_s
    t_ref: int      # T_s: delay-commutator reference cycle (stage 0: tapped line)
    b_ref: int      # B_s: butterfly-input reference cycle
    o_ref: int      # O_s: cycle at which the stage output of (frame 0, n = 0) is valid


def schedule(cfg: R4MDCConfig, kind: str = "rtl") -> list[StageTiming]:
    n, s_tot = cfg.n, cfg.stages
    out: list[StageTiming] = []
    for s in range(s_tot):
        d = cfg.stage_delay(s)
        last = s == s_tot - 1
        if kind == "rtl":
            b = n - d + 4 * s + 1
            t = 0 if s == 0 else n - 4 * d + 4 * s
            o = b + (1 if last else 3)
        elif kind == "zero":
            b = n - d
            t = 0 if s == 0 else n - 4 * d
            o = b
        else:
            raise ValueError(kind)
        out.append(StageTiming(s, d, t, b, o))
    return out


def output_latency(cfg: R4MDCConfig, kind: str = "rtl") -> int:
    return schedule(cfg, kind)[-1].o_ref


def frame_output_window(cfg: R4MDCConfig, frame: int, kind: str = "rtl") -> tuple[int, int]:
    """[start, stop) cycles in which frame `frame` leaves the FFT."""
    o = output_latency(cfg, kind)
    return o + frame * cfg.n, o + frame * cfg.n + cfg.n // 4


def utilisation(cfg: R4MDCConfig) -> float:
    """Busy fraction of every butterfly / multiplier: N/4 of every N cycles."""
    return 0.25
