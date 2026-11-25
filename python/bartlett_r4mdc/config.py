"""Design parameters of the R4MDC Bartlett PSD estimator.

Every model in this repository (Python, MATLAB, Verilog RTL, Vitis HLS) is
driven by the same three numbers:

    LOG4N  number of radix-4 stages S, FFT length N = 4**S
    W      data word length (input samples and the whole FFT datapath), Q1.(W-1)
    T      twiddle-factor word length, Q1.(T-1)

The Bartlett average is taken over K = N non-overlapping segments.  This is the
operating point at which the safe-scaling factor of the FFT (1/N per transform,
1/N**2 after squaring) is exactly the Bartlett normalisation 1/(K*N), so the
accumulator output *is* the PSD -- no divider, no multiplier, no rescaling.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class R4MDCConfig:
    """Parameter set shared by all implementations."""

    log4n: int = 3
    w: int = 16
    t: int = 16

    def __post_init__(self) -> None:
        if not 2 <= self.log4n <= 5:
            raise ValueError("log4n must be in [2, 5] (N = 16 ... 1024)")
        if not 4 <= self.w <= 24:
            raise ValueError("w must be in [4, 24]")
        if not 4 <= self.t <= 24:
            raise ValueError("t must be in [4, 24]")

    # ------------------------------------------------------------------ sizes
    @property
    def n(self) -> int:
        """FFT length N = 4**S."""
        return 4 ** self.log4n

    @property
    def log2n(self) -> int:
        return 2 * self.log4n

    @property
    def stages(self) -> int:
        """Number of radix-4 stages S = log4(N)."""
        return self.log4n

    @property
    def k(self) -> int:
        """Number of averaged segments (K = N, the paper's K = L condition)."""
        return self.n

    @property
    def samples_per_psd(self) -> int:
        """Input samples consumed by one Bartlett estimate (K * N = N**2)."""
        return self.k * self.n

    # ------------------------------------------------------------ word sizes
    @property
    def power_bits(self) -> int:
        """|Y|^2 = Yr^2 + Yi^2 of two W-bit numbers fits in 2W unsigned bits."""
        return 2 * self.w

    @property
    def acc_bits(self) -> int:
        """Accumulator width: 2W + log2(K) with K = N."""
        return 2 * self.w + self.log2n

    @property
    def psd_frac_bits(self) -> int:
        """Fractional bits of the PSD output word (LSB weight 2**-(2W-2))."""
        return 2 * self.w - 2

    # --------------------------------------------------------------- timing
    def stage_delay(self, s: int) -> int:
        """Delay unit D_s = N / 4**(s+1) of stage s (butterfly span)."""
        return self.n >> (2 * s + 2)

    @property
    def rtl_latency(self) -> int:
        """Clock-enable cycles from input sample 0 to the first FFT output beat
        in the Verilog microarchitecture (input register, registered butterflies,
        2-cycle twiddle multipliers, registered commutator switch)."""
        return self.n + 4 * self.log4n - 3

    @property
    def psd_latency(self) -> int:
        """Cycles from the first sample of the last frame of an estimate to the
        first PSD beat at the RTL outputs (FFT latency + 3 accumulator stages)."""
        return self.rtl_latency + 3

    # ------------------------------------------------------------- resources
    @property
    def n_multipliers(self) -> int:
        """Complex twiddle multipliers of an R4MDC: 3 (log4 N - 1)."""
        return 3 * (self.log4n - 1)

    @property
    def delay_words_tapped(self) -> int:
        """Delay storage (complex words) of this implementation: a 3N/4 tapped
        input line plus delay commutators of 12 D_s words each -> 7N/4 - 4."""
        return 7 * self.n // 4 - 4

    @property
    def delay_words_classic(self) -> int:
        """Delay storage of the classic R4MDC with an input commutator: 5N/2 - 4."""
        return 5 * self.n // 2 - 4

    @property
    def tag(self) -> str:
        return f"N{self.n}_W{self.w}_T{self.t}"

    def __str__(self) -> str:  # pragma: no cover - cosmetic
        return (f"R4MDC Bartlett PSD: N={self.n} (S={self.stages}), K={self.k}, "
                f"W={self.w}, T={self.t}, accumulator {self.acc_bits} bits")
