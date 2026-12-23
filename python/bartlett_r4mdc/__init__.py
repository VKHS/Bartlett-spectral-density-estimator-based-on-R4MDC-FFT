"""Bartlett power-spectral-density estimator on a radix-4 multi-path delay
commutator (R4MDC) FFT -- bit-accurate models.

Modules
-------
config        design parameters (N = 4**S, W, T, K = N) and derived sizes
fixed         integer arithmetic helpers shared by all models
twiddle       quantised twiddle ROM, .mem / C-header export
fft_r4mdc     vectorised bit-accurate safe-scaled radix-4 DIF FFT (golden)
r4mdc_stream  sample-by-sample R4MDC dataflow model (delay commutators)
bartlett      Bartlett accumulator (K = N) and floating-point references
timing        closed-form pipeline schedule (RTL and untimed)
signals       test signals with known spectra
vectors       golden test vectors for the RTL / HLS / MATLAB benches
noise_model   closed-form noise floor of the arithmetic
api           hardware_psd(): one call, physical units, same conventions as scipy.signal.welch
"""

from .api import hardware_psd
from .bartlett import (bartlett_psd_fixed, bartlett_psd_float, fixed_to_float,
                       periodogram, sqnr_db)
from .config import R4MDCConfig
from .fft_r4mdc import (digit_reverse4, hw_bin_order, position_to_natural,
                        r4_fft_safe)
from .r4mdc_stream import R4MDCStream
from .timing import output_latency, schedule
from .twiddle import twiddle_table

__all__ = [
    "R4MDCConfig", "r4_fft_safe", "digit_reverse4", "hw_bin_order",
    "position_to_natural", "bartlett_psd_fixed", "bartlett_psd_float",
    "fixed_to_float", "periodogram", "sqnr_db", "R4MDCStream", "schedule",
    "output_latency", "twiddle_table", "hardware_psd",
]

__version__ = "1.1.0"
