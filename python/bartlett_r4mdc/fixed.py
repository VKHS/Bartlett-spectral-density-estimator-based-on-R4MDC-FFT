"""Integer helpers that reproduce the hardware arithmetic bit for bit.

All values are carried as numpy int64.  Every operation below has a one-line
Verilog / C++ / MATLAB counterpart; the comments name them so the four
implementations can be audited against each other.
"""

from __future__ import annotations

import numpy as np


def smin(bits: int) -> int:
    """Most negative two's-complement value of a `bits`-wide word."""
    return -(1 << (bits - 1))


def smax(bits: int) -> int:
    """Most positive two's-complement value of a `bits`-wide word."""
    return (1 << (bits - 1)) - 1


def asr(x: np.ndarray, s: int) -> np.ndarray:
    """Arithmetic shift right (floor division by 2**s).

    Verilog: ``x >>> s`` on a signed operand.   C++: ``x >> s``.
    MATLAB:  ``floor(x / 2^s)``.
    """
    return np.right_shift(x, s)


def round_shift(x: np.ndarray, s: int) -> np.ndarray:
    """Round-half-up then shift: (x + 2**(s-1)) >> s."""
    return np.right_shift(x + (1 << (s - 1)), s)


def saturate(x: np.ndarray, bits: int) -> np.ndarray:
    """Clamp to the two's-complement range of a `bits`-wide word."""
    return np.clip(x, smin(bits), smax(bits))


def wrap(x: np.ndarray, bits: int) -> np.ndarray:
    """Two's-complement wrap-around to `bits` (what an unchecked adder does)."""
    m = 1 << bits
    y = np.bitwise_and(x, m - 1)
    return np.where(y >= (m >> 1), y - m, y)


def to_unsigned(x: np.ndarray, bits: int) -> np.ndarray:
    """Two's-complement bit pattern of x as a non-negative integer."""
    return np.bitwise_and(np.asarray(x, dtype=np.int64), (1 << bits) - 1)


def from_unsigned(u: np.ndarray, bits: int) -> np.ndarray:
    """Interpret `bits`-wide bit patterns as signed integers."""
    u = np.asarray(u, dtype=np.int64)
    return np.where(u >= (1 << (bits - 1)), u - (1 << bits), u)


def quantize(x: np.ndarray, bits: int) -> np.ndarray:
    """Real value in [-1, 1) -> Q1.(bits-1) integer, round half up, saturate."""
    scale = float(1 << (bits - 1))
    q = np.floor(np.asarray(x, dtype=np.float64) * scale + 0.5)
    return saturate(q.astype(np.int64), bits)
