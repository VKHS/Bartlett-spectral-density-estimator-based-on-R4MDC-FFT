# Fixed-point design

Every implementation in this repository computes **the same integers**. This note fixes the formats, proves that the
datapath cannot overflow, and quantifies what the finite word lengths cost. Numbers marked *measured* come from the
bit-accurate models (the script at the end reproduces them).

---

## 1. Formats

| signal | format | bits | notes |
|---|---|---:|---|
| input sample $x$ | Q1.(W−1), two's complement, re and im | W | value $= x_{\text{int}}\cdot 2^{-(W-1)} \in [-1, 1)$ |
| butterfly inputs after the safe scaler | $\lfloor x/4 \rfloor$ | W | range $[-2^{W-3}, 2^{W-3}-1]$ |
| butterfly outputs | Q1.(W−1) | W | no growth, see §2 |
| twiddle $W_N^e$ | Q1.(T−1), re and im | T | round half up, saturated (§3) |
| twiddle product $x\cdot w$ | exact | W+T | four real products |
| product sums $s_r, s_i$ | exact | W+T+1 | |
| rounded product | $\lfloor (s + 2^{T-2}) / 2^{T-1} \rfloor$ | W+2 → **W** | round half up, then saturate (§4) |
| FFT output $Y = X/N$ | Q1.(W−1) | W | |
| power $Y_r^2 + Y_i^2$ | unsigned, $2W-2$ fractional bits | 2W | max $2^{2W-1}$ |
| accumulator / PSD | unsigned, $2W-2$ fractional bits | $2W + \log_2 N$ | $\hat P_B = A \cdot 2^{-(2W-2)}$ |

The same operations in the four languages:

| operation | Verilog (`rtl/src`) | C++ (`hls/src`) | MATLAB (`matlab/`) | Python (`fft_r4mdc.py`) |
|---|---|---|---|---|
| safe scaler | `a >>> 2` (signed) | `a.re >> 2` (`ap_int`) | `floor(a/4)` | `a >> 2` (int64) |
| product | `p <= xr * wr;` into W+T bits | `prod_t p = x.re * wr;` | `x .* w` (exact in double) | `xr * wr` |
| rounding | `(s + 2^(T-2)) >>> (T-1)` | `(s + rnd) >> (T-1)` | `floor((s + 2^(T-2)) / 2^(T-1))` | `(s + 2**(T-2)) >> (T-1)` |
| saturation | top bits equal? else `POS_MAX`/`NEG_MIN` | `if (v > hi) … else if (v < lo) …` | `min(max(q, lo), hi)` | `np.clip` |
| W⁰ bypass | `bypass_d ? x_d : sat` | `if (n != 0) …` | `y(1,:,:,:) = x(1,:,:,:)` | `np.where(n == 0, x, y)` |

MATLAB carries the integers in doubles: exact while every intermediate stays below $2^{53}$, i.e.
$W+T+1 \le 53$ and $2W + \log_2 N \le 53$.

---

## 2. The butterfly cannot overflow

After the safe scaler every component $u$ of $a', b', c', d'$ satisfies $-2^{W-3} \le u \le 2^{W-3}-1$. Written out,
the eight output components are

| output | real part | imaginary part |
|---|---|---|
| $X_0 = a'+b'+c'+d'$ | $a_r + b_r + c_r + d_r$ | $a_i + b_i + c_i + d_i$ |
| $X_1 = (a'-c') - j(b'-d')$ | $a_r + b_i - c_r - d_i$ | $a_i - b_r - c_i + d_r$ |
| $X_2 = (a'+c') - (b'+d')$ | $a_r - b_r + c_r - d_r$ | $a_i - b_i + c_i - d_i$ |
| $X_3 = (a'-c') + j(b'-d')$ | $a_r - b_i - c_r + d_i$ | $a_i + b_r - c_i - d_r$ |

Each is a sum of four scaled components with **at most two negations**. A negated term lies in
$[-2^{W-3}+1, 2^{W-3}]$, so

```math
X_0:\ [-2^{W-1},\ 2^{W-1}-4], \qquad X_{1,2,3}:\ [-2^{W-1}+2,\ 2^{W-1}-2].
```

Every butterfly output fits in W bits **for every possible input word**, not only for inputs inside the unit circle,
so the W-bit adders need no guard bits. The first-level sums $a'\pm c'$, $b' \pm d'$ need only W−1 bits. The test
`test_butterfly_never_overflows` checks the bounds exhaustively over extreme values and on 200 000 random butterflies;
both ends, $-2^{W-1}$ and $2^{W-1}-2$, are reached.

---

## 3. Twiddle quantisation

$`w_r = \mathrm{sat}_T\lfloor \cos(2\pi e/N)\,2^{T-1} + \tfrac12 \rfloor`$,
$`w_i = \mathrm{sat}_T\lfloor -\sin(2\pi e/N)\,2^{T-1} + \tfrac12 \rfloor`$. One table of N entries
(`rtl/mem/tw_N<N>_T<T>.mem`) holds every twiddle; the multiplier of stage $s$, lane $m$ reads entry $e = n m 4^s$.

* **+1 is not representable** in Q1.(T−1), so entries that round to $+2^{T-1}$ saturate to $2^{T-1}-1$:
  * $e = 0$ ($W^0 = 1$): never used for arithmetic, because every implementation **bypasses** the multiplier when
    $n = 0$ (the outputs of the $n = 0$ butterflies stay exact);
  * $e = 3N/4$ ($W = +j$): never addressed, since the largest address is $3(D_s - 1)4^s = 3N/4 - 3\cdot4^s$;
  * for short $T$, the entries closest to $\pm1$ (e.g. $T = 8$, $N = 256$: $e = 1, 2, 3$) clip by less than one
    twiddle LSB. That is an accuracy limit of short twiddles, not an error, and the tests allow it.
* Quantised twiddles can have magnitude slightly above one: the largest $|W_q|$ over N = 16…1024 is 1.0054 for
  $T = 8$, 1.00025 for $T = 12$ and 1.000017 for $T = 16$ (*measured*).
* MATLAB computes the table itself; its smoke test compares it with the RTL ROM image bit for bit.

---

## 4. Rounding and saturation in the multiplier

$q = \lfloor (s + 2^{T-2}) / 2^{T-1} \rfloor$ rounds the exact sum half up (one rounding per product pair). $|s| \le
2^{W+T-1}$ bounds $q$ to W+2 bits, and saturation brings it back to W bits.

A rotation by $|W| = 1$ keeps data inside the unit circle, but it can grow **one component** by up to $\sqrt2$ when
$|x| > 1$ (e.g. $`(1, 1) \cdot e^{-j\pi/4} = (\sqrt2, 0)`$). Saturation is the guard for that case. *Measured* with
65 536 samples per N = 16…1024, at uniform angles on circles of radius $r$:

| W = T | r = 0.95 | 0.99 | 0.999 | 1.0 | 1.2 |
|---:|---:|---:|---:|---:|---:|
| 16 | 0 | 0 | 0 | 0 | 1 391 |
| 12 | 0 | 0 | 0 | 0 | 1 374 |
| 8 | 0 | 0 | 2 | 2 | 1 174 |

(saturating products, summed over the four transform sizes). The safe-scaling operating range is $|x| \le 1$, with
$|x| \le 0.99$ recommended for $W, T \le 8$. Real-valued inputs in $[-1, 1)$, such as biomedical signals, are always
inside it.

---

## 5. Accumulator width

$|Y|^2 = Y_r^2 + Y_i^2 \le 2\cdot(2^{W-1})^2 = 2^{2W-1} < 2^{2W}$, so the power word needs 2W bits; the sum of
$K = N$ of them is below $2^{2W-1+\log_2 N} < 2^{2W+\log_2 N}$. No accumulator overflow is possible for any input
(`test_worst_case_word_length` drives full-scale DC).

---

## 6. The systematic error of floor scaling

$\lfloor a/4 \rfloor$ truncates toward $-\infty$: the error is $0, -\tfrac14, -\tfrac12, -\tfrac34$ LSB with mean
$-\tfrac38$ LSB per component. In outputs $X_1, X_2, X_3$ of a butterfly the four means enter with mixed signs and
cancel. In $X_0$ they add up to $-\tfrac32$ LSB.

**It reaches a quarter of the spectrum, not only bin 0.** An offset leaves a stage constant over the sub-transform of
lane 0, so the next stage passes it on through its own output $X_0$ only. Bin $k$ leaves stage $s$ through output
$m$ = digit $s$ of $k$ in base 4, lowest digit first. The offset that survives to the end is therefore set by the
**leading zeros** of $k$:

```math
o[k] = -\tfrac32\, z(k)\ \text{LSB in the real and in the imaginary part},
```

with $z(k)$ the number of leading zero digits of $k$ written with $S$ base-4 digits. Bins $k \ge N/4$ have $z = 0$ and no
offset; bins $N/16 \le k < N/4$ have $-1.5$ LSB, bins $N/64 \le k < N/16$ have $-3$ LSB, and bin 0 has $`-1.5\,S`$ LSB.
[Experiment E1](experiments.md#e1-arithmetic-noise-floor) confirms the formula within 0.016 LSB for every bin of N = 16,
64 and 256.

Together with the random rounding error (variance $c$ per component, 0.43 LSB² for N = 64) the PSD is too high by
$2(c + o^2)$ LSB² per frame. *Measured* bias for N = 64, complex white input uniform in $|x| \le 0.5$, 200 estimates,
and the model of [`noise_model.py`](../python/bartlett_r4mdc/noise_model.py) in brackets:

| W | output level | bins 16 … 63 | bins 4 … 15 | bins 1 … 3 | bin 0 |
|---:|---:|---:|---:|---:|---:|
| 8 | 5.7 LSB | +2.6 % (2.7) | +16 % (17) | +59 % (59) | +130 % (129) |
| 10 | 23 LSB | +0.22 % (0.17) | +1.1 % (1.0) | +3.7 % (3.7) | +8.4 % (8.1) |
| 12 | 91 LSB | +0.01 % (0.01) | +0.07 % (0.07) | +0.24 % (0.23) | +0.59 % (0.50) |
| 16 | 1 448 LSB | 0.00 % | 0.00 % | 0.00 % | +0.01 % |

**What to do about it.**

* *Real input:* read bin $N-k$ instead of $k$. Both hold the same estimate, and bins above $N/4$ have no offset.
* *Enough bits:* the bias falls with the square of the output level. At W = 16 it is irrelevant.
* *Another scaler:* a carry-in of 1 on the last adder of $X_0$ cancels two thirds of the offset and needs no hardware; dividing after
  the adders with rounding removes nearly all of it. [Experiment E6](experiments.md#e6-ablation-of-the-arithmetic) compares the
  variants and their cost. The design keeps the plain shift, so that all implementations stay bit-identical to release 1.0.0.

**The two lowest input bits are never used.** The first operation on every sample is $\lfloor x/4 \rfloor$. Inputs that
differ only in their two low bits give the same output, bit for bit. A $b$-bit converter therefore needs $W \ge b + 2$,
left-aligned.

---

## 7. Signal-to-quantisation-noise ratio

*Measured* with complex white input uniform in $|x| \le 0.95$, $T = 16$:

**FFT output** ($Y$ vs the exact $X/N$ of the same quantised samples)

| W | N = 16 | N = 64 | N = 256 | N = 1024 |
|---:|---:|---:|---:|---:|
| 8 | 22.3 | 15.6 | 9.5 | 3.4 |
| 10 | 34.2 | 27.7 | 21.5 | 15.4 |
| 12 | 46.3 | 39.7 | 33.5 | 27.4 |
| 14 | 58.4 | 51.7 | 45.6 | 39.5 |
| 16 | 70.4 | 63.8 | 57.6 | 51.5 |
| 18 | 82.3 | 75.8 | 69.6 | 63.5 |

**PSD estimate** (hardware vs double-precision Bartlett of the same quantised samples, 4 estimates)

| W | N = 16 | N = 64 | N = 256 |
|---:|---:|---:|---:|
| 8 | 28.2 | 23.7 | 11.3 |
| 10 | 45.7 | 42.8 | 34.5 |
| 12 | 56.4 | 55.7 | 54.0 |
| 14 | 67.9 | 65.1 | 66.8 |
| 16 | 80.1 | 79.4 | 78.5 |
| 18 | 91.0 | 90.8 | 90.6 |

Rules of thumb: **≈ 6 dB per data bit**, **≈ 6 dB lost per radix-4 stage** at the FFT output. The PSD SQNR depends
less on N, because the error of $|Y|^2$ is dominated by the larger bins and averaging over K = N frames reduces its
random part.

Reproduce (from the repository root):

```python
import sys, numpy as np; sys.path.insert(0, "python")
from bartlett_r4mdc import *
from bartlett_r4mdc.fixed import quantize
from bartlett_r4mdc.signals import random_disc

cfg = R4MDCConfig(log4n=3, w=12, t=16); n = cfg.n
rng = np.random.default_rng(115); frames = 1024
xs = random_disc(frames * n, rng, 0.95)
xr, xi = quantize(xs.real, cfg.w), quantize(xs.imag, cfg.w)
yr, yi = r4_fft_safe(xr.reshape(frames, n), xi.reshape(frames, n), cfg)
y = position_to_natural(yr + 1j * yi, cfg) / 2 ** (cfg.w - 1)
ref = np.fft.fft((xr + 1j * xi).reshape(frames, n) / 2 ** (cfg.w - 1), axis=-1) / n
print(sqnr_db(np.r_[ref.real.ravel(), ref.imag.ravel()], np.r_[y.real.ravel(), y.imag.ravel()]))  # ~39.7
```
