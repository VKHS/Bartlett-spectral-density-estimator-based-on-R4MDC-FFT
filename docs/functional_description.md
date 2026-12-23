# Functional description

What the estimator does, block by block and cycle by cycle, how it behaves at start-up, during input gaps and at the
end of a stream, and how to turn its output into a calibrated spectrum. The
[structural description](structural_description.md) lists the parts; [theory.md](theory.md) has the mathematics.

---

## 1. The function in one paragraph

Samples enter one per clock. The FFT engine cuts the stream into frames of N samples and delivers, for every frame,
the N values Y[k] = X[k] / N. The accumulator adds |Y[k]|² over K = N frames. The sum *is* the Bartlett estimate

> P[k] = (1/K) Σ (1/N) |X_i[k]|²,

because the division by N inside the FFT, squared, equals the 1/(K N) of the definition. After the last frame the N
sums leave the design in N/4 beats of four bins, and the next estimate has already begun.

---

## 2. One frame, number by number

![Walk-through](figures/fig23_walkthrough.svg)

These are register contents of the Verilog design for N = 16 and W = T = 12. The input is the sum of two complex tones
at bins 3 and 9. Follow the tables:

1. **Operands.** In cycles 13 to 16 the tapped delay line shows the butterfly four samples that are N/4 apart. Until
   then the design only stores.
2. **First butterfly.** Each operand is divided by four and rounded down, then sixteen adders form the four outputs.
   Both tones are already separated from the even lanes: bin 3 ends in digit 3 (base 4) and goes to lane 3, bin 9 ends
   in digit 1 and goes to lane 1.
3. **Twiddle multipliers.** Lane m is rotated by W^(n m). The values of a lane were turning from column to column; now
   they stand still (lane 3) or alternate in sign (lane 1). Each lane holds a four-point problem of its own.
4. **Delay commutator.** Rows and columns change places. Before, one cycle held four different sub-problems; now one
   cycle holds four samples of the *same* sub-problem, which is what the next butterfly needs.
5. **Second butterfly.** The FFT output. Tone 1 is in lane 0, beat 3, which is bin 4 · 0 + 3 = 3, with value 1227
   instead of 0.60 · 2¹¹ = 1229; tone 2 is in lane 2, beat 1, bin 9.
6. **Power.** One real number per bin. After 16 frames the accumulator holds sixteen times this value.

Bin 0 shows −4 − 4j although the input has no constant part. This is the systematic part of the rounding: ⌊x/4⌋ is
never too large, so its error has a mean, and a constant error appears at frequency 0. Section 6 of
[fixed_point.md](fixed_point.md) explains where it goes for larger N.

---

## 3. What each block does

**Input register and tapped delay line (stage 0).** Three delays of N/4 words in series. Their taps present x[t],
x[t−N/4], x[t−N/2] and x[t−3N/4]. These four samples are a butterfly operand set only during the last quarter of a
frame, the *operand window*.

**Safe-scaled butterfly.** Divides the four operands by four, then computes the 4-point DFT with additions only
(multiplication by ±j swaps real and imaginary part). The division comes first, so the sum of four operands can never
exceed the word: a [formal proof](experiments.md#e10-formal-proofs) covers all inputs.

**Twiddle unit.** Reads three coefficients from ROMs and multiplies lanes 1 to 3; lane 0 waits two cycles. In the first
column (n = 0) every coefficient is 1, which a T-bit fraction cannot represent, so the multiplier is bypassed and the
value stays exact. The products are rounded once, to the nearest value.

**Delay commutator.** Delays lane p by p · D, rotates the lanes with a switch that advances every D cycles, and delays
lane q by (3 − q) · D. The result is a transposition of 4 × 4 chunks of D words. The unit moves words and never changes
them.

**Power unit.** Squares real and imaginary part and adds them, without rounding.

**Accumulator.** Reads the running sum of the bin, adds the new power, writes it back. The first frame of an estimate
overwrites the memory instead of adding to it. The last frame does not have to be read back: its sums go straight to
the output.

---

## 4. Control

![Control signals](figures/fig25_control.svg)

The figure is a trace of the RTL with N = 16. Control consists of counters:

* **Phase counters.** Each stage counts (t − reference) mod N. The low bits of (t − B_s) are the twiddle index n, its two
  high bits tell whether the operand window is open. Two bits of (t − T_s) select the switch position. Reset loads each
  counter with minus its reference, which is why the counters do not start at 0.
* **Start-up.** A second counter runs once from reset to the latency N + 4S − 3 and then stays there. `fft_valid` needs
  it, because the phase counters already open their windows before the first frame has arrived (cycles 4 to 7 in the
  figure).
* **Frame counter.** Counts the frames of the running estimate. Frame 0 selects *overwrite*, frame N − 1 enables the
  output.

---

## 5. Operating situations

**Start-up.** After reset the first sample is taken in the first cycle with `in_valid = 1`. The first FFT beat appears
N + 4S − 3 enabled cycles later, the first estimate after N² samples.

**Steady state.** One sample per clock, without pause. Frames overlap in the pipeline: while frame i + 1 fills the
tapped delay line, frame i is in the later stages. Estimates follow each other without a gap, so N² clocks per
estimate is also the period.

**Input gaps.** `in_valid = 0` freezes every register, so a gap of any length at any place has no effect on the result.
The clock count grows by exactly the number of idle cycles:

| idle share of `in_valid`, N = 64 | 0 | 1/8 | 4/8 | 7/8 |
|---|---:|---:|---:|---:|
| first FFT beat, clock after reset | 74 | 82 | 150 | 593 |
| last PSD beat of the first two estimates | 8 220 | 9 385 | 16 405 | 65 717 |
| same, counted in enabled cycles | identical | identical | identical | identical |

The outputs `out_valid` and `out_last` are high for exactly one clock per beat, also when a gap follows immediately.

**End of a stream.** The pipeline moves only when samples arrive. After the last sample of an estimate, N/4 + 4S − 1 more
enabled cycles push the last beat out (27 for N = 64). Feed the next samples, or zeros. The first frame of the next
estimate is then partly filled with these zeros, so apply `rst` before a new, unrelated record.

**Reset during operation.** One clock of `rst = 1` restarts all counters. Data left in the pipeline is ignored, because
the start-up counter runs again and the first frame overwrites the accumulator.

**Overload.** Inputs with |x| ≤ 1 pass without saturation, apart from the rare one-LSB clip described in
[fixed_point.md](fixed_point.md). A complex sample outside the unit circle can grow by up to √2 in one component when
it is rotated; the multiplier then saturates instead of wrapping around. Real input cannot leave the unit circle.

---

## 6. Reading the output

### Which bin is where

`out_bin` carries the bin index of each lane, so no table is needed. The rule behind it: lane q, beat τ holds bin
k = q · N/4 + (τ with its base-4 digits reversed). Bin k is the frequency

* f = k · f_s / N for k < N/2,
* f = (k − N) · f_s / N for k > N/2 (negative frequencies of a complex signal).

### Units

| quantity | formula |
|---|---|
| estimate in units of full scale² | P[k] = `out_psd` · 2^−(2W−2) |
| PSD of a complex signal, V²/Hz | P[k] · V_FS² / f_s |
| one-sided PSD of a real signal, V²/Hz | 2 · P[k] · V_FS² / f_s for 0 < k < N/2 |
| signal power (mean square) | Σ P[k] / N over all bins, times V_FS² |
| amplitude A of a complex tone at bin k | P[k] = N · A² (in units of full scale²) |

V_FS is the voltage of the digital value 1.0.

### Real signals: read the mirrored bins

For a real input P[N − k] = P[k], so each frequency is available twice. The two copies are not equally good: truncation
adds a systematic offset to bins below N/4 and none above. **Read bin N − k instead of k.** On a recorded
electrocardiogram this lowers the excess power above 40 Hz by a factor of 2.75 at no cost
([E5](experiments.md#e5-a-real-signal-electrocardiogram)).

### How exact is one estimate

With K = N averaged frames the standard deviation of every bin is P[k] / √N. The 95 % interval for the true PSD
reaches from a · P[k] to b · P[k]:

| N = K | standard deviation | a | b | in dB |
|---:|---:|---:|---:|---|
| 16 | 25 % | 0.65 | 1.75 | −1.9 … +2.4 |
| 64 | 12.5 % | 0.79 | 1.30 | −1.0 … +1.1 |
| 256 | 6.3 % | 0.89 | 1.14 | −0.5 … +0.6 |
| 1024 | 3.1 % | 0.94 | 1.06 | −0.3 … +0.3 |

[E2](experiments.md#e2-statistics-of-the-estimate) confirms that the bit-accurate hardware model follows this law.

### In Python

```python
import numpy as np

def to_spectrum(out_bin, out_psd, w, n, fs, v_fs, real_input=True):
    """Beats (arrays of shape (N/4, 4)) -> frequency axis and calibrated PSD in V^2/Hz."""
    p = np.empty(n)
    p[np.asarray(out_bin).ravel()] = np.asarray(out_psd, dtype=float).ravel()
    p *= 2.0 ** -(2 * w - 2) * v_fs ** 2 / fs
    if real_input:
        k = np.arange(1, n // 2)
        return k * fs / n, 2 * p[n - k]          # mirrored bins: no truncation offset
    f = np.fft.fftfreq(n, 1 / fs)
    order = np.argsort(f)
    return f[order], p[order]
```

---

## 7. Choosing the parameters

| decision | rule | source |
|---|---|---|
| N | resolution is f_s / N, one estimate takes N² samples; N also sets the variance, because K = N | [theory](theory.md) |
| W, from the converter | W ≥ b + 2 for a b-bit converter, left-aligned | [structure, section 4](structural_description.md#4-word-formats) |
| W, from the signal | keep the noise floor of the signal above 9 LSB rms at the FFT output for 1 % bias (bins ≥ N/4); 3 LSB for 10 % | [E1](experiments.md#e1-arithmetic-noise-floor) |
| W, from the dynamic range | weakest correct tone: −40 dBFS at W = 10, −52.5 at 12, −75 at 16 (N = 64) | [E1](experiments.md#e1-arithmetic-noise-floor) |
| T | W − 3 bits; more do not improve the result | [E7](experiments.md#e7-data-and-twiddle-word-length) |
| window | none inside the design. For spectra with more than about 30 dB of range multiply the input by a Hann window; the hardware does not change | [E4](experiments.md#e4-estimators-at-equal-record-length) |
| `GATE_IDLE` | 1 when power matters | [E9](experiments.md#e9-utilisation-and-switching-activity) |
