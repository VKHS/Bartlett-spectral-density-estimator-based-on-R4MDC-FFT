# Experiments

Ten experiments on the questions a user of this estimator will ask: how exact is it, how many bits does it need, what
does it cost, and how do we know that it is right?

| | question | answer |
|---|---|---|
| [E1](#e1-arithmetic-noise-floor) | Where does the arithmetic noise go? | Into a flat random floor of 0.43 LSB² and into an offset staircase over the lowest quarter of the bins. A closed formula predicts both. |
| [E2](#e2-statistics-of-the-estimate) | Can the output carry confidence intervals? | Yes. It follows the χ² law; the 95 % interval covers 95.0 % at W = 16. |
| [E3](#e3-detection-of-a-weak-tone) | What does averaging buy, what do short words cost? | 12 dB of sensitivity from 64 averages; a loss of 1.3 dB with W = 8 at a noise level of −20 dBFS. |
| [E4](#e4-estimators-at-equal-record-length) | Is it as good as other estimators? | Equal to double-precision Bartlett from W = 12. A Hann window in front cuts the error for a 65 dB spectrum from 18.7 to 2.5 dB. |
| [E5](#e5-a-real-signal-electrocardiogram) | Does it work on a recorded signal? | Yes. With W = 12, 0.65 dB from double precision on five minutes of ECG. |
| [E6](#e6-ablation-of-the-arithmetic) | Which arithmetic decision matters? | The ÷4 scaler. A single carry bit in one adder removes 4.6 dB of noise and needs no hardware. |
| [E7](#e7-data-and-twiddle-word-length) | How many twiddle bits? | T = W − 3 is always enough. |
| [E8](#e8-fpga-resources-and-timing) | What does it cost on an FPGA? | 2 547 LUTs, 1 794 flip-flops, 32 DSP blocks and no block RAM for N = 64, W = 16. |
| [E9](#e9-utilisation-and-switching-activity) | What do idle units do? | They toggle for nothing in 3 of 4 cycles. Gating stops that for 9 LUTs. |
| [E10](#e10-formal-proofs) | Is the RTL right for *all* inputs? | Butterfly, multiplier rounding, commutator and stall are proved. |

**What the numbers are.** E1 to E7 use the bit-accurate model, which produces the same integers as the RTL and the HLS
kernel (the [test benches](verification.md) check that). E8 to E10 use the Verilog itself: synthesis, place and route,
simulation and proof with open-source tools. Nothing here was measured on a board, and Vivado and Vitis HLS were not
used.

```bash
python3 experiments/run_all.py --quick          # all checks with few trials, half a minute
python3 experiments/e01_noise_floor.py          # one experiment: result tables + figure
python3 experiments/run_all.py                  # everything, about an hour (E8 dominates)
```

Result tables are in [`experiments/results`](../experiments/results) as CSV files. Every script states its question,
method and limits in its header, prints its checks and stops if one fails.

---

## E1 Arithmetic noise floor

![Noise floor](figures/fig12_noise_floor.png)

**Method.** The error of the FFT output against the exact transform of the same integers, per bin, over six million
samples of a busy random input; then the bias of the PSD of white noise against the signal level; then a level
sweep of a tone.

**Result.** The error has two parts.

* A **random part**, equal in all bins. Its variance per component is 0.40 / 0.43 / 0.43 LSB² for N = 16 / 64 / 256.
* A **systematic part**, because ⌊x/4⌋ always rounds down. It is −1.5 LSB, in the real and in the imaginary part, for
  each leading zero of the bin index k written in base 4. Bins k ≥ N/4 have none, bins N/16 … N/4 − 1 have −1.5 LSB,
  and so on, down to bin 0 with −1.5 S LSB.

| N | total error per component, measured | model |
|---:|---:|---:|
| 16 | 1.386 LSB² | 1.387 LSB² |
| 64 | 1.586 LSB² | 1.586 LSB² |
| 256 | 1.651 LSB² | 1.653 LSB² |

The largest deviation of any single bin from the offset formula is 0.016 LSB. The formulas are in
[`noise_model.py`](../python/bartlett_r4mdc/noise_model.py); the derivation is in its header.

**What it means.** The PSD is too high by 2 (c + o²) / level², with c the random variance, o the offset and *level* the
rms magnitude of the FFT output in LSB. For 1 % bias the level has to reach

| bins | k ≥ N/4 | N/16 ≤ k < N/4 | N/64 ≤ k < N/16 | bin 0 (N = 64) |
|---|---:|---:|---:|---:|
| level | 9.2 LSB | 23 LSB | 43 LSB | 64 LSB |

A tone in bin 20 (N = 64) is displayed within 1 dB down to these levels (sweep in steps of 2.5 dB). The second row is
the offset in bin 0 while a full-scale tone is present, which is the largest false line in the spectrum.

| | W = 8 | W = 10 | W = 12 | W = 16 |
|---|---:|---:|---:|---:|
| weakest correct tone | −27.5 dBFS | −40 dBFS | −52.5 dBFS | −75 dBFS |
| false line in bin 0 | −27.4 dBFS | −39.7 dBFS | −51.9 dBFS | −75.7 dBFS |

---

## E2 Statistics of the estimate

![Statistics](figures/fig13_statistics.png)

**Method.** Circular white Gaussian noise through the bit-accurate model with K = N, 94 000 to 1.5 million PSD values
per configuration.

**Result.** 2K P̂ / P should follow a χ² law with 2K degrees of freedom. It does:

| N = K | standard deviation / mean | theory 1/√K | share inside the nominal 95 % interval | largest distance to the χ² distribution function |
|---:|---:|---:|---:|---:|
| 16 | 0.2501 | 0.2500 | 94.98 % | 0.0007 (p = 0.41) |
| 64 | 0.1248 | 0.1250 | 95.00 % | 0.0025 (p = 0.02) |
| 256 | 0.0626 | 0.0625 | 94.98 % | 0.0043 (p = 0.06) |

Short words spoil the interval only when the output level is low. Coverage is back at its nominal value from about
8 LSB for bins k ≥ N/4 and from about 20 LSB for bins N/16 … N/4 − 1, the ones with the −1.5 LSB offset.

**What it means.** Error bars may be attached to the hardware output:
[functional description, section 6](functional_description.md#how-exact-is-one-estimate).

---

## E3 Detection of a weak tone

![Detection](figures/fig14_detection.png)

**Method.** A complex tone in white noise, N = K = 64, false-alarm probability 1 %, 2 000 trials per point. The
threshold of each configuration is taken from its own noise-only output.

**Result.** For 90 % detection a single periodogram needs −8.7 dB signal-to-noise ratio per sample, the 64-fold average
−20.7 dB: averaging buys **12.0 dB**. With W = 16 the hardware model reaches the theoretical curve. Short words add
their noise floor to the noise of the signal and lose 10 log₁₀(1 + floor/noise) dB:

| noise level at the input | −10 dBFS | −20 dBFS | −25 dBFS | −30 dBFS | −35 dBFS |
|---|---:|---:|---:|---:|---:|
| loss at W = 8 | 0.1 dB | 1.3 dB | 3.0 dB | 5.8 dB | 9.7 dB |
| loss at W = 10 | 0.0 dB | 0.0 dB | 0.2 dB | 0.7 dB | 2.2 dB |
| loss at W = 12 | 0.0 dB | 0.0 dB | 0.0 dB | 0.0 dB | 0.2 dB |

(95 % intervals ±0.07 to ±0.1 dB; small negative estimates are shown as 0.0.) Below an output level of 1 LSB, W = 8 at
−25 dBFS and lower, the noise model overestimates the loss, because the rounding error is no longer random.

---

## E4 Estimators at equal record length

![Estimators](figures/fig15_estimators.png)

**Method.** 4 096 samples per estimate, 400 records of two autoregressive processes with known spectra (Percival and
Walden, *Spectral Analysis for Physical Applications*, 1993): AR(2) with 14 dB and AR(4) with 65 dB of range. All
estimators are evaluated at the same 31 frequencies. The measure is the log-spectral distance to the true PSD.

| estimator | AR(2) | AR(4) |
|---|---:|---:|
| periodogram, 4 096 points | 5.94 dB | 7.13 dB |
| Bartlett 256 × 16 | 1.10 dB | 14.7 dB |
| Bartlett 64 × 64, double precision | 0.58 dB | 18.7 dB |
| **R4MDC model, W = 16** | **0.58 dB** | **18.7 dB** |
| R4MDC model, W = 12 | 0.58 dB | 18.8 dB |
| R4MDC model, W = 10 | 0.61 dB | 19.8 dB |
| **Hann window in front of the R4MDC model, W = 16** | **0.54 dB** | **2.5 dB** |
| Welch, Hann 64, 50 % overlap | 0.39 dB | 2.4 dB |

**What it means.**

* For moderate spectra the fixed-point hardware equals double precision, and it is ten times closer to the truth than
  the periodogram of the same record.
* For spectra with a large dynamic range the limit is not the arithmetic but Bartlett's method: the rectangular segments
  leak power from the peaks into the valleys. Multiplying the input by a Hann window (one real coefficient per sample,
  outside the estimator) removes most of it. The hardware stays as it is; divide its output by the mean of w², 0.375.
* Welch's method with overlap extracts more from the same record, at the price of a second pass over every sample. It
  needs twice the FFT throughput.

---

## E5 A real signal: electrocardiogram

![ECG](figures/fig16_ecg.png)

**Method.** Five minutes of ECG, 360 Hz, 11-bit converter: MIT-BIH Arrhythmia Database, record 208
([source and licence](../experiments/data/README.md)). The converter code minus its zero level is the input word;
nothing else is done to the signal. N = 64 gives 26 estimates of 11.4 s each.

**Result.** The input is real, so every frequency can be read at bin k or at bin N − k.

| W = T | log-spectral distance, read at k | read at N − k | excess power above 40 Hz, read at k | read at N − k | noise model for N − k |
|---:|---:|---:|---:|---:|---:|
| 8 | 15.2 dB | 13.0 dB | +4 269 % | +1 874 % | +2 151 % |
| 10 | 6.1 dB | 4.7 dB | +334 % | +135 % | +134 % |
| 12 | 1.00 dB | 0.65 dB | +21.7 % | +7.9 % | +8.4 % |
| 14 | 0.10 dB | 0.08 dB | +1.5 % | +0.5 % | +0.5 % |
| 16 | 0.02 dB | 0.02 dB | +0.1 % | +0.0 % | +0.0 % |

**What it means.**

* An ECG is a hard case: its power falls by three decades between 5 and 100 Hz, and all of it sits in the bins with the
  offset of E1. W = 12 is usable, W = 14 is transparent.
* **For real input read the mirrored bins.** They carry no offset. At W = 12 the excess power is 2.75 times smaller; the
  noise model of E1, derived for random input, predicts 2.76.

---

## E6 Ablation of the arithmetic

![Ablation](figures/fig17_ablation.png)

**Method.** The golden model with selectable decisions, N = 64. The Verilog of the scaler variants
([`r4_butterfly_variants.v`](../experiments/rtl/r4_butterfly_variants.v)) is compared with the Python variants on 4 000
operand sets each. For the cost, the *complete* estimator is synthesised with every variant at W = 16, and each netlist has to
reproduce the FFT beats and PSD bins of its own variant.

| variant | output noise per component | SQNR | LUTs | flip-flops |
|---|---:|---:|---:|---:|
| **the design: ÷4 before the adders, truncated** | 1.58 LSB² | – | 2 550 | 1 794 |
| **design + carry-in on output X₀** | 0.55 LSB² | **+4.6 dB** | **±0** | **±0** |
| ÷4 before the adders, rounded | 0.55 LSB² | +4.6 dB | +144 | +28 |
| ÷4 after the adders, truncated | 0.41 LSB² | +5.9 dB | +184 | +56 |
| ÷4 after the adders, rounded | 0.15 LSB² | +10.3 dB | +237 | +56 |
| design, one more bit (W = T = 17) | | +6.0 dB | +161 | +108 |
| **carry-in and one more bit** | | **+10.6 dB** | **+158** | **+108** |
| design, but products truncated | 1.93 LSB² | −0.9 dB | | |
| design, but no W⁰ bypass | 1.58 LSB² | 0.0 dB | | |
| no scaling, adders wrap | – | useless | | |

(LUT differences below about 10 are noise of the mapper.)

**What it means.**

* Three quarters of the noise is the offset of the truncation, and all of it arises in one butterfly output, X₀, where four
  errors of −3/8 LSB add up to −1.5 LSB. The carry input of its last adder is unused. Setting it to 1 moves the mean to −0.5 LSB:
  the same accuracy as rounding all eight operands, without a LUT or a flip-flop. The sum still cannot overflow.
* One more bit costs about as much per decibel as the best alternative scaler. The carry-in and one more bit together are better *and*
  smaller than rounding after the adders.
* The W⁰ bypass gives exact values in the first column at the price of a multiplexer; the SQNR does not change.

The design in `rtl/src` keeps the plain shift, so that all implementations stay bit-identical to release 1.0.0. The
carry-in is the first of the [extension ideas](extension_ideas.md).

---

## E7 Data and twiddle word length

![Word length map](figures/fig18_word_length_map.png)

**Method.** FFT output SQNR for W = 8 … 18 and T = 5 … 18 bits. The smallest sufficient T is the first one within 0.5 dB
of the value at T = 22.

| W | 8 | 10 | 12 | 14 | 16 | 18 |
|---|---:|---:|---:|---:|---:|---:|
| SQNR limit, N = 64 | 15.7 dB | 27.7 dB | 39.7 dB | 51.8 dB | 63.8 dB | 75.8 dB |
| sufficient T, N = 64 | 5 | 7 | 9 | 10 | 12 | 15 |
| sufficient T, N = 256 | 5 | 6 | 8 | 10 | 11 | 14 |

**What it means.** T = W − 3 is enough in every case. T = W, the choice of most examples here, costs ROM and register
bits but no DSP blocks (a DSP48E1 multiplies 25 × 18 bits). For W = 16 a 13-bit twiddle saves 3 of 16 ROM bits and costs
0.2 dB.

---

## E8 FPGA resources and timing

![Resources](figures/fig19_resources.png)

**Method.** Synthesis for 7-series with Yosys 0.72. Every netlist replaces the RTL in the self-checking test bench and
must reproduce all golden vectors before it is counted. Placement and routing with nextpnr-xilinx on an XC7A100T-1,
target 125 MHz, five seeds per configuration.

**Resources.** [Table in the structural description](structural_description.md#6-fpga-primitives). DSP blocks, shift
register LUTs and RAM LUTs follow closed formulas exactly. One more bit of word length costs 163 LUTs at N = 64; a step
from N = 64 to N = 256 costs one stage, 1 600 LUTs and 12 DSP blocks. No block RAM is used up to N = 256.

**Fabric frequency**, median of five placements (minimum … maximum):

| configuration | release 1.0.0 | release 1.1.0 | |
|---|---:|---:|---:|
| N = 16, W = 16 | 147 MHz (143 … 166) | 152 MHz (144 … 165) | +3 % |
| N = 64, W = 8 | 104 MHz (102 … 112) | 169 MHz (159 … 185) | +63 % |
| N = 64, W = 12 | 99 MHz (91 … 115) | 157 MHz (153 … 166) | +60 % |
| N = 64, W = 16 | 103 MHz (88 … 117) | 154 MHz (143 … 160) | +50 % |
| N = 256, W = 16 | – | 141 MHz (116 … 150) | |

This experiment changed the design. In release 1.0.0 all 15 placements at N = 64 ended in the same path, and it was in the
control, not in the arithmetic: global sample counter → subtractor → 3n adder → twiddle ROM. Two changes removed it:

1. every stage has its own phase counters, preset by the reset, so no subtractor is needed;
2. 3n is a counter that advances by 3, so no adder stands in front of the ROM.

The two changes cost 29 LUTs and 26 flip-flops at N = 64, W = 16, and every output beat is unchanged. Now 16 of the 25
critical paths end in the butterfly adders, where they belong; the other nine are spread over six units, and most of their delay is
routing.

**Limits.** These are fabric paths only. nextpnr-xilinx has no delays for DSP48E1 blocks and cannot place their internal
registers, so the numbers do not replace a timing report. For timing closure run
[`rtl/vivado/synth_artix7.tcl`](../rtl/vivado/synth_artix7.tcl).

**A trap for others who use this flow.** The DSP packing pass of Yosys (seen in 0.33 and 0.72) moves the last adder of
the final butterfly into the pre-adder of the squaring DSP48E1 and leaves the second multiplier operand undefined. The
netlist looks smaller and is wrong. Only the gate-level simulation showed it; `rtl/scripts/synth_yosys.py` works around
it and explains how.

---

## E9 Utilisation and switching activity

![Activity](figures/fig20_activity.png)

**Method.** RTL simulation of 16 frames in steady state, N = 64, W = 16, full-scale input. Counted are the register bits
that change per clock edge, by unit, with and without idle gating. Both runs are compared with the golden vectors.

**Result.** Without gating, butterflies, ROM outputs and products toggle in every cycle, although only one cycle in four
carries data. With `GATE_IDLE = 1` their activity falls to **25 %**, the utilisation of an R4MDC. Over all listed registers
1 246 toggles per clock become 425 (−66 %).

| cost of gating, N = 64, W = 16 | LUTs | flip-flops | DSP | fabric paths |
|---|---:|---:|---:|---|
| from the netlists of E8 | +9 (0.4 %) | +10 | 0 | one more AND in the enable |

**Limits.** Toggles of register bits rank the units and show the effect of the gating. They are not a power figure: no
capacitances, no glitches, no clock tree. Delay lines and the accumulator RAM are not included.

---

## E10 Formal proofs

**Method.** A SAT solver looks for a violation of a property. It may choose any register state at the start and any
inputs. All units checked here are feed-forward, so after a fixed number of cycles (the window) their registers depend on
those inputs only. If no violation exists at the end of the window, the property holds in every cycle of every run.

| property | proved for | window | time |
|---|---|---:|---:|
| The butterfly delivers the exact sums of ⌊x/4⌋; no overflow in W bits | W = 8, 12, 16, 18, 24 | 1 | 9 … 51 s |
| The multiplier rounds half up and saturates correctly for every value the four products can take; the bypass passes x | W/T = 8/8, 12/12, 16/12, 16/16, 18/18, 24/24 | 2 | < 1 s |
| The delay commutator transposes 4 × 4 chunks of D words with 3D + 1 cycles of delay | D = 1, 4, 16, 64 | 6D + 1 | 0.1 … 29 s |
| With `ce = 0` no output of the commutator changes | D = 4 | 1 | < 1 s |

**Negative controls.** A proof that cannot fail proves nothing. Each property is also checked on a copy of the RTL with one
deliberate error (a wrong sign, swapped saturation limits, two swapped switch inputs, an ignored clock enable) and with a
window one cycle too short. All eight checks find a counterexample. They were useful: an early version of the commutator
proof passed on the broken copy as well, because the initial values of the counters had fixed the phase.

**What it does not cover.** The proofs are about the building blocks. That the complete pipeline computes the FFT and the
average is shown by simulation against the golden model, not by proof.
