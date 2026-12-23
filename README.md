<h1 align="center">Bartlett Spectral Density Estimator on a Radix-4 MDC FFT</h1>

<p align="center">
<b>A streaming power-spectrum core for FPGAs.</b><br>
One complex sample per clock goes in, a calibrated power spectral density comes out. No divider, no overflow, no dead time.
</p>

<p align="center">
  <a href="https://github.com/VKHS/Bartlett-spectral-density-estimator-based-on-R4MDC-FFT/actions/workflows/smoke-test.yml"><img alt="smoke test" src="https://github.com/VKHS/Bartlett-spectral-density-estimator-based-on-R4MDC-FFT/actions/workflows/smoke-test.yml/badge.svg"></a>
  <a href="https://vkhs.github.io/Bartlett-spectral-density-estimator-based-on-R4MDC-FFT/demo/"><img alt="demo in the browser" src="https://img.shields.io/badge/demo-in%20the%20browser-257de0"></a>
  <a href="https://colab.research.google.com/github/VKHS/Bartlett-spectral-density-estimator-based-on-R4MDC-FFT/blob/main/notebooks/quickstart.ipynb"><img alt="Open in Colab" src="https://colab.research.google.com/assets/colab-badge.svg"></a>
  <a href="https://doi.org/10.1109/IranianCEE.2019.8786645"><img alt="DOI" src="https://img.shields.io/badge/DOI-10.1109%2FIranianCEE.2019.8786645-e4611f"></a>
  <a href="LICENSE"><img alt="MIT license" src="https://img.shields.io/badge/license-MIT-008a17"></a>
</p>

<p align="center"><img src="docs/figures/hero.gif" alt="Animation: samples move through delay line, butterflies and delay commutator while the averaged spectrum converges" width="100%"></p>
<p align="center"><sub>Every position in this animation is read from the registers of the Verilog design (N = 16). The curve is the output of the hardware model while it averages.</sub></p>

<table>
<tr><td><b>Rate</b></td><td>one complex sample per clock, frames and estimates back to back</td></tr>
<tr><td><b>Size</b></td><td>N = 64, 16 bits: <b>2 547 LUTs, 1 794 flip-flops, 32 DSP blocks, no block RAM</b> (7-series, Yosys netlist, simulated)</td></tr>
<tr><td><b>Range</b></td><td>N = 16, 64, 256, 1024 · 4 to 24 data bits · 4 to 24 coefficient bits</td></tr>
<tr><td><b>Interfaces</b></td><td>plain valid / clock enable, or <b>AXI4-Stream</b> with back-pressure</td></tr>
<tr><td><b>Accuracy</b></td><td>12 bits reach the error of a double-precision Bartlett estimate on AR test spectra; the noise floor is known in closed form</td></tr>
<tr><td><b>Implementations</b></td><td><b>Verilog, Vitis HLS, Python, MATLAB / Octave, JavaScript</b>, all returning the same integers</td></tr>
<tr><td><b>Checked by</b></td><td>bit-exact benches, simulated netlists, formal proofs of the building blocks, 14 of 14 injected bugs found</td></tr>
</table>

This is the companion repository of the paper **“Hardware Implementation of High Speed Bartlett Spectral Density Estimator Based
on R4MDC FFT”** by A. V. Khalili Sadaghiani and S. Sheikhaei, *27th Iranian Conference on Electrical Engineering (ICEE 2019)*,
pp. 1518–1522 ([IEEE Xplore](https://ieeexplore.ieee.org/document/8786645)).

---

## Try it

**In the browser, nothing to install.** [The demo](https://vkhs.github.io/Bartlett-spectral-density-estimator-based-on-R4MDC-FFT/demo/)
runs a bit-exact model on test signals, on an electrocardiogram or on your own signal, and steps through the pipeline clock by clock.
It also works offline: open `docs/demo/index.html` in a clone, no server needed.

**In Python.** `hardware_psd` is used like `scipy.signal.welch` and returns what the FPGA would return:

```bash
pip install "git+https://github.com/VKHS/Bartlett-spectral-density-estimator-based-on-R4MDC-FFT.git#subdirectory=python"
```

```python
import numpy as np
from bartlett_r4mdc import hardware_psd

fs = 1000.0
t = np.arange(40960) / fs
x = 0.5 * np.sin(2 * np.pi * 120 * t) + 0.01 * np.random.default_rng(0).normal(size=t.size)
f, pxx = hardware_psd(x, fs, nperseg=64, w=12)      # 64-point transform, 12-bit hardware
print(f[np.argmax(pxx)])                            # 125.0 (bins are 15.6 Hz wide)
```

**Everything on your machine.** The smoke test runs every implementation for which it finds a tool:

```bash
git clone https://github.com/VKHS/Bartlett-spectral-density-estimator-based-on-R4MDC-FFT.git
cd Bartlett-spectral-density-estimator-based-on-R4MDC-FFT
pip install -r python/requirements.txt
./smoke_test.sh                                     # Python, HLS, Verilog, AXI, MATLAB/Octave, JavaScript
```

## Use it in your design

Add `rtl/src/*.v` and one coefficient table from [`rtl/mem`](rtl/mem) to your project:

```verilog
bartlett_psd_axis #(
    .LOG4N(3), .W(16), .T(16),                      // N = 4^3 = 64, 16-bit samples and coefficients
    .TW_FILE("tw_N64_T16.mem")
) u_psd (
    .aclk(clk), .aresetn(resetn),
    .s_axis_tdata({im, re}), .s_axis_tvalid(x_valid), .s_axis_tready(x_ready), .s_axis_tlast(x_last),
    .m_axis_tdata(psd),      .m_axis_tvalid(p_valid), .m_axis_tready(p_ready), .m_axis_tlast(p_last),
    .m_axis_tuser(bin)                              // bin 0 ... N-1 in natural order
);
```

With FuseSoC: `fusesoc library add bartlett_psd https://github.com/VKHS/Bartlett-spectral-density-estimator-based-on-R4MDC-FFT`, then
`fusesoc run --target=sim vkhs:dsp:bartlett_psd_r4mdc`. Three rules save time later:

1. connect a b-bit converter left-aligned to **W ≥ b + 2** bits, because the first operation divides by four;
2. for a **real** input read bin N − k instead of k: same spectrum, no rounding offset;
3. for spectra with more than 30 dB of range put a **Hann window** in front. The core stays as it is.

Units, confidence intervals and a calibration snippet: [functional description](docs/functional_description.md#6-reading-the-output).

---

## Contents

[How it works](#how-it-works) · [Structure](#structure) · [Function](#function) · [Experiments](#experiments) · [Interfaces](#interfaces) ·
[Verification](#verification) · [More commands](#more-commands) · [Repository layout](#repository-layout) · [Documentation](#documentation) ·
[Build on it](#build-on-it) · [Citation](#citation)

---

## How it works

Bartlett's method splits $x[0 \dots KN-1]$ into $K$ segments of $N$ samples and averages their periodograms:

```math
\hat P_B[k] \;=\; \frac{1}{K}\sum_{i=0}^{K-1}\frac{1}{N}\,\bigl|X_i[k]\bigr|^2, \qquad X_i[k] = \sum_{n=0}^{N-1} x[iN+n]\,e^{-j2\pi nk/N}.
```

A radix-4 FFT has $S=\log_4 N$ stages. Dividing every butterfly input by four (*safe scaling*) keeps all values inside the word
and makes the engine return

```math
Y_i[k] \;=\; \frac{X_i[k]}{4^S} \;=\; \frac{X_i[k]}{N}.
```

Accumulating $|Y_i[k]|^2$ over $K$ frames gives $\frac{1}{N^2}\sum_i |X_i[k]|^2$, and with **$K=N$** this is exactly
$\frac{1}{KN}\sum_i|X_i[k]|^2=\hat P_B[k]$. This is the observation behind the paper: if the number of averaged segments equals the
transform length, the scaling that prevents overflow *is* the normalisation of the estimator. The hardware is an FFT engine
plus two units, a |·|² unit and an accumulator. The accumulator output is the estimate itself, with LSB weight $2^{-(2W-2)}$.
Derivations and statistics: [`docs/theory.md`](docs/theory.md).

<p align="center"><img src="docs/figures/fig01_system_overview.svg" alt="System overview" width="100%"></p>

---

## Structure

### The R4MDC datapath (N = 64)

<p align="center"><img src="docs/figures/fig02_r4mdc_datapath_n64.svg" alt="R4MDC datapath, N = 64" width="100%"></p>

* **Stage 0** takes the four butterfly operands from a **tapped delay line** ($x[t-3N/4], x[t-N/2], x[t-N/4], x[t]$). It does the
  same job as the classic input commutator with $3N/4$ words instead of $3N/2$.
* **Every later stage** begins with a **delay commutator** (input delays $0, D, 2D, 3D$, a rotating 4×4 switch, output delays
  $3D, 2D, D, 0$ with $D = N/4^{s+1}$) that hands the butterfly the elements $n, n+D, n+2D, n+3D$ of one sub-transform at the
  same time.
* Lanes 1–3 of stages $0 \dots S-2$ are multiplied by $`W_N^{\,n m 4^s}`$: **$3(\log_4 N-1)$ complex multipliers**, each with
  its own coefficient ROM. For $n = 0$ the multiplier is bypassed, because $W^0=1$ does not fit into Q1.(T−1).
* The frame leaves in $N/4$ beats of four bins: lane $q$, beat $\tau$ carries bin $k = qN/4 + \mathrm{rev}_4(\tau)$.

### Module tree with resources

<p align="center"><img src="docs/figures/fig21_hierarchy.svg" alt="Module tree with FPGA resources" width="100%"></p>

### Arithmetic units

<p align="center"><img src="docs/figures/fig03_arithmetic_units.svg" alt="Butterfly and twiddle multiplier" width="100%"></p>

After the ÷4 scaler every component lies in $[-2^{W-3}, 2^{W-3}-1]$, and each butterfly output component is a sum of four of them,
so it stays inside $[-2^{W-1}, 2^{W-1}-2]$ **for any input**. The twiddle multiplier keeps exact products, rounds once and
saturates. Both statements are [formally proved](docs/experiments.md#e10-formal-proofs). Word-length budget:
[`docs/fixed_point.md`](docs/fixed_point.md).

### The delay commutator

<p align="center"><img src="docs/figures/fig04_delay_commutator.svg" alt="Delay commutator" width="100%"></p>

The commutator **transposes every 4 × 4 block of D-sample chunks**: lane $p$ arrives carrying sub-transform $p$, and after $3D+1$
cycles every output time slot holds chunks 0…3 of a single sub-transform.

Registers, memories, word formats, FPGA primitives, a comparison with other pipeline FFTs and what limits the clock:
[**structural description**](docs/structural_description.md).

---

## Function

### One frame, number by number

<p align="center"><img src="docs/figures/fig23_walkthrough.svg" alt="Register contents of one frame, N = 16" width="100%"></p>

Two complex tones at bins 3 and 9 enter a 16-point, 12-bit version of the core. The tables are register contents of the Verilog
design. Follow them from the samples to the two peaks: [explanation step by step](docs/functional_description.md#2-one-frame-number-by-number).

### Pipeline timing

<p align="center"><img src="docs/figures/fig06_pipeline_timing.svg" alt="Pipeline timing" width="100%"></p>

The first FFT beat appears **N + 4S − 3** enabled cycles after sample 0. The first frame of each estimate **overwrites** the
accumulator and the last frame **streams the PSD out**, so there is no clear phase and the next estimate starts in the next cycle.

| N | stages S | complex multipliers | delay storage (complex words) | FFT latency (cycles) | accumulator | samples / estimate | estimates / s at 125 MHz |
|---:|:---:|:---:|---:|---:|---:|---:|---:|
| 16 | 2 | 3 | 24 | 21 | 16 × 36 bit | 256 | 488 281 |
| 64 | 3 | 6 | 108 | 73 | 64 × 38 bit | 4 096 | 30 518 |
| 256 | 4 | 9 | 444 | 269 | 256 × 40 bit | 65 536 | 1 907 |
| 1024 | 5 | 12 | 1 788 | 1 041 | 1024 × 42 bit | 1 048 576 | 119 |

<sub>W = 16. Delay storage is 7N/4 − 4 words, against 5N/2 − 4 with the classic input commutator. The latencies are confirmed in RTL simulation
for all four lengths. 125 MHz is the clock rate reported in the paper for its VHDL implementation on an Artix-7.</sub>

Start-up, input gaps, end of a stream, control signals and how to read the output:
[**functional description**](docs/functional_description.md).

---

## Experiments

Ten experiments, each with a script, result tables and a figure. The arithmetic ones use the bit-accurate model, the others the
Verilog itself. Everything is explained in [**docs/experiments.md**](docs/experiments.md).

| | question | answer |
|---|---|---|
| [E1](docs/experiments.md#e1-arithmetic-noise-floor) | Where does the rounding noise go? | into a flat floor and an offset staircase over the lowest quarter of the bins; one formula predicts both |
| [E2](docs/experiments.md#e2-statistics-of-the-estimate) | Do confidence intervals hold? | yes: 95.0 % coverage at a nominal 95 % |
| [E3](docs/experiments.md#e3-detection-of-a-weak-tone) | How weak a tone is found? | 12 dB weaker than with one periodogram (N = K = 64) |
| [E4](docs/experiments.md#e4-estimators-at-equal-record-length) | Periodogram, Bartlett, Welch, this core? | equal to double-precision Bartlett from 12 bits; a Hann window in front cuts the error for a 65 dB spectrum from 18.7 to 2.5 dB |
| [E5](docs/experiments.md#e5-a-real-signal-electrocardiogram) | Does it work on a recorded signal? | 12 bits stay within 0.65 dB of double precision on five minutes of ECG |
| [E6](docs/experiments.md#e6-ablation-of-the-arithmetic) | Which arithmetic decision matters? | the scaler; one carry bit in one adder gives 4.6 dB for no hardware |
| [E7](docs/experiments.md#e7-data-and-twiddle-word-length) | How many coefficient bits? | T = W − 3 |
| [E8](docs/experiments.md#e8-fpga-resources-and-timing) | What does it cost? | 163 LUTs per bit and 1 600 LUTs per stage around N = 64; about 150 MHz in the fabric of an XC7A100T-1 |
| [E9](docs/experiments.md#e9-utilisation-and-switching-activity) | What do idle units do? | they toggle in vain in 3 of 4 cycles; `GATE_IDLE` stops that for 9 LUTs |
| [E10](docs/experiments.md#e10-formal-proofs) | Is the RTL right for *all* inputs? | butterfly, rounding and commutator are proved |

### A recorded electrocardiogram through the core

<p align="center"><img src="docs/figures/fig16_ecg.png" alt="ECG spectrum at several word lengths" width="100%"></p>

### Compared with other estimators

<p align="center"><img src="docs/figures/fig15_estimators.png" alt="Estimators at equal record length" width="100%"></p>

### Resources and timing

<p align="center"><img src="docs/figures/fig19_resources.png" alt="FPGA resources and fabric frequency" width="100%"></p>

<sub>Open-source flow: Yosys, every netlist simulated against the golden vectors, nextpnr-xilinx for the fabric paths. DSP-internal delays are not
modelled there; <a href="rtl/vivado/synth_artix7.tcl">rtl/vivado/synth_artix7.tcl</a> produces the Vivado reports.</sub>

<details>
<summary><b>More model results: PSD of an AR process, word length, variance, resolution, cost of safe scaling</b></summary>

<p align="center"><img src="docs/figures/fig07_psd_estimation.png" alt="PSD estimation" width="100%"></p>

A narrow-band AR(4) process (60 dB dynamic range). The hardware model lies on top of the double-precision Bartlett estimate and
removes the variance of the single periodogram. The gap to the true PSD at high frequencies is the leakage of the
rectangular segments, a property of Bartlett's method.

<p align="center"><img src="docs/figures/fig08_word_length.png" alt="Word length" width="100%"></p>

Each data bit is worth about 6 dB, and each radix-4 stage of safe scaling costs about 6 dB at the FFT output:

| FFT-output SQNR (dB) | N = 16 | N = 64 | N = 256 | N = 1024 |
|---|---:|---:|---:|---:|
| W = 8 | 22.3 | 15.6 | 9.5 | 3.4 |
| W = 12 | 46.3 | 39.7 | 33.5 | 27.4 |
| W = 16 | 70.4 | 63.8 | 57.6 | 51.5 |
| W = 18 | 82.3 | 75.8 | 69.6 | 63.5 |

| PSD SQNR (dB) vs double, same samples | N = 16 | N = 64 | N = 256 |
|---|---:|---:|---:|
| W = 8 | 28.2 | 23.7 | 11.3 |
| W = 12 | 56.4 | 55.7 | 54.0 |
| W = 16 | 80.1 | 79.4 | 78.5 |

<sub>Complex white input uniform in |x| ≤ 0.95, T = 16, fixed seeds (script in <code>docs/fixed_point.md</code>).</sub>

<p align="center"><img src="docs/figures/fig09_variance_resolution.png" alt="Variance and resolution" width="100%"></p>
<p align="center"><img src="docs/figures/fig10_safe_scaling.png" alt="Safe scaling" width="100%"></p>
<p align="center"><img src="docs/figures/fig11_cost_and_rates.png" alt="Cost and rates" width="100%"></p>

With K = N the normalised standard deviation of every bin is $1/\sqrt N$ and the resolution is $1/N$: a larger transform buys
both, at the price of N² samples per estimate.
</details>

---

## Interfaces

**AXI4-Stream: `bartlett_psd_axis`** ([source](rtl/src/bartlett_psd_axis.v))

| signal | meaning |
|---|---|
| `s_axis_tdata` | `{im, re}`, each sign-extended to whole bytes, real part low; Q1.(W−1) |
| `s_axis_tready` | goes low while the previous estimate has not been read, and during the flush after `tlast`; no sample is lost |
| `s_axis_tlast` | optional: ends a record. The wrapper empties the pipeline, delivers all complete estimates and restarts |
| `m_axis_tdata` | $\hat P_B[k]$, unsigned, 64 bits, LSB $2^{-(2W-2)}$ |
| `m_axis_tuser`, `m_axis_tlast` | bin index k = 0 … N−1 in natural order; last bin |

**Native: `bartlett_psd_r4mdc`** ([source](rtl/src/bartlett_psd_r4mdc.v)), four bins per beat, smallest and without buffer

| port | dir | width | meaning |
|---|:---:|---|---|
| `clk`, `rst` | in | 1 | clock, synchronous active-high reset |
| `in_valid` | in | 1 | sample valid = **clock enable of the whole core**; gaps of any length are allowed |
| `in_re`, `in_im` | in | W | complex sample, Q1.(W−1) two's complement |
| `out_valid`, `out_last` | out | 1 | one clock per PSD beat; last of the N/4 beats of an estimate |
| `out_bin` | out | 4·log₂N | lane q at `[q*log2N +: log2N]`: bin index k |
| `out_psd` | out | 4·(2W+log₂N) | lane q at `[q*AW +: AW]`: $\hat P_B[k]$, unsigned, LSB $2^{-(2W-2)}$ |
| `fft_y`, `fft_valid`, `fft_tau` | out | 8W, 1, log₂N−2 | the FFT output $Y=X/N$, four lanes `{re, im}`; valid when `in_valid & fft_valid` |

| parameter | values | meaning |
|---|---|---|
| `LOG4N` | 2 … 5 | N = 16, 64, 256, 1024 |
| `W`, `T` | 4 … 24 | data and coefficient word length |
| `TW_FILE` | file | `rtl/mem/tw_N<N>_T<T>.mem`, others with `python/scripts/gen_twiddles.py --mem N:T` |
| `GATE_IDLE` | 0, 1 | 1 stops butterflies and multipliers while they have no operands; the results are identical |

**HLS: `bartlett_r4mdc_psd`** ([source](hls/src/bartlett_r4mdc_hls.cpp)), configured with `-DBSDE_LOG4N=… -DBSDE_W=… -DBSDE_T=…`

```cpp
void bartlett_r4mdc_psd(hls::stream<bsde_sample_t>   &s_in,    // AXI4-Stream {re, im}
                        hls::stream<bsde_psd_beat_t> &m_psd,   // AXI4-Stream, 4 bins per beat + last
                        unsigned n_samples, bool restart);     // AXI4-Lite
```

---

## Verification

```
                                  Python model (reference)
                                             |
                  gen_vectors.py --> in / exp_fft / exp_psd / exp_bin / twiddle ROM
         +-------------+--------------+------+-------+----------------+----------------+
         |             |              |              |                |                |
      HLS C sim     Verilog core   AXI wrapper    7-series         MATLAB /        browser model
      (g++, Vitis)  (Icarus,       (Icarus)       netlist          Octave          (JavaScript)
                    Verilator)                    (Yosys)
```

* **Every output bit is compared**: each FFT beat of each frame, each PSD bin, bin indices, `last` flags and the latency, with
  random gaps in the input.
* The stimulus has **two estimates**, the second partly outside the unit circle, so saturation and the restart of the
  accumulator are exercised as well.
* **Netlists are simulated, not only counted.** That is how a wrong optimisation of the synthesis tool was found
  ([E8](docs/experiments.md#e8-fpga-resources-and-timing)).
* **Formal proofs** cover butterfly, multiplier rounding and delay commutator for all inputs; every proof has a broken copy on
  which it must fail.
* [`mutation_test.py`](rtl/scripts/mutation_test.py) injects 14 typical design errors. The benches find every one.
* CI repeats these checks on every push.

Details: [`docs/verification.md`](docs/verification.md).

---

## More commands

<details>
<summary><b>Verilog RTL</b></summary>

```bash
rtl/scripts/run_iverilog.sh 64 16 16              # N W T [GAPS] [GATE_IDLE]; self-checking, prints PASS
rtl/scripts/run_axis.sh 64 16 16                  # AXI4-Stream wrapper
rtl/scripts/run_verilator.sh 1024 16 16           # large transforms
DUMP_VCD=1 rtl/scripts/run_iverilog.sh 16 16 16   # waveforms
python rtl/scripts/synth_yosys.py --cfg 64:16:16 --blocks        # resources per block, netlist simulated
python rtl/scripts/run_formal.py                                 # proofs
vivado -mode batch -source rtl/vivado/synth_artix7.tcl -tclargs 3 16 16 xc7a100tcsg324-1 8.0
```
</details>

<details>
<summary><b>Vitis HLS</b></summary>

```bash
make -C hls N=64 W=16 T=16                        # C simulation with g++ (no Vitis needed)
vitis_hls -f hls/run_hls.tcl -tclargs 3 16 16 xc7a100tcsg324-1 1   # csim, csynth, cosim, export IP
```
</details>

<details>
<summary><b>Python</b></summary>

```bash
python -m pytest -q python/tests                              # 38 tests
python python/scripts/gen_vectors.py --cfg 64:16:16 256:16:16 # golden vectors -> build/vectors
python python/scripts/gen_twiddles.py                         # ROM images (rtl/mem) + HLS header
python experiments/run_all.py --quick                         # checks of all experiments
```

```python
from bartlett_r4mdc import R4MDCConfig, bartlett_psd_fixed, fixed_to_float
from bartlett_r4mdc.fixed import quantize                     # integers in, integers out, as in the hardware
cfg = R4MDCConfig(log4n=3, w=16, t=16)
acc = bartlett_psd_fixed(quantize(x.real, 16), quantize(x.imag, 16), cfg, natural_order=True)
psd = fixed_to_float(acc, cfg)
```
</details>

<details>
<summary><b>MATLAB / GNU Octave</b></summary>

```matlab
cd matlab
ok = smoke_test_matlab()          % bit-exact against build/vectors/*
demo_bartlett_r4mdc               % AR(4) PSD and word-length figures
cfg = r4mdc_config(64, 16, 16);
P   = bartlett_psd_fixed(complex(xq_re, xq_im), cfg, true) / 2^cfg.psd_frac_bits;
```
</details>

---

## Repository layout

```
├── rtl/
│   ├── src/          Verilog-2005; tops: bartlett_psd_axis (AXI4-Stream), bartlett_psd_r4mdc (native)
│   ├── tb/           self-checking benches, small golden set vectors_n16/
│   ├── formal/       properties for the SAT solver
│   ├── mem/          coefficient tables tw_N<N>_T<T>.mem
│   ├── scripts/      simulation, synthesis, place and route, proofs, mutation test
│   └── vivado/       synth_artix7.tcl, bartlett_psd_125mhz.xdc
├── hls/              Vitis HLS kernel, C test bench, g++ stand-ins for ap_int and hls::stream
├── python/           bartlett_r4mdc: bit-accurate model, hardware_psd, noise model, golden vectors
├── matlab/           bit-accurate model for MATLAB and GNU Octave
├── experiments/      e01 ... e10, result tables, ECG excerpt
├── notebooks/        quickstart.ipynb
├── docs/             text, figures/ with their generators, demo/ (browser)
├── bartlett_psd_r4mdc.core                          FuseSoC
└── smoke_test.sh  Makefile  CONTRIBUTING.md  CHANGELOG.md  CITATION.cff  LICENSE
```

---

## Documentation

| document | contents |
|---|---|
| [`docs/theory.md`](docs/theory.md) | Bartlett's method, bias, variance and resolution, leakage, safe scaling, the K = N identity, radix-4 DIF and digit reversal |
| [`docs/architecture.md`](docs/architecture.md) | R4MDC microarchitecture, delay-commutator algebra, closed-form schedule, control, accumulator |
| [`docs/structural_description.md`](docs/structural_description.md) | modules, connections, registers, memories, word formats, FPGA primitives, comparison with other pipeline FFTs |
| [`docs/functional_description.md`](docs/functional_description.md) | one frame number by number, control signals, start-up, gaps, end of stream, units, confidence intervals, choice of parameters |
| [`docs/fixed_point.md`](docs/fixed_point.md) | formats, overflow proof, twiddle quantisation, rounding and saturation, systematic error, SQNR |
| [`docs/experiments.md`](docs/experiments.md) | the ten experiments |
| [`docs/verification.md`](docs/verification.md) | bit-exact chain, vector formats, benches, mutation test, proofs, CI |
| [`docs/hls.md`](docs/hls.md) | HLS kernel structure, pragmas, interfaces, running Vitis HLS |
| [`docs/extension_ideas.md`](docs/extension_ideas.md) | what to build next, with starting points |

---

## Build on it

The repository is made to be forked: golden vectors for any configuration, a bench that finds mistakes, synthesis with a checked
netlist. Some starting points from the [list of extension ideas](docs/extension_ideas.md):

| effort | idea |
|---|---|
| an evening | the free carry bit of E6 (+4.6 dB) · a report from Vivado or from your board · another FPGA family |
| a weekend | a window in front · Welch with overlap · cross-spectrum and coherence · a PYNQ system |
| a project or thesis | four samples per clock · a radix-2² SDF engine behind the same ports · N at run time |

Questions, board results and pull requests are welcome: [CONTRIBUTING.md](CONTRIBUTING.md). If the core or the explanations help you,
a ⭐ makes the repository easier to find for others.

---

## Citation

```bibtex
@inproceedings{KhaliliSadaghiani2019Bartlett,
  author    = {Khalili Sadaghiani, Abdolvahab and Sheikhaei, Samad},
  title     = {Hardware Implementation of High Speed {Bartlett} Spectral Density Estimator Based on {R4MDC} {FFT}},
  booktitle = {2019 27th Iranian Conference on Electrical Engineering (ICEE)},
  address   = {Yazd, Iran},
  pages     = {1518--1522},
  year      = {2019},
  publisher = {IEEE},
  doi       = {10.1109/IranianCEE.2019.8786645}
}
```

Software citation metadata: [`CITATION.cff`](CITATION.cff).

## License

[MIT](LICENSE) © Abdolvahab Khalili Sadaghiani. The ECG excerpt in `experiments/data` keeps its
[own licence](experiments/data/README.md) (ODC-By 1.0).
