<h1 align="center">Bartlett Spectral Density Estimator on a Radix-4 MDC FFT</h1>

<p align="center">
  <a href="https://github.com/VKHS/Bartlett-spectral-density-estimator-based-on-R4MDC-FFT/actions/workflows/smoke-test.yml"><img alt="smoke test" src="https://github.com/VKHS/Bartlett-spectral-density-estimator-based-on-R4MDC-FFT/actions/workflows/smoke-test.yml/badge.svg"></a>
  <img alt="Verilog-2005" src="https://img.shields.io/badge/RTL-Verilog--2005-4c7cc4">
  <img alt="Vitis HLS" src="https://img.shields.io/badge/HLS-Vitis%20C%2B%2B14-6a4ce2">
  <img alt="Python" src="https://img.shields.io/badge/model-Python%203-257de0">
  <img alt="MATLAB / Octave" src="https://img.shields.io/badge/model-MATLAB%20%7C%20Octave-f47230">
  <a href="LICENSE"><img alt="MIT license" src="https://img.shields.io/badge/license-MIT-008a17"></a>
</p>

<p align="center">
Hardware, bit-accurate models and verification for<br>
<b>“Hardware Implementation of High Speed Bartlett Spectral Density Estimator Based on R4MDC FFT”</b><br>
A. V. Khalili Sadaghiani and S. Sheikhaei, <i>27th Iranian Conference on Electrical Engineering (ICEE 2019)</i>, pp. 1518–1522 ·
<a href="https://ieeexplore.ieee.org/document/8786645">IEEE Xplore</a>
</p>

<p align="center"><img src="docs/figures/fig01_system_overview.svg" alt="System overview" width="100%"></p>

A non-parametric **power spectral density (PSD) estimator** that computes Bartlett's averaged periodogram in
streaming hardware: one complex sample per clock enters a **radix-4 multi-path delay commutator (R4MDC) FFT**,
and a new PSD of N bins leaves every N² samples. The design rests on one observation from the paper: if
every radix-4 butterfly divides its inputs by four (**modified safe scaling**) and the number of averaged
segments equals the transform length (**K = N**), the safe-scaling factor *is* the Bartlett normalisation.
The estimator is then the FFT engine plus **two added units**, a |·|² unit and an accumulator, with no divider,
no rescaling and no overflow anywhere in the datapath.

This repository implements that architecture four times, **bit-for-bit identical**:

| implementation | where | verified by |
|---|---|---|
| vectorised golden model + streaming delay-commutator model (Python) | [`python/`](python) | 22 unit tests; the reference for everything else |
| MATLAB / GNU Octave model | [`matlab/`](matlab) | every FFT beat and PSD bin against the golden vectors |
| synthesizable Verilog-2005 RTL (parameterised N, W, T) | [`rtl/`](rtl) | self-checking bench: every FFT beat + every PSD bin, random input gaps, latency; mutation-tested |
| Vitis HLS C++ kernel (AXI4-Stream, II = 1) | [`hls/`](hls) | C simulation (g++ or Vitis), also with the input split across many calls |

---

## Contents

- [The idea in three equations](#the-idea-in-three-equations)
- [Architecture](#architecture)
- [Results](#results)
- [Quick start](#quick-start)
- [Interfaces](#interfaces)
- [Verification](#verification)
- [Repository layout](#repository-layout)
- [Documentation](#documentation)
- [Citation](#citation)

---

## The idea in three equations

Bartlett's method splits $x[0 \dots KN-1]$ into $K$ non-overlapping segments of $N$ samples and averages their
periodograms:

$$\hat P_B[k] \;=\; \frac{1}{K}\sum_{i=0}^{K-1}\frac{1}{N}\,\bigl|X_i[k]\bigr|^2, \qquad X_i[k] = \sum_{n=0}^{N-1} x[iN+n]\,e^{-j2\pi nk/N}.$$

The R4MDC has $S=\log_4 N$ radix-4 stages. Dividing every butterfly input by four keeps every intermediate value
inside the input word length (no overflow, no guard bits) and makes the engine return

$$Y_i[k] \;=\; \frac{X_i[k]}{4^S} \;=\; \frac{X_i[k]}{N}.$$

Accumulating $|Y_i[k]|^2$ over $K$ frames gives $\frac{1}{N^2}\sum_i |X_i[k]|^2$, and with **$K=N$** this is exactly
$\frac{1}{KN}\sum_i|X_i[k]|^2=\hat P_B[k]$. In the paper's words, with the number of averaged values equal to the
transform length, the safe-scaled engine delivers the right PSD *without multiplying back* the safe-scaling
division. The accumulator output is the estimate itself, in $|x|^2$ units, with LSB weight $2^{-(2W-2)}$.
Derivations, statistics (bias, variance $\approx P^2/K$, resolution $1/N$) and leakage are in
[`docs/theory.md`](docs/theory.md).

---

## Architecture

### The R4MDC datapath (N = 64)

<p align="center"><img src="docs/figures/fig02_r4mdc_datapath_n64.svg" alt="R4MDC datapath, N = 64" width="100%"></p>

* **Stage 0** splits the serial input into the four butterfly operands with a **tapped delay line**
  ($x[t-3N/4], x[t-N/2], x[t-N/4], x[t]$). It does the same job as the classic R4MDC input commutator with
  delays $3N/4, N/2, N/4$, but needs $3N/4$ words instead of $3N/2$.
* **Every later stage** is preceded by a **delay commutator** (input delays $0, D, 2D, 3D$, a rotating 4×4
  switch, output delays $3D, 2D, D, 0$ with $D = N/4^{s+1}$) that hands the butterfly the elements
  $n, n+D, n+2D, n+3D$ of one sub-transform at the same time.
* Lanes 1–3 of stages $0 \dots S-2$ are multiplied by $W_N^{\,n m 4^s}$: **$3(\log_4 N-1)$ complex multipliers**
  in total, each with its own twiddle ROM; $n = 0$ bypasses the multiplier (exact, since $W^0=1$ is not
  representable in Q1.(T−1)).
* Every butterfly and multiplier is busy $N/4$ of every $N$ cycles (the R4MDC's 25 % utilisation), and the
  frame leaves in $N/4$ beats of four bins: lane $q$, beat $\tau$ carries bin $k = qN/4 + \mathrm{rev}_4(\tau)$.

### Arithmetic units

<p align="center"><img src="docs/figures/fig03_arithmetic_units.svg" alt="Butterfly and twiddle multiplier" width="100%"></p>

After the ÷4 scaler every component lies in $[-2^{W-3}, 2^{W-3}-1]$, and each butterfly output component is a sum
of four of them with at most two negations, so it stays inside $[-2^{W-1}, 2^{W-1}-2]$ **for any input**. The
twiddle multiplier keeps exact products, rounds once (half up) and saturates. Saturation is a guard for inputs
outside the unit circle; in tests it never fires for $|x| \le 0.99$. Proofs and word-length budget: [`docs/fixed_point.md`](docs/fixed_point.md).

### The delay commutator

<p align="center"><img src="docs/figures/fig04_delay_commutator.svg" alt="Delay commutator" width="100%"></p>

The commutator **transposes every 4 × 4 block of D-sample chunks**: lane $p$ arrives carrying sub-transform $p$, and
after $3D+1$ cycles every output time slot holds chunks 0…3 of a single sub-transform. Panel (d) is the
cycle-exact picture for $D=2$; the algebra is in [`docs/architecture.md`](docs/architecture.md).

### Radix-4 DIF signal-flow graph (N = 16)

<p align="center"><img src="docs/figures/fig05_sfg_16point_radix4_dif.svg" alt="16-point radix-4 DIF SFG" width="70%"></p>

### Pipeline timing

<p align="center"><img src="docs/figures/fig06_pipeline_timing.svg" alt="Pipeline timing" width="100%"></p>

Frames stream back to back with no gaps. The first FFT beat appears **N + 4S − 3** clock-enabled cycles after
sample 0. Because the first frame of each estimate **overwrites** the accumulator and the last frame **streams the
PSD out**, there is no clear phase and the next estimate starts in the very next frame.

| N | stages S | complex multipliers | delay storage (complex words) | FFT latency (cycles) | accumulator | samples / estimate | estimates / s at 125 MHz |
|---:|:---:|:---:|---:|---:|---:|---:|---:|
| 16 | 2 | 3 | 24 | 21 | 16 × 36 bit | 256 | 488 281 |
| 64 | 3 | 6 | 108 | 73 | 64 × 38 bit | 4 096 | 30 518 |
| 256 | 4 | 9 | 444 | 269 | 256 × 40 bit | 65 536 | 1 907 |
| 1024 | 5 | 12 | 1 788 | 1 041 | 1024 × 42 bit | 1 048 576 | 119 |

<sub>Closed-form counts of this implementation (W = 16). Delay storage is 7N/4 − 4 words, against 5N/2 − 4 for the classic
input commutator; the FFT latencies were confirmed in RTL simulation for N = 16, 64 and 256. The last column assumes one sample per
clock at the 125 MHz clock rate reported in the paper.</sub>

---

## Results

All curves below come from this repository's **bit-accurate models** (the same integers the RTL and the HLS
kernel produce). They can be regenerated with `python docs/figures/generate_figures.py`.

### PSD estimation

<p align="center"><img src="docs/figures/fig07_psd_estimation.png" alt="PSD estimation" width="100%"></p>

A narrow-band AR(4) process (60 dB dynamic range). The hardware model (orange) lies on top of the double-precision
Bartlett estimate (blue) and removes the variance of the single periodogram (grey). The gap to the true PSD at high
frequencies is the leakage of the rectangular window, a property of Bartlett's method, and it shrinks with N.
Panel (c) shows the arithmetic error of the model against double precision on the same samples.

### Word length

<p align="center"><img src="docs/figures/fig08_word_length.png" alt="Word length" width="100%"></p>

Panel (a) follows the paper's word-length study (its Fig. 6 shows the PSD of a random signal at several word
lengths). Each data bit is worth about 6 dB, and each radix-4 stage of safe scaling costs about 6 dB at the FFT
output:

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

<sub>Complex white input uniform in |x| ≤ 0.95, T = 16, fixed seeds (see `docs/fixed_point.md` for the script).</sub>

### Variance, resolution and the cost of safe scaling

<p align="center"><img src="docs/figures/fig09_variance_resolution.png" alt="Variance and resolution" width="100%"></p>
<p align="center"><img src="docs/figures/fig10_safe_scaling.png" alt="Safe scaling" width="100%"></p>

With K = N, the normalised standard deviation of every bin is $1/\sqrt N$ (Fig. 9a) and the resolution is
$1/N$ (Fig. 9b): a larger transform buys both, at the price of N² samples per estimate. Safe scaling attenuates the
signal by 6 dB per stage while the rounding noise stays at the LSB (Fig. 10a). That is the trade the design makes for
an overflow-free W-bit datapath.

### Cost and rates

<p align="center"><img src="docs/figures/fig11_cost_and_rates.png" alt="Cost and rates" width="100%"></p>

### Reported in the paper

The paper reports a **125 MHz** clock for its implementation on an **Artix-7** FPGA, written in **VHDL**, and
describes the estimator as a modified R4MDC FFT engine with **only two added hardware units**. The RTL here is a new
Verilog implementation of that architecture. [`rtl/vivado/synth_artix7.tcl`](rtl/vivado/synth_artix7.tcl) produces
utilisation, timing and power reports for it at 8 ns (125 MHz).

---

## Quick start

```bash
git clone https://github.com/VKHS/Bartlett-spectral-density-estimator-based-on-R4MDC-FFT.git
cd Bartlett-spectral-density-estimator-based-on-R4MDC-FFT
pip install -r python/requirements.txt          # numpy, scipy, matplotlib, pytest
./smoke_test.sh                                  # everything available on this machine
```

The smoke test generates the golden vectors and then runs every implementation it finds a tool for: Python unit
tests, HLS C simulation (g++), RTL simulation (Icarus Verilog) and the MATLAB/Octave model. It ends with a
PASS / FAIL / SKIP table.

<details>
<summary><b>Python</b></summary>

```python
import numpy as np, sys; sys.path.insert(0, "python")
from bartlett_r4mdc import R4MDCConfig, bartlett_psd_fixed, fixed_to_float
from bartlett_r4mdc.fixed import quantize

cfg = R4MDCConfig(log4n=3, w=16, t=16)                 # N = 64, K = 64
x = 0.9 * np.cos(2 * np.pi * 0.2 * np.arange(cfg.samples_per_psd))
xr, xi = quantize(x, cfg.w), np.zeros(cfg.samples_per_psd, dtype=np.int64)
psd = fixed_to_float(bartlett_psd_fixed(xr, xi, cfg, natural_order=True), cfg)[0]
print(np.argmax(psd[: cfg.n // 2]))                    # -> 13 (0.2 * 64 = 12.8)
```

```bash
python -m pytest -q python/tests                              # 22 tests
python python/scripts/gen_vectors.py --cfg 64:16:16 256:16:16 # golden vectors -> build/vectors
python python/scripts/gen_twiddles.py                         # ROM images (rtl/mem) + HLS header
```
</details>

<details>
<summary><b>Verilog RTL</b></summary>

```bash
rtl/scripts/run_iverilog.sh 64 16 16        # N W T [GAPS]; self-checking, prints PASS
DUMP_VCD=1 rtl/scripts/run_iverilog.sh 16 16 16
vivado -mode batch -source rtl/vivado/synth_artix7.tcl -tclargs 3 16 16 xc7a100tcsg324-1 8.0
```
</details>

<details>
<summary><b>Vitis HLS</b></summary>

```bash
make -C hls N=64 W=16 T=16                   # C simulation with g++ (no Vitis needed)
vitis_hls -f hls/run_hls.tcl -tclargs 3 16 16 xc7a100tcsg324-1 1   # csim, csynth, cosim, export IP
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

## Interfaces

**RTL top: `bartlett_psd_r4mdc`** ([`rtl/src/bartlett_psd_r4mdc.v`](rtl/src/bartlett_psd_r4mdc.v))

| port | dir | width | meaning |
|---|:---:|---|---|
| `clk`, `rst` | in | 1 | clock, synchronous active-high reset |
| `in_valid` | in | 1 | sample valid = **global clock enable** (gaps are absorbed, no back-pressure) |
| `in_re`, `in_im` | in | W | complex sample, Q1.(W−1) two's complement |
| `out_valid` | out | 1 | one clock per PSD beat |
| `out_last` | out | 1 | last of the N/4 beats of an estimate |
| `out_bin` | out | 4·log₂N | lane q at `[q*log2N +: log2N]`: bin index k |
| `out_psd` | out | 4·(2W+log₂N) | lane q at `[q*AW +: AW]`: $\hat P_B[k]$, unsigned, LSB $2^{-(2W-2)}$ |
| `fft_y`, `fft_valid`, `fft_tau` | out | 8W, 1, log₂N−2 | FFT engine tap: 4 lanes {re, im} of $Y=X/N$, beat valid when `in_valid & fft_valid` |

Parameters: `LOG4N` (2…5 → N = 16…1024), `W` (data word length), `T` (twiddle word length), `TW_FILE` (ROM image
`rtl/mem/tw_N<N>_T<T>.mem`).

**HLS top: `bartlett_r4mdc_psd`** ([`hls/src/bartlett_r4mdc_hls.cpp`](hls/src/bartlett_r4mdc_hls.cpp))

```cpp
void bartlett_r4mdc_psd(hls::stream<bsde_sample_t>   &s_in,    // AXI4-Stream {re, im}
                        hls::stream<bsde_psd_beat_t> &m_psd,   // AXI4-Stream, 4 bins per beat + last
                        unsigned n_samples, bool restart);     // AXI4-Lite
```

`r4mdc_fft_stream` exposes the FFT engine alone. Configuration via `-DBSDE_LOG4N=… -DBSDE_W=… -DBSDE_T=…`.

---

## Verification

```
                     python/bartlett_r4mdc  (golden, vectorised)
                                 |
              gen_vectors.py --> in / exp_fft / exp_psd / exp_bin  (+ twiddle ROM image)
                 |                 |                    |                      |
       r4mdc_stream.py     hls/tb (g++ | Vitis)   rtl/tb (iverilog)    matlab/smoke_test_matlab
       delay commutators   FFT tap + PSD + calls  FFT tap + PSD + gaps  ROM + FFT + PSD + bins
```

* **Everything is compared bit for bit**: every FFT output beat of every frame, every PSD bin of every estimate,
  bin indices, `last` flags and the FFT latency (N + 4S − 3).
* The stimulus has **two estimates**. The first is random inside the unit circle (the safe-scaling operating range).
  The second puts half of its samples on full-scale corners outside the unit circle, so the twiddle saturation logic
  and the accumulator restart are exercised as well.
* The RTL bench drops `in_valid` pseudo-randomly (about one cycle in eight) to exercise the clock-enable path, and the HLS
  bench also feeds the input split over many calls.
* [`rtl/scripts/mutation_test.py`](rtl/scripts/mutation_test.py) injects nine typical design errors (butterfly sign,
  logical vs arithmetic shift, switch mapping, rounding constant, saturation polarity, schedule offset, bin
  reversal, accumulator restart, twiddle bypass). The bench must catch every one of them.
* CI ([`.github/workflows/smoke-test.yml`](.github/workflows/smoke-test.yml)) runs the full smoke test with Icarus
  Verilog, g++ and GNU Octave on every push.

Details: [`docs/verification.md`](docs/verification.md).

---

## Repository layout

```
├── python/                      bit-accurate models
│   ├── bartlett_r4mdc/          config, fixed, twiddle, fft_r4mdc, r4mdc_stream, bartlett, timing, signals, vectors
│   ├── scripts/                 gen_vectors.py, gen_twiddles.py
│   └── tests/                   pytest suite
├── matlab/                      r4_fft_safe.m, bartlett_psd_fixed.m, smoke_test_matlab.m, demo_bartlett_r4mdc.m, ...
├── rtl/
│   ├── src/                     bartlett_psd_r4mdc (top), r4mdc_fft, r4mdc_stage0, r4mdc_stage, delay_commutator,
│   │                            r4_butterfly, r4_twiddle_stage, cmul_twiddle, twiddle_rom, delay_line, bartlett_accumulator
│   ├── tb/                      tb_bartlett_psd_r4mdc.v (self-checking)
│   ├── mem/                     twiddle ROM images tw_N<N>_T<T>.mem
│   ├── scripts/                 run_iverilog.sh, mutation_test.py
│   └── vivado/                  synth_artix7.tcl, bartlett_psd_125mhz.xdc
├── hls/
│   ├── include/                 bartlett_r4mdc_hls.h, hls_compat.h, ap_compat/ (g++ stand-ins for ap_int, hls::stream)
│   ├── src/ tb/ generated/      kernel, C test bench, per-multiplier twiddle ROMs
│   ├── Makefile                 g++ C simulation
│   └── run_hls.tcl              Vitis HLS: csim / csynth / cosim / export
├── docs/                        theory, architecture, fixed point, verification, HLS notes + figures/ (generator)
├── smoke_test.sh  Makefile  CITATION.cff  LICENSE
```

---

## Documentation

| document | contents |
|---|---|
| [`docs/theory.md`](docs/theory.md) | Bartlett's method, bias, variance and resolution, leakage, safe scaling, the K = N identity, radix-4 DIF and digit reversal |
| [`docs/architecture.md`](docs/architecture.md) | R4MDC microarchitecture, delay-commutator algebra, closed-form schedule, control, accumulator, resources |
| [`docs/fixed_point.md`](docs/fixed_point.md) | formats, overflow proof, twiddle quantisation, rounding and saturation, accumulator width, DC offset, SQNR |
| [`docs/verification.md`](docs/verification.md) | bit-exact chain, vector formats, smoke test, CI, mutation testing |
| [`docs/hls.md`](docs/hls.md) | HLS kernel structure, pragmas, interfaces, running Vitis HLS |

---

## Citation

If you use this work, please cite the paper:

```bibtex
@inproceedings{KhaliliSadaghiani2019Bartlett,
  author    = {Khalili Sadaghiani, Abdolvahab and Sheikhaei, Samad},
  title     = {Hardware Implementation of High Speed {Bartlett} Spectral Density Estimator Based on {R4MDC} {FFT}},
  booktitle = {2019 27th Iranian Conference on Electrical Engineering (ICEE)},
  address   = {Yazd, Iran},
  pages     = {1518--1522},
  year      = {2019},
  publisher = {IEEE},
  url       = {https://ieeexplore.ieee.org/document/8786645}
}
```

Software citation metadata: [`CITATION.cff`](CITATION.cff).

## License

[MIT](LICENSE) © Abdolvahab Khalili Sadaghiani
