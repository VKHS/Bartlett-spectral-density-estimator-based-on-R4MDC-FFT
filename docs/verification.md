# Verification

Every implementation is checked against **one golden model**,
[`python/bartlett_r4mdc/fft_r4mdc.py`](../python/bartlett_r4mdc/fft_r4mdc.py) +
[`bartlett.py`](../python/bartlett_r4mdc/bartlett.py), **bit for bit**: no tolerances anywhere.

```
                          golden model (vectorised numpy, exact int64)
                                          |
             python/scripts/gen_vectors.py --cfg N:W:T  -> build/vectors/N<N>_W<W>_T<T>/
                                          |
   +---------------+----------------+-----+-----------+------------------+------------------+
   |               |                |                 |                  |                  |
 r4mdc_stream.py  hls/tb          rtl/tb            synthesised        matlab/smoke_      docs/demo/
 delay-commutator (C simulation)  core and AXI4-    7-series netlist   test_matlab.m      test_model.js
 dataflow model                   Stream wrapper    in the same bench  (MATLAB, Octave)   (JavaScript)
```

Simulation with vectors shows that the RTL is right for these inputs. Two further methods cover what vectors cannot:
[formal proofs](#6-formal-proofs) of the building blocks for all inputs, and [mutation tests](#4-mutation-testing) that
check the benches themselves.

---

## 1. Golden vectors

[`python/bartlett_r4mdc/vectors.py`](../python/bartlett_r4mdc/vectors.py) writes, per configuration:

| file | content | used by |
|---|---|---|
| `in.mem` / `in.txt` | stimulus, `{re, im}` hex / signed decimal | RTL / HLS, MATLAB |
| `exp_fft.mem` / `exp_fft.txt` | every FFT beat of every frame: lane q at `[q*2W +: 2W]` / `frame tau lane re im` | RTL / HLS, MATLAB |
| `exp_psd.mem` / `exp_psd.txt` | every PSD beat of every estimate: lane q at `[q*AW +: AW]` / `estimate tau lane bin psd` | RTL / HLS, MATLAB |
| `exp_bin.mem` | bin index of every lane of the N/4 beats | RTL |
| `tw_N<N>_T<T>.mem` | twiddle ROM image | RTL (as `twiddle.mem`), MATLAB (cross-check) |
| `meta.json` | parameters, sizes, latency, seed, number of samples outside the unit circle | scripts |

**Stimulus.** Two Bartlett estimates ($2N^2$ samples):

1. complex samples uniform in the disc $|x| \le 0.99$, the safe-scaling operating range;
2. the same, but half of the samples replaced by full-scale corners $(\pm1, \pm1)$, which lie outside the unit
   circle and drive the twiddle multipliers into **saturation**.

Two estimates are needed to test the accumulator **restart** (the first frame of the second estimate must overwrite,
not add). The mutation test below shows that a single estimate would miss two classes of bugs.

---

## 2. What each bench checks

| check | Python tests | HLS C sim | RTL bench | AXI bench | MATLAB | browser model |
|---|:---:|:---:|:---:|:---:|:---:|:---:|
| FFT output, every beat of every frame | ✓ (stream model) | ✓ | ✓ | | ✓ | ✓ |
| PSD, every bin of every estimate | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| bin indices (digit reversal) | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| `last` flag | | ✓ | ✓ | ✓ | | |
| FFT latency $= N + 4S - 3$ | ✓ (schedule) | | ✓ | | | |
| input gaps of any density (0 to 7 of 8 cycles) | | | ✓ | ✓ | | |
| back-pressure, flush on `tlast`, incomplete estimates | | | | ✓ | | |
| input split over many calls (static state) | | ✓ | | | | |
| twiddle ROM vs RTL image | ✓ | (shared generator) | (is the image) | (is the image) | ✓ | |
| K = N identity vs double-precision Bartlett | ✓ | | | | | |
| statistics (white-noise level, $1/\sqrt K$) | ✓ | | | | | |
| overflow bounds of the butterfly | ✓ (exhaustive extremes) | | | | | |

Python unit tests ([`python/tests`](../python/tests), 38 tests) also cover the AR-process shape, the worst-case
accumulator width, the vector file round trip, the noise model against measured errors, and `hardware_psd` against
`scipy.signal.welch`.

**The RTL bench runs unchanged on other forms of the design:**

| run | what it adds |
|---|---|
| `rtl/scripts/run_iverilog.sh 64 16 16 GAPS GATE` | any density of input gaps, idle gating on or off |
| `rtl/scripts/run_verilator.sh 1024 16 16` | the largest transform: 2 097 152 samples, 524 288 FFT beats, half a minute |
| `rtl/scripts/synth_yosys.py --cfg 64:16:16` | the synthesised netlist instead of the RTL, down to LUT, SRL and DSP48E1 models |

The netlist run is not a formality. It exposed a wrong optimisation in the synthesis tool that no RTL simulation can
show ([E8](experiments.md#e8-fpga-resources-and-timing)).

**The AXI4-Stream bench** ([`tb_bartlett_psd_axis.v`](../rtl/tb/tb_bartlett_psd_axis.v)) sends records of different length,
drops `tvalid` and `tready` at random, holds `tready` low until the input stalls, ends a record in the middle of an estimate, and
checks order, values, `tuser` and `tlast` of every output word. It fails if one of these situations did not occur in the
run.

**Shipped vectors.** [`rtl/tb/vectors_n16`](../rtl/tb/vectors_n16) holds a small golden set for users who only want to
simulate (FuseSoC uses it). A unit test makes sure that it equals the current model.

---

## 3. Running it

```bash
./smoke_test.sh                    # N = 16, 64 (W = T = 16) and N = 64 (W = 10, T = 12), about 30 s
./smoke_test.sh --full             # adds N = 256, mutation test, formal proofs, experiments, about 3 min
./smoke_test.sh --only rtl         # python | hls | rtl | matlab | web | formal | experiments
```

Summary of a full run:

```
================ smoke test summary ================
  python unit tests                    PASS
  golden vectors                       PASS
  HLS C-sim   N16_W16_T16              PASS
  HLS C-sim   N64_W16_T16              PASS
  HLS C-sim   N64_W10_T12              PASS
  HLS C-sim   N256_W16_T16             PASS
  RTL sim     N16_W16_T16              PASS
  RTL sim     N64_W16_T16              PASS
  RTL sim     N64_W10_T12              PASS
  RTL sim     N256_W16_T16             PASS
  RTL sim     N64 with GATE_IDLE = 1   PASS
  RTL sim     N64 without input gaps   PASS
  AXI wrapper N16_W16_T16              PASS
  AXI wrapper N64_W10_T12, gated       PASS
  RTL mutation test (14 mutants)       PASS
  MATLAB model (Octave)                PASS
  browser model (JavaScript)           PASS
  formal proofs (one per property)     PASS
  register inventory vs RTL            PASS
  experiments E1-E9, few trials        PASS
====================================================
```

Components whose tool is missing (`iverilog`, `g++`, `octave`/`matlab`, `node`, `yosys`) are reported as SKIP; the script
fails only on FAIL. Individual benches:

```bash
python -m pytest -q python/tests
python python/scripts/gen_vectors.py --cfg 64:16:16
make -C hls N=64 W=16 T=16
rtl/scripts/run_iverilog.sh 64 16 16
rtl/scripts/run_axis.sh 64 16 16
octave --no-gui --eval "cd matlab; exit(~smoke_test_matlab())"
node docs/demo/test_model.js
python rtl/scripts/run_formal.py
```

**CI.** [`.github/workflows/smoke-test.yml`](../.github/workflows/smoke-test.yml) runs two jobs on every push and pull
request. The first installs Icarus Verilog, GNU Octave, Node and Yosys on Ubuntu and runs `./smoke_test.sh --full`. The second
synthesises two configurations and simulates their netlists, runs N = 1024 in Verilator, executes the notebook and installs the
Python package in a clean environment. Logs are uploaded as workflow artifacts.

---

## 4. Mutation testing

A bench is only as good as the bugs it catches.
[`rtl/scripts/mutation_test.py`](../rtl/scripts/mutation_test.py) injects 14 typical design errors into the
RTL, one at a time, and requires the bench to **FAIL** on each:

| # | file | injected error | caught through |
|---|---|---|---|
| 1 | `r4_butterfly.v` | sign of the $-j$ term ($t_{1i} + t_{3r}$) | FFT and PSD mismatches |
| 2 | `r4_butterfly.v` | logical instead of arithmetic shift (`>>`) | FFT and PSD mismatches |
| 3 | `delay_commutator.v` | wrong permutation in one switch state | FFT and PSD mismatches |
| 4 | `cmul_twiddle.v` | rounding constant removed (truncation) | FFT and PSD mismatches |
| 5 | `cmul_twiddle.v` | saturation polarity swapped | estimate 2 (corner samples) |
| 6 | `r4mdc_stage.v` | butterfly reference cycle off by one | twiddle misalignment |
| 7 | `bartlett_accumulator.v` | bin digit reversal dropped | bin-index check |
| 8 | `bartlett_accumulator.v` | first frame adds instead of overwriting | estimate 2 (restart) |
| 9 | `r4_twiddle_stage.v` | W⁰ bypass disabled | FFT mismatches at n = 0 |
| 10 | `r4_twiddle_stage.v` | the 3n counter does not restart with n | twiddle errors in lane 3 |
| 11 | `bartlett_psd_axis.v` | back-pressure ignored | lost output words |
| 12 | `bartlett_psd_axis.v` | flush after `tlast` too short | last beat missing |
| 13 | `bartlett_psd_axis.v` | no restart after `tlast` | packet after a cut-off packet |
| 14 | `bartlett_psd_axis.v` | `tlast` one bin early | `tlast` check |

Mutants 5 and 8 survive a single-estimate stimulus. They are the reason the vector set has two estimates, the
second one partly outside the unit circle.

---

## 5. Timing behaviour worth knowing

* The RTL presents the first FFT beat of frame 0 **N + 4S − 3** clock-enabled cycles after sample 0. After the last sample of
  an estimate, **N/4 + 4S − 1** more clock-enabled cycles push out its last PSD beat. Keep `in_valid` high (for example with the
  next estimate's samples) to flush it; the benches append N + 64 zeros. The AXI4-Stream wrapper does this by itself.
* The HLS kernel (untimed schedule) emits the first beat of a frame with the frame's last sample and the
  remaining N/4 − 1 beats with the next samples, so N/4 − 1 extra samples flush an estimate.

---

## 6. Formal proofs

[`rtl/scripts/run_formal.py`](../rtl/scripts/run_formal.py) hands three building blocks to the SAT solver of Yosys, with
arbitrary inputs and an arbitrary register state:

* the butterfly delivers exact sums of ⌊x/4⌋ and never overflows;
* the twiddle multiplier rounds half up and saturates correctly, and the bypass is exact;
* the delay commutator transposes 4 × 4 chunks with the documented delay, and holds when `ce = 0`.

Each property is also checked on a deliberately broken copy, where the solver has to find a counterexample. Method, table and
limits: [experiment E10](experiments.md#e10-formal-proofs).

---

## 7. Numbers in the documentation

Counts are checked like code. `rtl/scripts/register_inventory.py --check` compares every storage formula of the
[structural description](structural_description.md#3-registers-and-memories) with the elaborated Verilog,
`experiments/e08_resources.py` compares the primitive formulas with nine netlists, and
[`noise_model.py`](../python/bartlett_r4mdc/noise_model.py) is compared with the bit-accurate model in E1 and in the unit tests.
