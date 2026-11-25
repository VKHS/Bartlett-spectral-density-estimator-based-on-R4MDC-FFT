# Verification

All four implementations are checked against **one golden model**,
[`python/bartlett_r4mdc/fft_r4mdc.py`](../python/bartlett_r4mdc/fft_r4mdc.py) +
[`bartlett.py`](../python/bartlett_r4mdc/bartlett.py), **bit for bit**: no tolerances anywhere.

```
                         golden model (vectorised numpy, exact int64)
                                        |
            python/scripts/gen_vectors.py --cfg N:W:T  -> build/vectors/N<N>_W<W>_T<T>/
                                        |
     +------------------+---------------+----------------+-------------------------+
     |                  |                                |                         |
 r4mdc_stream.py    hls/tb (C sim)                 rtl/tb (Icarus)          matlab/smoke_test_matlab
 delay-commutator   FFT tap, PSD beats,            FFT tap, PSD beats,      ROM image, every FFT beat,
 dataflow model     bins, last, split calls        bins, last, latency,     every PSD bin, bin indices
                                                   random in_valid gaps
```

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

| check | Python tests | HLS C sim | RTL bench | MATLAB |
|---|:---:|:---:|:---:|:---:|
| FFT output, every beat of every frame | ✓ (stream model) | ✓ | ✓ | ✓ |
| PSD, every bin of every estimate | ✓ | ✓ | ✓ | ✓ |
| bin indices (digit reversal) | ✓ | ✓ | ✓ | ✓ |
| `last` flag | | ✓ | ✓ | |
| FFT latency $= N + 4S - 3$ | ✓ (schedule) | | ✓ | |
| input gaps (`in_valid` low ~1 cycle in 8) | | | ✓ | |
| input split over many calls (static state) | | ✓ | | |
| twiddle ROM vs RTL image | ✓ | (shared generator) | (is the image) | ✓ |
| K = N identity vs double-precision Bartlett | ✓ | | | |
| statistics (white-noise level, $1/\sqrt K$) | ✓ | | | |
| overflow bounds of the butterfly | ✓ (exhaustive extremes) | | | |

Python unit tests ([`python/tests`](../python/tests), 22 tests) also cover the AR-process shape, the worst-case
accumulator width and the vector file round trip.

---

## 3. Running it

```bash
./smoke_test.sh                    # default: N = 16, 64 (W = T = 16) and N = 64 (W = 10, T = 12)
./smoke_test.sh --full             # adds N = 256 and the RTL mutation test
./smoke_test.sh --only rtl         # python | hls | rtl | matlab
```

Example summary:

```
================ smoke test summary ================
  python unit tests                  PASS
  golden vectors                     PASS
  HLS C-sim   N16_W16_T16            PASS
  RTL sim     N16_W16_T16            PASS
  MATLAB      all vector sets        PASS
  ...
```

Components whose tool is missing (`iverilog`, `g++`, `octave`/`matlab`) are reported as SKIP; the script fails only
on FAIL. Individual benches:

```bash
python -m pytest -q python/tests
python python/scripts/gen_vectors.py --cfg 64:16:16
make -C hls N=64 W=16 T=16
rtl/scripts/run_iverilog.sh 64 16 16
octave --no-gui --eval "cd matlab; exit(~smoke_test_matlab())"
```

**CI.** [`.github/workflows/smoke-test.yml`](../.github/workflows/smoke-test.yml) installs Icarus Verilog, GNU Octave
and the Python requirements on Ubuntu and runs `./smoke_test.sh --full` on every push and pull request. Simulation
logs are uploaded as workflow artifacts.

---

## 4. Mutation testing

A bench is only as good as the bugs it catches.
[`rtl/scripts/mutation_test.py`](../rtl/scripts/mutation_test.py) injects nine typical design errors into the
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

Mutants 5 and 8 survive a single-estimate stimulus. They are the reason the vector set has two estimates, the
second one partly outside the unit circle.

---

## 5. Timing behaviour worth knowing

* The RTL presents the first FFT beat of frame 0 **N + 4S − 3** clock-enabled cycles after sample 0, and the last PSD
  beat of an estimate **N/4 + 4S − 1** clock-enabled cycles after the last sample of that estimate. Keep
  `in_valid` high (for example with the next estimate's samples) to flush it; the benches append N + 64 zeros.
* The HLS kernel (untimed schedule) emits the first beat of a frame with the frame's last sample and the
  remaining N/4 − 1 beats with the next samples, so N/4 − 1 extra samples flush an estimate.
