# Vitis HLS kernel

[`hls/src/bartlett_r4mdc_hls.cpp`](../hls/src/bartlett_r4mdc_hls.cpp) describes the same R4MDC estimator as the
RTL, in synthesizable C++14 for AMD/Xilinx Vitis HLS. It is bit-identical to the golden model and emits the PSD in
the same beat order as the RTL.

## Structure

| C++ construct | hardware | RTL counterpart |
|---|---|---|
| `DelayLine<INST, ID, DEPTH>::run()` | circular buffer (BRAM/LUTRAM), register for DEPTH = 1, wire for 0 | `delay_line` |
| `Stage0<INST>` | tapped line 3 × N/4, butterfly, twiddles | `r4mdc_stage0` |
| `Stage<INST, s>` (recursive template) | delay commutator, butterfly, twiddles (none in the last stage) | `r4mdc_stage` |
| `r4_bf()` | safe-scaled radix-4 butterfly | `r4_butterfly` |
| `cmul_tw()`, `sat_w()` | twiddle multiplier, round half up, saturate | `cmul_twiddle` |
| `Twiddle<s, true>` + `bsde_tw<s, m>::get()` | one D_s-entry ROM per multiplier | `twiddle_rom` |
| `Engine<INST>` | sample counter mod N, start-up counter | counters in `r4mdc_fft` |
| `acc[4][N/4]` in the top | four accumulator banks | `bartlett_accumulator` |

The kernel follows the **untimed** schedule (every unit combinational within one sample period, only the delay lines
delay): butterfly reference $B_s = N - D_s$, commutator reference $T_s = N - 4D_s$, first output at sample
$O = N - 1$. Vitis HLS adds its own pipeline registers when it schedules the loop. Those registers change latency, not
values or order.

`INST` gives the two top functions independent static state, so one C simulation can run both.

## Top functions and interfaces

```cpp
void bartlett_r4mdc_psd(hls::stream<bsde_sample_t> &s_in,    // axis: {re, im}, W bits each
                        hls::stream<bsde_psd_beat_t> &m_psd, // axis: psd0..3, bin0..3, last
                        unsigned n_samples,                   // s_axilite
                        bool restart);                        // s_axilite

void r4mdc_fft_stream(hls::stream<bsde_sample_t> &s_in,      // FFT engine alone (verification tap)
                      hls::stream<bsde_fft_beat_t> &m_fft,
                      unsigned n_samples, bool restart);
```

* One call consumes `n_samples` samples. State persists between calls, so a long stream can be fed in pieces of
  any size; the C test bench checks this with irregular chunks.
* `restart = true` realigns frame and estimate boundaries to the first sample of the call (counters and frame index
  are reset; the delay-line contents are irrelevant).
* PSD beats appear only for the last frame of each estimate: N/4 beats every N² samples.

## Pragmas and why they are safe

| pragma | where | reason |
|---|---|---|
| `PIPELINE II=1` | sample loop | one sample per clock |
| `DEPENDENCE variable=buf inter false` | circular buffers (DEPTH ≥ 2) | the read of iteration i+DEPTH and the write of iteration i hit the same address; with DEPTH ≥ 2 the write is always earlier |
| `DEPENDENCE variable=acc inter false` | accumulator banks | each address is revisited once per N samples |
| `ARRAY_PARTITION complete` | lane arrays, accumulator dim 1 | four lanes in parallel |
| `INLINE` | all helpers | one flat pipeline |

Each multiplier gets its own ROM through a function-local `static const` table in its `bsde_tw<s, m>`
specialisation, so all $3(S-1)$ twiddles are read in the same cycle without port conflicts.

## Configuration

```
-DBSDE_LOG4N=3   (N = 64)    -DBSDE_W=16    -DBSDE_T=16
```

[`hls/generated/bsde_twiddles.h`](../hls/generated/bsde_twiddles.h) holds the twiddle ROMs for
N ∈ {16, 64, 256, 1024} × T ∈ {12, 16}. For other values:

```bash
python python/scripts/gen_twiddles.py --hls 64:14 256:14 --mem 64:14 256:14
```

## Running

**Without Vitis (g++/clang++):** [`hls/include/hls_compat.h`](../hls/include/hls_compat.h) uses the Vitis headers when
they are on the include path, and otherwise minimal stand-ins for `ap_int`/`ap_uint` and `hls::stream`
([`hls/include/ap_compat`](../hls/include/ap_compat)). The kernel avoids every construct whose stand-in semantics
could differ: no left shifts of `ap_[u]int`, no mixed types in `?:`, and every intermediate is assigned to an
explicitly sized type.

```bash
python python/scripts/gen_vectors.py --cfg 64:16:16
make -C hls N=64 W=16 T=16
```

**With Vitis HLS:**

```bash
python python/scripts/gen_vectors.py --cfg 64:16:16
vitis_hls -f hls/run_hls.tcl -tclargs 3 16 16 xc7a100tcsg324-1 1
#                                     LOG4N W T  part             COSIM
```

The script runs C simulation against the same vectors, C synthesis at an 8 ns clock (125 MHz), optional C/RTL
co-simulation, and exports an IP-catalog package to `build/vitis_hls/`. Check the synthesis report for II = 1 on
`sample_loop` and for the resources of your configuration.
