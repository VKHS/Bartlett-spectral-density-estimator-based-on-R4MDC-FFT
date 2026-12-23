# Architecture

This note describes the microarchitecture implemented in [`rtl/src`](../rtl/src) (and, untimed, in
[`hls/src`](../hls/src) and [`python/bartlett_r4mdc/r4mdc_stream.py`](../python/bartlett_r4mdc/r4mdc_stream.py)).
Figures: [system](figures/fig01_system_overview.svg), [N = 64 datapath](figures/fig02_r4mdc_datapath_n64.svg),
[arithmetic units](figures/fig03_arithmetic_units.svg), [delay commutator](figures/fig04_delay_commutator.svg),
[timing](figures/fig06_pipeline_timing.svg). Two companion notes go into detail: the
[structural description](structural_description.md) (registers, memories, word formats, FPGA primitives) and the
[functional description](functional_description.md) (a frame number by number, control, operating situations, reading
the output).

---

## 1. Module hierarchy

```
bartlett_psd_r4mdc                      top: ce = in_valid
├── r4mdc_fft                           input register, stage chain, output window
│   ├── r4mdc_stage0                    tapped delay line 3 x N/4, butterfly, twiddles
│   │   ├── delay_line  x3
│   │   ├── r4_butterfly                safe scaler (>>>2) + radix-4 butterfly, 1 register stage
│   │   └── r4_twiddle_stage            lane 0: z^-2;  lanes 1..3: twiddle_rom + cmul_twiddle
│   └── r4mdc_stage  (s = 1 .. S-1)
│       ├── delay_commutator            delays 0,D,2D,3D | registered 4x4 switch | 3D,2D,D,0
│       ├── r4_butterfly
│       └── r4_twiddle_stage            (not in the last stage)
└── bartlett_accumulator                frame counter, |.|^2 x4, accumulator banks x4, output register
```

| module | file | function |
|---|---|---|
| `bartlett_psd_r4mdc` | [bartlett_psd_r4mdc.v](../rtl/src/bartlett_psd_r4mdc.v) | top level, ports, FFT tap |
| `r4mdc_fft` | [r4mdc_fft.v](../rtl/src/r4mdc_fft.v) | input register, stage chain, start-up counter, output window `y_valid`/`y_tau` |
| `r4mdc_stage0` | [r4mdc_stage0.v](../rtl/src/r4mdc_stage0.v) | first stage |
| `r4mdc_stage` | [r4mdc_stage.v](../rtl/src/r4mdc_stage.v) | stages 1 … S−1 |
| `delay_commutator` | [delay_commutator.v](../rtl/src/delay_commutator.v) | data reordering between stages |
| `r4_butterfly` | [r4_butterfly.v](../rtl/src/r4_butterfly.v) | safe-scaled radix-4 butterfly |
| `r4_twiddle_stage` | [r4_twiddle_stage.v](../rtl/src/r4_twiddle_stage.v) | the three multipliers of a stage, ROM addressing, W⁰ bypass |
| `cmul_twiddle` | [cmul_twiddle.v](../rtl/src/cmul_twiddle.v) | complex multiply, round half up, saturate, 2 cycles |
| `twiddle_rom` | [twiddle_rom.v](../rtl/src/twiddle_rom.v) | synchronous ROM from `tw_N<N>_T<T>.mem` |
| `delay_line` | [delay_line.v](../rtl/src/delay_line.v) | clock-enabled shift register (SRL-friendly) |
| `bartlett_accumulator` | [bartlett_accumulator.v](../rtl/src/bartlett_accumulator.v) | the two added units |

All modules use one clock, a synchronous active-high reset on the control state only, and a common clock enable
`ce = in_valid`. Data registers have no reset, so the delay lines map onto SRL primitives.

---

## 2. Stage 0: the tapped delay line

The serial input must be presented to the first butterfly as $x[n], x[n+N/4], x[n+N/2], x[n+3N/4]$. The classic
R4MDC does this with an input commutator that routes each quarter of a frame into its own path, followed by delays
of $3N/4$, $N/2$ and $N/4$ ($3N/2$ words). This implementation taps one delay line instead:

```
x --+-----------------------------------------> d = x[t]
    +--[z^-N/4]--+--------------------------> c = x[t-N/4]
                 +--[z^-N/4]--+-------------> b = x[t-N/2]
                              +--[z^-N/4]---> a = x[t-3N/4]
```

During the last quarter of every frame, $(a, b, c, d)$ are exactly the four butterfly operands; in the other three
quarters the butterfly output is ignored. The function is identical and the storage is $3N/4$ words instead of
$3N/2$. The total delay storage becomes $7N/4 - 4$ words, against $5N/2 - 4$ for the classic R4MDC.

---

## 3. The delay commutator

Before stage $s \ge 1$, lane $p$ carries the stage-$(s-1)$ output $m = p$. Within every group of $4D$ consecutive
active cycles ($D = D_s = N/4^{s+1}$), lane $p$ carries the $4D$ samples of sub-transform $p$ in natural order, i.e.
**chunks** $c = 0, 1, 2, 3$ of $D$ samples each. The next butterfly needs elements $j, j+D, j+2D, j+3D$ of *one*
sub-transform at the same time, i.e. chunk $c$ of sub-transform $p$ must move to lane $c$. This is a transposition
of the 4 × 4 block of chunks.

The commutator does it with input delays $pD$ on lane $p$, a rotating switch, and output delays $(3-q)D$ on lane $q$:

* After the input delays, at switch time $\tau$ (relative to the group start) lane $p$ holds element
  $\tau - pD$ of sub-transform $p$, i.e. chunk $\lfloor\tau/D\rfloor - p$.
* With $c = \lfloor\tau/D\rfloor \bmod 4$, the switch connects **output $q$ ← input $p = (c - q) \bmod 4$**.
  Output $q$ then receives chunk $c - p = q$ of sub-transform $p = c - q$: the chunk index now equals the lane
  index.
* Output $q$ is delayed by $(3-q)D$. Chunk $q$ of sub-transform $p$ entered the switch at
  $\tau = (p+q)D + j$ and leaves at $(p+q)D + j + (3-q)D = 3D + pD + j$, the same time on every lane.

So at time $3D + pD + j$ (plus one cycle for the switch register) lanes $0 \dots 3$ carry elements
$j, j+D, j+2D, j+3D$ of sub-transform $p$. The butterfly processes sub-transform $p$ during $D$ consecutive cycles,
$p = 0, 1, 2, 3$ in turn. Every path is delayed by exactly $3D + 1$ cycles, so consecutive groups and frames pipeline
without gaps. The four switch states are four cyclic permutations ([Fig. 4b](figures/fig04_delay_commutator.svg)).
Storage: $(0+1+2+3)D + (3+2+1+0)D = 12D$ words plus four switch registers.

At stage $s$ there are $4^{s-1}$ groups per frame, processed back to back. Because $c$ depends only on
$\lfloor\tau/D\rfloor \bmod 4$ and the group length $4D$ divides the frame length, a free-running sample counter
gives the right switch state for every group of every frame.

---

## 4. Closed-form schedule

Count clock-enabled cycles $t$ from reset (sample $x[t]$ is presented in cycle $t$).
Pipeline registers: the input register, every butterfly output, two in every multiplier (lane 0 matched by
$z^{-2}$), and every switch output. Then, for stage $s$ with $D_s = N/4^{s+1}$:

| quantity | RTL | untimed (HLS, stream model) |
|---|---|---|
| butterfly inputs of frame 0, $n = 0$ | $B_s = N - D_s + 4s + 1$ | $N - D_s$ |
| commutator reference ($s \ge 1$) | $T_s = N - 4D_s + 4s$ | $N - 4D_s$ |
| stage output valid | $O_s = B_s + 3$ ($B_s + 1$ in the last stage) | $B_s$ |
| first FFT output beat | $O = N + 4S - 3$ | $N - 1$ |

and the control signals are pure functions of $t$:

```math
c_s(t) = \Bigl\lfloor \frac{(t - T_s) \bmod N}{D_s} \Bigr\rfloor \bmod 4, \qquad
n_s(t) = (t - B_s) \bmod D_s, \qquad
\text{twiddle address } e = n_s \cdot m \cdot 4^s ,
```

each a bit field of $(t - \text{reference}) \bmod N$. Every unit owns this value as a register: a modulo-N phase counter
that reset presets to minus the reference. The address $3n$ of lane 3 is a counter that advances by three. No adder sits in
front of the switches and the ROMs, which is what limited the clock of release 1.0.0
([experiment E8](experiments.md#e8-fpga-resources-and-timing)). The twiddle address is presented in the butterfly *input*
cycle, so the synchronous ROM output arrives together with the registered butterfly output. Frame $f$ leaves
the FFT in cycles $[O + fN,\ O + fN + N/4)$ as $N/4$ beats; `y_valid` = (warm-up done) ∧ $((t - O) \bmod N < N/4)$ and
`y_tau` $= (t - O) \bmod N$. [`python/bartlett_r4mdc/timing.py`](../python/bartlett_r4mdc/timing.py) evaluates these
expressions, and the RTL test bench checks the measured latency against $O$.

| N | 16 | 64 | 256 | 1024 |
|---|---:|---:|---:|---:|
| FFT latency $O$ (cycles) | 21 | 73 | 269 | 1 041 |
| at 125 MHz | 0.17 µs | 0.58 µs | 2.15 µs | 8.33 µs |

Because every register is gated by `ce`, the schedule holds in clock-enabled cycles: input gaps stretch it but
cannot break it. The bench drops `in_valid` at random to test this.

---

## 5. The accumulator (the two added units)

```
P0  FFT beat: lanes q = 0..3, beat tau, frame f of the running average
P1  sq_r = Yr^2, sq_i = Yi^2                rd = bank_q[tau]            (synchronous read)
P2  pw = sq_r + sq_i                         sum = (f == 0) ? pw : rd + pw
                                             bank_q[tau] <= sum
P3  out_psd[q] <= sum, out_bin[q] <= q*N/4 + rev4(tau), out_valid <= (f == K-1)
```

* **No clear phase.** The first frame of every estimate writes $|Y|^2$ instead of adding it. Estimates follow
  each other without dead time.
* **No read-out phase.** The last frame computes the final sums and streams them straight to the output. The memory
  is never read back for output.
* **No hazards.** Each address of a bank is touched once per frame ($N$ cycles apart); the read–modify–write
  pipeline is 2 cycles deep.
* `out_valid` is updated every clock (`ce && v2 && last`), so it is high for exactly one clock per beat even when
  `ce` has gaps.

Banks: 4 × $N/4$ words × $(2W + \log_2 N)$ bits. Bin of lane $q$, beat $\tau$: $k = qN/4 + \mathrm{rev}_4(\tau)$
(base-4 digit reversal of the $S-1$ digits of $\tau$ is pure wiring).

---

## 6. Resources (closed form, this implementation)

| resource | count | N = 64 |
|---|---|---:|
| radix-4 butterflies | $S$ (16 real adders each) | 3 |
| complex twiddle multipliers | $3(S-1)$ (4 real products + 4 adders each, incl. rounding) | 6 |
| real multipliers (incl. 8 for \|·\|²) | $12(S-1) + 8$ | 32 |
| real adders (excl. counters) | $16S + 12(S-1) + 8$ | 80 |
| FFT delay storage (complex words) | $7N/4 - 4$ | 108 |
| switch / pipeline registers (complex words) | $4(S-1)$ switch $+$ butterfly, multiplier and alignment registers | – |
| accumulator banks | $N \times (2W + \log_2 N)$ bits | 64 × 38 |
| twiddle ROMs | $3(S-1)$ ROMs, multiplier $(s, m)$ reads $D_s$ distinct entries | – |

Each `twiddle_rom` instance is declared with $N$ entries, but its address $n \cdot m \cdot 4^s$ has constant zero
low bits and a bounded range, so synthesis keeps only the entries it can read. The HLS kernel stores exactly $D_s$
entries per multiplier.

Mapped resources of nine configurations are in the
[structural description](structural_description.md#6-fpga-primitives). Run
[`rtl/vivado/synth_artix7.tcl`](../rtl/vivado/synth_artix7.tcl) for a Vivado report (utilisation, timing, power) of a
given configuration.

---

## 7. Throughput and rates

* One complex sample per clock-enabled cycle, sustained indefinitely (frames and estimates back to back).
* One estimate of $N$ bins per $N^2$ samples, delivered in a burst of $N/4$ beats of four bins.
* At the 125 MHz clock reported in the paper: 125 MS/s input, i.e. 488 281 / 30 518 / 1 907 / 119 estimates per
  second for N = 16 / 64 / 256 / 1024.

## 8. Parameter ranges

| parameter | range | notes |
|---|---|---|
| `LOG4N` | 2 … 5 | N = 16 … 1024 (`LOG4N = 1` would need no commutator and is not supported) |
| `W` | 4 … 24 | data word length; the models check $2W + \log_2 N \le 62$ |
| `T` | 4 … 24 | twiddle word length, ≥ 4 because of the rounding constant $2^{T-2}$ |
| `TW_FILE` | path | `rtl/mem/tw_N<N>_T<T>.mem` (`python/scripts/gen_twiddles.py --mem N:T`) |
| `GATE_IDLE` | 0, 1 | 1 stops butterflies and coefficient registers in the 3N/4 cycles without operands; same output ([details](structural_description.md#8-idle-gating-gate_idle)) |
