# Structural description

What the design is built from: modules, connections, registers, memories, word formats, FPGA primitives. The
companion [functional description](functional_description.md) explains what the same blocks *do*, cycle by cycle;
[architecture.md](architecture.md) holds the derivations.

Every count in this note is checked by a script against the Verilog in [`rtl/src`](../rtl/src) or against a
synthesised netlist. The scripts are named where the numbers appear.

**Symbols.** S = log₄ N stages · L = log₂ N = 2S · D_s = N/4^(s+1), the delay unit of stage s · W data bits ·
T twiddle bits · AW = 2W + L accumulator bits.

---

## 1. Module tree

![Module tree](figures/fig21_hierarchy.svg)

The top level contains two units. `r4mdc_fft` is a chain of S stages; `bartlett_accumulator` is the only part that
belongs to the estimator and not to the FFT. A stage is always the same sequence of three blocks:

| position | block | stage 0 | stages 1 … S−2 | stage S−1 |
|:---:|---|---|---|---|
| 1 | reordering | tapped delay line, 3 · N/4 words | delay commutator, 12 D_s + 4 words | delay commutator, 16 words |
| 2 | arithmetic | safe-scaled radix-4 butterfly | same | same |
| 3 | rotation | 3 ROMs + 3 complex multipliers | same | none (all factors are 1) |

The butterfly, the multiplier, the ROM and the delay line are single modules that are instantiated everywhere; only
their parameters change. Changing N changes the number of stages and the delays, nothing else.

---

## 2. Connections

All data connections are complex words `{re, im}` of 2W bits. Between stages four of them run in parallel (lanes 0–3).

| module | data in | data out | control in | latency (enabled cycles) |
|---|---|---|---|---:|
| `r4mdc_stage0` | x: 2W | 4 × 2W | `rst`, `ce` | 3N/4 + 3 |
| `r4mdc_stage` | 4 × 2W | 4 × 2W | `rst`, `ce` | 3 D_s + 4 (last stage: 3 D_s + 2) |
| ├ `delay_commutator` | 4 × 2W | 4 × 2W | `ce`, `sel` (2) | 3 D_s + 1 |
| ├ `r4_butterfly` | 4 × 2W | 4 × 2W | `ce` | 1 |
| └ `r4_twiddle_stage` | 4 × 2W | 4 × 2W | `ce`, `ce_op`, `n_idx` (L) | 2 |
| &nbsp;&nbsp;&nbsp;├ `twiddle_rom` | – | 2T | `ce`, `addr` (L) | 1 |
| &nbsp;&nbsp;&nbsp;└ `cmul_twiddle` | 2W, 2T | 2W | `ce`, `bypass` | 2 |
| `bartlett_accumulator` | 4 × 2W | 4 × AW, 4 × L | `rst`, `ce`, `y_valid`, `y_tau` | 3 |

Three structural rules keep the design simple:

1. **One clock, one enable.** `in_valid` is the clock enable `ce` of every register. There is no handshake inside the
   design and no FIFO. (`rtl/src/bartlett_psd_axis.v` adds AXI4-Stream ports with back-pressure around it.)
2. **Reset touches control only.** Phase counters, frame counter and valid flags are reset; data registers are not.
   Shift registers without reset map onto SRL primitives, which have none.
3. **Control is local.** Every stage owns its phase counters. Reset presets them to minus the reference cycle of the
   stage, so the value a unit needs, (t − T_s) mod N or (t − B_s) mod N, is a register output. The address 3n of the third
   ROM is a counter as well; it advances by 3. No signal except `ce` and `rst` crosses the whole design.

---

## 3. Registers and memories

Output of `python3 rtl/scripts/register_inventory.py`. With `--check` the script elaborates the Verilog with Yosys and
demands that the totals agree **exactly**; they do for N = 16, 64, 256 and several word lengths.

| storage | formula (bits) | N = 64, W = T = 16 | N = 256, W = T = 16 |
|---|---|---:|---:|
| input register | 2W | 32 | 32 |
| tapped delay line | 3 · N/4 · 2W | 1 536 | 6 144 |
| delay commutators | Σ (12 D_s + 4) · 2W | 2 176 | 8 448 |
| butterfly output registers | S · 8W | 384 | 512 |
| twiddle units | (S−1)(12(W+T) + 16W + 6T + 4) | 1 480 | 2 220 |
| phase and start-up counters | (2S−2) L + 2L + 1 | 37 | 65 |
| 3n address counters | Σ (2 + log₂ D_s), s < S − 1 | 10 | 18 |
| squares, power words | 4 · 6W | 384 | 384 |
| accumulator read and output registers | 4 (2 AW + L) | 328 | 352 |
| accumulator control | 3L + 4 | 22 | 28 |
| **flip-flops and shift registers** | | **6 389** | **18 203** |
| accumulator RAM | N · AW, four banks | 2 432 | 10 240 |
| twiddle ROM, entries that are read | 3 Σ D_s · 2T | 1 920 | 8 064 |

Storage grows with N in the delay lines, the RAM and the ROM; everything else grows with log N.

### How long a word stays

![Reservation table](figures/fig24_reservation.svg)

The figure is a register trace of the RTL with N = 16. Panel (a) colours every register by the frame whose data it
holds; panel (b) counts the words that are still going to be used.

* Arithmetic registers hold useful data in 4 of 16 cycles. This is the 25 % utilisation of the R4MDC: the serial input
  delivers one sample per cycle, and a radix-4 butterfly consumes four.
* The tapped delay line fills up to all of its 12 words just before the butterfly starts, 6.0 words on average (50 %).
* The commutator reaches 16 of 16 words for one cycle and holds 4.0 words on average (25 %).

A design with a higher utilisation would share one butterfly between stages or accept four samples per cycle. Both are
listed in the [extension ideas](extension_ideas.md).

---

## 4. Word formats

![Word formats](figures/fig22_word_formats.svg)

The binary point never moves relative to the data word: every signal between two registers of the data path is
Q1.(W−1) again. Three places change the width.

| place | what happens to the bits |
|---|---|
| scaler in front of each butterfly | two low bits are cut off, two sign bits appear at the top |
| after the twiddle product | W + T + 1 exact bits are rounded half up to W and saturated |
| accumulator | L bits are added at the top; nothing is lost below 2^−(2W−2) |

**The two lowest input bits are never used.** The first operation on every sample is ⌊x/4⌋, so x and x with its two low
bits cleared give the same result, bit for bit (`test_two_lsbs_of_the_input_are_ignored`). For the same reason the
delay lines need W − 2 bits per component, and synthesis removes the rest. In practice: connect a b-bit converter
left-aligned to a word of **W ≥ b + 2** bits, otherwise converter bits are lost.

---

## 5. Arithmetic units

| unit | count | N = 16 | N = 64 | N = 256 | N = 1024 |
|---|---|---:|---:|---:|---:|
| radix-4 butterflies (16 real adders each) | S | 2 | 3 | 4 | 5 |
| complex twiddle multipliers | 3(S−1) | 3 | 6 | 9 | 12 |
| real multipliers, with the 8 squarers | 12(S−1) + 8 | 20 | 32 | 44 | 56 |

How the R4MDC compares with the other classic pipeline FFTs for one complex sample per clock (complex multipliers,
complex adders and complex words of memory, after He and Torkelson,
[doi:10.1109/IPPS.1996.508145](https://doi.org/10.1109/IPPS.1996.508145)):

| architecture | multipliers | adders | memory | N = 64 | N = 256 | multiplier use |
|---|---|---|---|---:|---:|---:|
| R2MDC | log₂N − 2 | 2 log₂N | 3N/2 − 2 | 4 / 12 / 94 | 6 / 16 / 382 | 50 % |
| R2SDF | log₂N − 2 | 2 log₂N | N − 1 | 4 / 12 / 63 | 6 / 16 / 255 | 50 % |
| R4SDF | log₄N − 1 | 8 log₄N | N − 1 | 2 / 24 / 63 | 3 / 32 / 255 | 75 % |
| R4SDC | log₄N − 1 | 3 log₄N | 2N − 2 | 2 / 9 / 126 | 3 / 12 / 510 | 75 % |
| R2²SDF | log₄N − 1 | 4 log₄N | N − 1 | 2 / 12 / 63 | 3 / 16 / 255 | 75 % |
| **R4MDC** (classic) | 3(log₄N − 1) | 8 log₄N | 5N/2 − 4 | 6 / 24 / 156 | 9 / 32 / 636 | 25 % |
| **this design** | 3(log₄N − 1) | 8 log₄N | **7N/4 − 4** | 6 / 24 / **108** | 9 / 32 / **444** | 25 % |

The R4MDC buys simplicity with area. It has no feedback paths, its control is a counter per stage, and its butterfly and
multipliers see four samples at a time, so it is the natural starting point for a four-samples-per-clock version. The
single-path architectures need fewer multipliers for a serial input. The tapped input line removes 30 % of the memory
of the classic R4MDC.

---

## 6. FPGA primitives

Synthesis with Yosys for 7-series, `python3 rtl/scripts/synth_yosys.py --blocks`. Each netlist first has to reproduce
all golden vectors in the self-checking test bench ([experiment E8](experiments.md#e8-fpga-resources-and-timing)).

| N | W = T | LUTs | of these shift registers | of these RAM | flip-flops | CARRY4 | DSP48E1 | block RAM |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 16 | 1 486 | 140 | 96 | 1 159 | 213 | 20 | 0 |
| 64 | 8 | 1 230 | 132 | 64 | 935 | 181 | 32 | 0 |
| 64 | 10 | 1 572 | 176 | 80 | 1 150 | 245 | 32 | 0 |
| 64 | 12 | 1 884 | 220 | 80 | 1 365 | 255 | 32 | 0 |
| 64 | 14 | 2 218 | 264 | 96 | 1 580 | 319 | 32 | 0 |
| 64 | 16 | 2 547 | 308 | 112 | 1 794 | 329 | 32 | 0 |
| 64 | 18 | 2 859 | 352 | 112 | 2 004 | 393 | 32 | 0 |
| 256 | 16 | 4 147 | 616 | 224 | 2 523 | 442 | 44 | 0 |

An XC7A100T has 63 400 LUTs and 240 DSP48E1, so N = 64 with W = 16 uses 4 % of the LUTs and 13 % of the DSP blocks.

| RTL structure | becomes | count |
|---|---|---|
| real product, square | one DSP48E1 as long as W ≤ 18 and T ≤ 18 | 12(S−1) + 8, exact |
| delay of 3 … 32 words, one bit | one LUT as SRL16E / SRLC32E | (2W − 4) per SRL-deep segment, exact |
| delay of 1 or 2 words | flip-flops | |
| accumulator bank, N/4 ≤ 32 words | RAM32M, 6 bits per 4 LUTs | 16 ⌈AW/6⌉ LUTs, exact |
| accumulator bank, 64 words | RAM64M, 3 bits per 4 LUTs | 16 ⌈AW/3⌉ LUTs, exact |
| twiddle ROM | LUTs; only the D_s entries that are addressed survive | |
| ÷4 scaler, −j factor, digit reversal | wires | 0 |
| 4 × 4 switch | one LUT6 per bit | 8W LUTs + 8W flip-flops |

"Exact" means that `experiments/e08_resources.py` checks the formula against every netlist.

---

## 7. What limits the clock

Place and route with nextpnr-xilinx on an XC7A100T-1 gives the fabric paths (LUT, carry, routing). The delay of the DSP
blocks is not modelled by this tool, so these are not timing-closure figures; use
[`rtl/vivado/synth_artix7.tcl`](../rtl/vivado/synth_artix7.tcl) for that.

* In release 1.0.0 one global sample counter served all stages, and every stage subtracted its reference cycle from it.
  For N = 64 all 15 placements then ended in the same place: counter → subtractor → 3n adder → twiddle ROM → coefficient
  register. Two carry chains and a table look-up in one cycle, in the control logic, not in the arithmetic.
* Now each stage has preset phase counters, and 3n is a counter of its own. All values are the same in every cycle, but they
  come out of registers. The median fabric frequency at N = 64 rises by 50 to 63 % for 29 LUTs and 26 flip-flops
  ([E8](experiments.md#e8-fpga-resources-and-timing)).
* What remains is the arithmetic: 16 of 25 critical paths end in the two carry levels of a butterfly. A register between
  the two levels would be the next step, one cycle of latency per stage.

---

## 8. Idle gating (`GATE_IDLE`)

The butterflies and multipliers have valid operands in N/4 of N cycles. By default they also compute in the other
3N/4 cycles, on data that nobody reads. With `GATE_IDLE = 1` the enable of each butterfly and of the coefficient
registers behind it is `ce ∧ ((t − B_s) mod N < N/4)`. The multipliers follow by themselves, because their inputs
stop changing.

* Every output beat stays bit-identical; the regression runs both settings.
* The cost at N = 64, W = 16 is 9 LUTs and 10 flip-flops.
* Registers of the arithmetic toggle at 25 % of the ungated rate
  ([E9](experiments.md#e9-utilisation-and-switching-activity)).

The default is 0, the plain R4MDC.

---

## 9. Parameters

| parameter | range | changes |
|---|---|---|
| `LOG4N` | 2 … 5 | number of stages, all delays, ROM and RAM depth |
| `W` | 4 … 24 | data path width; accumulator width 2W + L |
| `T` | 4 … 24 | ROM width, multiplier width; T = W − 3 is enough ([E7](experiments.md#e7-data-and-twiddle-word-length)) |
| `TW_FILE` | file name | ROM contents, `python/scripts/gen_twiddles.py --mem N:T` |
| `GATE_IDLE` | 0, 1 | enable of butterflies and coefficient registers |
