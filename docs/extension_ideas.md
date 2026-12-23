# Extension ideas

Fork the repository and pick one. Each idea names the place to start and a test that tells you when it works. The
infrastructure is there: golden vectors for any configuration, a self-checking bench, synthesis with a simulated
netlist, place and route, formal proofs.

If you build one of these, open a pull request or [tell us about it](https://github.com/VKHS/Bartlett-spectral-density-estimator-based-on-R4MDC-FFT/issues/new/choose); results from real
boards are especially welcome.

---

## Small: an evening

**1. 4.6 dB for nothing.** The ÷4 scaler truncates, and the error piles up in one butterfly output only, X₀. A carry-in of 1
on the last adder of X₀ cancels two thirds of it. It needs no LUT, no carry cell and no flip-flop, and the noise at the FFT output
falls by 4.6 dB ([E6](experiments.md#e6-ablation-of-the-arithmetic)).
*Start:* `y0r`, `y0i` in [`r4_butterfly.v`](../rtl/src/r4_butterfly.v), then the same line in
[`fft_r4mdc.py`](../python/bartlett_r4mdc/fft_r4mdc.py), [`r4_fft_safe.m`](../matlab/r4_fft_safe.m), the
[HLS kernel](../hls/src/bartlett_r4mdc_hls.cpp) and [`model.js`](demo/model.js), as a parameter.
*Done when:* `./smoke_test.sh --full` passes with the parameter on and off, and `noise_model.py` predicts the new floor
(offset −0.5 instead of −1.5 LSB per leading zero).

**2. A Vivado report.** Run [`synth_artix7.tcl`](../rtl/vivado/synth_artix7.tcl) and add LUTs, timing and power to the table in
the [structural description](structural_description.md#6-fpga-primitives). *Done when:* the numbers stand next to the
open-source ones, with tool version and settings.

**3. Another FPGA family.** `synth_yosys.py` targets 7-series. Yosys also maps to ECP5, iCE40, Gowin and others.
*Done when:* the mapped netlist passes the same bench (`gate_level_check`).

**4. Longer averages.** K = 2^m · N frames instead of K = N: widen the frame counter and the accumulator by m bits, move the
binary point by m. The variance falls by 2^m. *Done when:* the PSD of white noise keeps its level and
[E2](experiments.md#e2-statistics-of-the-estimate) gives 1/√K.

**5. A running average.** Replace the block average by P ← P + (|Y|² − P) / 2^a and get a new spectrum after every frame.
*Start:* [`bartlett_accumulator.v`](../rtl/src/bartlett_accumulator.v).

## Medium: a weekend or two

**6. A window in front.** One coefficient ROM and two multipliers at the input. For spectra with a large dynamic range this
is the most useful change: 18.7 → 2.5 dB error in [E4](experiments.md#e4-estimators-at-equal-record-length).
*Done when:* `hardware_psd(..., window=...)` and the RTL agree bit for bit.

**7. Welch with 50 % overlap.** Two engines on shifted frames, or one engine at twice the clock. Same record, a third less error for
smooth spectra.

**8. Two real signals at once.** Put one into the real part and one into the imaginary part and separate them with
Z[k] and Z[N − k]. The two bins leave the engine in different beats, so a small buffer is needed.

**9. Cross-spectrum and coherence.** Two FFT engines, accumulate X · Y* instead of |X|². *Start:* the accumulator lanes.

**10. A PYNQ or Zynq system.** [`bartlett_psd_axis.v`](../rtl/src/bartlett_psd_axis.v) has AXI4-Stream ports, back-pressure and
`tlast`, so it connects to an AXI DMA directly. *Done when:* a notebook on the board shows the ECG of
[E5](experiments.md#e5-a-real-signal-electrocardiogram) and matches `hardware_psd`.

## Large: a project or a thesis

**11. Four samples per clock.** The R4MDC is used at 25 % because the input is serial. Feed four samples per clock, and
butterflies and multipliers work all the time: 500 MS/s at 125 MHz with almost the same arithmetic.
*Start:* replace [`r4mdc_stage0.v`](../rtl/src/r4mdc_stage0.v) by a commutator with four inputs.

**12. A feedback pipeline behind the same ports.** Radix-2² SDF needs one complex multiplier per stage instead of three
([comparison](structural_description.md#5-arithmetic-units)). Compare area and power at *equal accuracy*, with the models and
scripts of this repository.

**13. N at run time.** 16 to 1024 points in one circuit by bypassing stages.

**14. Better scaling.** Block floating point, or one or two guard bits in the first stages only. [E1](experiments.md#e1-arithmetic-noise-floor)
says where the noise comes from; the ablation script [`e06_ablation.py`](../experiments/e06_ablation.py) shows how to test a variant
in an hour.

**15. Silicon numbers.** An open ASIC flow would give area and power, and show what `GATE_IDLE` really saves.

---

## Questions without an answer yet

* How should a fixed number of bits be divided over the stages for the lowest noise?
* Can the known offset be removed at the output, with one constant per bin, better than inside the butterflies?
* Which estimator gives the lowest error per LUT at a given record length: Bartlett, windowed Bartlett or Welch?
