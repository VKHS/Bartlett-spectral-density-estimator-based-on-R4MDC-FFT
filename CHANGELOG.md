# Changelog

## 1.1.0 (2026-12-23)

**Hardware.** Outputs are bit-identical to 1.0.0.

- Every stage has preset phase counters, and 3n is a counter of its own. No adder sits in front of the twiddle ROMs any more;
  the median fabric frequency at N = 64 rises by 50 to 63 % (experiment E8).
- New parameter `GATE_IDLE` stops butterflies and multipliers in the cycles without operands (default 0).
- New top level `bartlett_psd_axis.v` with AXI4-Stream ports, back-pressure, natural bin order and flush on `tlast`.
- N = 1024 verified at RTL (Verilator).

**Experiments and proofs.**

- Ten experiments with scripts, tables and figures: noise floor, statistics, detection, estimators, ECG, ablation, word lengths, FPGA
  resources and timing, switching activity, formal proofs.
- Synthesis script that simulates every netlist before counting it; place and route; formal proofs of butterfly,
  multiplier rounding and delay commutator.
- Mutation test extended from 9 to 14 injected errors, now with the AXI4-Stream wrapper.

**Documentation.**

- Structural description, functional description, experiments, extension ideas.
- Corrected: the systematic rounding error affects the lowest quarter of the bins, not only bin 0 (`docs/fixed_point.md`, section 6).
- Corrected: formulas that GitHub displayed with stray commas and semicolons.
- Timing diagram redrawn; system and datapath diagrams follow the new control.

**Easier to use.**

- Demo in the browser, quick-start notebook, `pip install` of the Python model, `hardware_psd()` with the conventions of
  `scipy.signal.welch`, FuseSoC core file.

## 1.0.0 (2026-11-25)

- Verilog RTL, Vitis HLS kernel, Python and MATLAB models, all bit-identical.
- Golden vectors, self-checking benches, mutation test, smoke test, CI.
