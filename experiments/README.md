# Experiments

Scripts behind [`docs/experiments.md`](../docs/experiments.md), where the results are explained.

```bash
pip install -r python/requirements.txt
python3 experiments/run_all.py --quick          # all checks with few trials, nothing is written
python3 experiments/run_all.py --only e01 e05   # selected experiments: result tables and figures
python3 experiments/run_all.py --plot           # redraw the figures from the stored tables
python3 experiments/run_all.py                  # everything again; E6 and E8 synthesise and take most of the time
```

| script | question | writes to `results/` | figure | needs besides Python |
|---|---|---|---|---|
| `e01_noise_floor.py` | where does the rounding noise go? | `e01_*.csv` | fig12 | |
| `e02_statistics.py` | is the output χ² distributed, do confidence intervals hold? | `e02_*.csv` | fig13 | |
| `e03_detection.py` | how weak a tone is detected? | `e03_*.csv` | fig14 | |
| `e04_estimators.py` | periodogram, Bartlett, Welch and this design on the same record | `e04_*.csv` | fig15 | |
| `e05_ecg.py` | does it work on a recorded electrocardiogram? | `e05_*.csv` | fig16 | |
| `e06_ablation.py` | which arithmetic decision matters, and what do the alternatives cost? | `e06_*.csv` | fig17 | Icarus Verilog, Yosys 0.72 |
| `e07_word_length_map.py` | how many data and twiddle bits? | `e07_*.csv` | fig18 | |
| `e08_resources.py` | LUTs, flip-flops, DSP blocks, fabric frequency | `e08_*.csv` | fig19 | Yosys 0.72, Verilator or Icarus; nextpnr-xilinx for the frequency |
| `e09_activity.py` | what do idle units do, what does gating save? | `e09_*.csv` | fig20 | Icarus Verilog |
| `e10_formal.py` | is the RTL right for all inputs? | `e10_formal.csv` | | Yosys |

**Conventions**

* Each script names its question, method, checks and limits in the header.
* Fixed random seeds: the same machine and numpy version give the same tables.
* Every script checks its own result (for example measured noise against the formula) and exits with an error if a check
  fails. CI runs the checks.
* An experiment whose tool is missing is skipped or keeps the stored tables; it says so.
* `common.py` holds paths, CSV helpers and the figure style, `variants.py` the FFT with selectable arithmetic for E6,
  [`rtl/r4_butterfly_variants.v`](rtl/r4_butterfly_variants.v) the same variants in Verilog.
* The ECG excerpt has its own source and licence: [`data/README.md`](data/README.md).

**Your own experiment.** Copy a short one such as `e07_word_length_map.py`, keep the three functions `compute`, `figure` and the
`run(...)` line, and use `hw_psd()` or `hw_fft()` from `common.py` as the device under test. They return the same integers as the
Verilog.
