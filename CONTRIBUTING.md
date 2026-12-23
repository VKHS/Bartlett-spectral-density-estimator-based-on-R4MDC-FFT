# Contributing

Bug reports, questions, board results and code are welcome. If you look for something to do, see the
[extension ideas](docs/extension_ideas.md); they are sorted by size and each one says how to know that it works.

## Set up

```bash
git clone https://github.com/VKHS/Bartlett-spectral-density-estimator-based-on-R4MDC-FFT.git
cd Bartlett-spectral-density-estimator-based-on-R4MDC-FFT
pip install -r python/requirements.txt
sudo apt install iverilog octave g++ make        # optional, each part is skipped if its tool is missing
./smoke_test.sh
```

## The one rule

**All implementations compute the same integers.** Python is the reference; Verilog, HLS, MATLAB and the browser model
are compared with it bit for bit. A change to the arithmetic therefore touches all of them:

| what | where |
|---|---|
| reference | `python/bartlett_r4mdc/fft_r4mdc.py`, `bartlett.py` |
| Verilog | `rtl/src/` |
| HLS | `hls/src/bartlett_r4mdc_hls.cpp` |
| MATLAB / Octave | `matlab/r4_fft_safe.m`, `bartlett_psd_fixed.m` |
| browser | `docs/demo/model.js` |

A change that alters the results should be a parameter whose default keeps the present behaviour.

## Before you open a pull request

```bash
./smoke_test.sh --full                        # everything, about three minutes
python3 rtl/scripts/run_formal.py --quick     # if you touched butterfly, multiplier or commutator
python3 experiments/run_all.py --quick        # if you touched the models
```

* New RTL needs a self-checking bench. Check the bench itself: break the design on purpose and see it fail
  (`rtl/scripts/mutation_test.py` shows how).
* Numbers in the documentation come from a script in the repository. Name the script.
* Verilog-2005 for `rtl/src`, one module per file, a header comment that says what the module does and when its outputs
  are valid.

## Results from your board

Please use the issue form *Board or tool result*. Device, tool version, configuration, clock and the utilisation table are
enough. They help everybody who has to choose a device.

## Licence

Contributions are accepted under the [MIT licence](LICENSE) of the repository.
