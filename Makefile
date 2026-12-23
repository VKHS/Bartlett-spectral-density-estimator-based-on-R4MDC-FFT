# Convenience targets (see README.md).  All of them work from the repository root.
PY ?= python3

.PHONY: help test vectors twiddles hls rtl axis matlab web smoke smoke-full mutation formal experiments synth figures clean

help:
	@echo "make test        Python unit tests"
	@echo "make vectors     golden vectors -> build/vectors"
	@echo "make twiddles    ROM images (rtl/mem) + HLS twiddle header"
	@echo "make hls         HLS C simulation, N=64 W=16 T=16 (g++)"
	@echo "make rtl         RTL simulation, N=64 W=16 T=16 (Icarus Verilog)"
	@echo "make axis        simulation of the AXI4-Stream wrapper"
	@echo "make matlab      MATLAB/Octave model vs golden vectors"
	@echo "make web         JavaScript model of the browser demo vs golden vectors"
	@echo "make smoke       full smoke test   (make smoke-full: + N=256, mutation test)"
	@echo "make mutation    RTL mutation test"
	@echo "make formal      formal proofs (Yosys)"
	@echo "make experiments checks of all experiments, few trials"
	@echo "make synth       7-series synthesis with simulated netlist, N=64 W=16 (Yosys)"
	@echo "make figures     regenerate docs/figures"

test:
	$(PY) -m pytest -q python/tests

vectors:
	$(PY) python/scripts/gen_vectors.py --cfg 16:16:16 64:16:16 64:10:12

twiddles:
	$(PY) python/scripts/gen_twiddles.py

hls: vectors
	$(MAKE) -C hls N=64 W=16 T=16

rtl: vectors
	bash rtl/scripts/run_iverilog.sh 64 16 16

axis: vectors
	bash rtl/scripts/run_axis.sh 64 16 16

web: vectors
	node docs/demo/test_model.js

formal:
	$(PY) rtl/scripts/run_formal.py

experiments:
	$(PY) experiments/run_all.py --quick

synth:
	$(PY) rtl/scripts/synth_yosys.py --cfg 64:16:16 --blocks

matlab: vectors
	octave-cli --no-window-system --quiet --eval "cd('matlab'); exit(~smoke_test_matlab())"

smoke:
	./smoke_test.sh

smoke-full:
	./smoke_test.sh --full

mutation:
	$(PY) rtl/scripts/mutation_test.py

figures:
	$(PY) docs/figures/generate_figures.py

clean:
	rm -rf build
