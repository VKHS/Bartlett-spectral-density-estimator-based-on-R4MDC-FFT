# Convenience targets (see README.md).  All of them work from the repository root.
PY ?= python3

.PHONY: help test vectors twiddles hls rtl matlab smoke smoke-full mutation figures clean

help:
	@echo "make test        Python unit tests"
	@echo "make vectors     golden vectors -> build/vectors"
	@echo "make twiddles    ROM images (rtl/mem) + HLS twiddle header"
	@echo "make hls         HLS C simulation, N=64 W=16 T=16 (g++)"
	@echo "make rtl         RTL simulation, N=64 W=16 T=16 (Icarus Verilog)"
	@echo "make matlab      MATLAB/Octave model vs golden vectors"
	@echo "make smoke       full smoke test   (make smoke-full: + N=256, mutation test)"
	@echo "make mutation    RTL mutation test"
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
