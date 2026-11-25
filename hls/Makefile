# C simulation of the HLS kernel with a plain C++ compiler (no Vitis needed).
# Under Vitis HLS use run_hls.tcl instead (csim / csynth / cosim / export).
#
#   make            -> N=64, W=16, T=16 against ../build/vectors/N64_W16_T16
#   make N=16 W=16 T=16
#   make N=64 W=10 T=12 VEC=../build/vectors/N64_W10_T12

CXX      ?= g++
N        ?= 64
W        ?= 16
T        ?= 16
LOG4N    := $(shell python3 -c "import math;print(round(math.log($(N),4)))")
VEC      ?= ../build/vectors/N$(N)_W$(W)_T$(T)
BUILD    ?= ../build/hls
BIN      := $(BUILD)/tb_N$(N)_W$(W)_T$(T)
CXXFLAGS ?= -O2 -std=c++14 -Wall -Wextra -Wno-unknown-pragmas -Wno-unused-label
DEFS     := -DBSDE_LOG4N=$(LOG4N) -DBSDE_W=$(W) -DBSDE_T=$(T)
INCS     := -Iinclude -Igenerated

.PHONY: all csim clean
all: csim

$(BIN): src/bartlett_r4mdc_hls.cpp tb/tb_bartlett_r4mdc_hls.cpp include/*.h include/ap_compat/*.h generated/bsde_twiddles.h
	@mkdir -p $(BUILD)
	$(CXX) $(CXXFLAGS) $(DEFS) $(INCS) src/bartlett_r4mdc_hls.cpp tb/tb_bartlett_r4mdc_hls.cpp -o $@

csim: $(BIN)
	$(BIN) $(VEC)

clean:
	rm -rf $(BUILD)
