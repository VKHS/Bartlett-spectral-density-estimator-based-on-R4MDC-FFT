#!/usr/bin/env bash
# =============================================================================
# Same bench and checks as run_iverilog.sh, compiled with Verilator (5 or newer).
# About 50 times faster; use it for N = 1024 (two million samples).
#
#   rtl/scripts/run_verilator.sh [N] [W] [T] [GAPS] [GATE]      default: 1024 16 16 0 0
# =============================================================================
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
N=${1:-1024}; W=${2:-16}; T=${3:-16}; GAPS=${4:-0}; GATE=${5:-0}
case "$N" in
    16) LOG4N=2 ;; 64) LOG4N=3 ;; 256) LOG4N=4 ;; 1024) LOG4N=5 ;;
    *) echo "N must be 16, 64, 256 or 1024" >&2; exit 2 ;;
esac
TAG="N${N}_W${W}_T${T}"
VEC="$ROOT/build/vectors/$TAG"
RUN="$ROOT/build/rtl/verilator_$TAG"
command -v verilator >/dev/null || { echo "verilator not found" >&2; exit 3; }
[ -f "$VEC/meta.json" ] || python3 "$ROOT/python/scripts/gen_vectors.py" --cfg "$N:$W:$T"
NEST=$(python3 -c "import json,sys;print(json.load(open(sys.argv[1]))['n_estimates'])" "$VEC/meta.json")
mkdir -p "$RUN"
for f in in.mem exp_fft.mem exp_psd.mem exp_bin.mem; do cp "$VEC/$f" "$RUN/$f"; done
cp "$VEC/tw_N${N}_T${T}.mem" "$RUN/twiddle.mem"
TB=tb_bartlett_psd_r4mdc
cd "$RUN"
verilator --binary --timing -j 0 -O3 --unroll-count 2048 --unroll-stmts 200000 -Wno-fatal -Wno-lint -Wno-style -Wno-TIMESCALEMOD --top-module "$TB" -Mdir obj \
    -GLOG4N="$LOG4N" -GW="$W" -GT="$T" -GNEST="$NEST" -GGAPS="$GAPS" -GGATE_IDLE="$GATE" \
    "$ROOT"/rtl/src/*.v "$ROOT/rtl/tb/$TB.v" > build.log 2>&1 || { tail -20 build.log; exit 1; }
"./obj/V$TB" | tee sim.log
grep -q '^PASS' sim.log
