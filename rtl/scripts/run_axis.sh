#!/usr/bin/env bash
# =============================================================================
# Compile and run the bench of the AXI4-Stream wrapper with Icarus Verilog.
#
#   rtl/scripts/run_axis.sh [N] [W] [T] [GATE]          default: 64 16 16 0
# =============================================================================
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
N=${1:-64}; W=${2:-16}; T=${3:-16}; GATE=${4:-0}
case "$N" in
    16) LOG4N=2 ;; 64) LOG4N=3 ;; 256) LOG4N=4 ;; 1024) LOG4N=5 ;;
    *) echo "N must be 16, 64, 256 or 1024" >&2; exit 2 ;;
esac
TAG="N${N}_W${W}_T${T}"
VEC="$ROOT/build/vectors/$TAG"
RUN="$ROOT/build/rtl/axis_${RUN_TAG:-$TAG}"
SRC="${RTL_SRC:-$ROOT/rtl/src}"             # RTL_SRC and RUN_TAG are set by mutation_test.py
command -v iverilog >/dev/null || { echo "iverilog not found" >&2; exit 3; }
[ -f "$VEC/meta.json" ] || python3 "$ROOT/python/scripts/gen_vectors.py" --cfg "$N:$W:$T"
NEST=$(python3 -c "import json,sys;print(json.load(open(sys.argv[1]))['n_estimates'])" "$VEC/meta.json")
mkdir -p "$RUN"
for f in in.mem exp_psd.mem exp_bin.mem; do cp "$VEC/$f" "$RUN/$f"; done
cp "$VEC/tw_N${N}_T${T}.mem" "$RUN/twiddle.mem"
TB=tb_bartlett_psd_axis
iverilog -g2005 -Wall -o "$RUN/sim.vvp" -s "$TB" \
    -P"$TB.LOG4N=$LOG4N" -P"$TB.W=$W" -P"$TB.T=$T" -P"$TB.NEST=$NEST" -P"$TB.GATE_IDLE=$GATE" \
    "$SRC"/*.v "$ROOT/rtl/tb/$TB.v"
( cd "$RUN" && vvp -n sim.vvp | tee sim.log )
grep -q '^PASS' "$RUN/sim.log"
