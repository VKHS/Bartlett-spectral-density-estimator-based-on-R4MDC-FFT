#!/usr/bin/env bash
# =============================================================================
# Smoke test of the R4MDC Bartlett PSD estimator.
#
#   ./smoke_test.sh                 N = 16, 64 (W = T = 16) and N = 64 (W = 10, T = 12)
#   ./smoke_test.sh --full          + N = 256 and the RTL mutation test
#   ./smoke_test.sh --only rtl      python | hls | rtl | matlab
#
# 1. Python unit tests                       (python3 + numpy/scipy/pytest)
# 2. golden vectors                          (python3)
# 3. HLS kernel C simulation                 (g++ or clang++)
# 4. Verilog RTL simulation                  (Icarus Verilog)
# 5. MATLAB / GNU Octave model               (octave-cli, octave or matlab)
#
# Every comparison is bit-exact.  Missing tools give SKIP; the exit status is
# non-zero if anything FAILs.  Logs: build/smoke_logs/.
# =============================================================================
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

FULL=0
ONLY=""
while [ $# -gt 0 ]; do
    case "$1" in
        --full) FULL=1 ;;
        --only) ONLY="$2"; shift ;;
        -h|--help) sed -n '2,18p' "$0"; exit 0 ;;
        *) echo "unknown option $1" >&2; exit 2 ;;
    esac
    shift
done

CONFIGS=("16:16:16" "64:16:16" "64:10:12")
[ "$FULL" = 1 ] && CONFIGS+=("256:16:16")
LOGS="$ROOT/build/smoke_logs"
mkdir -p "$LOGS"
NAMES=()
STATES=()

want() { [ -z "$ONLY" ] || [ "$ONLY" = "$1" ]; }

record() {   # name status logfile
    NAMES+=("$1")
    STATES+=("$2")
    printf '  %-36s %s\n' "$1" "$2"
    if [ "$2" = "FAIL" ] && [ "${GITHUB_ACTIONS:-}" = "true" ] && [ -n "${3:-}" ] && [ -f "$3" ]; then
        # surface the failure as a workflow annotation
        echo "::error title=$1::$(tail -n 25 "$3" | tr '\n' '|' | sed 's/%/%25/g')"
    fi
}

run() {      # name logfile command...
    local name="$1" log="$2"
    shift 2
    if "$@" >"$log" 2>&1; then record "$name" PASS "$log"; else record "$name" FAIL "$log"; fi
}

echo "R4MDC Bartlett PSD estimator -- smoke test (${CONFIGS[*]})"

# ---------------------------------------------------------------- 1. python
if want python; then
    if python3 -c "import numpy, scipy, pytest" 2>/dev/null; then
        run "python unit tests" "$LOGS/pytest.log" python3 -m pytest -q python/tests
    else
        record "python unit tests" "SKIP (pip install -r python/requirements.txt)"
    fi
fi

# --------------------------------------------------------- 2. golden vectors
if python3 -c "import numpy, scipy" 2>/dev/null; then
    run "golden vectors" "$LOGS/vectors.log" python3 python/scripts/gen_vectors.py --cfg "${CONFIGS[@]}"
else
    record "golden vectors" "FAIL (numpy/scipy missing)"
fi

# ------------------------------------------------------------------- 3. HLS
if want hls; then
    CXX_BIN="$(command -v g++ || command -v clang++ || true)"
    if [ -n "$CXX_BIN" ]; then
        for c in "${CONFIGS[@]}"; do
            IFS=: read -r N W T <<<"$c"
            run "HLS C-sim   N${N}_W${W}_T${T}" "$LOGS/hls_N${N}_W${W}_T${T}.log" \
                make -s -C hls CXX="$CXX_BIN" N="$N" W="$W" T="$T"
        done
    else
        record "HLS C-sim" "SKIP (no C++ compiler)"
    fi
fi

# ------------------------------------------------------------------- 4. RTL
if want rtl; then
    if command -v iverilog >/dev/null 2>&1; then
        for c in "${CONFIGS[@]}"; do
            IFS=: read -r N W T <<<"$c"
            run "RTL sim     N${N}_W${W}_T${T}" "$LOGS/rtl_N${N}_W${W}_T${T}.log" \
                bash rtl/scripts/run_iverilog.sh "$N" "$W" "$T" 1
        done
        if [ "$FULL" = 1 ]; then
            run "RTL mutation test (9 mutants)" "$LOGS/rtl_mutation.log" python3 rtl/scripts/mutation_test.py
        fi
    else
        record "RTL sim" "SKIP (iverilog not found)"
    fi
fi

# ---------------------------------------------------------------- 5. MATLAB
if want matlab; then
    if command -v octave-cli >/dev/null 2>&1; then
        run "MATLAB model (Octave)" "$LOGS/matlab.log" \
            octave-cli --no-window-system --quiet --eval "cd('$ROOT/matlab'); exit(~smoke_test_matlab())"
    elif command -v octave >/dev/null 2>&1; then
        run "MATLAB model (Octave)" "$LOGS/matlab.log" \
            octave --no-gui --quiet --eval "cd('$ROOT/matlab'); exit(~smoke_test_matlab())"
    elif command -v matlab >/dev/null 2>&1; then
        run "MATLAB model" "$LOGS/matlab.log" \
            matlab -batch "cd('$ROOT/matlab'); exit(~smoke_test_matlab())"
    else
        record "MATLAB model" "SKIP (no octave/matlab)"
    fi
fi

# --------------------------------------------------------------- summary
echo
echo "================ smoke test summary ================"
fail=0
for i in "${!NAMES[@]}"; do
    printf '  %-36s %s\n' "${NAMES[$i]}" "${STATES[$i]}"
    case "${STATES[$i]}" in FAIL*) fail=1 ;; esac
done
echo "===================================================="
if [ "$fail" = 0 ]; then echo "SMOKE TEST PASSED"; else echo "SMOKE TEST FAILED (logs in build/smoke_logs)"; fi
exit "$fail"
