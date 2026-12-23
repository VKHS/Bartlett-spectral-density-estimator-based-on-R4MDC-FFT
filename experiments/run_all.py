#!/usr/bin/env python3
"""Run the experiments.

    python3 experiments/run_all.py --quick          checks of E1-E10 with few trials (half a minute)
    python3 experiments/run_all.py                  all results and figures (about an hour, E8 dominates)
    python3 experiments/run_all.py --only e01 e05   selected experiments
    python3 experiments/run_all.py --plot           redraw the figures from experiments/results/

E6 (Verilog cross-check), E9 and E10 need Icarus Verilog and Yosys; an experiment whose tools
are missing is reported as skipped.
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
NEEDS = {"e09": ("iverilog",), "e10": ("yosys|yowasp-yosys",)}


def missing(key: str) -> str:
    for t in NEEDS.get(key, ()):
        if not any(shutil.which(c) for c in t.split("|")):
            return t
    return ""


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--only", nargs="*", default=[])
    a = ap.parse_args()
    bad, skipped = [], []
    for f in sorted(HERE.glob("e[0-9][0-9]_*.py")):
        key = f.name[:3]
        if a.only and key not in a.only:
            continue
        if not a.plot and (tool := missing(key)):
            print(f"SKIP {f.stem}: {tool} not found")
            skipped.append(key)
            continue
        opt = ["--plot"] if a.plot else ["--quick"] if a.quick else []
        if subprocess.run([sys.executable, str(f), *opt]).returncode:
            bad.append(key)
    print(f"\n{'FAIL: ' + ', '.join(bad) if bad else 'PASS'}" + (f" (skipped: {', '.join(skipped)})" if skipped else ""))
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
