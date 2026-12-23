#!/usr/bin/env python3
"""E10 -- formal proofs of the building blocks.

Question  Simulation shows that the RTL is right for the operands it tried.  Is it
          right for all of them?
Method    rtl/scripts/run_formal.py lets a SAT solver (Yosys) search for a violation of
          four properties: exact butterfly without overflow, round and saturate of the
          twiddle multiplier, transposition by the delay commutator, holding under a
          low clock enable.  The search starts from an arbitrary register state and
          allows arbitrary inputs, so "none found" is a proof for all cases.
Controls  Every property is also checked on a copy of the RTL with one deliberate
          error, and with an observation window one cycle too short.  Both must be
          refuted; otherwise the proof would be empty.
"""

from __future__ import annotations

import subprocess
import sys

from common import RESULTS, ROOT, check, read_csv, run


def compute(quick: bool) -> None:
    cmd = [sys.executable, str(ROOT / "rtl" / "scripts" / "run_formal.py")]
    cmd += ["--quick"] if quick else ["--csv", str(RESULTS / "e10_formal.csv")]
    r = subprocess.run(cmd)
    check(r.returncode == 0, "all properties proved, all broken copies refuted")
    if not quick:
        q = read_csv("e10_formal.csv")
        print(f"    {len(q)} proofs, {sum(p['seconds'] for p in q):.0f} s in total")


if __name__ == "__main__":
    raise SystemExit(run(__doc__, "E10 formal proofs", compute, None))
