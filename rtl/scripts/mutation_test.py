#!/usr/bin/env python3
"""Mutation test of the RTL test benches.

Injects 14 typical design errors into a temporary copy of rtl/src, one at a time,
runs the self-checking bench (Icarus Verilog) and requires every mutant to FAIL:
ten in the estimator (N = 64, W = T = 16, two-estimate golden vectors) and four in
the AXI4-Stream wrapper (N = 16).  The unmodified design must PASS both benches
first.  Exit status 0 = all mutants caught.

    python3 rtl/scripts/mutation_test.py
"""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "rtl" / "src"
CORE = ("run_iverilog.sh", "64", "16", "16", "0")
AXIS = ("run_axis.sh", "16", "16", "16", "0")

MUTANTS = [
    ("r4_butterfly.v", "wire signed [W-1:0] y1i = t1i - t3r;", "wire signed [W-1:0] y1i = t1i + t3r;",
     "sign of the -j term"),
    ("r4_butterfly.v", "wire signed [W-1:0] qar = ar >>> 2;", "wire signed [W-1:0] qar = ar >> 2;",
     "logical instead of arithmetic shift"),
    ("delay_commutator.v", "2'd1: begin s0 <= d1; s1 <= d0; s2 <= d3; s3 <= d2; end",
     "2'd1: begin s0 <= d1; s1 <= d0; s2 <= d2; s3 <= d3; end", "wrong switch permutation"),
    ("cmul_twiddle.v", "wire signed [W+T:0] rnd = {{(W+2){1'b0}}, 1'b1, {(T-2){1'b0}}};",
     "wire signed [W+T:0] rnd = {(W+T+1){1'b0}};", "rounding constant removed"),
    ("cmul_twiddle.v", "(q_r[W+T] ? NEG_MIN : POS_MAX)", "(q_r[W+T] ? POS_MAX : NEG_MIN)",
     "saturation polarity swapped"),
    ("r4mdc_stage.v", "localparam integer BS    = N - D + 4*STAGE + 1;",
     "localparam integer BS    = N - D + 4*STAGE + 2;", "butterfly reference off by one"),
    ("bartlett_accumulator.v", "assign tau_rev[2*g +: 2] = tau2[2*(LOG4N-2-g) +: 2];",
     "assign tau_rev[2*g +: 2] = tau2[2*g +: 2];", "bin digit reversal dropped"),
    ("bartlett_accumulator.v", "wire [AW-1:0] sum    = f2 ? pw_ext : (rd + pw_ext);",
     "wire [AW-1:0] sum    = rd + pw_ext;", "first frame adds instead of overwriting"),
    ("r4_twiddle_stage.v", "if (ce_op) bypass_q <= (n_idx == {LOG2N{1'b0}});", "if (ce_op) bypass_q <= 1'b0;",
     "W^0 bypass disabled"),
    ("r4_twiddle_stage.v", "(n_idx[LOG2D-1:0] == {LOG2D{1'b1}}) ? {(LOG2D+2){1'b0}} : n3 + 2'd3;", "n3 + 2'd3;",
     "3n counter does not restart with n"),
]
WRAPPER_MUTANTS = [
    ("bartlett_psd_axis.v", "wire hold = full && fft_valid && (frame == {L{1'b1}});", "wire hold = 1'b0;",
     "back-pressure ignored"),
    ("bartlett_psd_axis.v", "localparam integer FLUSH = N/4 + 4*LOG4N;", "localparam integer FLUSH = N/4 + 4*LOG4N - 2;",
     "flush after tlast too short"),
    ("bartlett_psd_axis.v", "wire rst_i = !aresetn || (state == ST_RESTART);", "wire rst_i = !aresetn;",
     "no restart after tlast"),
    ("bartlett_psd_axis.v", "m_axis_tlast  <= (k == {L{1'b1}});", "m_axis_tlast  <= (k == {{(L-1){1'b1}}, 1'b0});",
     "tlast one bin early"),
]


def run(src: Path, tag: str, bench: tuple[str, ...]) -> bool:
    env = dict(os.environ, RTL_SRC=str(src), RUN_TAG=tag)
    r = subprocess.run(["bash", str(ROOT / "rtl" / "scripts" / bench[0]), *bench[1:]], env=env, capture_output=True, text=True)
    return r.returncode == 0


def main() -> int:
    if shutil.which("iverilog") is None:
        print("iverilog not found")
        return 3
    tmp = Path(tempfile.mkdtemp(prefix="r4mdc_mut_"))
    try:
        base = tmp / "base"
        shutil.copytree(SRC, base)
        if not (run(base, "mutation_base", CORE) and run(base, "mutation_base", AXIS)):
            print("unmodified design does not pass -- fix that first")
            return 2
        print("unmodified design: PASS")
        missed = 0
        jobs = [(m, CORE) for m in MUTANTS] + [(m, AXIS) for m in WRAPPER_MUTANTS]
        for i, ((fname, old, new, what), bench) in enumerate(jobs, 1):
            d = tmp / f"m{i}"
            shutil.copytree(SRC, d)
            text = (d / fname).read_text()
            if old not in text:
                print(f"  mutant {i:2d}: pattern not found in {fname}")
                missed += 1
                continue
            (d / fname).write_text(text.replace(old, new, 1))
            caught = not run(d, f"mutation_{i}", bench)
            missed += 0 if caught else 1
            print(f"  mutant {i:2d}: {what:<42s} {'caught' if caught else 'MISSED'}")
        print("PASS" if missed == 0 else f"FAIL: {missed} mutant(s) not caught")
        return 0 if missed == 0 else 1
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    raise SystemExit(main())
