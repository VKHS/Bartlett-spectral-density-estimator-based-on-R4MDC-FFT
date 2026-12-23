#!/usr/bin/env python3
"""Prove block-level properties of the RTL for ALL inputs (Yosys SAT).

    python3 rtl/scripts/run_formal.py            # every proof, about three minutes
    python3 rtl/scripts/run_formal.py --quick    # smallest configuration of each
    python3 rtl/scripts/run_formal.py --csv experiments/results/e10_formal.csv

Properties (rtl/formal/*.v)
  butterfly      outputs = radix-4 butterfly of floor(x/4), no overflow in W bits
  multiplier     y = clamp(round-half-up(x w / 2^(T-1))), or x when bypassed;
                 the four products are replaced by free values within the range of
                 a W x T multiplier, so the proof covers all operands
  commutator     4 x 4 chunk transposition with 3 D + 1 cycles delay
  commutator, ce = 0   outputs hold while the clock enable is low

Method.  The units have no feedback: after a known number of cycles (the window) every
register holds a value that depends on the inputs of the window only.  The solver starts
from an ARBITRARY register state, applies arbitrary inputs for one window and looks for a
violation at its end.  If there is none, the property holds at every time of every run.

A proof that cannot fail proves nothing.  Every property is therefore also checked
  - on a copy of the RTL with one deliberate error, and
  - with a window one cycle too short,
and must be refuted in both cases.
"""

from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from synth_yosys import ROOT, find_yosys, yosys_version  # noqa: E402

SRC, FV = ROOT / "rtl" / "src", ROOT / "rtl" / "formal"
RUN = ROOT / "build" / "formal"

# property, configuration, harness, sources, parameters, free products?, window in cycles, in --quick?
PROOFS = [
    *[("butterfly", f"W = {w}", "fv_butterfly", ["r4_butterfly.v"], dict(W=w), False, 1, w == 8) for w in (8, 12, 16, 18, 24)],
    *[("multiplier", f"W = {w}, T = {t}", "fv_cmul_twiddle", ["cmul_twiddle.v"], dict(W=w, T=t), True, 2, (w, t) == (8, 8))
      for w, t in ((8, 8), (12, 12), (16, 12), (16, 16), (18, 18), (24, 24))],
    *[("commutator", f"D = {d}", "fv_delay_commutator", ["delay_commutator.v", "delay_line.v"], dict(D=d), False, 6 * d + 1, d == 4)
      for d in (1, 4, 16, 64)],
    ("commutator, ce = 0", "D = 4", "fv_delay_commutator", ["delay_commutator.v", "delay_line.v"], dict(D=4, STALL=1), False, 1, True),
]
# property -> (file, correct text, broken text, description)
BREAK = {
    "butterfly": ("r4_butterfly.v", "y3r = t1r - t3i", "y3r = t1r + t3i", "sign of one adder"),
    "multiplier": ("cmul_twiddle.v", "(q_r[W+T] ? NEG_MIN : POS_MAX)", "(q_r[W+T] ? POS_MAX : NEG_MIN)", "saturation limits swapped"),
    "commutator": ("delay_commutator.v", "2'd2: begin s0 <= d2; s1 <= d1;", "2'd2: begin s0 <= d1; s1 <= d2;", "two switch inputs swapped"),
    "commutator, ce = 0": ("delay_line.v", "if (ce) begin", "if (1'b1) begin", "clock enable ignored"),
}


def prove(exe: str, tag: str, src: Path, harness: str, files: list[str], par: dict, free: bool, window: int) -> tuple[str, float]:
    """Return ("proved" | "refuted" | "open", seconds)."""
    run = RUN / tag
    shutil.rmtree(run, ignore_errors=True)
    run.mkdir(parents=True)
    for f in files:
        shutil.copy(src / f, run / f)
    shutil.copy(FV / f"{harness}.v", run / f"{harness}.v")
    chparam = " ".join(f"-chparam {k} {v}" for k, v in par.items())
    # design and reference use identical products: after merging exactly four multipliers must be left
    cut = "opt_merge\nselect -assert-count 4 t:$mul\ncutpoint t:$mul\nopt -full\n" if free else ""
    (run / "proof.ys").write_text(
        f"read_verilog -sv -formal {harness}.v {' '.join(files)}\nhierarchy -top {harness} {chparam}\nprep -flatten\nmemory_map\n"
        f"opt -full\n{cut}setattr -unset init w:*\nsat -seq {window + 1} -prove-skip {window} -prove-asserts -set-assumes\n")
    t = time.time()
    r = subprocess.run([exe, "-l", "proof.log", "proof.ys"], cwd=run, capture_output=True, text=True)
    dt = time.time() - t
    log = (run / "proof.log").read_text(errors="replace")
    if r.returncode:
        raise SystemExit(f"Yosys failed on {tag}:\n{(r.stderr or log)[-1200:]}")
    if "SAT proof finished - no model found: SUCCESS!" in log:
        return "proved", dt
    return ("refuted" if "SAT proof finished - model found: FAIL!" in log else "open"), dt


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true", help="smallest configuration of each property")
    ap.add_argument("--csv", default="", help="write the result table to this file")
    a = ap.parse_args()
    exe = find_yosys()
    ver = yosys_version(exe)
    print(f"Yosys {ver}, SAT from an arbitrary initial state")
    rows, bad, broken_done = [], 0, set()
    for prop, conf, harness, files, par, free, window, quick in PROOFS:
        if a.quick and not quick:
            continue
        tag = "".join(ch if ch.isalnum() else "_" for ch in f"{prop}_{conf}")
        res, dt = prove(exe, tag, SRC, harness, files, par, free, window)
        ok = res == "proved"
        neg = ""
        if prop not in broken_done:                       # negative controls, once per property
            broken_done.add(prop)
            name, good, wrong, what = BREAK[prop]
            mut = RUN / f"{tag}_mutant_src"
            shutil.rmtree(mut, ignore_errors=True)
            shutil.copytree(SRC, mut)
            text = (mut / name).read_text()
            assert text.count(good) >= 1, f"{name}: text to break not found"
            (mut / name).write_text(text.replace(good, wrong, 1))
            nres, _ = prove(exe, f"{tag}_mutant", mut, harness, files, par, free, window)
            sres, _ = prove(exe, f"{tag}_short", SRC, harness, files, par, free, window - 1)
            neg = f"broken copy ({what}): {nres}; window too short: {sres}"
            ok = ok and nres == sres == "refuted"
        bad += not ok
        rows.append({"property": prop, "configuration": conf, "window_cycles": window, "result": res, "seconds": round(dt, 1), "negative_controls": neg, "yosys": ver})
        print(f"  {'ok  ' if ok else 'FAIL'} {prop:20s} {conf:16s} {res:8s} {dt:6.1f} s   {neg}", flush=True)
    if a.csv:
        Path(a.csv).parent.mkdir(parents=True, exist_ok=True)
        with open(a.csv, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(f"wrote {a.csv}")
    print("PASS" if not bad else f"FAIL: {bad} item(s)")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
