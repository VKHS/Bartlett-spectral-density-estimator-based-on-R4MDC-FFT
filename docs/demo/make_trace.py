#!/usr/bin/env python3
"""Record which word sits in which register of the N = 16 RTL, clock by clock.

    python3 docs/demo/make_trace.py            writes docs/demo/trace_n16.js

The Verilog design runs in Icarus Verilog with random input; every register value is
looked up in the golden model and replaced by the name of the word it is.  The demo page
and the animation in the README play this recording back.

Code of a cell:  -1  nothing useful
                 64 f + n             input sample x[n] of frame f            (n = 0..15)
                 64 f + 16 + 4 m + n  word n of sub-transform m               (after butterfly 0)
                 64 f + 32 + k        FFT output or power of bin k
A sample that has been used but still sits in the delay line gets 10000 added.
acc[t][k] = number of frames summed up for bin k.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
for p in (ROOT / "python", ROOT / "rtl" / "scripts"):
    sys.path.insert(0, str(p))

from bartlett_r4mdc import R4MDCConfig, r4_fft_safe  # noqa: E402
from bartlett_r4mdc.fft_r4mdc import r4_butterfly_safe  # noqa: E402
from trace_n16 import dcm, run_trace  # noqa: E402

CLOCKS, FRAMES, W = 96, 8, 16
GROUPS = {                                                        # cell group -> trace columns
    "in": ["x_q"],
    "tap1": [f"tap1_{i}" for i in range(4)], "tap2": [f"tap2_{i}" for i in range(4)], "tap3": [f"tap3_{i}" for i in range(4)],
    "bf0": [f"bf0_{q}" for q in range(4)], "mul": [f"m_{q}" for q in range(4)], "rnd": [f"tw_{q}" for q in range(4)],
    "in1": ["in1_0"], "in2": ["in2_0", "in2_1"], "in3": ["in3_0", "in3_1", "in3_2"],
    "sw": [f"sw_{q}" for q in range(4)],
    "out0": ["out0_0", "out0_1", "out0_2"], "out1": ["out1_0", "out1_1"], "out2": ["out2_0"],
    "bf1": [f"bf1_{q}" for q in range(4)], "pw": [f"pw_{q}" for q in range(4)],
}


def main() -> int:
    rng = np.random.default_rng(16)
    x = rng.integers(-23000, 23000, size=(2, 16 * FRAMES))
    tr = run_trace(x[0], x[1], w=W, t=16, n_clk=CLOCKS, tag="demo")
    cfg = R4MDCConfig(log4n=2, w=W, t=16)
    xr, xi = x[0].reshape(FRAMES, 16), x[1].reshape(FRAMES, 16)
    stages: list = []
    yr, yi = r4_fft_safe(xr, xi, cfg, trace=stages)
    bf = r4_butterfly_safe(*[(xr.reshape(FRAMES, 4, 4)[:, m], xi.reshape(FRAMES, 4, 4)[:, m]) for m in range(4)])

    t_x, t_bf, t_tw, t_y, t_pw = {}, {}, {}, {}, {}
    for f in range(FRAMES):
        for i in range(16):
            m, n = divmod(i, 4)                                   # position order: sub-transform m, element n
            t_x[int(xr[f, i]), int(xi[f, i])] = 64 * f + i
            t_bf[int(bf[m][0][f, n]), int(bf[m][1][f, n])] = 64 * f + 16 + i
            t_tw[int(stages[0][1][f, i]), int(stages[0][2][f, i])] = 64 * f + 16 + i
            k = m + 4 * n                                         # output position -> bin (digit reversal)
            t_y[int(yr[f, i]), int(yi[f, i])] = 64 * f + 32 + k
            t_pw[int(yr[f, i]) ** 2 + int(yi[f, i]) ** 2] = 64 * f + 32 + k
    table = {"in": t_x, "tap1": t_x, "tap2": t_x, "tap3": t_x, "bf0": t_bf, "mul": t_bf, "bf1": t_y}

    cells: dict[str, list] = {}
    for g, cols in GROUPS.items():
        rows = []
        for t in range(CLOCKS):
            row = []
            for c in cols:
                v = tr[c][t]
                code = -1 if v is None else (t_pw.get(v, -1) if g == "pw" else table.get(g, t_tw).get(dcm(v, W), -1))
                if g.startswith("tap") and code >= 0:
                    f, n = divmod(code, 64)
                    if t > 13 + n % 4 + 16 * f:                   # last use: operand window of butterfly 0
                        code += 10000
                row.append(code)
            rows.append(row)
        cells[g] = rows

    # frames contained in every accumulator word, from the memory contents
    power = np.zeros((FRAMES, 16), dtype=np.int64)
    for v, code in t_pw.items():
        power[code // 64, code % 64 - 32] = v
    partial = np.cumsum(power, axis=0)
    acc = []
    for t in range(CLOCKS):
        row = []
        for k in range(16):
            v = tr[f"mem{k // 4}_{k % 4}"][t]
            hit = [f + 1 for f in range(FRAMES) if v is not None and partial[f, k] == v]
            row.append(hit[0] if hit else 0)
        acc.append(row)
    ctl = {c: [0 if v is None else v for v in tr[c]] for c in ("sel", "y_valid", "y_tau", "frame", "bf_ph0", "bf_ph1")}
    assert sum(c >= 0 for row in cells["bf1"] for c in row) >= 4 * 16, "FFT outputs not recognised"
    out = {"clocks": CLOCKS, "cells": cells, "acc": acc, "control": ctl}
    path = Path(__file__).with_name("trace_n16.js")
    path.write_text("// Recorded from the Verilog design by docs/demo/make_trace.py -- do not edit.\nvar TRACE_N16 = "
                    + json.dumps(out, separators=(",", ":")) + ";\n")
    print(f"wrote {path.relative_to(ROOT)} ({path.stat().st_size // 1024} kB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
