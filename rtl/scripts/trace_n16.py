#!/usr/bin/env python3
"""Register-level trace of the N = 16 RTL: run tb_trace_n16.v and parse it.

    from trace_n16 import run_trace, dcm            # used by docs/figures/rtl_views.py
    tr = run_trace(xr, xi, w=16, t=16, n_clk=80)    # {"t": [...], "x_q": [...], ...}
    dcm(tr["x_q"][5], 16)                           # packed word -> (re, im)

Every column holds one Python int per clock (None while the register is still
undefined).  Command line: print the first clocks of a random-input run.
"""

from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "python"))

from bartlett_r4mdc.fixed import to_unsigned  # noqa: E402
from bartlett_r4mdc.twiddle import write_rom_mem  # noqa: E402


def dcm(word: int | None, w: int) -> tuple[int, int] | None:
    """Unpack a complex word {re[w-1:0], im[w-1:0]} into signed integers."""
    if word is None:
        return None
    m = (1 << w) - 1
    re, im = (word >> w) & m, word & m
    sgn = 1 << (w - 1)
    return (re - (re & sgn) * 2, im - (im & sgn) * 2)


def run_trace(xr, xi, w: int = 16, t: int = 16, n_clk: int = 300, idle_at: int = 0, idle_len: int = 0,
              gate_idle: int = 0, tag: str = "trace") -> dict[str, list]:
    if shutil.which("iverilog") is None:
        raise RuntimeError("iverilog not found")
    run = ROOT / "build" / "rtl" / tag
    run.mkdir(parents=True, exist_ok=True)
    ur, ui = to_unsigned(np.asarray(xr), w), to_unsigned(np.asarray(xi), w)
    digits = (2 * w + 3) // 4
    (run / "in.mem").write_text("\n".join(f"{(int(a) << w) | int(b):0{digits}x}" for a, b in zip(ur, ui)) + "\n")
    write_rom_mem(run / "twiddle.mem", 16, t)
    tb = "tb_trace_n16"
    par = dict(W=w, T=t, NSAMP=len(ur), NCLK=n_clk, IDLE_AT=idle_at, IDLE_LEN=idle_len, GATE_IDLE=gate_idle)
    subprocess.run(["iverilog", "-g2005", "-o", str(run / "trace.vvp"), "-s", tb]
                   + [f"-P{tb}.{k}={v}" for k, v in par.items()]
                   + [str(p) for p in sorted((ROOT / "rtl" / "src").glob("*.v"))]
                   + [str(ROOT / "rtl" / "tb" / f"{tb}.v")], check=True)
    subprocess.run(["vvp", "-n", "trace.vvp"], cwd=run, check=True, capture_output=True)
    lines = (run / "trace.txt").read_text().splitlines()
    names = lines[0].split()
    cols: dict[str, list] = {n: [] for n in names}
    for ln in lines[1:]:
        for n, v in zip(names, ln.split()):
            cols[n].append(None if "x" in v.lower() else int(v, 16))
    return cols


if __name__ == "__main__":
    rng = np.random.default_rng(1)
    x = rng.integers(-20000, 20000, size=(2, 64))
    tr = run_trace(x[0], x[1], n_clk=48)
    for name in ("clk", "t", "bf_ph0", "dc_ph1", "bf_ph1", "sel", "n_idx0", "bypass0", "y_valid", "y_tau", "frame"):
        print(f"{name:8s}", " ".join("--" if v is None else f"{v:2d}" for v in tr[name]))
