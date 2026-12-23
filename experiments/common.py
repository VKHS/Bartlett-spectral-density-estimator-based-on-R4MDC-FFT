"""Shared helpers of the experiments: paths, arguments, result files, figure style."""

from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "experiments" / "results"
FIGURES = ROOT / "docs" / "figures"
for p in (ROOT / "python", FIGURES):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

import matplotlib.pyplot as plt  # noqa: E402

import figlib  # noqa: E402
from bartlett_r4mdc import (R4MDCConfig, bartlett_psd_fixed, fixed_to_float,  # noqa: E402
                            position_to_natural, r4_fft_safe)
from bartlett_r4mdc.fixed import quantize  # noqa: E402

PAL, SERIES, INK, INK2 = figlib.PAL, figlib.SERIES, figlib.INK, figlib.INK2
# one colour and one marker per word length, the same in every experiment
WL_COLOR = {8: PAL["red"], 10: PAL["yellow"], 12: PAL["aqua"], 14: PAL["violet"], 16: PAL["blue"], 18: PAL["green"]}
WL_MARK = {8: "s", 10: "^", 12: "D", 14: "v", 16: "o", 18: "P"}


def style() -> None:
    """Repository style with type sizes for ~10.5 in wide figures (README / docs width)."""
    figlib.setup_style()
    plt.rcParams.update({"font.size": 10.0, "axes.titlesize": 10.5, "axes.labelsize": 10.0,
                         "xtick.labelsize": 9.0, "ytick.labelsize": 9.0, "legend.fontsize": 9.0,
                         "axes.titleweight": "bold", "lines.linewidth": 1.8, "savefig.dpi": 170})


def run(doc: str, title: str, compute, figure) -> int:
    """Command line shared by all experiments.

    default   compute (writes experiments/results/*.csv), then draw the figure
    --quick   few trials, checks only, nothing written (used by the smoke test)
    --plot    redraw the figure from the stored result files
    """
    ap = argparse.ArgumentParser(description=doc, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true", help="few trials, checks only, no files written")
    ap.add_argument("--plot", action="store_true", help="only redraw the figure from the stored CSV files")
    a = ap.parse_args()
    print(title)
    t = time.time()
    if not a.plot:
        compute(a.quick)
    if not a.quick and figure is not None:
        style()
        figure()
    print(f"  done in {time.time() - t:.1f} s")
    return 0


def config(n: int, w: int = 16, t: int = 16) -> R4MDCConfig:
    return R4MDCConfig(log4n=int(round(np.log(n) / np.log(4))), w=w, t=t)


def hw_psd(x: np.ndarray, cfg: R4MDCConfig) -> np.ndarray:
    """Bartlett PSD of the bit-accurate model: (estimates, N), natural bin order, |x|^2 units."""
    x = np.asarray(x)
    xr, xi = quantize(x.real, cfg.w), quantize(np.imag(x) + np.zeros(x.shape), cfg.w)
    return fixed_to_float(bartlett_psd_fixed(xr, xi, cfg, natural_order=True), cfg)


def hw_fft(xr: np.ndarray, xi: np.ndarray, cfg: R4MDCConfig) -> np.ndarray:
    """FFT output of the bit-accurate model in LSB, natural bin order, complex."""
    yr, yi = r4_fft_safe(xr, xi, cfg)
    return position_to_natural(yr + 1j * yi, cfg)


def circular_noise(shape, sigma2: float, rng: np.random.Generator) -> np.ndarray:
    """Circular complex Gaussian noise with E|x|^2 = sigma2."""
    return np.sqrt(sigma2 / 2.0) * (rng.normal(size=shape) + 1j * rng.normal(size=shape))


def db(x, floor: float = 1e-30):
    return 10.0 * np.log10(np.maximum(x, floor))


def write_csv(name: str, rows: list[dict]) -> Path:
    RESULTS.mkdir(parents=True, exist_ok=True)
    path = RESULTS / name
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, (float, np.floating)) else v) for k, v in r.items()})
    print(f"  wrote {path.relative_to(ROOT)} ({len(rows)} rows)")
    return path


def read_csv(name: str) -> list[dict]:
    """Rows of a result file; numeric fields converted to float."""
    out = []
    with (RESULTS / name).open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            row = {}
            for k, v in r.items():
                try:
                    row[k] = float(v)
                except ValueError:
                    row[k] = v
            out.append(row)
    return out


def dark(color):
    """Darker shade of a series colour for text (contrast on white)."""
    return figlib.shade(color, 0.28)


def save_figure(fig, name: str) -> Path:
    for p in figlib.save(fig, FIGURES, name, formats=("png",)):
        print(f"  wrote {p.relative_to(ROOT)}")
    return p


def check(ok: bool, what: str) -> None:
    """Assertion that names what it checked; experiments abort on the first failure."""
    print(f"  {'ok  ' if ok else 'FAIL'} {what}")
    if not ok:
        raise SystemExit(1)
