#!/usr/bin/env python3
"""Regenerate the block diagrams and the model plots of the repository.

    python docs/figures/generate_figures.py                 # all of them into docs/figures/
    python docs/figures/generate_figures.py --only fig04    # one figure
    python docs/figures/generate_figures.py --out /tmp/f --format pdf

fig01 - fig06   block diagrams (SVG)                                    diagrams.py
fig07 - fig11   plots of the bit-accurate models (PNG)                  results.py
fig21 - fig22   module tree with measured resources, word formats (SVG) structure.py
fig23 - fig25   views of an RTL register trace, needs Icarus Verilog    rtl_views.py

--format overrides the file type.  The figures of the experiments (fig12 - fig20) are
drawn by experiments/e01 ... e09, the animation and the preview picture by hero.py.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import figlib  # noqa: E402

figlib.setup_style()

import diagrams  # noqa: E402
import results  # noqa: E402
import rtl_views  # noqa: E402
import structure  # noqa: E402

MODULES = (diagrams, results, structure, rtl_views)

FIG_IDS = {
    "fig_system": "fig01", "fig_datapath": "fig02", "fig_units": "fig03", "fig_commutator": "fig04",
    "fig_sfg16": "fig05", "fig_timing": "fig06", "fig_psd_demo": "fig07", "fig_word_length": "fig08",
    "fig_variance_resolution": "fig09", "fig_scaling": "fig10", "fig_cost": "fig11",
    "fig_hierarchy": "fig21", "fig_word_formats": "fig22", "fig_walkthrough": "fig23",
    "fig_reservation": "fig24", "fig_control": "fig25",
}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(HERE))
    ap.add_argument("--only", default="", help="substring of the figure function / file name")
    ap.add_argument("--format", default="", help="force one output format (svg, png, pdf)")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    if a.format:
        orig = figlib.save

        def save(fig, out_dir, name, formats=None):
            return orig(fig, out_dir, name, formats=(a.format,))
        for m in MODULES:
            m.save = save
    for fn in (fn for m in MODULES for fn in m.ALL):
        if a.only and a.only not in fn.__name__ and a.only != FIG_IDS.get(fn.__name__):
            continue
        for p in fn(out):
            print(f"wrote {p}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
