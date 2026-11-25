#!/usr/bin/env python3
"""Generate the twiddle ROMs used by the RTL ($readmemh) and the HLS kernel.

    python python/scripts/gen_twiddles.py                       # repo defaults
    python python/scripts/gen_twiddles.py --mem 256:16 --hls 256:16
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "python"))

from bartlett_r4mdc.twiddle import write_rom_header, write_rom_mem  # noqa: E402

DEFAULT_MEM = [(n, t) for n in (16, 64, 256, 1024) for t in (12, 16)]
DEFAULT_HLS = [(n, t) for n in (16, 64, 256, 1024) for t in (12, 16)]


def parse_pairs(items: list[str]) -> list[tuple[int, int]]:
    out = []
    for it in items:
        n, t = it.split(":")
        out.append((int(n), int(t)))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mem", nargs="*", default=None, help="N:T pairs for rtl/mem/tw_N<N>_T<T>.mem")
    ap.add_argument("--hls", nargs="*", default=None, help="N:T pairs for hls/generated/bsde_twiddles.h")
    ap.add_argument("--mem-dir", default=str(ROOT / "rtl" / "mem"))
    ap.add_argument("--hls-header", default=str(ROOT / "hls" / "generated" / "bsde_twiddles.h"))
    a = ap.parse_args()
    mem = DEFAULT_MEM if a.mem is None else parse_pairs(a.mem)
    hls = DEFAULT_HLS if a.hls is None else parse_pairs(a.hls)
    for n, t in mem:
        p = write_rom_mem(Path(a.mem_dir) / f"tw_N{n}_T{t}.mem", n, t)
        print(f"wrote {p.relative_to(ROOT) if p.is_relative_to(ROOT) else p}")
    if hls:
        p = write_rom_header(a.hls_header, hls)
        print(f"wrote {p.relative_to(ROOT) if p.is_relative_to(ROOT) else p} ({len(hls)} configurations)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
