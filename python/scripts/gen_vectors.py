#!/usr/bin/env python3
"""Generate golden test vectors (RTL / HLS / MATLAB) for one or more configurations.

    python python/scripts/gen_vectors.py                          # N=16 and N=64, W=T=16
    python python/scripts/gen_vectors.py --cfg 256:16:16 --n-est 1
    python python/scripts/gen_vectors.py --cfg 64:10:12 --out build/vectors

Each --cfg is N:W:T.  Output: <out>/N<N>_W<W>_T<T>/{in,exp_fft,exp_psd,exp_bin}.mem,
*.txt and meta.json (see bartlett_r4mdc/vectors.py).
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "python"))

from bartlett_r4mdc import R4MDCConfig  # noqa: E402
from bartlett_r4mdc.twiddle import write_rom_mem  # noqa: E402
from bartlett_r4mdc.vectors import write_vector_set  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cfg", nargs="*", default=["16:16:16", "64:16:16"], help="N:W:T triples")
    ap.add_argument("--n-est", type=int, default=2, help="Bartlett estimates per vector set")
    ap.add_argument("--seed", type=int, default=2019)
    ap.add_argument("--out", default=str(ROOT / "build" / "vectors"))
    a = ap.parse_args()
    for spec in a.cfg:
        n, w, t = (int(v) for v in spec.split(":"))
        log4n = int(round(math.log(n, 4)))
        if 4 ** log4n != n:
            raise SystemExit(f"N = {n} is not a power of 4")
        cfg = R4MDCConfig(log4n=log4n, w=w, t=t)
        out = Path(a.out) / cfg.tag
        meta = write_vector_set(out, cfg, n_est=a.n_est, seed=a.seed)
        # the RTL test bench also needs the ROM image of this (N, T)
        write_rom_mem(out / f"tw_N{n}_T{t}.mem", n, t)
        print(f"{cfg.tag}: {meta['n_samples']} samples, {meta['n_fft_beats']} FFT beats, "
              f"{meta['n_psd_beats']} PSD beats -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
