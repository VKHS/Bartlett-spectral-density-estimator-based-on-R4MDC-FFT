#!/usr/bin/env python3
"""E6 -- ablation of the arithmetic decisions.

Question  What does each arithmetic decision of the design contribute, and what
          would the alternatives cost?
Method    The golden FFT with selectable scaler placement (before / after the
          adders, truncated / rounded), product rounding and W^0 bypass
          (experiments/variants.py), N = 64.
          (a) output noise per component in LSB^2, split into the systematic
              offset and the random part;
          (b) FFT output SQNR against the word length;
          (c) LUTs of the whole estimator (Yosys, 7-series) with each butterfly of
              experiments/rtl/r4_butterfly_variants.v, and with one more bit of word
              length.  The Verilog butterflies are compared with the Python variants on
              random and extreme operands first, and every netlist has to reproduce the
              FFT beats and PSD bins of its own Python variant before it counts.

The cost is taken from the complete estimator on purpose: a scaler behind the adders
also makes the delay lines two bits wider, and the mapper finds other optimisations in
the full design than in a single butterfly.

    python3 experiments/e06_ablation.py            about 8 min, nearly all of it for (c)
"""

from __future__ import annotations

import shutil
import subprocess
import sys

import numpy as np

from common import PAL, RESULTS, ROOT, check, config, plt, read_csv, run, save_figure, write_csv
from bartlett_r4mdc import position_to_natural, r4_fft_safe, sqnr_db
from bartlett_r4mdc.fixed import quantize, smax, smin, to_unsigned
from bartlett_r4mdc.signals import random_disc
from variants import SCALERS, butterfly, fft_variant

CASES = [  # name, arguments
    ("the design: ÷4 before the adders, truncated", {}),
    ("design + carry-in on output X₀", {"scaler": "carry_in"}),
    ("÷4 before the adders, rounded", {"scaler": "round_in"}),
    ("÷4 after the adders, truncated", {"scaler": "floor_out"}),
    ("÷4 after the adders, rounded", {"scaler": "round_out"}),
    ("design, but products truncated", {"product": "trunc"}),
    ("design, but no W⁰ bypass", {"bypass": False}),
    ("no scaling (adders wrap)", {"scaler": "none"}),
]


def measure(n: int, w: int, t: int, args: dict, frames: int, seed: int) -> dict:
    cfg = config(n, w, t)
    rng = np.random.default_rng(seed)
    x = random_disc(frames * n, rng, 0.95)
    xr, xi = quantize(x.real, w).reshape(frames, n), quantize(x.imag, w).reshape(frames, n)
    yr, yi = fft_variant(xr, xi, cfg, **args)
    gain = 1.0 if args.get("scaler") == "none" else 1.0 / n
    y, ref = position_to_natural(yr + 1j * yi, cfg), np.fft.fft(xr + 1j * xi, axis=-1) * gain
    e = y - ref
    m = e.mean(axis=0)
    off = np.mean(np.abs(m) ** 2) / 2 - np.mean(np.abs(e - m) ** 2) / 2 / frames      # unbiased offset power
    return {"offset_LSB2": max(off, 0.0), "random_LSB2": np.mean(np.abs(e - m) ** 2) / 2,
            "SQNR_dB": sqnr_db(np.r_[ref.real.ravel(), ref.imag.ravel()], np.r_[y.real.ravel(), y.imag.ravel()])}


def verilog_matches_python(w: int = 16, count: int = 4000) -> None:
    """Simulate the four Verilog butterflies on random and extreme operands."""
    d = ROOT / "build" / "e06"
    d.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(6)
    v = rng.integers(smin(w), smax(w) + 1, size=(8, count))
    ext = rng.integers(0, 2, size=(8, count // 4))
    v[:, : count // 4] = np.where(ext == 1, smax(w), smin(w))
    u = to_unsigned(v, w)
    (d / "op.mem").write_text("\n".join("".join(f"{int(u[i, j]):0{w // 4}x}" for i in range(8)) for j in range(count)) + "\n")
    (d / "tb.v").write_text(f"""module tb; parameter MODE = 0; reg clk = 0; reg [{8 * w - 1}:0] op [0:{count - 1}]; reg [{8 * w - 1}:0] v; wire [{8 * w - 1}:0] y; integer i, fd;
r4_butterfly_variants #(.W({w}), .MODE(MODE)) dut (.clk(clk), .ce(1'b1), .a(v[{8 * w - 1}:{6 * w}]), .b(v[{6 * w - 1}:{4 * w}]), .c(v[{4 * w - 1}:{2 * w}]), .d(v[{2 * w - 1}:0]), .y(y));
initial begin $readmemh("op.mem", op); fd = $fopen("y.txt", "w"); for (i = 0; i < {count}; i = i + 1) begin v = op[i]; #1 clk = 1; #1 $fdisplay(fd, "%h", y); clk = 0; #1; end $fclose(fd); end endmodule
""")
    for mode, scaler in enumerate(SCALERS):
        subprocess.run(["iverilog", "-g2005", f"-Ptb.MODE={mode}", "-o", "tb.vvp", "tb.v",
                        str(ROOT / "experiments/rtl/r4_butterfly_variants.v")], cwd=d, check=True)
        subprocess.run(["vvp", "-n", "tb.vvp"], cwd=d, check=True, capture_output=True)
        got = [int(line, 16) for line in (d / "y.txt").read_text().split()]
        out = butterfly([(v[2 * i], v[2 * i + 1]) for i in range(4)], w, scaler)
        bad = 0
        for j, word in enumerate(got):
            for m, (re_, im_) in enumerate(out):
                exp = (int(to_unsigned(re_[j], w)) << w) | int(to_unsigned(im_[j], w))
                bad += ((word >> (2 * w * m)) & ((1 << 2 * w) - 1)) != exp
        check(bad == 0, f"Verilog butterfly '{scaler}' equals the Python variant on {count} operand sets")


DESIGN = CASES[0][0]
ONE_MORE_BIT = "design, one more bit (W = T = 17)"
CARRY_AND_BIT = "carry-in and one more bit (W = T = 17)"
ADAPTER = """module r4_butterfly #(parameter integer W = 16) (input wire clk, input wire ce,
    input wire [2*W-1:0] a, input wire [2*W-1:0] b, input wire [2*W-1:0] c, input wire [2*W-1:0] d,
    output wire [2*W-1:0] x0, output wire [2*W-1:0] x1, output wire [2*W-1:0] x2, output wire [2*W-1:0] x3);
    r4_butterfly_variants #(.W(W), .MODE(%d)) v (.clk(clk), .ce(ce), .a(a), .b(b), .c(c), .d(d), .y({x3, x2, x1, x0}));
endmodule
"""


def estimator_cost(gain: dict[str, float]) -> list[dict]:
    """Synthesise the complete estimator, N = 64, with every butterfly variant at W = 16 and two of them at W = 17."""
    sys.path.insert(0, str(ROOT / "rtl" / "scripts"))
    import synth_yosys as sy
    from bartlett_r4mdc import bartlett, vectors
    exe, rows = sy.find_yosys(), []
    sy.KEEP += " w:*u_bf.v.y"
    names = {args.get("scaler", "floor_in"): name for name, args in CASES if set(args) <= {"scaler"}}
    jobs = [(names[s], s, 16) for s in SCALERS] + [(ONE_MORE_BIT, "floor_in", 17), (CARRY_AND_BIT, "carry_in", 17)]
    for name, scaler, w in jobs:
        run_dir = sy.prepare(64, w, w, 0, f"e06_{scaler}_W{w}")
        shutil.copy(ROOT / "experiments/rtl/r4_butterfly_variants.v", run_dir / "src")
        (run_dir / "src" / "r4_butterfly.v").write_text(ADAPTER % SCALERS.index(scaler))
        original = bartlett.r4_fft_safe
        bartlett.r4_fft_safe = vectors.r4_fft_safe = lambda xr, xi, cfg: fft_variant(xr, xi, cfg, scaler=scaler)
        try:
            vectors.write_vector_set(run_dir / "vec", config(64, w, w))
        finally:
            bartlett.r4_fft_safe = vectors.r4_fft_safe = original
        for f in ("in.mem", "exp_fft.mem", "exp_psd.mem", "exp_bin.mem"):
            shutil.copy(run_dir / "vec" / f, run_dir / f)
        res = sy.summary(sy.count(sy.synthesise(exe, run_dir, blocks=False)))
        ok, sim = sy.gate_level_check(exe, run_dir, 64, w, w)
        check(ok, f"estimator netlist '{scaler}', W = {w}, reproduces its Python variant ({sim})")
        keys = ("LUT_logic", "LUT_SRL", "LUT_RAM", "LUT_total", "FF", "CARRY4", "DSP48E1")
        rows.append({"variant": name, "N": 64, "W": w, "T": w, **{k: res[k] for k in keys},
                     "SQNR_gain_dB": gain[name], "gate_level": "PASS", "yosys": sy.yosys_version(exe)})
    base = rows[0]
    for r in rows:
        extra, g = r["LUT_total"] - base["LUT_total"], r["SQNR_gain_dB"]
        print(f"    {r['variant']:46s} {r['LUT_total']:5d} LUT ({extra:+4d})  {r['FF']:5d} FF ({r['FF'] - base['FF']:+4d})  {g:+5.1f} dB")
    return rows


def compute(quick: bool) -> None:
    cfg = config(64, 12, 12)
    rng = np.random.default_rng(1)
    xr, xi = rng.integers(-2048, 2048, (50, 64)), rng.integers(-2048, 2048, (50, 64))
    a, b = fft_variant(xr, xi, cfg), r4_fft_safe(xr, xi, cfg)
    check(np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1]), "default variant equals the golden model bit for bit")
    frames = 4000 if quick else 60000
    rows = []
    for w in (12,) if quick else (8, 10, 12, 14, 16):
        for name, args in CASES:
            rows.append({"N": 64, "W": w, "T": w, "case": name, **measure(64, w, w, args, frames, 600 + w)})
    sel = {r["case"]: r for r in rows if r["W"] == 12}
    base = sel[CASES[0][0]]["SQNR_dB"]
    for r in sel.values():
        print(f"    {r['case']:46s} offset {r['offset_LSB2']:6.3f}  random {r['random_LSB2']:6.3f} LSB²   "
              f"SQNR {r['SQNR_dB']:5.1f} dB ({r['SQNR_dB'] - base:+.1f})")
    gain = {name: sel[name]["SQNR_dB"] - base for name, _ in CASES}
    check(gain["÷4 after the adders, rounded"] > 8, "scaling after the adders with rounding gains more than 8 dB")
    check(abs(gain["design + carry-in on output X₀"] - gain["÷4 before the adders, rounded"]) < 0.2,
          "a carry-in on X₀ gains as much as rounding every operand")
    if quick:
        return
    write_csv("e06_ablation.csv", rows)
    if shutil.which("iverilog"):
        verilog_matches_python()
    try:
        ref = {r["case"]: r["SQNR_dB"] for r in rows if r["W"] == 16}
        ref[ONE_MORE_BIT] = measure(64, 17, 17, {}, frames, 617)["SQNR_dB"]
        ref[CARRY_AND_BIT] = measure(64, 17, 17, {"scaler": "carry_in"}, frames, 617)["SQNR_dB"]
        write_csv("e06_estimator_cost.csv", estimator_cost({c: v - ref[DESIGN] for c, v in ref.items()}))
    except SystemExit as exc:
        if exc.code == 1:
            raise
        print(f"    cost not recomputed ({exc}); stored results kept: {(RESULTS / 'e06_estimator_cost.csv').exists()}")


def figure() -> None:
    rows = read_csv("e06_ablation.csv")
    cost = {r["variant"]: r for r in read_csv("e06_estimator_cost.csv")}
    fig, ax = plt.subplots(1, 3, figsize=(11.0, 4.2), gridspec_kw=dict(width_ratios=[1.45, 1, 1.35]))
    show = [c for c, _ in CASES if "wrap" not in c]
    r12 = {r["case"]: r for r in rows if r["W"] == 12}
    y = np.arange(len(show))[::-1]
    off, rnd = np.array([r12[c]["offset_LSB2"] for c in show]), np.array([r12[c]["random_LSB2"] for c in show])
    ax[0].barh(y, rnd, 0.62, color=PAL["blue"], label="random")
    ax[0].barh(y, off, 0.62, left=rnd, color=PAL["orange"], hatch="///", edgecolor="white", lw=0, label="systematic")
    base = r12[show[0]]["SQNR_dB"]
    for yy, c in zip(y, show):
        gain = r12[c]["SQNR_dB"] - base
        txt = "reference" if c == show[0] else "same" if abs(gain) < 0.05 else f"{gain:+.1f} dB".replace("-", "−")
        ax[0].text(r12[c]["offset_LSB2"] + r12[c]["random_LSB2"] + 0.04, yy, txt, va="center", fontsize=9)
    ax[0].set_yticks(y, [c.replace("the design: ", "design: ") for c in show])
    ax[0].grid(axis="y", visible=False)
    ax[0].set(xlabel="output noise per component (LSB²)", xlim=(0, 2.62), ylim=(-0.6, len(show) + 0.35))
    ax[0].set_title("(a) noise, N = 64, W = T = 12", loc="left")
    ax[0].legend(loc="upper right", ncols=2, handlelength=1.4, columnspacing=1.2, borderaxespad=0.2)

    order = ["the design: ÷4 before the adders, truncated", "design + carry-in on output X₀", "÷4 before the adders, rounded",
             "÷4 after the adders, truncated", "÷4 after the adders, rounded"]
    look = {order[0]: (PAL["blue"], "o"), order[1]: (PAL["green"], "P"), order[2]: (PAL["yellow"], "D"), order[3]: (PAL["violet"], "^"),
            order[4]: (PAL["orange"], "s")}
    short = dict(zip(order, ("design", "carry-in on X₀", "before, rounded", "after, truncated", "after, rounded")))
    for c in order[::-1]:
        q = [r for r in rows if r["case"] == c]
        ax[1].plot([r["W"] for r in q], [r["SQNR_dB"] for r in q], color=look[c][0], marker=look[c][1], ms=5.5, mec="white",
                   mew=0.6, lw=1.5, ls="--" if c == order[1] else "-", label=short[c])
    ax[1].set(xlabel="word length W = T (bits)", ylabel="FFT output SQNR (dB)", xticks=[8, 10, 12, 14, 16], ylim=(10, 112))
    ax[1].set_title("(b) accuracy", loc="left")
    ax[1].legend(loc="upper left", handlelength=1.6, borderaxespad=0.2)

    # (c) what a decibel costs in the whole estimator
    base_lut = cost[order[0]]["LUT_total"]
    look[ONE_MORE_BIT], look[CARRY_AND_BIT] = (PAL["blue"], "v"), (PAL["green"], "*")
    text = {order[0]: ("design", 9, -3, "left"), order[1]: ("carry-in on X₀", 0, 8, "left"), order[2]: ("before, rounded", 0, -15, "center"),
            order[3]: ("after, truncated", 3, -15, "left"), order[4]: ("after, rounded", 0, -16, "center"),
            ONE_MORE_BIT: ("one more bit", -8, 3, "right"), CARRY_AND_BIT: ("carry-in and\none more bit", -9, -5, "right")}
    for name, (words, dx, dy, ha) in text.items():
        pt = (cost[name]["LUT_total"] - base_lut, cost[name]["SQNR_gain_dB"])
        ax[2].plot(*pt, look[name][1], color=look[name][0], ms=11 if look[name][1] == "*" else 7, mec="white", mew=0.6, zorder=4)
        ax[2].annotate(words, pt, xytext=(dx, dy), textcoords="offset points", ha=ha, fontsize=9)
    ax[2].set(xlabel="extra LUTs, whole estimator", ylabel="gain in SQNR (dB)", xlim=(-20, 360), ylim=(-0.9, 12.4))
    ax[2].set_title("(c) cost, N = 64, W = 16", loc="left")
    fig.tight_layout(w_pad=1.6)
    save_figure(fig, "fig17_ablation")


if __name__ == "__main__":
    raise SystemExit(run(__doc__, "E6 ablation of the arithmetic decisions", compute, figure))
