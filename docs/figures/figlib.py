"""Drawing helpers shared by the figure generator (block diagrams + plot style)."""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import to_rgb  # noqa: E402
from matplotlib.patches import (Circle, FancyArrowPatch, FancyBboxPatch,  # noqa: E402
                                Polygon, Rectangle)

# categorical palette (fixed order) and ink / chrome
PAL = {
    "blue": "#257de0", "orange": "#f47230", "aqua": "#00b894", "yellow": "#f2a600",
    "magenta": "#ee7fac", "green": "#008a17", "violet": "#6a4ce2", "red": "#ec4647",
}
SERIES = [PAL[k] for k in ("blue", "orange", "aqua", "yellow", "magenta", "green", "violet", "red")]
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
GRAY = "#8a8a8a"


def tint(color: str, amount: float = 0.86) -> tuple:
    r, g, b = to_rgb(PAL.get(color, color))
    return (r + (1 - r) * amount, g + (1 - g) * amount, b + (1 - b) * amount)


def shade(color: str, amount: float = 0.25) -> tuple:
    r, g, b = to_rgb(PAL.get(color, color))
    return (r * (1 - amount), g * (1 - amount), b * (1 - amount))


def setup_style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.edgecolor": AXIS,
        "axes.linewidth": 0.8,
        "axes.labelcolor": INK,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.titlecolor": INK,
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.color": GRID,
        "grid.linewidth": 0.8,
        "grid.linestyle": "-",
        "xtick.color": INK2,
        "ytick.color": INK2,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.frameon": False,
        "legend.fontsize": 8.5,
        "lines.linewidth": 1.6,
        "lines.solid_capstyle": "round",
        "lines.solid_joinstyle": "round",
        "svg.fonttype": "path",
        "savefig.dpi": 200,
        "mathtext.fontset": "dejavusans",
    })


def canvas(w_in: float, h_in: float, xlim: tuple, ylim: tuple):
    fig = plt.figure(figsize=(w_in, h_in))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect("equal")
    ax.axis("off")
    return fig, ax


# ------------------------------------------------------------------ shapes
def block(ax, x, y, w, h, text="", color="blue", fs=9.0, fill=None, lw=1.2, pad=0.0,
          text_color=INK, weight="normal", ls="-", rounding=0.12, alpha=1.0, zorder=3,
          va="center", ha="center", tx=None, ty=None, edge=None):
    """Rounded box with lower-left corner (x, y)."""
    fc = tint(color) if fill is None else fill
    ec = PAL.get(color, color) if edge is None else edge
    p = FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad={pad},rounding_size={rounding}",
                       fc=fc, ec=ec, lw=lw, ls=ls, alpha=alpha, zorder=zorder)
    ax.add_patch(p)
    if text:
        ax.text(x + w / 2 if tx is None else tx, y + h / 2 if ty is None else ty, text,
                ha=ha, va=va, fontsize=fs, color=text_color, weight=weight, zorder=zorder + 1)
    return p


def rect(ax, x, y, w, h, fc, ec="none", lw=0.0, zorder=1, alpha=1.0, hatch=None):
    r = Rectangle((x, y), w, h, fc=fc, ec=ec, lw=lw, zorder=zorder, alpha=alpha, hatch=hatch)
    ax.add_patch(r)
    return r


def arrow(ax, x0, y0, x1, y1, color=INK2, lw=1.1, head=True, ls="-", zorder=2, ms=8, shrink=0):
    a = FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>" if head else "-",
                        mutation_scale=ms, color=color, lw=lw, ls=ls, zorder=zorder,
                        shrinkA=shrink, shrinkB=shrink, joinstyle="miter", capstyle="butt")
    ax.add_patch(a)
    return a


def path(ax, pts, color=INK2, lw=1.1, head=True, ls="-", zorder=2, ms=8):
    """Polyline through pts with an arrow head on the last segment."""
    for (xa, ya), (xb, yb) in zip(pts[:-2], pts[1:-1]):
        ax.plot([xa, xb], [ya, yb], color=color, lw=lw, ls=ls, zorder=zorder,
                solid_capstyle="butt")
    (xa, ya), (xb, yb) = pts[-2], pts[-1]
    arrow(ax, xa, ya, xb, yb, color=color, lw=lw, head=head, ls=ls, zorder=zorder, ms=ms)


def line(ax, xs, ys, color=INK2, lw=1.1, ls="-", zorder=2, alpha=1.0):
    ax.plot(xs, ys, color=color, lw=lw, ls=ls, zorder=zorder, alpha=alpha, solid_capstyle="butt")


def dot(ax, x, y, r=0.07, color=INK2, zorder=4):
    ax.add_patch(Circle((x, y), r, fc=color, ec="none", zorder=zorder))


def op_circle(ax, x, y, sym, r=0.22, color="violet", fs=10, zorder=4, lw=1.2):
    ax.add_patch(Circle((x, y), r, fc=tint(color, 0.80), ec=PAL.get(color, color), lw=lw, zorder=zorder))
    ax.text(x, y - 0.01, sym, ha="center", va="center", fontsize=fs, color=INK, zorder=zorder + 1,
            weight="bold")


def delay(ax, x, y, w, h, label, color="aqua", fs=8.5, zorder=3):
    """Delay element centred at (x, y)."""
    block(ax, x - w / 2, y - h / 2, w, h, label, color=color, fs=fs, rounding=0.06, zorder=zorder)


def trapezoid(ax, x, y, w, h, text="", color="yellow", fs=8, zorder=3, flip=False):
    """Multiplexer shape centred at (x, y), wide side on the left (or right if flip)."""
    d = h * 0.18
    if not flip:
        pts = [(x - w / 2, y - h / 2), (x + w / 2, y - h / 2 + d), (x + w / 2, y + h / 2 - d),
               (x - w / 2, y + h / 2)]
    else:
        pts = [(x - w / 2, y - h / 2 + d), (x + w / 2, y - h / 2), (x + w / 2, y + h / 2),
               (x - w / 2, y + h / 2 - d)]
    ax.add_patch(Polygon(pts, closed=True, fc=tint(color, 0.82), ec=PAL.get(color, color), lw=1.2,
                         zorder=zorder))
    if text:
        ax.text(x, y, text, ha="center", va="center", fontsize=fs, color=INK, zorder=zorder + 1)


def label(ax, x, y, text, fs=8.5, color=INK2, ha="center", va="center", weight="normal",
          style="normal", zorder=6, rotation=0, bbox=None):
    return ax.text(x, y, text, fontsize=fs, color=color, ha=ha, va=va, weight=weight,
                   style=style, zorder=zorder, rotation=rotation, bbox=bbox)


def bracket(ax, x0, x1, y, text, color=INK2, fs=8.5, h=0.15, up=True):
    s = 1 if up else -1
    line(ax, [x0, x0, x1, x1], [y - s * h, y, y, y - s * h], color=color, lw=0.9)
    label(ax, (x0 + x1) / 2, y + s * 0.28, text, fs=fs, color=color)


def save(fig, out_dir, name, formats=("svg",)):
    paths = []
    for fmt in formats:
        p = out_dir / f"{name}.{fmt}"
        fig.savefig(p, format=fmt, bbox_inches="tight", pad_inches=0.06, facecolor="white")
        paths.append(p)
    plt.close(fig)
    return paths
