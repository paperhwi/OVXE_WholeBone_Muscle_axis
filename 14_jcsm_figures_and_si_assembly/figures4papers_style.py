"""
figures4papers_style.py
Reusable publication-grade Matplotlib styling and plotting helpers modeled on:
  https://github.com/ChenLiu-1996/figures4papers (scientific-figure-making)
"""
from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

import matplotlib as mpl
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
import numpy as np

# Register core Windows TrueType fonts so PDF Type-42 embedding & Hangul rendering are exact
_FONT_FILES = [
    r"C:\Windows\Fonts\arial.ttf",
    r"C:\Windows\Fonts\arialbd.ttf",
    r"C:\Windows\Fonts\ariali.ttf",
    r"C:\Windows\Fonts\malgun.ttf",
    r"C:\Windows\Fonts\malgunbd.ttf",
]
for _fp in _FONT_FILES:
    if os.path.exists(_fp):
        try:
            fm.fontManager.addfont(_fp)
        except Exception:
            pass

# Semantic house palette from ChenLiu-1996/figures4papers (+ clean biomedical shades)
PALETTE: dict[str, str] = {
    "blue_main": "#0F4D92",
    "blue_secondary": "#3775BA",
    "blue_light": "#C7DCF2",
    "green_1": "#DDF3DE",
    "green_2": "#AADCA9",
    "green_3": "#8BCF8B",
    "green_dark": "#2E7D5B",
    "red_1": "#F6CFCB",
    "red_2": "#E9A6A1",
    "red_strong": "#B64342",
    "neutral": "#CFCECE",
    "neutral_light": "#EDEDED",
    "neutral_dark": "#6E747C",
    "teal": "#42949E",
    "violet": "#9A4D8E",
    "amber": "#D89C27",
    "highlight": "#FFD700",
    "ink": "#000000",
    "subink": "#2B2B2B",
}

# Diverging & sequential colormaps harmonized with PALETTE (#0F4D92 <-> white <-> #B64342)
F4P_DIV_CMAP = mcolors.LinearSegmentedColormap.from_list(
    "f4p_div",
    ["#0A3566", "#0F4D92", "#3775BA", "#DCE9F7", "#F9F9F9", "#F6CFCB", "#E07B75", "#B64342", "#7A1C1C"],
)
F4P_SEQ_CMAP = mcolors.LinearSegmentedColormap.from_list(
    "f4p_seq",
    ["#F7F9FC", "#D6E5F5", "#7FAEDB", "#3775BA", "#0F4D92", "#072549"],
)

GROUP_FILLS = {
    "SC": PALETTE["blue_light"],
    "SE": PALETTE["blue_secondary"],
    "OVXC": PALETTE["red_2"],
    "OVXE": PALETTE["red_strong"],
}


@dataclass(frozen=True)
class FigureStyle:
    font_size: float = 12.0
    axes_linewidth: float = 2.2
    tick_length: float = 6.0
    lang: str = "en"  # "en" -> Arial/Helvetica first; "ko" -> Malgun Gothic first
    use_tex: bool = False
    dpi: int = 300


def apply_publication_style(style: FigureStyle = FigureStyle()) -> None:
    """Apply the ChenLiu-1996/figures4papers minimalist high-contrast Matplotlib house style."""
    if style.lang.lower().startswith("ko"):
        sans_stack = ["Malgun Gothic", "Arial", "Helvetica", "DejaVu Sans", "sans-serif"]
    else:
        sans_stack = ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans", "sans-serif"]

    mpl.rcParams.update({
        "text.usetex": style.use_tex,
        "font.family": "sans-serif",
        "font.sans-serif": sans_stack,
        "axes.unicode_minus": False,
        "font.size": style.font_size,
        "axes.titlesize": style.font_size * 1.12,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.labelsize": style.font_size * 1.02,
        "axes.labelweight": "bold",
        "axes.labelcolor": PALETTE["ink"],
        "axes.edgecolor": PALETTE["ink"],
        "axes.linewidth": style.axes_linewidth,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": True,
        "axes.spines.bottom": True,
        "axes.grid": False,
        "xtick.labelsize": style.font_size * 0.92,
        "ytick.labelsize": style.font_size * 0.92,
        "xtick.color": PALETTE["ink"],
        "ytick.color": PALETTE["ink"],
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.width": style.axes_linewidth,
        "ytick.major.width": style.axes_linewidth,
        "xtick.major.size": style.tick_length,
        "ytick.major.size": style.tick_length,
        "xtick.top": False,
        "ytick.right": False,
        "legend.frameon": False,
        "legend.fontsize": style.font_size * 0.88,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "figure.dpi": style.dpi,
        "savefig.dpi": style.dpi,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    })


def despine(ax: plt.Axes, top: bool = True, right: bool = True, left: bool = False, bottom: bool = False) -> None:
    """Explicitly hide specified spines and ensure remaining ticks match."""
    ax.spines["top"].set_visible(not top)
    ax.spines["right"].set_visible(not right)
    ax.spines["left"].set_visible(not left)
    ax.spines["bottom"].set_visible(not bottom)
    ax.xaxis.set_ticks_position("bottom" if not bottom else "none")
    ax.yaxis.set_ticks_position("left" if not left else "none")


def style_heatmap_axes(ax: plt.Axes, border_lw: float = 2.0) -> None:
    """Style a matrix/heatmap axis with a crisp 4-sided black frame."""
    for side in ("top", "right", "left", "bottom"):
        ax.spines[side].set_visible(True)
        ax.spines[side].set_linewidth(border_lw)
        ax.spines[side].set_edgecolor(PALETTE["ink"])
    ax.grid(False)


def group_marker_kwargs(group: str, size: float = 64.0) -> dict:
    """Return high-contrast 2x2 factorial scatter/strip kwargs (SC/SE circles, OVXC/OVXE squares)."""
    g = group.upper()
    if g == "SC":
        return dict(marker="o", facecolors="white", edgecolors=PALETTE["blue_main"], linewidths=1.9, s=size)
    if g == "SE":
        return dict(marker="o", facecolors=PALETTE["blue_secondary"], edgecolors=PALETTE["ink"], linewidths=1.5, s=size)
    if g == "OVXC":
        return dict(marker="s", facecolors=PALETTE["red_1"], edgecolors=PALETTE["red_strong"], linewidths=1.8, s=size)
    return dict(marker="s", facecolors=PALETTE["red_strong"], edgecolors=PALETTE["ink"], linewidths=1.6, s=size)


def annotate_bars(
    ax: plt.Axes,
    bars: Iterable,
    fmt: str = "{:.0f}",
    orientation: str = "v",
    offset_frac: float = 0.02,
    fontsize: float = 9.5,
    fontweight: str = "bold",
    color: str = "#000000",
) -> None:
    """Add clean in-place numerical labels above vertical bars or beside horizontal bars."""
    if orientation == "v":
        ymin, ymax = ax.get_ylim()
        dy = (ymax - ymin) * offset_frac
        for b in bars:
            val = b.get_height()
            if np.isnan(val):
                continue
            y = val + dy if val >= 0 else val - dy
            va = "bottom" if val >= 0 else "top"
            ax.text(
                b.get_x() + b.get_width() / 2.0,
                y,
                fmt.format(val),
                ha="center",
                va=va,
                fontsize=fontsize,
                fontweight=fontweight,
                color=color,
            )
    else:
        xmin, xmax = ax.get_xlim()
        dx = (xmax - xmin) * offset_frac
        for b in bars:
            val = b.get_width()
            if np.isnan(val):
                continue
            x = val + dx if val >= 0 else val - dx
            ha = "left" if val >= 0 else "right"
            ax.text(
                x,
                b.get_y() + b.get_height() / 2.0,
                fmt.format(val),
                ha=ha,
                va="center",
                fontsize=fontsize,
                fontweight=fontweight,
                color=color,
            )


def add_panel_label(ax: plt.Axes, label: str, x: float = -0.10, y: float = 1.08, fontsize: float = 15.0) -> None:
    """Place a crisp bold panel letter (e.g. 'a', 'b' or 'A', 'B') at the top-left of an axis."""
    ax.text(
        x,
        y,
        label,
        transform=ax.transAxes,
        fontsize=fontsize,
        fontweight="bold",
        va="bottom",
        ha="left",
        color=PALETTE["ink"],
    )


def finalize_figure(
    fig: plt.Figure,
    out_prefix: str | Path,
    formats: Sequence[str] = ("png", "pdf"),
    dpi: int = 300,
    pad_inches: float = 0.08,
    close: bool = True,
) -> list[Path]:
    """Export figure cleanly across vector/raster formats with tight bounding boxes."""
    out_base = Path(out_prefix)
    if out_base.suffix.lower() in (".png", ".pdf", ".svg"):
        out_base = out_base.with_suffix("")
    out_base.parent.mkdir(parents=True, exist_ok=True)

    written: list[Path] = []
    for ext in formats:
        ext_clean = ext.lstrip(".").lower()
        target = out_base.with_suffix(f".{ext_clean}")
        fig.savefig(target, dpi=dpi, bbox_inches="tight", pad_inches=pad_inches, facecolor="white")
        written.append(target)
    if close:
        plt.close(fig)
    return written
