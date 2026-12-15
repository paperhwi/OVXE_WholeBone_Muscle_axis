"""Re-lay out existing matplotlib figures at JCSM final print size.
Width 174 mm (6.85 in, double column). Text 8-11 pt at final size, thin lines, constrained layout.
"""
import textwrap, re
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.text import Text
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.collections import Collection

W_IN = 174 / 25.4
LETTER_PT, MIN_PT, MAX_PT = 11.0, 8.0, 9.0

def map_fs(fs):
    if fs >= 12.5:                      # panel letters
        return LETTER_PT
    return float(np.clip(MIN_PT + (fs - 7.6) * 0.45, MIN_PT, MAX_PT))

def _fix_zero_ratios(fig):
    """Colorbar gridspecs made with shrink=1 carry 0-width ratios, which break constrained layout."""
    seen = set()
    for ax in fig.axes:
        ss = ax.get_subplotspec()
        gs = ss.get_gridspec() if ss is not None else None
        while gs is not None and id(gs) not in seen:
            seen.add(id(gs))
            for attr in ("_col_width_ratios", "_row_height_ratios"):
                r = getattr(gs, attr, None)
                if r is not None:
                    setattr(gs, attr, [max(float(x), 1e-3) for x in r])
            parent = gs.get_topmost_subplotspec().get_gridspec() if hasattr(gs, "get_topmost_subplotspec") else None
            gs = parent if parent is not gs else None

def compact(fig, height_in, title_edits=None, lw_scale=0.45, size_scale=0.30, wrap_titles=True,
            w_pad=0.02, h_pad=0.03, wspace=0.04, hspace=0.04, layout=True):
    fig.set_size_inches(W_IN, height_in)
    for t in fig.findobj(Text):
        if not t.get_text():
            continue
        t.set_fontsize(map_fs(t.get_fontsize()))
        if title_edits:
            s = t.get_text()
            for a, b in title_edits.items():
                if a in s:
                    s = s.replace(a, b)
            t.set_text(s)
        bb = t.get_bbox_patch()
        if bb is not None:
            bb.set_linewidth(max(0.4, bb.get_linewidth() * lw_scale))
    for ln in fig.findobj(Line2D):
        ln.set_linewidth(max(0.4, ln.get_linewidth() * lw_scale))
        ln.set_markersize(ln.get_markersize() * 0.55)
        ln.set_markeredgewidth(max(0.3, ln.get_markeredgewidth() * 0.5))
    for p in fig.findobj(Patch):
        if p is fig.patch:
            continue
        p.set_linewidth(max(0.3, p.get_linewidth() * lw_scale) if p.get_linewidth() > 0 else 0)
    for c in fig.findobj(Collection):
        try:
            sz = c.get_sizes()
            if sz is not None and len(sz):
                c.set_sizes(np.asarray(sz) * size_scale)
            lws = c.get_linewidths()
            if lws is not None and len(np.atleast_1d(lws)):
                c.set_linewidths(np.maximum(0.25, np.atleast_1d(lws) * lw_scale))
        except Exception:
            pass
    for ax in fig.axes:
        for sp in ax.spines.values():
            sp.set_linewidth(0.8)
        ax.tick_params(width=0.7, length=2.5, pad=1.5)
        ax.xaxis.labelpad = 2; ax.yaxis.labelpad = 2
        txt = ax.get_title("left") or ax.get_title("center")
        fs_t = (ax._left_title if ax.get_title("left") else ax.title).get_fontsize()
        ax.set_title("", loc="center")
        ax.set_title(txt, fontsize=fs_t, pad=3, loc="left", fontweight="bold")
        lg = ax.get_legend()
        if lg is not None:
            lg.set_frame_on(False)
            for h in getattr(lg, "legend_handles", []):
                try:
                    h.set_linewidth(max(0.4, h.get_linewidth() * lw_scale))
                except Exception:
                    pass
            lg._legend_box.sep = 2
            lg.handlelength = 1.2; lg.handletextpad = 0.4; lg.borderaxespad = 0.2
    for ax in fig.axes + [ca for a in fig.axes for ca in getattr(a, "child_axes", [])]:   # tick labels set via tick_params are created at draw time
        for axis in (ax.xaxis, ax.yaxis):
            tk = axis.get_major_ticks()
            if tk:
                fs = min(t.label1.get_fontsize() for t in tk)
                axis.set_tick_params(labelsize=max(MIN_PT, map_fs(fs) if fs > MAX_PT + 0.5 else fs))
    letters = [t for ax in fig.axes for t in ax.texts
               if len(t.get_text().strip()) == 1 and t.get_fontsize() >= LETTER_PT - 0.01]
    for t in letters:
        t.set_visible(False)
    fig._jcsm_letters = letters
    if layout:
        _fix_zero_ratios(fig)
        fig.set_layout_engine("constrained", w_pad=w_pad, h_pad=h_pad, wspace=wspace, hspace=hspace)
    if wrap_titles:
        fig.canvas.draw()
        for ax in fig.axes:
            t = ax._left_title
            if not t.get_text():
                continue
            width_pt = ax.get_position().width * W_IN * 72
            max_chars = max(14, int(width_pt / (0.56 * t.get_fontsize())))
            lines = []
            for ln in t.get_text().split("\n"):
                lines += textwrap.wrap(ln, max_chars) or [""]
            t.set_text("\n".join(lines))
    return fig

def font_audit(fig):
    sizes = sorted({round(t.get_fontsize(), 1) for t in fig.findobj(Text) if t.get_text() and t.get_visible()})
    return sizes


def place_panel_letters(fig, dx_pt=0.0):
    """Freeze the layout, then put every panel letter at the top-left corner of its panel's
    tight bounding box (ylabel/ticklabels/title included), in figure coordinates."""
    letters = getattr(fig, "_jcsm_letters", [])
    fig.canvas.draw()
    fig.set_layout_engine("none")
    r = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    for t in letters:
        ax = t.axes
        bb = ax.get_tightbbox(r)
        for ca in getattr(ax, "child_axes", []):
            pass
        (x0, y0), (x1, y1) = inv.transform([[bb.x0, bb.y0], [bb.x1, bb.y1]])
        t.set_transform(fig.transFigure)
        t.set_position((max(0.0, x0 - dx_pt / 72 / fig.get_size_inches()[0]), min(1.0, y1)))
        t.set_ha("left"); t.set_va("top"); t.set_visible(True)
        t.set_clip_on(False)
        # if the panel title starts at the letter position (no y-axis decorations), nudge the title right
        lt = ax._left_title
        if lt.get_text():
            tb = lt.get_window_extent(r)
            le = t.get_window_extent(r)
            gap = 0.35 * le.width
            if tb.x0 < le.x1 + gap and tb.y1 > le.y0 and tb.y0 < le.y1:
                ax_w = ax.get_window_extent(r).width
                lt.set_x(lt.get_position()[0] + (le.x1 + gap - tb.x0) / ax_w)
