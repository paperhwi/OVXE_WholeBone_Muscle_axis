"""
build_figS22_liver_timecourse_2026_12_29.py
Generates publication-ready 4-panel Supporting Figure S22 (figures4papers house style, 100% English):
  Cross-duration hepatic transcriptional comparison (10 days to 40 weeks) across 7 public ethanol
  liver cohorts (GSE346368, GSE280478, GSE221713, GSE33785, GSE239714, GSE269058, Willis 2026)
  anchoring our 6-week OVXE vs SC (and SE vs SC) female rat liver (n = 11 unique rats).
"""
from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import FixedLocator
from scipy.stats import spearmanr

sys.path.insert(0, r"D:\HN00222960\.agents\skills\scientific-figure-making\scripts")
from figures4papers_style import (
    PALETTE,
    FigureStyle,
    apply_publication_style,
    despine,
    add_panel_label,
    finalize_figure,
)

BASE = Path(r"D:\HN00222960\outputs\JCSM_Manuscript_2026-12-10\JCSM_Audited_Final_2026-12-29\additional_analyses_2026-12-29")
TBL_DIR = BASE / "tables"
FIG_DIR = BASE / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

conc_df = pd.read_csv(TBL_DIR / "09a_Liver_CrossDuration_Concordance.csv")
mod_df  = pd.read_csv(TBL_DIR / "09b_Liver_CrossDuration_ModuleTrajectories.csv").set_index("Module")
gene_df = pd.read_csv(TBL_DIR / "09c_Liver_CrossDuration_KeyGenes.csv").set_index("Gene")

apply_publication_style(FigureStyle(font_size=10.5, axes_linewidth=1.9, lang="en"))

fig = plt.figure(figsize=(15.6, 11.4))
gs = fig.add_gridspec(
    2, 2,
    height_ratios=[1.02, 1.18],
    width_ratios=[1.12, 1.0],
    hspace=0.36, wspace=0.28,
    left=0.07, right=0.97, top=0.94, bottom=0.07,
)

# ==============================================================================
# PANEL A: Module-Level Temporal Trajectory (10d+binge -> 34-40 wk)
# ==============================================================================
ax_a = fig.add_subplot(gs[0, 0])

# Ordered x positions along timeline (external cohorts + Ours at x=3)
x_cols = ["10d_NIAAA_M", "3wk_LDC_F", "5wk_LDC_Rat", "6wk_Our_OVXE", "8wk_LDC_F", "16wk_WDA_M", "34wk_EtOH_F"]
x_pos  = np.arange(len(x_cols))
x_lbls = [
    "10d+B\n(M, NIAAA)\nGSE346368",
    "3 wk\n(F, LDC)\nGSE221713",
    "5 wk\n(M rat, LDC)\nGSE33785",
    "6 wk\n(F rat, OVXE)\nOurs (n=11)",
    "8 wk\n(F, 5% EtOH)\nGSE239714",
    "16 wk\n(M, WDA)\nGSE269058",
    "34–40 wk\n(F, 20% H2O)\nWillis 2026",
]

# Highlight our 6-week inflection window
ax_a.axvspan(2.58, 3.42, color="#FFF3CD", alpha=0.65, zorder=0)
ax_a.axhline(0, color="#555555", linestyle="--", linewidth=1.3, zorder=1)

mod_specs = [
    ("Periportal Nitrogen / Urea",    PALETTE["teal"],        "o", "Periportal nitrogen / urea (8)"),
    ("Early ECM & Integrin Priming",  PALETTE["red_strong"],  "s", "Early ECM & integrin priming (10)"),
    ("Late Overt Fibrosis / Myofib.", PALETTE["violet"],      "D", "Late overt fibrosis / myofib. (11)"),
    ("De Novo Lipogenesis",           PALETTE["amber"],       "^", "De novo lipogenesis (5)"),
    ("NRF2 Antioxidant / Detox",      PALETTE["blue_main"],   "v", "NRF2 antioxidant shield (7)"),
]

for mname, col, mk, leg in mod_specs:
    ys = np.array([mod_df.loc[mname, c] for c in x_cols], dtype=float)
    # Connect valid points (if 8wk is NaN for DNL, draw dashed bridge so missingness is explicit!)
    valid = ~np.isnan(ys)
    if not np.all(valid):
        # plot contiguous solid segments and dashed bridge across NaN
        ax_a.plot(x_pos[valid], ys[valid], color=col, linewidth=1.6, linestyle=":", alpha=0.75, zorder=2)
        idx_v = np.where(valid)[0]
        # split into contiguous runs
        splits = np.where(np.diff(idx_v) > 1)[0] + 1
        for run in np.split(idx_v, splits):
            if len(run) >= 2:
                ax_a.plot(x_pos[run], ys[run], color=col, linewidth=2.5, zorder=3)
        ax_a.scatter(x_pos[valid], ys[valid], color=col, marker=mk, s=66, edgecolor="black", linewidth=1.2, zorder=4, label=leg)
    else:
        ax_a.plot(x_pos, ys, color=col, linewidth=2.5, marker=mk, markersize=7.5,
                  markeredgecolor="black", markeredgewidth=1.2, zorder=4, label=leg)

    # Also plot intact-ovary 6-wk SE/SC as open hollow marker slightly offset at x=2.84 for ECM & DNL
    if mname in ("Early ECM & Integrin Priming", "De Novo Lipogenesis"):
        y_se = float(mod_df.loc[mname, "6wk_Our_SE"])
        ax_a.scatter([2.80], [y_se], facecolor="white", edgecolor=col, marker=mk, s=58, linewidth=1.9, zorder=5)

# Compact callout for open markers placed cleanly in open bottom-right space
ax_a.annotate("Open markers = 6 wk SE/SC\n(intact ovaries: ECM +0.28, DNL −0.20)",
              xy=(2.80, -0.20), xytext=(3.48, -1.62),
              fontsize=8.5, color="#2B3640",
              arrowprops=dict(arrowstyle="->", color="#4B5563", lw=1.1, connectionstyle="arc3,rad=-0.16"))
ax_a.text(3.0, 2.66, "6-wk OVXE\ninflection", ha="center", va="top", fontsize=8.8, fontweight="bold", color="#7C4D00")
ax_a.text(5.0, 2.66, "16-wk WDA\novert fibrosis", ha="center", va="top", fontsize=8.5, fontweight="bold", color="#6B21A8")

ax_a.set_xticks(x_pos)
ax_a.set_xticklabels(x_lbls, fontsize=8.4)
ax_a.set_xlim(-0.35, 6.45)
ax_a.set_ylim(-1.85, 2.78)
ax_a.yaxis.set_major_locator(FixedLocator([-1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5]))
ax_a.set_ylabel(r"Module mean log$_2$FC (EtOH vs Ctrl)", fontsize=10.8, fontweight="bold")
ax_a.set_title("Hepatic pathway trajectories from acute-on-chronic (10 d) to ultra-late (40 wk) ethanol", fontsize=11.0, fontweight="bold", loc="left", pad=10)
ax_a.legend(loc="upper left", frameon=False, fontsize=8.5, ncol=1, handlelength=2.1, borderaxespad=0.3)
despine(ax_a)
add_panel_label(ax_a, "a", x=-0.10, y=1.08, fontsize=14)

# ==============================================================================
# PANEL B: Direct Scatter (6-wk OVXE/SC vs 16-wk WDA) — Early Priming vs Late Fibrosis
# ==============================================================================
ax_b = fig.add_subplot(gs[0, 1])

early_ecm = ["SPP1", "COL1A1", "COL3A1", "COL6A1", "MMP2", "DES", "TGFB3", "ITGA8", "ITGA6", "PXN"]
late_fib  = ["ACTA2", "TIMP1", "LOXL2", "TGFB1", "CCL2"]

ax_b.axhline(0, color="#6B7280", linestyle="--", linewidth=1.2, zorder=1)
ax_b.axvline(0, color="#6B7280", linestyle="--", linewidth=1.2, zorder=1)
ax_b.axhspan(0, 3.85, xmin=0.22 / (1.80 + 0.22), xmax=1.0, color="#FDE8E8", alpha=0.25, zorder=0)

def plot_scat_group(genes, col, mk, lbl):
    xs, ys, gs_ok = [], [], []
    for g in genes:
        x = gene_df.loc[g, "6wk_Our_OVXE_LFC"]
        y = gene_df.loc[g, "16wk_WDA_M_LFC"]
        if pd.notna(x) and pd.notna(y):
            xs.append(x); ys.append(y); gs_ok.append(g)
    ax_b.scatter(xs, ys, color=col, marker=mk, s=78, edgecolor="black", linewidth=1.3, zorder=4, label=lbl)
    return list(zip(gs_ok, xs, ys))

pts_e = plot_scat_group(early_ecm, PALETTE["red_strong"], "s", "6-wk OVXE DEGs: ECM & integrin (9/10 up in WDA)")
pts_l = plot_scat_group(late_fib,  PALETTE["violet"],     "D", "Late myofibroblast / inflamm. (6-wk FDR-NS)")

# Manual collision-free offsets (dx, dy in data coords)
lbl_offsets = {
    "SPP1":   ( 0.00,  0.19, "center"),
    "COL1A1": ( 0.06,  0.14, "left"),
    "COL3A1": ( 0.06,  0.05, "left"),
    "COL6A1": ( 0.05, -0.17, "left"),
    "MMP2":   ( 0.06,  0.03, "left"),
    "DES":    (-0.02, -0.19, "center"),
    "TGFB3":  (-0.06,  0.15, "right"),
    "ITGA8":  (-0.06, -0.15, "right"),
    "ITGA6":  ( 0.06,  0.09, "left"),
    "PXN":    ( 0.06, -0.14, "left"),
    "ACTA2":  (-0.06,  0.03, "right"),
    "TIMP1":  (-0.06,  0.15, "right"),
    "LOXL2":  (-0.06, -0.16, "right"),
    "TGFB1":  ( 0.00,  0.18, "center"),
    "CCL2":   ( 0.06, -0.04, "left"),
}
for g, x, y in pts_e + pts_l:
    dx, dy, ha = lbl_offsets.get(g, (0.05, 0.08, "left"))
    pretty = g[0] + g[1:].lower()
    ax_b.text(x + dx, y + dy, f"${pretty}$", fontsize=8.8, ha=ha, va="center", color="#111827", zorder=5)

ax_b.text(1.72, 3.55, "Late fibrotic surge\n(not yet sig. at 6 wk)", ha="right", va="top", fontsize=8.6, color="#6B21A8", fontweight="bold")
ax_b.text(1.72, -0.35, "Q1: 9/10 early ECM/integrin\ngenes concordant with 16-wk WDA", ha="right", va="bottom", fontsize=8.5, color="#991B1B")

ax_b.set_xlim(-0.22, 1.80)
ax_b.set_ylim(-0.45, 3.75)
ax_b.xaxis.set_major_locator(FixedLocator([0.0, 0.4, 0.8, 1.2, 1.6]))
ax_b.yaxis.set_major_locator(FixedLocator([0.0, 1.0, 2.0, 3.0]))
ax_b.set_xlabel(r"6-wk OVXE vs SC rat liver log$_2$FC (Ours, n = 11)", fontsize=10.5, fontweight="bold")
ax_b.set_ylabel(r"16-wk WDA vs Chow mouse liver log$_2$FC (GSE269058)", fontsize=10.5, fontweight="bold")
ax_b.set_title("Pre-fibrotic ECM/integrin priming vs delayed myofibroblast activation", fontsize=11.0, fontweight="bold", loc="left", pad=10)
ax_b.legend(loc="upper left", frameon=False, fontsize=8.4)
despine(ax_b)
add_panel_label(ax_b, "b", x=-0.12, y=1.08, fontsize=14)

# ==============================================================================
# PANEL C: Gene-by-Gene Heatmap of 28 Key OVXE & Stage-Anchor Genes (ND explicit!)
# ==============================================================================
ax_c = fig.add_subplot(gs[1, :])

hm_cols = ["10d_NIAAA_M", "10d_NIAAA_F", "3wk_LDC_F", "5wk_LDC_Rat", "6wk_Our_SE", "6wk_Our_OVXE", "8wk_LDC_F", "16wk_WDA_M", "34wk_EtOH_F"]
hm_col_lbls = [
    "10d+B (M)\nGSE346368",
    "10d+B (F*)\nGSE280478",
    "3 wk (F)\nGSE221713",
    "5 wk (M rat)\nGSE33785",
    "6 wk SE\n(F rat, Ours)",
    "6 wk OVXE\n(F rat, Ours)",
    "8 wk (F)\nGSE239714",
    "16 wk WDA\nGSE269058",
    "34–40 wk (F)\nWillis 2026",
]

# Compact 26-gene curated panel organized into 5 clear groups (transposed: columns=genes, rows=cohorts!
# Wait: columns=genes (26 cols) x rows=9 cohorts fits the full bottom wide axis MUCH cleaner with 100% legible labels!)
hm_groups = [
    ("Antiox. / Endotox.", ["NQO1", "HMOX1", "BHMT", "CD14"]),
    ("Periportal N / Urea", ["SDS", "GPT", "GLS2", "ASS1", "ASL", "RHBG"]),
    ("DNL / FAO", ["SREBF1", "FASN", "CRAT", "CPT2", "PDK4", "FGF21"]),
    ("GH–STAT5 / PRMT6", ["LIFR", "GHR", "SOCS2", "PRMT6", "A1BG"]),
    ("ECM / Integrin (6 wk)", ["SPP1", "COL1A1", "COL3A1", "MMP2", "DES", "ITGA8", "ITGA6"]),
    ("Late Fibrosis", ["ACTA2", "TIMP1", "LOXL2", "CCL2"]),
]
hm_genes = [g for _, gl in hm_groups for g in gl]

mat = np.full((len(hm_cols), len(hm_genes)), np.nan)
qmat = np.full((len(hm_cols), len(hm_genes)), np.nan)
for r_i, cid in enumerate(hm_cols):
    for c_i, g in enumerate(hm_genes):
        mat[r_i, c_i]  = gene_df.loc[g, cid + "_LFC"]
        qmat[r_i, c_i] = gene_df.loc[g, cid + "_q"]

norm = TwoSlopeNorm(vmin=-3.0, vcenter=0.0, vmax=3.0)
cmap = plt.cm.RdBu_r.copy()
cmap.set_bad(color="#E5E7EB")

im = ax_c.imshow(np.clip(mat, -3.0, 3.0), cmap=cmap, norm=norm, aspect="auto")

# Draw crisp gridlines and explicit ND hatching/labels + FDR asterisks
for r_i in range(len(hm_cols)):
    for c_i in range(len(hm_genes)):
        v = mat[r_i, c_i]
        q = qmat[r_i, c_i]
        if np.isnan(v):
            rect = patches.Rectangle((c_i - 0.5, r_i - 0.5), 1, 1, facecolor="#E5E7EB",
                                     edgecolor="#D1D5DB", hatch="///", linewidth=0.5, zorder=2)
            ax_c.add_patch(rect)
            ax_c.text(c_i, r_i, "ND", ha="center", va="center", fontsize=6.5, color="#6B7280", zorder=3)
        else:
            txt_col = "white" if abs(v) >= 1.9 else "#111827"
            star = "*" if (pd.notna(q) and q < 0.05) else ""
            lbl_s = f"{v:+.1f}{star}" if abs(v) < 5.0 else f"{v:+.0f}{star}"
            ax_c.text(c_i, r_i, lbl_s, ha="center", va="center",
                      fontsize=6.9, fontweight="bold" if star else "normal", color=txt_col, zorder=3)

# Crisp group dividers & group headers above heatmap
x_cursor = -0.5
for idx_g, (gtitle, gl) in enumerate(hm_groups):
    w = len(gl)
    if idx_g > 0:
        ax_c.axvline(x_cursor, color="black", linewidth=2.0, zorder=5)
    ax_c.text(x_cursor + w / 2.0, -0.78, gtitle, ha="center", va="bottom",
              fontsize=9.0, fontweight="bold", color="#0F4D92" if idx_g != 5 else "#6B21A8")
    x_cursor += w

# Highlight our 6-wk OVXE/SC row with a crisp bold navy/gold box
ovxe_row = hm_cols.index("6wk_Our_OVXE")
hl_rect = patches.Rectangle((-0.5, ovxe_row - 0.5), len(hm_genes), 1.0,
                            facecolor="none", edgecolor="#111827", linewidth=2.4, zorder=6)
ax_c.add_patch(hl_rect)

ax_c.set_xticks(np.arange(len(hm_genes)))
ax_c.set_xticklabels([f"${g[0] + g[1:].lower()}$" for g in hm_genes], rotation=48, ha="right", fontsize=8.8)
ax_c.set_yticks(np.arange(len(hm_cols)))
ax_c.set_yticklabels([l.replace("\n", " — ") for l in hm_col_lbls], fontsize=8.8)
# Bold our two 6-wk rows on y-axis
for idx_r in (hm_cols.index("6wk_Our_SE"), hm_cols.index("6wk_Our_OVXE")):
    ax_c.get_yticklabels()[idx_r].set_fontweight("bold")
    if idx_r == ovxe_row:
        ax_c.get_yticklabels()[idx_r].set_color("#B64342")

for sp in ax_c.spines.values():
    sp.set_visible(True)
    sp.set_color("black")
    sp.set_linewidth(1.8)
ax_c.tick_params(length=4, width=1.4, direction="out")

# Compact colorbar on right margin of Panel c
cax = fig.add_axes([0.978, 0.11, 0.011, 0.34])
cb = fig.colorbar(im, cax=cax)
cb.set_label(r"log$_2$FC (clipped ±3)", fontsize=9.2, fontweight="bold")
cb.set_ticks([-3, -2, -1, 0, 1, 2, 3])
cb.ax.tick_params(labelsize=8.3)

ax_c.set_title("Gene-level hepatic log$_2$FC progression across 9 cohorts (*BH FDR < 0.05 within cohort; ND = unprobed/not detected)",
               fontsize=10.8, fontweight="bold", loc="left", pad=30)
add_panel_label(ax_c, "c", x=-0.06, y=1.13, fontsize=14)

out_prefix = FIG_DIR / "FigS22_Liver_CrossDuration_2026-12-29"
finalize_figure(fig, out_prefix, formats=("png", "pdf"), dpi=300)
print("Saved:", out_prefix)
