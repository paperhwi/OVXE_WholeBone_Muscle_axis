"""
build_figS13_3panel_2026_12_29.py
Generates clean 3-panel Figure S13 (removing FilterByExpr interaction DEGs panel a completely)
strictly following ChenLiu-1996/figures4papers publication house style:
  a: Matched-rat association screens (TA-liver n=10, 80 pairs; vWAT-liver n=7, 72 pairs)
  b: Portal-central spatial gradients (GSE192741: Ahsg, Spp1, Apoe, Gdf2)
  c: Liver metabolic transcripts (OVXE vs SC, n=11 unique rats: Sds, Cbs, Csad, Crat)
"""
from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator

sys.path.insert(0, r"D:\HN00222960\.agents\skills\scientific-figure-making\scripts")
from figures4papers_style import (
    PALETTE,
    FigureStyle,
    apply_publication_style,
    despine,
    add_panel_label,
    finalize_figure,
)

OUT_DIR = Path(r"D:\HN00222960\outputs\JCSM_Manuscript_2026-12-10\JCSM_Audited_Final_2026-12-29\additional_analyses_2026-12-29\figures")
OUT_DIR.mkdir(parents=True, exist_ok=True)
LIVER_CSV = Path(r"D:\HN00222960\outputs\JCSM_Manuscript_2026-12-10\JCSM_Audited_Final_2026-12-29\additional_analyses_2026-12-29\deseq2_stats\Liver_n11_primary_4contrasts_DESeq2.csv")

# Verify exact panel c numbers programmatically from primary Liver_n11 DESeq2 table
ldf = pd.read_csv(LIVER_CSV)
sub = ldf[(ldf["Contrast"] == "OVXE_vs_SC") & (ldf["Gene_Symbol"].isin(["Sds", "Cbs", "Csad", "Crat"]))].set_index("Gene_Symbol")
c_genes = ["Sds", "Cbs", "Csad", "Crat"]
c_vals = [float(sub.loc[g, "log2FoldChange"]) for g in c_genes]
c_qs = [float(sub.loc[g, "padj"]) for g in c_genes]
print("Verified Panel c values:", list(zip(c_genes, [round(v, 2) for v in c_vals], c_qs)))

apply_publication_style(FigureStyle(font_size=11.5, axes_linewidth=2.0, lang="en"))

fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.45), gridspec_kw={"width_ratios": [1.18, 1.0, 1.05], "wspace": 0.34})

# ---- Panel a: Matched-rat association screens ----
ax = axes[0]
models = ["Unadjusted", "Clock + GR", "Treatment group"]
y = np.arange(len(models))
h = 0.35
ta_hits = [20, 0, 0]
vwat_hits = [0, 0, 0]

b1 = ax.barh(y - h / 2, ta_hits, height=h, color=PALETTE["teal"], edgecolor="black", linewidth=1.6, label="TA–liver (n = 10, 80 pairs)")
b2 = ax.barh(y + h / 2, vwat_hits, height=h, color=PALETTE["red_strong"], edgecolor="black", linewidth=1.6, label="vWAT–liver (n = 7, 72 pairs)")

for i, (tv, vv) in enumerate(zip(ta_hits, vwat_hits)):
    ax.text(tv + 0.55, y[i] - h / 2, f"{tv}/80", va="center", ha="left", fontsize=10.5, fontweight="bold" if tv > 0 else "normal", color="#161D24")
    ax.text(vv + 0.55, y[i] + h / 2, f"{vv}/72", va="center", ha="left", fontsize=10.5, color="#161D24")

ax.set_yticks(y)
ax.set_yticklabels(models, fontsize=11)
ax.invert_yaxis()
ax.set_xlim(0, 26.5)
ax.xaxis.set_major_locator(FixedLocator([0, 5, 10, 15, 20, 25]))
ax.set_xlabel("Pairs at BH FDR < 0.05", fontsize=11.5, fontweight="bold")
ax.set_title("Matched-rat association screens", fontsize=12, fontweight="bold", pad=12, loc="left")
ax.legend(loc="lower right", frameon=False, fontsize=9.8)
despine(ax)
add_panel_label(ax, "a", x=-0.16, y=1.10, fontsize=14)

# ---- Panel b: Portal-central spatial gradients (GSE192741) ----
ax = axes[1]
b_genes = ["Ahsg", "Spp1", "Apoe", "Gdf2"]
b_vals = [0.42, 0.42, -0.36, -0.08]
b_cols = [PALETTE["teal"] if v > 0 else PALETTE["red_strong"] for v in b_vals]
yb = np.arange(len(b_genes))

ax.barh(yb, b_vals, height=0.62, color=b_cols, edgecolor="black", linewidth=1.6)
ax.axvline(0, color="black", linewidth=1.6, zorder=3)
for i, v in enumerate(b_vals):
    if v >= 0:
        ax.text(v + 0.025, yb[i], f"+{v:.2f}", va="center", ha="left", fontsize=10.5, color="#161D24")
    else:
        ax.text(v - 0.025, yb[i], f"−{abs(v):.2f}", va="center", ha="right", fontsize=10.5, color="#161D24")

ax.set_yticks(yb)
ax.set_yticklabels([f"${g}$" for g in b_genes], fontsize=11.5)
ax.invert_yaxis()
ax.set_xlim(-0.56, 0.60)
ax.xaxis.set_major_locator(FixedLocator([-0.4, -0.2, 0.0, 0.2, 0.4]))
ax.set_xticklabels(["−0.4", "−0.2", "0.0", "0.2", "0.4"])
ax.set_xlabel("Spearman ρ (central → portal, GSE192741)", fontsize=11, fontweight="bold")
ax.set_title("Portal–central spatial gradients", fontsize=12, fontweight="bold", pad=12, loc="left")
despine(ax)
add_panel_label(ax, "b", x=-0.16, y=1.10, fontsize=14)

# ---- Panel c: Liver metabolic transcripts (OVXE vs SC, n=11 rats) ----
ax = axes[2]
c_cols = [PALETTE["teal"] if v > 0 else PALETTE["red_strong"] for v in c_vals]
yc = np.arange(len(c_genes))

ax.barh(yc, c_vals, height=0.62, color=c_cols, edgecolor="black", linewidth=1.6)
ax.axvline(0, color="black", linewidth=1.6, zorder=3)
for i, v in enumerate(c_vals):
    if v >= 0:
        ax.text(v + 0.22, yc[i], f"+{v:.2f}", va="center", ha="left", fontsize=10.5, color="#161D24")
    else:
        ax.text(v - 0.22, yc[i], f"−{abs(v):.2f}", va="center", ha="right", fontsize=10.5, color="#161D24")

ax.set_yticks(yc)
ax.set_yticklabels([f"${g}$" for g in c_genes], fontsize=11.5)
ax.invert_yaxis()
ax.set_xlim(-4.85, 8.2)
ax.xaxis.set_major_locator(FixedLocator([-4, -2, 0, 2, 4, 6]))
ax.set_xticklabels(["−4", "−2", "0", "2", "4", "6"])
ax.set_xlabel(r"OVXE vs SC log$_2$FC (n = 11 rats)", fontsize=11.5, fontweight="bold")
ax.set_title("Liver metabolic transcripts", fontsize=12, fontweight="bold", pad=12, loc="left")
despine(ax)
add_panel_label(ax, "c", x=-0.16, y=1.10, fontsize=14)

fig.subplots_adjust(left=0.11, right=0.98, top=0.84, bottom=0.18, wspace=0.34)
out_prefix = OUT_DIR / "FigS13_rebuilt_3panel_2026-12-29"
finalize_figure(fig, out_prefix, formats=("png", "pdf"), dpi=300)
print("Saved:", out_prefix)
