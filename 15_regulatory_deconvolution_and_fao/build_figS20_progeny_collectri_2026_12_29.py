"""
build_additional_figs_and_notebook_2026_12_29.py
Generates:
  1. FigS20_4Organ_PROGENy_CollecTRI_2026-12-29 (.pdf + 300-dpi .png)
  (Clean Figure S20 standalone generator; exploratory 18-locus receptor splicing excluded)

Strictly follows ChenLiu-1996/figures4papers publication house style (100% English, Arial,
Type-42 PDF, despined, crisp black edges, zero overlapping text).
"""
from __future__ import annotations

import base64
import json
from pathlib import Path
import sys

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

BASE = Path(r"D:\HN00222960\outputs\JCSM_Manuscript_2026-12-10\JCSM_Audited_Final_2026-12-29\additional_analyses_2026-12-29")
TAB_DIR = BASE / "tables"
FIG_DIR = BASE / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)
PROJECT = Path(r"D:\HN00222960")

sys.path.insert(0, str(PROJECT / ".agents/skills/scientific-figure-making/scripts"))
from figures4papers_style import FigureStyle, PALETTE, apply_publication_style, despine, finalize_figure

NAVY = PALETTE["blue_main"]
BLUE = PALETTE["blue_secondary"]
RED = PALETTE["red_strong"]
PINK = PALETTE["red_2"]
TEAL = PALETTE["teal"]
AMBER = PALETTE["amber"]
GRAY = PALETTE["neutral"]
DARK_GRAY = PALETTE["neutral_dark"]
INK = "#151B20"
MUTED = "#4A5B65"


# ==============================================================================
# FIGURE S20: 4-ORGAN PROGENy MLM + CollecTRI ULM REGULATORY ATLAS
# ==============================================================================
def build_fig_s20():
    apply_publication_style(FigureStyle(font_size=9.5, axes_linewidth=1.5, tick_length=4.0, lang="en", dpi=300))
    mpl.rcParams.update({"axes.unicode_minus": True, "mathtext.fontset": "dejavusans", "axes.labelweight": "normal"})

    p5 = pd.read_csv(TAB_DIR / "02_PROGENy_top500_4Organ_4Contrasts_MLM.csv")
    tf = pd.read_csv(TAB_DIR / "01_CollecTRI_4Organ_4Contrasts_ULM.csv")

    org_order = ["WholeBone_n12", "TA_n12", "vWAT_n8", "Liver_n11"]
    org_short = {"WholeBone_n12": "Bone", "TA_n12": "TA", "vWAT_n8": "vWAT", "Liver_n11": "Liver"}
    cols_8 = [(o, c) for c in ["OVXE_vs_SC", "OVXE_vs_OVXC"] for o in org_order]
    col_lbls = [f"{org_short[o]}\n({'OE/SC' if c=='OVXE_vs_SC' else 'OE/OC'})" for o, c in cols_8]

    fig = plt.figure(figsize=(13.2, 8.6), facecolor="white")
    gs = fig.add_gridspec(2, 2, width_ratios=[1.12, 1.18], height_ratios=[1.18, 0.92],
                          wspace=0.32, hspace=0.40, left=0.09, right=0.95, top=0.93, bottom=0.09)

    # --- Panel a: PROGENy 14 Pathways x (4 Organs x 2 Contrasts) ---
    ax_a = fig.add_subplot(gs[0, 0])
    pw_order = ["PI3K", "JAK-STAT", "Androgen", "EGFR", "TGFb", "Hypoxia", "p53",
                "Trail", "NFkB", "MAPK", "VEGF", "Estrogen", "WNT", "TNFa"]
    mat_a = np.zeros((len(pw_order), len(cols_8)))
    q_a = np.ones_like(mat_a)
    for i, pw in enumerate(pw_order):
        for j, (o, c) in enumerate(cols_8):
            r = p5[(p5["Organ"] == o) & (p5["Contrast"] == c) & (p5["Pathway"] == pw)].iloc[0]
            mat_a[i, j] = r["MLM_t"]
            q_a[i, j] = r["FDR_within"]

    norm_a = TwoSlopeNorm(vmin=-7.0, vcenter=0.0, vmax=7.0)
    im_a = ax_a.imshow(np.clip(mat_a, -7, 7), cmap="RdBu_r", norm=norm_a, aspect="auto")
    for i in range(len(pw_order)):
        for j in range(len(cols_8)):
            v, q = mat_a[i, j], q_a[i, j]
            st = "**" if q < 0.01 else ("*" if q < 0.05 else "")
            txt = f"{v:+.1f}{st}"
            col_t = "white" if abs(v) >= 4.0 else INK
            ax_a.text(j, i, txt, ha="center", va="center", fontsize=7.0,
                      fontweight="bold" if st else "normal", color=col_t)
    ax_a.axvline(3.5, color="black", lw=1.8)
    ax_a.set_xticks(range(len(cols_8)))
    ax_a.set_xticklabels(col_lbls, fontsize=7.4)
    ax_a.set_yticks(range(len(pw_order)))
    ax_a.set_yticklabels(pw_order, fontsize=8.3)
    ax_a.set_title("a   PROGENy pathway activity (top-500 MLM t)", loc="left", fontsize=10.2, fontweight="bold", pad=8)
    for sp in ax_a.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(1.1)
    cb_a = fig.colorbar(im_a, ax=ax_a, fraction=0.036, pad=0.025)
    cb_a.set_label("MLM t (clipped ±7)", fontsize=7.8)
    cb_a.ax.tick_params(labelsize=7.4)

    # --- Panel b: CollecTRI Key Mechanistic TFs (16 anchor TFs x 8 columns) ---
    ax_b = fig.add_subplot(gs[0, 1])
    tf_order = ["Runx2", "Twist1", "Stat5a", "Stat5b", "Cebpa", "Cebpb",
                "Mef2a", "Foxo3", "Myc", "Nfe2l2",
                "Srebf1", "Srebf2", "Nfkb1", "Rela", "Hif1a", "Nr1i2"]
    mat_b = np.full((len(tf_order), len(cols_8)), np.nan)
    q_b = np.ones_like(mat_b)
    for i, tname in enumerate(tf_order):
        for j, (o, c) in enumerate(cols_8):
            sub = tf[(tf["Organ"] == o) & (tf["Contrast"] == c) & (tf["TF"] == tname)]
            if len(sub):
                mat_b[i, j] = sub.iloc[0]["ULM_t"]
                q_b[i, j] = sub.iloc[0]["FDR"]

    norm_b = TwoSlopeNorm(vmin=-5.5, vcenter=0.0, vmax=5.5)
    im_b = ax_b.imshow(np.clip(mat_b, -5.5, 5.5), cmap="RdBu_r", norm=norm_b, aspect="auto")
    for i in range(len(tf_order)):
        for j in range(len(cols_8)):
            v, q = mat_b[i, j], q_b[i, j]
            if np.isnan(v):
                ax_b.text(j, i, "NA", ha="center", va="center", fontsize=6.6, color=MUTED)
            else:
                st = "**" if q < 0.01 else ("*" if q < 0.05 else "")
                col_t = "white" if abs(v) >= 3.4 else INK
                ax_b.text(j, i, f"{v:+.1f}{st}", ha="center", va="center", fontsize=6.8,
                          fontweight="bold" if st else "normal", color=col_t)
    ax_b.axvline(3.5, color="black", lw=1.8)
    ax_b.set_xticks(range(len(cols_8)))
    ax_b.set_xticklabels(col_lbls, fontsize=7.4)
    ax_b.set_yticks(range(len(tf_order)))
    ax_b.set_yticklabels([f"{t} (PXR)" if t == "Nr1i2" else f"{t} (NRF2)" if t == "Nfe2l2" else t for t in tf_order], fontsize=8.0)
    ax_b.set_title("b   CollecTRI mechanistic TF regulons (ULM t; 502–524 TFs)", loc="left", fontsize=10.2, fontweight="bold", pad=8)
    for sp in ax_b.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(1.1)
    cb_b = fig.colorbar(im_b, ax=ax_b, fraction=0.034, pad=0.025)
    cb_b.set_label("ULM t (clipped ±5.5)", fontsize=7.8)
    cb_b.ax.tick_params(labelsize=7.4)

    # --- Panel c (bottom full width): Top FDR-significant TFs per organ (OVXE/SC + key OVXE/OVXC) ---
    gs_bot = gs[1, :].subgridspec(1, 4, wspace=0.45)
    org_titles = [
        ("WholeBone_n12", "OVXE_vs_SC", "Bone (OVXE/SC; 27 sig)"),
        ("TA_n12", "OVXE_vs_SC", "TA (OVXE/SC; 4 sig)"),
        ("vWAT_n8", "OVXE_vs_SC", "vWAT (OVXE/SC; 37 sig)"),
        ("Liver_n11", "OVXE_vs_SC", "Liver (OVXE/SC; 2 sig)"),
    ]
    for k, (org, ctr, ttl) in enumerate(org_titles):
        ax = fig.add_subplot(gs_bot[0, k])
        sub = tf[(tf["Organ"] == org) & (tf["Contrast"] == ctr)].copy()
        sub["abs_t"] = sub["ULM_t"].abs()
        top = sub.sort_values("abs_t", ascending=False).head(8).iloc[::-1]
        y = np.arange(len(top))
        cols = [RED if (v > 0 and q < 0.05) else (NAVY if (v < 0 and q < 0.05) else GRAY)
                for v, q in zip(top["ULM_t"], top["FDR"])]
        ax.barh(y, top["ULM_t"], height=0.66, color=cols, edgecolor="black", lw=0.95)
        ax.axvline(0, color="black", lw=0.9)
        for yi, (_, row) in enumerate(top.iterrows()):
            v, q = row["ULM_t"], row["FDR"]
            st = "**" if q < 0.01 else ("*" if q < 0.05 else "†" if q < 0.10 else "")
            if v >= 0:
                ax.text(v + 0.16, yi, f"{v:+.1f}{st}", va="center", ha="left", fontsize=7.0,
                        fontweight="bold" if "*" in st else "normal", color=INK)
            else:
                ax.text(v - 0.16, yi, f"{v:+.1f}{st}", va="center", ha="right", fontsize=7.0,
                        fontweight="bold" if "*" in st else "normal", color=INK)
        ax.set_yticks(y)
        ax.set_yticklabels(top["TF"], fontsize=7.8)
        lim = max(6.2, float(top["abs_t"].max()) + 2.8)
        ax.set_xlim(-lim, lim)
        ax.set_xlabel("CollecTRI ULM t", fontsize=8.0)
        pref = "c   " if k == 0 else ""
        ax.set_title(f"{pref}{ttl}", loc="left", fontsize=8.8, fontweight="bold", pad=6)
        despine(ax)
        ax.tick_params(axis="x", labelsize=7.5)

    fig.text(0.09, 0.012,
             "* BH FDR < 0.05, ** BH FDR < 0.01 within each organ × contrast (PROGENy m = 14 pathways; CollecTRI m = 502–524 TFs; † FDR < 0.10). "
             r"PROGENy top-500 vs top-100 sensitivity: 4-contrast global $\rho$ = 0.65 (P = 8.6 × $10^{-28}$; Bone 0.60, TA 0.47, vWAT 0.80, Liver 0.61; OVXE/SC-only TA $\rho$ = 0.06).",
             fontsize=7.2, color=MUTED)

    out_prefix = FIG_DIR / "FigS20_4Organ_PROGENy_CollecTRI_2026-12-29"
    finalize_figure(fig, str(out_prefix), formats=("png", "pdf"), dpi=300)
    print(f"Saved {out_prefix.name}.png/.pdf")
    return out_prefix.with_suffix(".png")



if __name__ == "__main__":
    build_fig_s20()
