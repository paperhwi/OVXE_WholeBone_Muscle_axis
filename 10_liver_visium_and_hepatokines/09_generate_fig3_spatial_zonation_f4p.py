# -*- coding: utf-8 -*-
r"""
09_generate_fig3_spatial_zonation_f4p.py
Creates dedicated publication-grade Figure 3 (4 panels a-d) explaining the
Spatial Transcriptomics Reference-Guided Hepatic Lobular Zonation approach
(20 Zone 1 Periportal vs 20 Zone 3 Pericentral landmark markers) strictly in
ChenLiu-1996/figures4papers house style, and re-stages Figs 4-7 in figures_manuscript/.
"""
from __future__ import annotations

import shutil
import sys
import warnings
warnings.filterwarnings("ignore")

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, RegularPolygon, Patch
from matplotlib.lines import Line2D

sys.path.insert(0, r"D:\HN00222960\.agents\skills\scientific-figure-making\scripts")
from figures4papers_style import (
    PALETTE,
    GROUP_FILLS,
    FigureStyle,
    apply_publication_style,
    despine,
    add_panel_label,
    finalize_figure,
)

BASE    = Path(r"D:\HN00222960")
OUT_DIR = BASE / "outputs" / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04"
TAB_DIR = OUT_DIR / "tables"
FIG_SRC = OUT_DIR / "figures"
FIG_MS  = OUT_DIR / "figures_manuscript"
LIV_PKG = BASE / "outputs" / "Liver_Complete_Data_and_Analysis_Package_2026-11-26"
FIG_MS.mkdir(parents=True, exist_ok=True)


def build_fig3_spatial_zonation():
    apply_publication_style(FigureStyle(font_size=10.2, axes_linewidth=2.0, tick_length=5.2, lang="en", dpi=300))

    df02a = pd.read_csv(TAB_DIR / "02a_Liver_CellType_Zonation_GenePanel_DE.csv")
    df02b = pd.read_csv(TAB_DIR / "02b_Liver_CellType_Zonation_Enrichment_Summary.csv").set_index("Panel")
    liv_lcpm = pd.read_csv(LIV_PKG / "01_Expression_Matrices" / "Liver_12samples_edgeR_TMM_logCPM.csv")
    annot = pd.read_csv(LIV_PKG / "02_Gene_Annotation_and_Reference" / "Liver_Gene_Annotation_rn6_NCBI106_all37991.csv")
    liv_lcpm = (
        liv_lcpm.merge(annot[["Gene_ID", "Gene_Symbol"]], on="Gene_ID", how="left")
        .dropna(subset=["Gene_Symbol"])
        .drop_duplicates("Gene_Symbol")
        .set_index("Gene_Symbol")
    )

    z1_df = df02a[df02a["Panel"] == "Hepatocyte_Zone1_Periportal"].copy()
    z3_df = df02a[df02a["Panel"] == "Hepatocyte_Zone3_Pericentral"].copy()
    z1_df = z1_df.sort_values("OVXE_vs_SC_lfc", ascending=True).reset_index(drop=True)
    z3_df = z3_df.sort_values("OVXE_vs_SC_lfc", ascending=True).reset_index(drop=True)

    fig = plt.figure(figsize=(17.2, 12.6))
    # Top row: Panel a (full-width spatial reference methodology diagram)
    # Bottom row: Panel b (20 Zone 1 genes), Panel c (20 Zone 3 genes), Panel d (Rat-level & cross-cohort divergence)
    gs_top = gridspec.GridSpec(1, 1, figure=fig, left=0.04, right=0.97, top=0.95, bottom=0.69)
    gs_bot = gridspec.GridSpec(1, 3, figure=fig, left=0.075, right=0.975, top=0.60, bottom=0.07,
                               width_ratios=[1.12, 1.12, 1.02], wspace=0.36)

    # =========================================================================
    # PANEL a: Spatial Transcriptomics-Guided Virtual Zonation Conceptual Workflow
    # =========================================================================
    ax = fig.add_subplot(gs_top[0, 0])
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 26)
    ax.axis("off")

    # Box 1: Hepatic Lobule Spatial Reference Atlas (left: x=0.5..36)
    b1 = FancyBboxPatch((0.5, 1.2), 35.5, 22.8, boxstyle="round,pad=0.3,rounding_size=1.0",
                        facecolor="#F8FAFC", edgecolor=PALETTE["blue_main"], linewidth=1.8)
    ax.add_patch(b1)
    ax.text(18.25, 22.4, "1. Spatial Transcriptomics Reference Atlases",
            ha="center", va="center", fontsize=10.6, fontweight="bold", color=PALETTE["blue_main"])
    ax.text(18.25, 19.7, "Halpern et al. (Nature 2017)  •  Droin et al. (Nat Metab 2021)  •  Guilliams et al. (Cell 2022)",
            ha="center", va="center", fontsize=7.6, style="italic", color=PALETTE["neutral_dark"])

    # Draw portal -> midlobular -> central gradient bar inside Box 1
    grad_colors = [PALETTE["red_strong"], "#D9756C", "#E8B8A0", "#CBD8E6", "#6D9BC3", PALETTE["blue_main"]]
    gx0, gw = 3.0, 30.5
    seg_w = gw / len(grad_colors)
    for k, gc in enumerate(grad_colors):
        ax.add_patch(plt.Rectangle((gx0 + k * seg_w, 10.6), seg_w, 5.2, facecolor=gc, edgecolor="none"))
    ax.add_patch(plt.Rectangle((gx0, 10.6), gw, 5.2, facecolor="none", edgecolor="black", linewidth=1.5))

    # Zone labels inside/above gradient
    ax.text(gx0 + 5.1, 13.2, "Zone 1\nPeriportal", ha="center", va="center", fontsize=8.4, fontweight="bold", color="white")
    ax.text(gx0 + 15.25, 13.2, "Zone 2\n(Gradient)", ha="center", va="center", fontsize=8.0, fontweight="bold", color=PALETTE["ink"])
    ax.text(gx0 + 25.4, 13.2, "Zone 3\nPericentral", ha="center", va="center", fontsize=8.4, fontweight="bold", color="white")

    # Portal Triad & Central Vein icons/labels
    ax.text(gx0 + 5.1, 17.2, "Portal Triad (High O2)", ha="center", va="center", fontsize=7.8, fontweight="bold", color=PALETTE["red_strong"])
    ax.text(gx0 + 25.4, 17.2, "Central Vein (Low O2 / Wnt)", ha="center", va="center", fontsize=7.8, fontweight="bold", color=PALETTE["blue_main"])
    ax.text(gx0 + 5.1, 6.4, "20 Landmark Markers:\nUrea cycle, AA catabolism,\ngluconeogenesis (Ass1, Sds, Gpt)",
            ha="center", va="center", fontsize=7.6, color=PALETTE["ink"], linespacing=1.28)
    ax.text(gx0 + 25.4, 6.4, "20 Landmark Markers:\nGlutamine synthesis, Wnt,\nCYP detox (Glul, Axin2, Cyp2e1)",
            ha="center", va="center", fontsize=7.6, color=PALETTE["ink"], linespacing=1.28)
    ax.plot([gx0 + 15.25, gx0 + 15.25], [3.0, 9.6], ls=":", lw=1.1, color=PALETTE["neutral_dark"])

    # Arrow 1 -> 2
    ax.annotate("", xy=(39.6, 12.6), xytext=(36.3, 12.6),
                arrowprops=dict(arrowstyle="-|>", lw=2.2, color=PALETTE["ink"], mutation_scale=15))

    # Box 2: Whole-Liver Bulk RNA-seq Mapping (middle: x=40..68.5)
    b2 = FancyBboxPatch((40.0, 1.2), 28.5, 22.8, boxstyle="round,pad=0.3,rounding_size=1.0",
                        facecolor="#FFFDF7", edgecolor=PALETTE["amber"], linewidth=1.8)
    ax.add_patch(b2)
    ax.text(54.25, 22.4, "2. Whole-Liver Bulk RNA-seq Projection",
            ha="center", va="center", fontsize=10.6, fontweight="bold", color="#9A5B06")
    ax.text(54.25, 19.6, "(No Physical Microdissection — Computational Virtual Zonation)",
            ha="center", va="center", fontsize=7.7, style="italic", color=PALETTE["neutral_dark"])

    b2_txt = (
        "• Discovery Cohort: Macrogen Whole-Liver RNA-seq\n"
        "  (SC, SE, OVXC, OVXE; n = 3/group; Clean10 sensitivity)\n"
        "• Independent Cohort: R21 Clean Liver (n = 8)\n"
        "• All 20 Zone 1 & 20 Zone 3 rat orthologs quantified\n"
        "  against the 37,991-gene hepatic transcriptome\n"
        "• Zone 2 treated as continuous transition gradient"
    )
    ax.text(42.0, 10.1, b2_txt, ha="left", va="center", fontsize=8.3, color=PALETTE["ink"], linespacing=1.42)

    # Arrow 2 -> 3
    ax.annotate("", xy=(72.1, 12.6), xytext=(68.8, 12.6),
                arrowprops=dict(arrowstyle="-|>", lw=2.2, color=PALETTE["ink"], mutation_scale=15))

    # Box 3: 3-Stage Statistical & Biological Validation (right: x=72.5..99.5)
    b3 = FancyBboxPatch((72.5, 1.2), 27.0, 22.8, boxstyle="round,pad=0.3,rounding_size=1.0",
                        facecolor="#F3FAF5", edgecolor=PALETTE["green_dark"], linewidth=1.8)
    ax.add_patch(b3)
    ax.text(86.0, 22.4, "3. 3-Stage Statistical Verification",
            ha="center", va="center", fontsize=10.6, fontweight="bold", color=PALETTE["green_dark"])
    ax.text(86.0, 19.6, "Controlling Inter-Gene Correlation & Cohort Bias",
            ha="center", va="center", fontsize=7.7, style="italic", color=PALETTE["neutral_dark"])

    b3_txt = (
        "1) Signed Rank Enrichment (MWU BH FDR):\n"
        "   Zone 1 Z = +5.77***  vs  Zone 3 Z = +1.71 (ns)\n"
        "2) Strict Camera VIF Test (Wu & Smyth 2012):\n"
        "   Zone 1 P = 0.0044 (q = 0.022)  vs  Zone 3 P = 0.33 (ns)\n"
        "3) Cross-Cohort & Metabolite Confirmation:\n"
        "   R21 replicated + Ser↓ / Ala↓ / Orn:Cit↑ (Fig. 6)\n"
        "   *Next step: ASS1/SDS vs GLUL/CYP2E1 dual IHC"
    )
    ax.text(74.1, 9.8, b3_txt, ha="left", va="center", fontsize=8.1, color=PALETTE["ink"], linespacing=1.38)
    add_panel_label(ax, "a", x=-0.02, y=1.05, fontsize=14.5)

    # =========================================================================
    # PANEL b: All 20 Zone 1 (Periportal) Landmark Genes (OVXE vs SC)
    # =========================================================================
    ax = fig.add_subplot(gs_bot[0, 0])
    y1 = np.arange(len(z1_df))
    CAP_X = 3.70
    lfc1 = z1_df["OVXE_vs_SC_lfc"].to_numpy()
    q1   = z1_df["OVXE_vs_SC_q"].to_numpy()
    plot_v1 = np.clip(lfc1, -2.0, CAP_X)
    cols1 = [
        PALETTE["red_strong"] if (v > 0 and q < 0.05) else (
            PALETTE["red_1"] if v > 0 else (PALETTE["blue_main"] if q < 0.05 else PALETTE["neutral"])
        )
        for v, q in zip(lfc1, q1)
    ]
    bars1 = ax.barh(y1, plot_v1, height=0.70, color=cols1, edgecolor="black", linewidth=1.2, zorder=3)
    ax.axvline(0, color="black", lw=1.6, zorder=4)
    ax.axvline(float(np.mean(lfc1)), color=PALETTE["red_strong"], ls="--", lw=1.3, alpha=0.55, zorder=1)

    for i, (g, v, q, pv) in enumerate(zip(z1_df["Gene"], lfc1, q1, plot_v1)):
        fc = 2.0 ** abs(v)
        st = "***" if q < 0.001 else ("**" if q < 0.01 else ("*" if q < 0.05 else ""))
        if v > CAP_X:
            # Visual axis-break slashes near tip of clipped Sds bar
            ax.plot([3.28, 3.38], [i - 0.36, i + 0.36], color="white", lw=2.4, zorder=4)
            ax.plot([3.38, 3.48], [i - 0.36, i + 0.36], color="white", lw=2.4, zorder=4)
            ax.text(1.62, i, f"+6.21{st} ({fc:.0f}x)", va="center", ha="center",
                    fontsize=7.6, fontweight="bold", color="white", zorder=5)
        elif v >= 0:
            ax.text(pv + 0.08, i, f"{fc:.1f}x{st}", va="center", ha="left",
                    fontsize=7.3, fontweight="bold" if st else "normal", color=PALETTE["ink"],
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.3, alpha=0.78), zorder=5)
        else:
            ax.text(pv - 0.08, i, f"-{fc:.1f}x{st}", va="center", ha="right",
                    fontsize=7.3, fontweight="bold" if st else "normal", color=PALETTE["ink"], zorder=5)

    ax.set_yticks(y1)
    ax.set_yticklabels(z1_df["Gene"], fontsize=8.3, fontweight="bold", style="italic")
    ax.set_xlim(-2.60, 4.15)
    ax.set_ylim(-0.7, len(z1_df) - 0.2)
    ax.set_xlabel("Liver OVXE vs SC log2 Fold Change (Matched Scale)")
    ax.set_title("Zone 1 Periportal Panel (All 20 Markers)", fontsize=10.5, pad=8)

    # Stats callout box (bottom right whitespace of Panel b)
    ax.text(
        0.97, 0.04,
        "9 Up / 0 Down (BH q < 0.05)\nMean: +1.06 (2.1x Up)\nMWU Z = +5.77 (q = 7.8e-8)\nCamera P = 0.0044 (q = 0.022)",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=7.5, fontweight="bold",
        color=PALETTE["red_strong"],
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#FDF2F2", edgecolor=PALETTE["red_strong"], lw=1.1)
    )
    despine(ax)
    add_panel_label(ax, "b", x=-0.18, y=1.04, fontsize=14.5)

    # =========================================================================
    # PANEL c: All 20 Zone 3 (Pericentral) Landmark Genes (OVXE vs SC)
    # =========================================================================
    ax = fig.add_subplot(gs_bot[0, 1])
    y3 = np.arange(len(z3_df))
    lfc3 = z3_df["OVXE_vs_SC_lfc"].to_numpy()
    q3   = z3_df["OVXE_vs_SC_q"].to_numpy()
    cols3 = [
        PALETTE["red_strong"] if (v > 0 and q < 0.05) else (
            PALETTE["blue_main"] if (v < 0 and q < 0.05) else (
                PALETTE["red_1"] if v > 0 else PALETTE["blue_light"]
            )
        )
        for v, q in zip(lfc3, q3)
    ]
    ax.barh(y3, lfc3, height=0.70, color=cols3, edgecolor="black", linewidth=1.2, zorder=3)
    ax.axvline(0, color="black", lw=1.6, zorder=4)
    ax.axvline(float(np.mean(lfc3)), color=PALETTE["neutral_dark"], ls="--", lw=1.3, alpha=0.55, zorder=1)

    key_z3_ns = {"Glul", "Axin2", "Cyp2e1", "Cyp1a2", "Oat"}
    for i, (g, v, q) in enumerate(zip(z3_df["Gene"], lfc3, q3)):
        fc = 2.0 ** abs(v)
        st = "***" if q < 0.001 else ("**" if q < 0.01 else ("*" if q < 0.05 else ""))
        ns_tag = " (ns)" if (g in key_z3_ns and not st) else ""
        if v >= 0:
            ax.text(v + 0.08, i, f"{fc:.1f}x{st}{ns_tag}", va="center", ha="left",
                    fontsize=7.3, fontweight="bold" if st else "normal",
                    color=PALETTE["ink"] if st else PALETTE["neutral_dark"],
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.3, alpha=0.78), zorder=5)
        else:
            ax.text(v - 0.08, i, f"-{fc:.1f}x{st}{ns_tag}", va="center", ha="right",
                    fontsize=7.3, fontweight="bold" if st else "normal",
                    color=PALETTE["ink"] if st else PALETTE["neutral_dark"], zorder=5)

    ax.set_yticks(y3)
    ax.set_yticklabels(z3_df["Gene"], fontsize=8.3, fontweight="bold", style="italic")
    ax.set_xlim(-2.60, 4.15)
    ax.set_ylim(-0.7, len(z3_df) - 0.2)
    ax.set_xlabel("Liver OVXE vs SC log2 Fold Change (Matched Scale)")
    ax.set_title("Zone 3 Pericentral Panel (All 20 Markers)", fontsize=10.5, pad=8)

    ax.text(
        0.97, 0.04,
        "3 Up / 2 Down (Mixed Direction)\nMean: +0.16 (1.1x; Flat)\nMWU Z = +1.71 (q = 0.104, ns)\nCamera P = 0.328 (Not Sig.)",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=7.5, fontweight="bold",
        color=PALETTE["neutral_dark"],
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#F8FAFC", edgecolor=PALETTE["neutral_dark"], lw=1.1)
    )
    despine(ax)
    add_panel_label(ax, "c", x=-0.18, y=1.04, fontsize=14.5)

    # =========================================================================
    # PANEL d: Split into d-top (Individual-Rat 4-Group Zone 1 vs Zone 3 Scores)
    #          and d-bottom (Cross-Contrast & Independent R21 Validation)
    # =========================================================================
    gs_d = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs_bot[0, 2], height_ratios=[1.15, 0.95], hspace=0.46)

    # d-top: Individual-rat (n=3/group) Zone 1 vs Zone 3 composite Z-scores
    ax_d1 = fig.add_subplot(gs_d[0, 0])
    liv_sids = [f"Liver-{i}" for i in range(1, 13)]
    grp_idx = {"SC": [0, 1, 2], "SE": [3, 4, 5], "OVXC": [6, 7, 8], "OVXE": [9, 10, 11]}

    def panel_rat_scores(gene_list):
        use = [g for g in gene_list if g in liv_lcpm.index]
        X = liv_lcpm.loc[use, liv_sids].to_numpy(dtype=float)
        Z = (X - X.mean(axis=1, keepdims=True)) / (X.std(axis=1, keepdims=True) + 1e-8)
        return Z.mean(axis=0)

    sc_z1 = panel_rat_scores(z1_df["Gene"].tolist())
    sc_z3 = panel_rat_scores(z3_df["Gene"].tolist())
    xg = np.arange(4)

    m1 = [sc_z1[grp_idx[g]].mean() for g in ["SC", "SE", "OVXC", "OVXE"]]
    e1 = [sc_z1[grp_idx[g]].std(ddof=1) / np.sqrt(3) for g in ["SC", "SE", "OVXC", "OVXE"]]
    m3 = [sc_z3[grp_idx[g]].mean() for g in ["SC", "SE", "OVXC", "OVXE"]]
    e3 = [sc_z3[grp_idx[g]].std(ddof=1) / np.sqrt(3) for g in ["SC", "SE", "OVXC", "OVXE"]]

    ax_d1.axhline(0, ls="--", lw=1.2, color=PALETTE["neutral_dark"])
    # Plot individual rat dots with tiny x-jitter
    for gi, gname in enumerate(["SC", "SE", "OVXC", "OVXE"]):
        idx3 = grp_idx[gname]
        ax_d1.scatter(np.full(3, gi - 0.10) + np.array([-0.04, 0.0, 0.04]), sc_z1[idx3],
                      s=32, c=PALETTE["red_1"], edgecolors=PALETTE["red_strong"], linewidths=1.0, zorder=3)
        ax_d1.scatter(np.full(3, gi + 0.10) + np.array([-0.04, 0.0, 0.04]), sc_z3[idx3],
                      s=32, c=PALETTE["blue_light"], edgecolors=PALETTE["blue_main"], linewidths=1.0, zorder=3)

    ax_d1.errorbar(xg - 0.10, m1, yerr=e1, color=PALETTE["red_strong"], marker="o", markersize=7.0, lw=2.3,
                   capsize=3.2, markeredgecolor="black", markeredgewidth=1.1, label="Zone 1 (20 markers)", zorder=4)
    ax_d1.errorbar(xg + 0.10, m3, yerr=e3, color=PALETTE["blue_main"], marker="s", markersize=6.6, lw=2.3, ls="--",
                   capsize=3.2, markeredgecolor="black", markeredgewidth=1.1, label="Zone 3 (20 markers)", zorder=4)

    ax_d1.set_xticks(xg)
    ax_d1.set_xticklabels(["SC\n(n=3)", "SE\n(n=3)", "OVXC\n(n=3)", "OVXE\n(n=3)"], fontsize=8.4, fontweight="bold")
    ax_d1.set_ylim(-1.65, 1.55)
    ax_d1.set_ylabel("Composite Z-Score")
    ax_d1.set_title("Individual-Rat Trajectory (Macrogen)", fontsize=9.8, pad=6)
    ax_d1.legend(loc="upper left", frameon=False, fontsize=7.8)
    despine(ax_d1)
    add_panel_label(ax_d1, "d", x=-0.22, y=1.08, fontsize=14.5)

    # d-bottom: Mean Panel LFC across 4 Contrasts & Independent R21 Clean Liver
    ax_d2 = fig.add_subplot(gs_d[1, 0])
    contrasts = ["OVXC/SC\n(Mac)", "OVXE/SC\n(Mac)", "2nd-Hit\n(OE/OC)", "R21 Clean\n(OVXC/SC)"]
    z1_vals = [
        float(df02b.loc["Hepatocyte_Zone1_Periportal", "Mean_LFC_OVXC_SC"]),
        float(df02b.loc["Hepatocyte_Zone1_Periportal", "Mean_LFC_OVXE_SC"]),
        float(df02b.loc["Hepatocyte_Zone1_Periportal", "Mean_LFC_OVXE_OVXC"]),
        float(df02b.loc["Hepatocyte_Zone1_Periportal", "R21_Mean_LFC_OVXC_SC"]),
    ]
    z3_vals = [
        float(df02b.loc["Hepatocyte_Zone3_Pericentral", "Mean_LFC_OVXC_SC"]),
        float(df02b.loc["Hepatocyte_Zone3_Pericentral", "Mean_LFC_OVXE_SC"]),
        float(df02b.loc["Hepatocyte_Zone3_Pericentral", "Mean_LFC_OVXE_OVXC"]),
        float(df02b.loc["Hepatocyte_Zone3_Pericentral", "R21_Mean_LFC_OVXC_SC"]),
    ]
    xc = np.arange(len(contrasts))
    w = 0.36
    b_z1 = ax_d2.bar(xc - w/2, z1_vals, width=w, color=PALETTE["red_strong"], edgecolor="black", lw=1.3, label="Zone 1 (Periportal)")
    b_z3 = ax_d2.bar(xc + w/2, z3_vals, width=w, color=PALETTE["blue_main"], edgecolor="black", lw=1.3, label="Zone 3 (Pericentral)")
    ax_d2.axhline(0, color="black", lw=1.4)
    z1_stars = ["", "**", "*", ""]
    for b, v, st in zip(b_z1, z1_vals, z1_stars):
        ax_d2.text(b.get_x() + b.get_width()/2, v + 0.04, f"+{v:.2f}{st}", ha="center", va="bottom",
                   fontsize=7.2, fontweight="bold", color=PALETTE["red_strong"])
    for b, v in zip(b_z3, z3_vals):
        ax_d2.text(b.get_x() + b.get_width()/2, v + 0.04, f"+{v:.2f}", ha="center", va="bottom",
                   fontsize=7.0, color=PALETTE["blue_main"])

    ax_d2.set_xticks(xc)
    ax_d2.set_xticklabels(contrasts, fontsize=7.8, fontweight="bold")
    ax_d2.set_ylim(-0.08, 1.38)
    ax_d2.set_ylabel("Mean Panel log2FC")
    ax_d2.set_title("Cross-Contrast & R21 Cohort Consistency", fontsize=9.8, pad=6)
    ax_d2.text(0.98, 0.94, "Camera: **p<0.01, *p<0.05", transform=ax_d2.transAxes,
               ha="right", va="top", fontsize=7.2, style="italic", color=PALETTE["neutral_dark"])
    despine(ax_d2)
    add_panel_label(ax_d2, "e", x=-0.22, y=1.10, fontsize=14.5)

    finalize_figure(fig, FIG_MS / "Fig3_Spatial_Reference_Hepatic_Lobular_Zonation", formats=("png", "pdf"), dpi=300)
    print("Saved Fig3_Spatial_Reference_Hepatic_Lobular_Zonation (PNG + PDF).")


def restage_figs_4_to_7():
    # Keep Fig1 placeholder and Fig2 untouched; re-stage original computational figs 2..5 as Figs 4..7!
    mapping = [
        ("Fig2_Liver_Zonation_Hepatokines_and_BoneFeedback", "Fig4_Liver_Zonation_Hepatokines_and_BoneFeedback"),
        ("Fig3_Bone_Liver_Pancreas_Triad_Pathways_and_Phenotypes", "Fig5_Bone_Liver_Pancreas_Triad_Pathways_and_Phenotypes"),
        ("Fig4_Liver_Transcriptome_Metabolome_and_BloodBridge", "Fig6_Liver_Transcriptome_Metabolome_and_BloodBridge"),
        ("Fig5_Pancreas_Metabolome_QC_2x2_and_TriadCascade", "Fig7_Pancreas_Metabolome_QC_2x2_and_TriadCascade"),
    ]
    # Clean up old shifted filenames in figures_manuscript/ that no longer match 7-figure numbering
    for old in [
        "Fig3_Liver_Zonation_Hepatokines_and_BoneFeedback",
        "Fig4_Bone_Liver_Pancreas_Triad_Pathways_and_Phenotypes",
        "Fig5_Liver_Transcriptome_Metabolome_and_BloodBridge",
        "Fig6_Pancreas_Metabolome_QC_2x2_and_TriadCascade",
    ]:
        for ext in (".png", ".pdf"):
            p = FIG_MS / f"{old}{ext}"
            if p.exists():
                p.unlink()
    for src_stem, dst_stem in mapping:
        for ext in (".png", ".pdf"):
            src = FIG_SRC / f"{src_stem}{ext}"
            dst = FIG_MS / f"{dst_stem}{ext}"
            assert src.exists(), f"Missing: {src}"
            shutil.copy2(src, dst)
    print("Re-staged Figs 4-7 cleanly in figures_manuscript/ (7-Figure Manuscript Set).")


if __name__ == "__main__":
    build_fig3_spatial_zonation()
    restage_figs_4_to_7()
