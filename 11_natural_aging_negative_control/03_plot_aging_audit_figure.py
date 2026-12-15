# -*- coding: utf-8 -*-
"""
03_plot_aging_audit_figure.py
Generates a publication-ready 4-panel English figures4papers-style diagnostic figure
summarizing the Dry-Lab Accelerated Aging Feasibility Audit (OVXE vs GSE132040
Tabula Muris Senis Bulk Lifespan Atlas + 14 Senescence & Hallmarks CAMERA modules).
"""
from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.colors import TwoSlopeNorm

sys.path.insert(0, r"D:\HN00222960\.agents\skills\scientific-figure-making\scripts")
from figures4papers_style import (
    PALETTE, FigureStyle, apply_publication_style, despine,
    style_heatmap_axes, add_panel_label, finalize_figure,
)

BASE = Path(r"D:\HN00222960\outputs\OVXE_Accelerated_Aging_Audit_2026-12-09")
TBL  = BASE / "tables"
FIGS = BASE / "figures"
FIGS.mkdir(parents=True, exist_ok=True)

proj  = pd.read_csv(TBL / "01_NaturalAging_Projection_Summary.csv")
cam   = pd.read_csv(TBL / "03_Senescence_Hallmarks_CAMERA_OVXE_vs_NaturalAging.csv")
canon = pd.read_csv(TBL / "04_Canonical_25_Senescence_Markers_OVXE_vs_TMS.csv")

apply_publication_style(FigureStyle(font_size=10.5, axes_linewidth=1.8, lang="en"))

fig = plt.figure(figsize=(15.5, 11.4))
gs = GridSpec(2, 2, figure=fig, width_ratios=[1.0, 1.18], height_ratios=[0.95, 1.25],
              wspace=0.28, hspace=0.34, left=0.06, right=0.97, top=0.95, bottom=0.07)

ORGANS = ["WholeBone_n12", "TA_n12", "Liver_n12", "vWAT_n8"]
ORG_LBL = ["Whole Bone\n(n=3/grp)", "TA Muscle\n(n=3/grp)", "Liver\n(n=3/grp)", "vWAT\n(n=8)"]
ORG_SHORT = ["Bone", "TA", "Liver", "vWAT"]

# =============================================================================
# PANEL A: Transcriptome-Wide Spearman rho vs GSE132040 Natural Aging
# =============================================================================
ax_a = fig.add_subplot(gs[0, 0])
p_all = proj[proj["Benchmark"] == "GSE132040_AllSex_3to27m"]
p_fem = proj[proj["Benchmark"] == "GSE132040_Female_3to21m"]

x = np.arange(len(ORGANS))
bw = 0.25
contrasts = [
    ("OVXC_vs_SC",   "OVX alone (OVXC/SC)",       PALETTE["blue_secondary"]),
    ("OVXE_vs_SC",   "Combined (OVXE/SC)",        PALETTE["red_strong"]),
    ("OVXE_vs_OVXC", "Ethanol 2nd-hit (OE/OC)",   PALETTE["amber"]),
]

for i, (cn, lbl, col) in enumerate(contrasts):
    vals_all = [p_all[(p_all["Organ"] == o) & (p_all["Contrast"] == cn)]["Transcriptome_Spearman_LFC"].values[0] for o in ORGANS]
    vals_fem = [p_fem[(p_fem["Organ"] == o) & (p_fem["Contrast"] == cn)]["Transcriptome_Spearman_LFC"].values[0] for o in ORGANS]
    pos = x + (i - 1) * bw
    bars = ax_a.bar(pos, vals_all, width=bw * 0.92, color=col, edgecolor="black", linewidth=1.4, label=lbl, zorder=3)
    # Overlay Female-only 3-21m benchmark as crisp white-filled black-edged diamonds
    ax_a.scatter(pos, vals_fem, marker="D", s=34, facecolor="white", edgecolor="black", linewidth=1.3, zorder=5,
                 label="Female-only 3–21m (n=14)" if i == 0 else None)
    for px, va in zip(pos, vals_all):
        va_off = 0.015 if va >= 0 else -0.022
        ax_a.text(px, va + va_off, f"{va:+.2f}", ha="center", va="bottom" if va >= 0 else "top",
                  fontsize=7.6, fontweight="bold", color="#172D43")

ax_a.axhline(0, color="black", lw=1.4, zorder=2)
ax_a.set_xticks(x)
ax_a.set_xticklabels(ORG_LBL, fontsize=9.5, fontweight="bold")
ax_a.set_ylim(-0.35, 0.34)
ax_a.set_ylabel("Transcriptome-wide Spearman ρ\n(vs GSE132040 Natural Aging " + r"$\log_2\mathrm{FC}$" + ")", fontsize=9.6, fontweight="bold")
ax_a.set_title("Transcriptome-Wide Alignment to Natural Aging", fontsize=11.2, fontweight="bold", pad=10, color="#0B2545")
ax_a.legend(frameon=False, fontsize=8.0, ncol=2, loc="lower left")
despine(ax_a)
add_panel_label(ax_a, "a", x=-0.12, y=1.06, fontsize=14)

# =============================================================================
# PANEL B: Sign Concordance on External Natural-Aging DEGs (q < 0.05) + CAMERA Summary
# =============================================================================
ax_b = fig.add_subplot(gs[0, 1])
for i, (cn, lbl, col) in enumerate(contrasts):
    vals_conc = [100.0 * p_all[(p_all["Organ"] == o) & (p_all["Contrast"] == cn)]["Aging_DEGs_SignConc"].values[0] for o in ORGANS]
    pos = x + (i - 1) * bw
    ax_b.bar(pos, vals_conc, width=bw * 0.92, color=col, edgecolor="black", linewidth=1.4, label=lbl, zorder=3)
    for px, vc in zip(pos, vals_conc):
        ax_b.text(px, vc + 1.3, f"{vc:.0f}%", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#172D43")

# Annotate N external aging DEGs under organ labels
deg_counts = [int(p_all[(p_all["Organ"] == o) & (p_all["Contrast"] == "OVXE_vs_SC")]["N_Aging_DEGs_q05"].values[0]) for o in ORGANS]
xt_b = [f"{s}\n(n={n:,} aging DEGs)" for s, n in zip(ORG_SHORT, deg_counts)]
ax_b.axhline(50.0, color="#555555", lw=1.5, ls="--", zorder=2)
ax_b.text(3.45, 51.3, "50% chance", ha="right", va="bottom", fontsize=8.2, style="italic", color="#555555")
ax_b.set_xticks(x)
ax_b.set_xticklabels(xt_b, fontsize=9.0, fontweight="bold")
ax_b.set_ylim(0, 96)
ax_b.set_ylabel("Directional Concordance (%)\non GSE132040 Aging DEGs (BH q < 0.05)", fontsize=9.8, fontweight="bold")
ax_b.set_title("External Aging-DEG Concordance & CAMERA Audit", fontsize=11.2, fontweight="bold", pad=10, color="#0B2545")
ax_b.legend(frameon=False, fontsize=8.0, ncol=1, loc="upper left")

# Callout box summarizing CAMERA external aging-set result (cleanly above all bars)
ax_b.text(
    0.98, 0.96,
    "limma-voom CAMERA on External\nTop-200 Aging UP & DN Sets:\n• All-Sex 3–27m: 0 / 32 BH q < 0.05\n• Female 3–21m: 0 / 32 BH q < 0.05\n• Female 18–21 vs 3–6m: 0 / 32 BH",
    transform=ax_b.transAxes, ha="right", va="top", fontsize=7.9,
    bbox=dict(boxstyle="round,pad=0.35", facecolor="#FDF2F2", edgecolor=PALETTE["red_strong"], linewidth=1.2),
    color="#172D43", zorder=6
)
despine(ax_b)
add_panel_label(ax_b, "b", x=-0.10, y=1.06, fontsize=14)

# =============================================================================
# PANEL C: 14-Module Senescence & Hallmarks CAMERA (OVXE/SC vs TMS Natural Aging)
# =============================================================================
ax_c = fig.add_subplot(gs[1, 0])
MOD_ORDER = [
    ("01_SAUL_SEN_MAYO",             "SenMayo (Saul 2022)"),
    ("02_FRIDMAN_SENESCENCE_UP",     "Fridman Senescence UP"),
    ("03_FRIDMAN_SENESCENCE_DN",     "Fridman Senescence DN"),
    ("04_REACTOME_CELL_SENESCENCE",  "Reactome Cell Senescence"),
    ("05_REACTOME_SASP",             "Reactome SASP"),
    ("06_REACTOME_OXSTRESS_SEN",     "Reactome OxStress Sen."),
    ("07_REACTOME_DDR_TELOMERE_SEN", "Reactome DDR/Telomere Sen."),
    ("08_GOBP_CELLULAR_SENESCENCE",  "GO BP Cellular Senescence"),
    ("09_Core_CellCycle_Arrest",     "Core Cell-Cycle (p16/p21)"),
    ("10_SASP_ProInflammatory",      "SASP Pro-Inflammatory"),
    ("11_SASP_ECM_Remodeling",       "SASP ECM Remodeling"),
    ("12_Mito_OXPHOS_Sirtuin",       "Mito / OXPHOS / Sirtuins"),
    ("13_DNA_Damage_Telomere_DDR",   "DNA Damage / Telomere DDR"),
    ("14_Nutrient_IGF_Insulin",      "Nutrient / IGF / Insulin"),
]
COL_SPECS = [
    ("OVXE_Rat", "WholeBone_n12", "OVXE_vs_SC", "OVXE\nBone"),
    ("OVXE_Rat", "TA_n12",        "OVXE_vs_SC", "OVXE\nTA"),
    ("OVXE_Rat", "Liver_n12",     "OVXE_vs_SC", "OVXE\nLiver"),
    ("OVXE_Rat", "vWAT_n8",       "OVXE_vs_SC", "OVXE\nvWAT"),
    ("GSE132040_AllSex_3to27m", "Bone (Bone)",          "AllSex_3to27m", "Aged\nBone"),
    ("GSE132040_AllSex_3to27m", "Muscle (Limb_Muscle)", "AllSex_3to27m", "Aged\nMuscle"),
    ("GSE132040_AllSex_3to27m", "Liver (Liver)",        "AllSex_3to27m", "Aged\nLiver"),
    ("GSE132040_AllSex_3to27m", "vWAT (GAT)",           "AllSex_3to27m", "Aged\nGAT"),
]

mat_c = np.zeros((len(MOD_ORDER), len(COL_SPECS)))
ann_c = np.empty((len(MOD_ORDER), len(COL_SPECS)), dtype=object)

for r_i, (mk, _) in enumerate(MOD_ORDER):
    for c_i, (coh, org, con, _) in enumerate(COL_SPECS):
        row = cam[(cam["Cohort"] == coh) & (cam["Organ"] == org) & (cam["Contrast"] == con) & (cam["Module"] == mk)]
        if len(row):
            pv = float(row["PValue"].values[0])
            qv = float(row["FDR"].values[0])
            dr = str(row["Direction"].values[0])
            sgn = 1.0 if dr == "Up" else -1.0
            val = sgn * (-np.log10(max(pv, 1e-6)))
            mat_c[r_i, c_i] = val
            if qv < 0.05:
                ann_c[r_i, c_i] = f"{'+' if sgn>0 else '-'}*"
            elif pv < 0.05:
                ann_c[r_i, c_i] = f"{'+' if sgn>0 else '-'}†"
            else:
                ann_c[r_i, c_i] = ""
        else:
            mat_c[r_i, c_i] = np.nan
            ann_c[r_i, c_i] = "NA"

norm_c = TwoSlopeNorm(vmin=-3.5, vcenter=0.0, vmax=3.5)
im_c = ax_c.imshow(mat_c, cmap="RdBu_r", norm=norm_c, aspect="auto")
for r_i in range(mat_c.shape[0]):
    for c_i in range(mat_c.shape[1]):
        txt_s = ann_c[r_i, c_i]
        if txt_s:
            tc = "white" if abs(mat_c[r_i, c_i]) > 2.0 else "black"
            ax_c.text(c_i, r_i, txt_s, ha="center", va="center", fontsize=8.8, fontweight="bold", color=tc)

ax_c.axvline(3.5, color="black", lw=2.2)
ax_c.axhline(7.5, color="#333333", lw=1.4, ls="--")
ax_c.set_xticks(range(len(COL_SPECS)))
ax_c.set_xticklabels([c[3] for c in COL_SPECS], fontsize=8.2, fontweight="bold")
ax_c.set_yticks(range(len(MOD_ORDER)))
ax_c.set_yticklabels([m[1] for m in MOD_ORDER], fontsize=8.2)
ax_c.set_title("Senescence & Hallmarks CAMERA: OVXE vs Natural Aging", fontsize=10.8, fontweight="bold", pad=20, color="#0B2545")
ax_c.text(1.5, -0.78, "OVXE / SC (Rat)", ha="center", va="bottom", fontsize=8.6, fontweight="bold", color=PALETTE["red_strong"])
ax_c.text(5.5, -0.78, "Natural Aging (GSE132040)", ha="center", va="bottom", fontsize=8.6, fontweight="bold", color=PALETTE["blue_main"])
cb_c = fig.colorbar(im_c, ax=ax_c, fraction=0.042, pad=0.02)
cb_c.set_label(r"Signed $-\log_{10}(p)$  (*BH q < 0.05, †p < 0.05)", fontsize=8.2)
style_heatmap_axes(ax_c)
add_panel_label(ax_c, "c", x=-0.28, y=1.05, fontsize=14)

# =============================================================================
# PANEL D: Canonical Senescence vs Osteosarcopenia/Remodeling Gene Comparison
# =============================================================================
ax_d = fig.add_subplot(gs[1, 1])
GENES_D = [
    ("CDKN1A",   "Cdkn1a (p21)"),
    ("CDKN2B",   "Cdkn2b (p15)"),
    ("LMNB1",    "Lmnb1 (Sen. ↓)"),
    ("GLB1",     "Glb1 (SA-β-gal)"),
    ("IL1B",     "Il1b (SASP)"),
    ("TNF",      "Tnf (SASP)"),
    ("CCL2",     "Ccl2 (SASP)"),
    ("GDF15",    "Gdf15 (Stress)"),
    ("SIRT3",    "Sirt3 (Mito)"),
    ("SERPINE1", "Serpine1 (ECM)"),
    ("MMP3",     "Mmp3 (ECM)"),
    ("MMP2",     "Mmp2 (ECM)"),
    ("POSTN",    "Postn (Periost.)"),
    ("IGFBP2",   "Igfbp2 (IGF)"),
    ("PAPPA2",   "Pappa2 (IGF)"),
]

mat_d = np.full((len(GENES_D), 8), np.nan)
ann_d = np.empty((len(GENES_D), 8), dtype=object)

for r_i, (gk, _) in enumerate(GENES_D):
    for o_i, ok in enumerate(ORGANS):
        row = canon[(canon["Organ"] == ok) & (canon["Gene"] == gk)]
        # Left 4 cols: OVXE/SC log2FC
        if len(row) and pd.notna(row["OVXE_log2FC"].values[0]):
            bm = row["OVXE_baseMean"].values[0]
            lfc = row["OVXE_log2FC"].values[0]
            qv = row["OVXE_q"].values[0]
            if pd.notna(bm) and bm < 20:
                mat_d[r_i, o_i] = np.nan
                ann_d[r_i, o_i] = "low"
            else:
                mat_d[r_i, o_i] = np.clip(lfc, -3.0, 3.0)
                st = "*" if (pd.notna(qv) and qv < 0.05) else ""
                ann_d[r_i, o_i] = f"{lfc:+.1f}{st}" if abs(lfc) < 9.5 else f"{lfc:.0f}{st}"
        else:
            ann_d[r_i, o_i] = "ND"

        # Right 4 cols: TMS AllSex log2FC per year
        if len(row) and pd.notna(row["TMS_AllSex_log2FC_perYr"].values[0]):
            lfc_t = row["TMS_AllSex_log2FC_perYr"].values[0]
            qv_t = row["TMS_AllSex_q"].values[0]
            mat_d[r_i, 4 + o_i] = np.clip(lfc_t, -3.0, 3.0)
            st_t = "*" if (pd.notna(qv_t) and qv_t < 0.05) else ""
            ann_d[r_i, 4 + o_i] = f"{lfc_t:+.1f}{st_t}"
        else:
            ann_d[r_i, 4 + o_i] = "ND"

cmap_d = plt.cm.RdBu_r.copy()
cmap_d.set_bad(color="#EFEFEF")
norm_d = TwoSlopeNorm(vmin=-2.5, vcenter=0.0, vmax=2.5)
im_d = ax_d.imshow(mat_d, cmap=cmap_d, norm=norm_d, aspect="auto")

for r_i in range(mat_d.shape[0]):
    for c_i in range(mat_d.shape[1]):
        s_txt = ann_d[r_i, c_i]
        v = mat_d[r_i, c_i]
        if np.isnan(v):
            ax_d.text(c_i, r_i, s_txt, ha="center", va="center", fontsize=7.0, style="italic", color="#7A828A")
        else:
            tc = "white" if abs(v) > 1.55 else "black"
            ax_d.text(c_i, r_i, s_txt, ha="center", va="center", fontsize=7.2,
                      fontweight="bold" if "*" in s_txt else "normal", color=tc)

ax_d.axvline(3.5, color="black", lw=2.2)
ax_d.axhline(7.5, color="#333333", lw=1.4, ls="--")
ax_d.set_xticks(range(8))
ax_d.set_xticklabels(["OVXE\nBone", "OVXE\nTA", "OVXE\nLiver", "OVXE\nvWAT",
                      "Aged\nBone", "Aged\nMuscle", "Aged\nLiver", "Aged\nGAT"], fontsize=8.2, fontweight="bold")
ax_d.set_yticks(range(len(GENES_D)))
ax_d.set_yticklabels([g[1] for g in GENES_D], fontsize=8.2)
ax_d.set_title("Canonical Senescence vs Remodeling Markers (*BH q < 0.05)", fontsize=10.8, fontweight="bold", pad=20, color="#0B2545")
ax_d.text(1.5, -0.82, "OVXE / SC (Rat)", ha="center", va="bottom", fontsize=8.6, fontweight="bold", color=PALETTE["red_strong"])
ax_d.text(5.5, -0.82, "Natural Aging (GSE132040 / yr)", ha="center", va="bottom", fontsize=8.6, fontweight="bold", color=PALETTE["blue_main"])
cb_d = fig.colorbar(im_d, ax=ax_d, fraction=0.042, pad=0.02)
cb_d.set_label(r"$\log_2\mathrm{FC}$ (OVXE/SC vs Aged / yr; clipped ±2.5)", fontsize=8.2)
style_heatmap_axes(ax_d)
add_panel_label(ax_d, "d", x=-0.20, y=1.05, fontsize=14)

out_prefix = FIGS / "Fig_OVXE_Accelerated_Aging_Feasibility_Audit"
finalize_figure(fig, out_prefix, formats=("png", "pdf"), dpi=300)
print(f"Saved: {out_prefix}.png & .pdf")
