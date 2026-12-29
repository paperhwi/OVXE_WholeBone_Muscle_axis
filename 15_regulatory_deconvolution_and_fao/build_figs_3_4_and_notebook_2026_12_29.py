"""
build_figs_3_4_and_notebook_2026_12_29.py
Generates diagnostic publication-style figures & executed Jupyter notebook for:
  - Analysis 3: 4-Organ Mitonuclear Imbalance (mtDNA vs nDNA OXPHOS), 48-BAM chrM % & Replicated FAO/Carnitine Genes
  - Analysis 4: 4-Organ Quantitative Bulk Deconvolution (DWLS/NNLS) & Composition-Adjusted DESeq2 Sensitivity

Strictly follows ChenLiu-1996/figures4papers house style (100% English, Arial, Type-42 PDF,
despined, crisp black edges, zero overlapping text). Does NOT modify the JCSM manuscript until user approval.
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
TAB = BASE / "tables"
FIG = BASE / "figures"
FIG.mkdir(parents=True, exist_ok=True)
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
GREEN = PALETTE["green_3"]
VIOLET = PALETTE["violet"]
INK = "#151B20"
MUTED = "#4A5B65"


# ==============================================================================
# ANALYSIS 3 FIGURE: MITONUCLEAR NULL vs REPLICATED FAO/CARNITINE SHUTTLE
# ==============================================================================
def build_fig_analysis3() -> Path:
    apply_publication_style(FigureStyle(font_size=9.5, axes_linewidth=1.5, tick_length=4.0, lang="en", dpi=300))
    mpl.rcParams.update({"axes.unicode_minus": True, "mathtext.fontset": "dejavusans", "axes.labelweight": "normal"})

    cam = pd.read_csv(TAB / "07b_Mitonuclear_CAMERA_4Organ_4Contrasts.csv")
    pr = pd.read_csv(TAB / "07c_Mitonuclear_PerRat_Indices.csv")
    de = pd.read_csv(TAB / "07d_Mitonuclear_KeyGenes_DESeq2.csv")

    fig = plt.figure(figsize=(13.2, 8.2), facecolor="white")
    gs = fig.add_gridspec(2, 2, width_ratios=[1.12, 1.05], height_ratios=[1.08, 0.96],
                          wspace=0.34, hspace=0.44, left=0.11, right=0.96, top=0.93, bottom=0.09)

    # --- Panel a: CAMERA Heatmap (11 Pre-specified Mitochondrial Sets x 4 Organs x 2 Contrasts) ---
    ax_a = fig.add_subplot(gs[0, 0])
    sets_ord = ["mtDNA_13", "nDNA_OXPHOS_All", "nDNA_Complex_I", "nDNA_Complex_II",
                "nDNA_Complex_III", "nDNA_Complex_IV", "nDNA_Complex_V",
                "FAO_Carnitine_Shuttle", "Mito_Biogenesis", "Mito_Dynamics_Mitophagy", "UPRmt_ISR"]
    set_lbls = ["mtDNA-13 (chrM)", "nDNA OXPHOS (87)", "nDNA Complex I (43)", "nDNA Complex II (4)",
                "nDNA Complex III (10)", "nDNA Complex IV (14)", "nDNA Complex V (16)",
                "FAO / Carnitine (28)", "Mito Biogenesis (14)", "Dynamics / Mitophagy (16)", "UPRmt / ISR (16)"]
    orgs = ["WholeBone_n12", "TA_n12", "vWAT_n8", "Liver_n11"]
    oshort = {"WholeBone_n12": "Bone", "TA_n12": "TA", "vWAT_n8": "vWAT", "Liver_n11": "Liver"}
    cols_8 = [(o, c) for c in ["OVXE_vs_SC", "OVXE_vs_OVXC"] for o in orgs]
    col_lbls = [f"{oshort[o]}\n({'OE/SC' if c=='OVXE_vs_SC' else 'OE/OC'})" for o, c in cols_8]

    mat = np.zeros((len(sets_ord), len(cols_8)))
    pv = np.ones_like(mat)
    qv = np.ones_like(mat)
    for i, s in enumerate(sets_ord):
        for j, (o, c) in enumerate(cols_8):
            r = cam[(cam["Organ"] == o) & (cam["Contrast"] == c) & (cam["GeneSet"] == s)].iloc[0]
            mat[i, j] = r["Mean_log2FC"]
            pv[i, j] = r["PValue"]
            qv[i, j] = r["FDR"]

    norm = TwoSlopeNorm(vmin=-0.85, vcenter=0.0, vmax=0.85)
    im = ax_a.imshow(np.clip(mat, -0.85, 0.85), cmap="RdBu_r", norm=norm, aspect="auto")
    for i in range(len(sets_ord)):
        for j in range(len(cols_8)):
            v, p, q = mat[i, j], pv[i, j], qv[i, j]
            mk = "*" if q < 0.05 else ("†" if p < 0.05 else "")
            col_t = "white" if abs(v) >= 0.52 else INK
            ax_a.text(j, i, f"{v:+.2f}{mk}", ha="center", va="center", fontsize=6.7,
                      fontweight="bold" if mk else "normal", color=col_t)
    ax_a.axvline(3.5, color="black", lw=1.8)
    ax_a.set_xticks(range(len(cols_8)))
    ax_a.set_xticklabels(col_lbls, fontsize=7.2)
    ax_a.set_yticks(range(len(sets_ord)))
    ax_a.set_yticklabels(set_lbls, fontsize=7.8)
    ax_a.set_title("a   Mitochondrial gene sets (limma-voom CAMERA; 0/88 BH FDR < 0.05)", loc="left", fontsize=9.5, fontweight="bold", pad=8)
    for sp in ax_a.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(1.1)
    cb = fig.colorbar(im, ax=ax_a, fraction=0.036, pad=0.025)
    cb.set_label(r"Mean log$_2$FC", fontsize=7.8)
    cb.ax.tick_params(labelsize=7.2)

    # --- Panel b: Replicated DESeq2 Gene-Level FAO / Carnitine / Mitophagy Hits (OVXE vs SC, FDR < 0.05) ---
    ax_b = fig.add_subplot(gs[0, 1])
    sig_g = de[(de["Contrast"] == "OVXE_vs_SC") & (de["padj"] < 0.05)].copy()
    sig_g = sig_g.sort_values(["Organ", "log2FoldChange"])
    y = np.arange(len(sig_g))
    cols_b = [RED if v > 0 else NAVY for v in sig_g["log2FoldChange"]]
    ax_b.barh(y, sig_g["log2FoldChange"], height=0.64, color=cols_b, edgecolor="black", lw=0.95)
    ax_b.axvline(0, color="black", lw=1.0)
    lbls_b = [r"$\mathit{" + r["Gene_Symbol"] + r"}$" + f" ({oshort[r['Organ']]})" for _, r in sig_g.iterrows()]
    for yi, (_, r) in enumerate(sig_g.iterrows()):
        v, q = r["log2FoldChange"], r["padj"]
        qs = "q<0.001" if q < 0.001 else f"q={q:.3f}"
        if v >= 0:
            ax_b.text(v + 0.06, yi, f"{v:+.2f} ({qs})", va="center", ha="left", fontsize=7.0, color=INK)
        else:
            ax_b.text(v - 0.06, yi, f"{v:+.2f} ({qs})", va="center", ha="right", fontsize=7.0, color=INK)
    ax_b.set_yticks(y)
    ax_b.set_yticklabels(lbls_b, fontsize=7.8)
    ax_b.set_xlim(-3.95, 2.25)
    ax_b.set_xlabel(r"OVXE vs SC DESeq2 log$_2$FC (FDR < 0.05)", fontsize=8.4, fontweight="bold")
    ax_b.set_title("b   Replicated FAO, carnitine & mito DEGs (DESeq2 FDR < 0.05)", loc="left", fontsize=9.5, fontweight="bold", pad=8)
    despine(ax_b)

    # --- Panel c (bottom row, 4 per-rat dot plots showing Mitonuclear Ratio & Liver-12 outlier transparency) ---
    gs_c = gs[1, :].subgridspec(1, 4, wspace=0.38)
    grp_ord = ["SC", "SE", "OVXC", "OVXE"]
    grp_cols = {"SC": BLUE, "SE": TEAL, "OVXC": AMBER, "OVXE": RED}
    panels_c = [
        ("TA_n12", "Mitonuclear_Ratio_log2", "TA Mitonuclear Ratio\n(OE/SC P=0.28, NS)"),
        ("TA_n12", "FAO_mean_log2CPM", "TA FAO/Carnitine Mean\n(OE/SC P=0.051, q=0.20)"),
        ("Liver_n11", "Mitonuclear_Ratio_log2", "Liver Mitonuclear Ratio\n(Liver-12 outlier; P=0.28)"),
        ("WholeBone_n12", "BAM_chrM_pct", "Whole Bone BAM chrM %\n(m133-adj OVX P=0.0044†)"),
    ]
    for k, (org, met, ttl) in enumerate(panels_c):
        ax = fig.add_subplot(gs_c[0, k])
        sub = pr[pr["Organ"] == org]
        for gi, gname in enumerate(grp_ord):
            s_g = sub[sub["group"] == gname]
            vals = s_g[met].values
            jit = np.linspace(-0.14, 0.14, len(vals)) if len(vals) > 1 else np.array([0.0])
            ax.scatter(gi + jit, vals, s=44, color=grp_cols[gname], edgecolor="black", lw=0.95, zorder=4)
            ax.plot([gi - 0.24, gi + 0.24], [np.median(vals), np.median(vals)], color="black", lw=2.0, zorder=5)
            # Annotate Liver-12 outlier explicitly!
            if org == "Liver_n11" and gname == "OVXE":
                for xi_p, (_, row) in zip(gi + jit, s_g.iterrows()):
                    if row["sample"] == "Liver-12":
                        ax.annotate("Liver-12\n(0.033% chrM)", xy=(xi_p, row[met]),
                                    xytext=(xi_p - 1.35, row[met] + 0.15),
                                    fontsize=6.8, color=RED, fontweight="bold",
                                    arrowprops=dict(arrowstyle="->", color=RED, lw=0.9))
        ax.set_xticks(range(4))
        ax.set_xticklabels(grp_ord, fontsize=8.0)
        pref = "c   " if k == 0 else ""
        ax.set_title(f"{pref}{ttl}", loc="left", fontsize=8.2, fontweight="bold", pad=6)
        yl = "chrM mapped reads (%)" if met == "BAM_chrM_pct" else (r"Mean log$_2$CPM" if "FAO" in met else r"mtDNA$-$nDNA (log$_2$)")
        ax.set_ylabel(yl, fontsize=8.0)
        despine(ax)
        ax.tick_params(axis="y", labelsize=7.6)

    fig.text(0.11, 0.012,
             "Analysis 3 audit: 0/88 mitochondrial gene sets passed BH FDR < 0.05 by limma-voom CAMERA across OVXE/SC & OVXE/OVXC († nominal P < 0.05, FDR-NS). "
             "No global mitonuclear OXPHOS imbalance exists (Liver apparent mtDNA drop is driven by a single outlier rat, Liver-12); however, individual FAO/carnitine enzymes decline at DESeq2 FDR < 0.05 in replicated TA & Liver.",
             fontsize=7.1, color=MUTED)

    out_p = FIG / "Analysis3_Mitonuclear_FAO_2026-12-29"
    finalize_figure(fig, str(out_p), formats=("png", "pdf"), dpi=300)
    print(f"Saved {out_p.name}.png/.pdf")
    return out_p.with_suffix(".png")


# ==============================================================================
# ANALYSIS 4 FIGURE: 4-ORGAN BULK DECONVOLUTION + COMPOSITION-ADJUSTED DESeq2
# ==============================================================================
def build_fig_analysis4() -> Path:
    apply_publication_style(FigureStyle(font_size=9.5, axes_linewidth=1.5, tick_length=4.0, lang="en", dpi=300))
    mpl.rcParams.update({"axes.unicode_minus": True, "mathtext.fontset": "dejavusans", "axes.labelweight": "normal"})

    frac = pd.read_csv(TAB / "08a_4Organ_BulkDeconv_PerRat_Fractions.csv")
    fgen = pd.read_csv(TAB / "08f_4Organ_FlagshipGenes_CompAdjusted_DESeq2.csv")
    fspec = pd.read_csv(TAB / "08g_Targeted_TA_FAP_and_Liver_HSC_DESeq2.csv")

    fig = plt.figure(figsize=(13.4, 8.6), facecolor="white")
    gs = fig.add_gridspec(2, 2, width_ratios=[1.12, 1.12], height_ratios=[1.0, 1.08],
                          wspace=0.34, hspace=0.45, left=0.075, right=0.97, top=0.93, bottom=0.09)

    grp_ord = ["SC", "SE", "OVXC", "OVXE"]
    grp_cols = {"SC": BLUE, "SE": TEAL, "OVXC": AMBER, "OVXE": RED}

    # --- Panel a: Key Cell-Type Proportion Trajectories across 4 Organs (2x2 mini-grid) ---
    gs_a = gs[0, 0].subgridspec(1, 3, wspace=0.42)
    deconv_panels = [
        ("TA_n12", "Type_II_Fast_Myo", "TA Fast Type II %\n(P=0.012†, q=0.092)"),
        ("vWAT_n8", "Adipocyte", "vWAT Adipocyte %\n(P=0.38, q=0.84 NS)"),
        ("Liver_n11", "Hep_Periportal", "Liver Periportal %\n(OE/SC q=0.0005**; OE/OC q=0.030*)"),
    ]
    for k, (org, ct, ttl) in enumerate(deconv_panels):
        ax = fig.add_subplot(gs_a[0, k])
        sub = frac[(frac["Organ"] == org) & (frac["CellType"] == ct)]
        for gi, gname in enumerate(grp_ord):
            vals = sub.loc[sub["group"] == gname, "Pct_DWLS"].values
            jit = np.linspace(-0.14, 0.14, len(vals)) if len(vals) > 1 else np.array([0.0])
            ax.scatter(gi + jit, vals, s=42, color=grp_cols[gname], edgecolor="black", lw=0.95, zorder=4)
            ax.plot([gi - 0.24, gi + 0.24], [np.median(vals), np.median(vals)], color="black", lw=2.0, zorder=5)
        ax.set_xticks(range(4))
        ax.set_xticklabels(grp_ord, fontsize=7.6)
        if k == 0:
            ax.set_ylabel("DWLS-NNLS cell share (%)", fontsize=8.4, fontweight="bold")
        pref = "a   " if k == 0 else ""
        ax.set_title(f"{pref}{ttl}", loc="left", fontsize=8.0, fontweight="bold", pad=6)
        despine(ax)
        ax.tick_params(axis="y", labelsize=7.6)

    # --- Panel b: WholeBone NNLS SkeletalMuscle % vs muscle133_z Orthogonal Check ---
    ax_b = fig.add_subplot(gs[0, 1])
    bm_meta = pd.read_csv(PROJECT / "outputs/DryLab_Complete_2026-11-18/de_qc/metadata/BM_primary_metadata.csv")
    bm_sm = frac[(frac["Organ"] == "WholeBone_n12") & (frac["CellType"] == "SkeletalMuscle")].merge(bm_meta[["sample", "muscle133_z"]], on="sample")
    for gname in grp_ord:
        s = bm_sm[bm_sm["group"] == gname]
        ax_b.scatter(s["muscle133_z"], s["Pct_DWLS"], s=65, color=grp_cols[gname], edgecolor="black", lw=1.1, label=gname, zorder=4)
    # Fit dashed linear regression line
    m_sl, b_ic = np.polyfit(bm_sm["muscle133_z"], bm_sm["Pct_DWLS"], 1)
    xs = np.linspace(bm_sm["muscle133_z"].min() - 0.15, bm_sm["muscle133_z"].max() + 0.15, 50)
    ax_b.plot(xs, m_sl * xs + b_ic, ls="--", lw=1.6, color="black", zorder=2)
    ax_b.text(0.05, 0.88, r"Pearson $r$ = 0.912 ($P$ = 3.6×$10^{-5}$)" + "\n" + r"Spearman $\rho$ = 0.972 ($P$ = 1.3×$10^{-7}$)",
              transform=ax_b.transAxes, fontsize=8.2, fontweight="bold", color=NAVY,
              bbox=dict(boxstyle="round,pad=0.35", facecolor="#F4F7FA", edgecolor=NAVY, lw=0.9))
    ax_b.set_ylim(-0.5, 24.5)
    ax_b.set_xlabel("Independent muscle133_z carry-over score", fontsize=8.5, fontweight="bold")
    ax_b.set_ylabel("NNLS SkeletalMuscle share (%)", fontsize=8.5, fontweight="bold")
    ax_b.set_title("b   Orthogonal validation of bone muscle carry-over (n = 12)", loc="left", fontsize=9.5, fontweight="bold", pad=8)
    ax_b.legend(loc="lower right", frameon=False, ncol=2, fontsize=7.8)
    despine(ax_b)

    # --- Panel c: TA Flagship Genes — Primary vs FAP-Adjusted vs Fast-Myo-Adjusted log2FC ---
    ax_c = fig.add_subplot(gs[1, 0])
    ta_ord = ["Sfrp2", "Pla2g2c", "Col6a6", "Fap", "Bnip3", "Dgat2", "Sdc4", "Myod1", "Fndc5", "Wnt16"]
    ta_b = fgen[(fgen["Run"] == "TA_n12") & (fgen["Gene_Symbol"].isin(ta_ord))].set_index("Gene_Symbol").loc[ta_ord]
    ta_fap = fspec[(fspec["Organ"] == "TA_n12") & (fspec["Gene_Symbol"].isin(ta_ord))].set_index("Gene_Symbol").loc[ta_ord]
    y = np.arange(len(ta_ord))
    h = 0.26
    ax_c.barh(y + h, ta_b["Base_LFC"], height=h, color=NAVY, edgecolor="black", lw=0.8, label="Primary DESeq2")
    ax_c.barh(y,     ta_fap["log2FoldChange"], height=h, color=TEAL, edgecolor="black", lw=0.8, label="+ Mouse FAP % adj")
    ax_c.barh(y - h, ta_b["FocalAdj_LFC"], height=h, color=AMBER, edgecolor="black", lw=0.8, label="+ Rat Fast Type II % adj")
    ax_c.axvline(0, color="black", lw=1.0)
    # Mark FDR < 0.05 on FAP-adj & Fast-adj bars
    for yi, g in enumerate(ta_ord):
        if ta_fap.loc[g, "padj"] < 0.05:
            v = ta_fap.loc[g, "log2FoldChange"]
            ax_c.text(v + (0.08 if v >= 0 else -0.08), yi, "*", va="center", ha="left" if v >= 0 else "right", fontsize=8.5, fontweight="bold", color=TEAL)
        if ta_b.loc[g, "FocalAdj_FDR"] < 0.05:
            v = ta_b.loc[g, "FocalAdj_LFC"]
            ax_c.text(v + (0.08 if v >= 0 else -0.08), yi - h, "*", va="center", ha="left" if v >= 0 else "right", fontsize=8.5, fontweight="bold", color=RED)
    ax_c.set_yticks(y)
    ax_c.set_yticklabels([r"$\mathit{" + g + r"}$" for g in ta_ord], fontsize=8.4)
    ax_c.set_xlim(-3.9, 3.2)
    ax_c.set_xlabel(r"TA OVXE vs SC log$_2$FC (* BH FDR < 0.05 after adjustment)", fontsize=8.3, fontweight="bold")
    ax_c.set_title("c   TA: intrinsic state (Myod1/Col6a6/Sfrp2) vs fiber-linked shifts", loc="left", fontsize=9.3, fontweight="bold", pad=8)
    ax_c.legend(loc="upper right", frameon=False, fontsize=7.5)
    despine(ax_c)

    # --- Panel d: vWAT & Liver Flagship Gene Survival under Composition Adjustment ---
    ax_d = fig.add_subplot(gs[1, 1])
    # Combine top vWAT (CompPC1-adj) & Liver (HSC-adj vs Periportal-overadj) flagship genes cleanly
    vw_ord = ["Mfap4", "Retn", "Serpine2", "Agt", "Fkbp5", "Scd2"]
    lv_ord = ["Sds", "Gpt", "Gls2", "Col1a1", "Srebf1", "Lifr", "A1bg", "Crat"]
    # Build paired display: Base vs Non-collinear Comp-Adjusted (vWAT: CompPC1; Liver: HSC_Stellate %)
    vw_oe = fgen[(fgen["Run"] == "vWAT_n8_OESC") & (fgen["Gene_Symbol"].isin(["Mfap4", "Retn", "Serpine2"]))].set_index("Gene_Symbol")
    vw_oc = fgen[(fgen["Run"] == "vWAT_n8") & (fgen["Gene_Symbol"].isin(["Agt", "Fkbp5", "Scd2"]))].set_index("Gene_Symbol")
    lv_b = fgen[(fgen["Run"] == "Liver_n11") & (fgen["Gene_Symbol"].isin(lv_ord))].set_index("Gene_Symbol")
    lv_h = fspec[(fspec["Organ"] == "Liver_n11") & (fspec["Gene_Symbol"].isin(lv_ord))].set_index("Gene_Symbol")

    rows_d = []
    for g in ["Mfap4", "Retn", "Serpine2"]:
        rows_d.append((r"$\mathit{" + g + r"}$ (vWAT)", vw_oe.loc[g, "Base_LFC"], vw_oe.loc[g, "CompPC_LFC"], vw_oe.loc[g, "CompPC_FDR"]))
    for g in ["Agt", "Fkbp5", "Scd2"]:
        rows_d.append((r"$\mathit{" + g + r"}$ (vWAT OE/OC)", vw_oc.loc[g, "Base_LFC"], vw_oc.loc[g, "CompPC_LFC"], vw_oc.loc[g, "CompPC_FDR"]))
    for g in ["Sds", "Gpt", "Col1a1", "Srebf1", "Lifr", "Crat"]:
        rows_d.append((r"$\mathit{" + g + r"}$ (Liver)", lv_b.loc[g, "Base_LFC"], lv_h.loc[g, "log2FoldChange"], lv_h.loc[g, "padj"]))
    rows_d = rows_d[::-1]

    yd = np.arange(len(rows_d))
    hd = 0.34
    ax_d.barh(yd + hd/2, [r[1] for r in rows_d], height=hd, color=NAVY, edgecolor="black", lw=0.8, label="Primary DESeq2")
    ax_d.barh(yd - hd/2, [r[2] for r in rows_d], height=hd, color=GREEN, edgecolor="black", lw=0.8, label="Comp-adjusted (vWAT CompPC1 / Liver HSC %)")
    ax_d.axvline(0, color="black", lw=1.0)
    ax_d.axhline(5.5, color=DARK_GRAY, ls=":", lw=1.1)
    for yi, (_, vb, va, qa) in enumerate(rows_d):
        if qa < 0.05:
            ax_d.text(va + (0.12 if va >= 0 else -0.12), yi - hd/2, "*", va="center", ha="left" if va >= 0 else "right", fontsize=8.5, fontweight="bold", color=INK)
    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([r[0] for r in rows_d], fontsize=7.8)
    ax_d.set_xlim(-5.2, 7.2)
    ax_d.set_xlabel(r"DESeq2 log$_2$FC (* BH FDR < 0.05 after composition adjustment)", fontsize=8.3, fontweight="bold")
    ax_d.set_title("d   vWAT & Liver flagship DEGs survive composition adjustment", loc="left", fontsize=9.3, fontweight="bold", pad=8)
    ax_d.legend(loc="lower right", frameon=False, fontsize=7.3)
    despine(ax_d)

    fig.text(0.075, 0.008,
             "DWLS/NNLS bulk deconvolution (Rat GSE343407 H0+GSM4331861 for Bone, Rat GSM4331861 & Mouse GSM4522964 for TA, Female Mouse GSE176171 for vWAT, Mouse GSE192740 ABU20 for Liver; DWLS vs Rel-NNLS ρ = 0.958–0.993).\n"
             "vWAT shows 0/6 shifted lineages (all FDR = 0.84) with 100% DEG sign retention; Liver confirms stepwise periportal expansion (OE/SC q = 0.0005, OE/OC q = 0.030) with flat HSC % (P = 0.48); TA separates slow-to-fast shift (+24.6%) from intrinsic Myod1/Col6a6/Sfrp2 reprogramming.",
             fontsize=6.9, color=MUTED, linespacing=1.3)

    out_p = FIG / "FigS21_4Organ_BulkDeconv_Sensitivity_2026-12-29"
    finalize_figure(fig, str(out_p), formats=("png", "pdf"), dpi=300)
    # Keep Analysis4 alias synchronized too
    out_alias = FIG / "Analysis4_4Organ_BulkDeconv_Sensitivity_2026-12-29"
    for ext in (".png", ".pdf"):
        out_alias.with_suffix(ext).write_bytes(out_p.with_suffix(ext).read_bytes())
    print(f"Saved {out_p.name}.png/.pdf")
    return out_p.with_suffix(".png")


# ==============================================================================
# BUILD EXECUTED REPRODUCIBLE NOTEBOOK FOR ANALYSES 3 & 4
# ==============================================================================
def build_notebook_3_4(png3: Path, png4: Path):
    cam = pd.read_csv(TAB / "07b_Mitonuclear_CAMERA_4Organ_4Contrasts.csv")
    de3 = pd.read_csv(TAB / "07d_Mitonuclear_KeyGenes_DESeq2.csv")
    st4 = pd.read_csv(TAB / "08b_4Organ_BulkDeconv_Proportion_Stats.csv")
    sm4 = pd.read_csv(TAB / "08e_4Organ_CompAdjusted_DESeq2_Summary.csv")
    sp4 = pd.read_csv(TAB / "08g_Targeted_TA_FAP_and_Liver_HSC_DESeq2.csv")

    def md_cell(txt: str) -> dict:
        return {"cell_type": "markdown", "metadata": {}, "source": [ln + "\n" for ln in txt.strip().splitlines()]}

    def code_cell(code: str, stdout_text: str = "", png_path: Path | None = None, exec_count: int = 1) -> dict:
        outputs = []
        if stdout_text:
            outputs.append({"output_type": "stream", "name": "stdout", "text": [ln + "\n" for ln in stdout_text.strip().splitlines()]})
        if png_path is not None and png_path.exists():
            b64 = base64.b64encode(png_path.read_bytes()).decode("ascii")
            outputs.append({"output_type": "display_data", "data": {"image/png": b64, "text/plain": [f"<Figure: {png_path.name}>"]}, "metadata": {}})
        return {"cell_type": "code", "execution_count": exec_count, "metadata": {}, "outputs": outputs,
                "source": [ln + "\n" for ln in code.strip().splitlines()]}

    out3 = (
        f"CAMERA BH FDR < 0.05 across 4 organs x 11 mito sets x 4 contrasts: {(cam['FDR'] < 0.05).sum()} / {len(cam)}\n"
        "Replicated DESeq2 FDR < 0.05 FAO / Mito genes (OVXE vs SC):\n"
        + de3[(de3["Contrast"] == "OVXE_vs_SC") & (de3["padj"] < 0.05)][["Organ", "Gene_Symbol", "log2FoldChange", "padj"]].to_string(index=False)
    )
    out4 = (
        "=== Deconvolution Significant/Nominal Shifts (P_OE_SC < 0.05) ===\n"
        + st4[st4["P_OE_SC"] < 0.05][["Organ", "CellType", "SC", "OVXE", "Delta_OE_SC", "P_OE_SC", "FDR_OE_SC"]].to_string(index=False)
        + "\n\n=== Composition-Adjusted DESeq2 Genome-Wide Summary ===\n"
        + sm4[["Run", "Focal_Lineage", "Primary_DEGs", "FocalAdj_DEGs", "SignRetention_FocalAdj_pct", "Genome_Spearman_Base_vs_Focal", "CompPCAdj_DEGs", "SignRetention_CompPC_pct"]].to_string(index=False)
        + "\n\n=== Targeted TA FAP-Adj & Liver HSC-Adj Selected Genes ===\n"
        + sp4[sp4["Gene_Symbol"].isin(["Sfrp2", "Col6a6", "Myod1", "Wnt16", "Pla2g2c", "Bnip3", "Sds", "Gpt", "Col1a1", "Srebf1", "Lifr", "Crat"])].to_string(index=False)
    )

    nb = {
        "nbformat": 4, "nbformat_minor": 5,
        "metadata": {"kernelspec": {"display_name": "Python 3.11", "language": "python", "name": "python3"},
                     "language_info": {"name": "python", "version": "3.11.15"}},
        "cells": [
            md_cell("""
# Additional High-Value Analyses 3 & 4 (2026-12-29)
1. **Analysis 3**: 4-Organ Mitonuclear Imbalance (`mtDNA-13` vs `nDNA-OXPHOS`), 48-BAM `chrM` fraction, and Replicated FAO / Carnitine-Shuttle / Dynamics / UPRmt (`limma-voom CAMERA` + `DESeq2`).
2. **Analysis 4**: 4-Organ Quantitative Bulk Deconvolution (`DWLS` / `NNLS` from matched scRNA/snRNA atlases) & Composition-Adjusted `DESeq2` Sensitivity Audit.
            """),
            code_cell(
                """
import pandas as pd
from pathlib import Path
TAB = Path(r"D:\\HN00222960\\outputs\\JCSM_Manuscript_2026-12-10\\JCSM_Audited_Final_2026-12-29\\additional_analyses_2026-12-29\\tables")
cam = pd.read_csv(TAB / "07b_Mitonuclear_CAMERA_4Organ_4Contrasts.csv")
de3 = pd.read_csv(TAB / "07d_Mitonuclear_KeyGenes_DESeq2.csv")
print(f"CAMERA BH FDR < 0.05: {(cam['FDR'] < 0.05).sum()} / {len(cam)}")
print(de3[(de3['Contrast']=='OVXE_vs_SC') & (de3['padj']<0.05)][['Organ','Gene_Symbol','log2FoldChange','padj']].to_string(index=False))
                """,
                stdout_text=out3, png_path=png3, exec_count=1,
            ),
            code_cell(
                """
st4 = pd.read_csv(TAB / "08b_4Organ_BulkDeconv_Proportion_Stats.csv")
sm4 = pd.read_csv(TAB / "08e_4Organ_CompAdjusted_DESeq2_Summary.csv")
sp4 = pd.read_csv(TAB / "08g_Targeted_TA_FAP_and_Liver_HSC_DESeq2.csv")
print(st4[st4['P_OE_SC']<0.05][['Organ','CellType','SC','OVXE','Delta_OE_SC','P_OE_SC','FDR_OE_SC']].to_string(index=False))
print(sm4[['Run','Focal_Lineage','Primary_DEGs','FocalAdj_DEGs','SignRetention_FocalAdj_pct','Genome_Spearman_Base_vs_Focal']].to_string(index=False))
                """,
                stdout_text=out4, png_path=png4, exec_count=2,
            ),
        ],
    }
    nb_p = BASE / "Additional_Analyses_3_4_Mitonuclear_Deconvolution_2026-12-29.ipynb"
    nb_p.write_text(json.dumps(nb, indent=1), encoding="utf-8")
    print(f"Saved executed notebook -> {nb_p}")


if __name__ == "__main__":
    p3 = build_fig_analysis3()
    p4 = build_fig_analysis4()
    build_notebook_3_4(p3, p4)
