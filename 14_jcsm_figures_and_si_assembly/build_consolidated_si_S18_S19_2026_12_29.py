"""
build_consolidated_si_S18_S19_2026_12_29.py
Builds the two clean, non-redundant consolidated SI reference figures that back up our
promoted Main Figure panels (reducing total SI from S1-S22 down to S1-S19!):
  - FigS18_Full_Regulatory_Deconv_2026-12-29 (.png/.pdf):
      a: Full 4-organ PROGENy pathway activity heatmap (14 pathways x 4 organs x 2 contrasts)
      b: Full 4-organ CollecTRI mechanistic TF heatmap (16 anchor TFs x 4 organs x 2 contrasts)
      c: Liver HSC-%-adjusted DESeq2 survival (1,298 DEGs incl. Col1a1, nitrogen, Srebf1, Lifr, Crat)
         & TA/vWAT snRNA cell-fraction summaries
  - FigS19_Lobular_CrossDuration_Matrix_2026-12-29 (.png/.pdf):
      a: Complete 9-cohort x 31-gene cross-duration hepatic log2FC heatmap (10d+B -> 34-40 wk)
      b: External cohort transcriptome-wide & 1,568-OVXE-DEG directional concordance summary
"""
from __future__ import annotations

import sys
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import FixedLocator
import numpy as np
import pandas as pd

sys.path.insert(0, r"D:\HN00222960\.agents\skills\scientific-figure-making\scripts")
from figures4papers_style import FigureStyle, PALETTE, apply_publication_style, despine, add_panel_label, finalize_figure

BASE = Path(r"D:\HN00222960\outputs\JCSM_Manuscript_2026-12-10\JCSM_Audited_Final_2026-12-29\additional_analyses_2026-12-29")
TAB = BASE / "tables"
FIG = BASE / "figures"

NAVY = PALETTE["blue_main"]
BLUE = PALETTE["blue_secondary"]
RED = PALETTE["red_strong"]
TEAL = PALETTE["teal"]
AMBER = PALETTE["amber"]
GRAY = PALETTE["neutral"]
INK = "#151B20"
MUTED = "#4A5B65"


def build_fig_s18():
    apply_publication_style(FigureStyle(font_size=9.5, axes_linewidth=1.6, tick_length=4.0, lang="en", dpi=300))
    mpl.rcParams.update({"axes.unicode_minus": True, "mathtext.fontset": "dejavusans", "axes.labelweight": "normal"})

    p5 = pd.read_csv(TAB / "02_PROGENy_top500_4Organ_4Contrasts_MLM.csv")
    tf = pd.read_csv(TAB / "01_CollecTRI_4Organ_4Contrasts_ULM.csv")
    fgen = pd.read_csv(TAB / "08f_4Organ_FlagshipGenes_CompAdjusted_DESeq2.csv")
    fspec = pd.read_csv(TAB / "08g_Targeted_TA_FAP_and_Liver_HSC_DESeq2.csv")
    frac = pd.read_csv(TAB / "08a_4Organ_BulkDeconv_PerRat_Fractions.csv")

    org_order = ["WholeBone_n12", "TA_n12", "vWAT_n8", "Liver_n11"]
    org_short = {"WholeBone_n12": "Bone", "TA_n12": "TA", "vWAT_n8": "vWAT", "Liver_n11": "Liver"}
    cols_8 = [(o, c) for c in ["OVXE_vs_SC", "OVXE_vs_OVXC"] for o in org_order]
    col_lbls = [f"{org_short[o]}\n({'OE/SC' if c=='OVXE_vs_SC' else 'OE/OC'})" for o, c in cols_8]

    fig = plt.figure(figsize=(13.6, 8.8), facecolor="white")
    gs = fig.add_gridspec(2, 2, width_ratios=[1.08, 1.16], height_ratios=[1.16, 0.92],
                          wspace=0.30, hspace=0.42, left=0.09, right=0.955, top=0.93, bottom=0.09)

    # Panel a: PROGENy 14 Pathways x 8 columns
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
    im_a = ax_a.imshow(np.clip(mat_a, -7, 7), cmap="RdBu_r", norm=TwoSlopeNorm(vcenter=0, vmin=-7, vmax=7), aspect="auto")
    for i in range(len(pw_order)):
        for j in range(len(cols_8)):
            v, q = mat_a[i, j], q_a[i, j]
            st = "**" if q < 0.01 else ("*" if q < 0.05 else "")
            ax_a.text(j, i, f"{v:+.1f}{st}", ha="center", va="center", fontsize=6.9,
                      fontweight="bold" if st else "normal", color="white" if abs(v) >= 4.0 else INK)
    ax_a.axvline(3.5, color="black", lw=1.8)
    ax_a.set_xticks(range(len(cols_8))); ax_a.set_xticklabels(col_lbls, fontsize=7.4)
    ax_a.set_yticks(range(len(pw_order))); ax_a.set_yticklabels(pw_order, fontsize=8.2)
    ax_a.set_title("a   4-organ PROGENy pathway activity (top-500 MLM t)", loc="left", fontsize=10.0, fontweight="bold", pad=8)
    for sp in ax_a.spines.values(): sp.set_visible(True); sp.set_linewidth(1.2)
    cb_a = fig.colorbar(im_a, ax=ax_a, fraction=0.036, pad=0.025)
    cb_a.set_label("MLM t (±7)", fontsize=7.8); cb_a.ax.tick_params(labelsize=7.2)

    # Panel b: CollecTRI 16 anchor TFs x 8 columns
    ax_b = fig.add_subplot(gs[0, 1])
    tf_order = ["Runx2", "Twist1", "Stat5a", "Stat5b", "Cebpa", "Cebpb",
                "Mef2a", "Foxo3", "Myc", "Nfe2l2", "Srebf1", "Srebf2", "Nfkb1", "Rela", "Hif1a", "Nr1i2"]
    mat_b = np.full((len(tf_order), len(cols_8)), np.nan)
    q_b = np.ones_like(mat_b)
    for i, tname in enumerate(tf_order):
        for j, (o, c) in enumerate(cols_8):
            sub = tf[(tf["Organ"] == o) & (tf["Contrast"] == c) & (tf["TF"] == tname)]
            if len(sub):
                mat_b[i, j] = sub.iloc[0]["ULM_t"]; q_b[i, j] = sub.iloc[0]["FDR"]
    im_b = ax_b.imshow(np.clip(mat_b, -5.5, 5.5), cmap="RdBu_r", norm=TwoSlopeNorm(vcenter=0, vmin=-5.5, vmax=5.5), aspect="auto")
    for i in range(len(tf_order)):
        for j in range(len(cols_8)):
            v, q = mat_b[i, j], q_b[i, j]
            if np.isnan(v):
                ax_b.text(j, i, "NA", ha="center", va="center", fontsize=6.6, color=MUTED)
            else:
                st = "**" if q < 0.01 else ("*" if q < 0.05 else "")
                ax_b.text(j, i, f"{v:+.1f}{st}", ha="center", va="center", fontsize=6.8,
                          fontweight="bold" if st else "normal", color="white" if abs(v) >= 3.4 else INK)
    ax_b.axvline(3.5, color="black", lw=1.8)
    ax_b.set_xticks(range(len(cols_8))); ax_b.set_xticklabels(col_lbls, fontsize=7.4)
    ax_b.set_yticks(range(len(tf_order)))
    ax_b.set_yticklabels([f"{t} (PXR)" if t == "Nr1i2" else f"{t} (NRF2)" if t == "Nfe2l2" else t for t in tf_order], fontsize=7.9)
    ax_b.set_title("b   4-organ CollecTRI mechanistic TF regulons (ULM t; 502–524 TFs)", loc="left", fontsize=10.0, fontweight="bold", pad=8)
    for sp in ax_b.spines.values(): sp.set_visible(True); sp.set_linewidth(1.2)
    cb_b = fig.colorbar(im_b, ax=ax_b, fraction=0.034, pad=0.025)
    cb_b.set_label("ULM t (±5.5)", fontsize=7.8); cb_b.ax.tick_params(labelsize=7.2)

    # Panel c: Liver HSC-%-Adjusted DESeq2 Retention (1,298 DEGs)
    ax_c = fig.add_subplot(gs[1, 0])
    lv_ord = ["Sds", "Gpt", "Gls2", "Col1a1", "Srebf1", "Fasn", "Lifr", "Ghr", "Nucb2", "A1bg", "Crat"][::-1]
    lv_b = fgen[(fgen["Run"] == "Liver_n11") & (fgen["Gene_Symbol"].isin(lv_ord))].set_index("Gene_Symbol").loc[lv_ord]
    lv_h = fspec[(fspec["Organ"] == "Liver_n11") & (fspec["Gene_Symbol"].isin(lv_ord))].set_index("Gene_Symbol").loc[lv_ord]
    yc = np.arange(len(lv_ord))
    hc = 0.35
    ax_c.barh(yc + hc/2, lv_b["Base_LFC"], height=hc, color=NAVY, edgecolor="black", lw=0.75, label="Primary DESeq2 (n = 11)")
    ax_c.barh(yc - hc/2, lv_h["log2FoldChange"], height=hc, color=TEAL, edgecolor="black", lw=0.75, label="+ HSC % adjusted")
    ax_c.axvline(0, color="black", lw=0.95)
    for yi, g in enumerate(lv_ord):
        if lv_h.loc[g, "padj"] < 0.05:
            v = lv_h.loc[g, "log2FoldChange"]
            ax_c.text(v + (0.14 if v >= 0 else -0.14), yi - hc/2, "*", va="center", ha="left" if v >= 0 else "right", fontsize=8.5, fontweight="bold", color=TEAL)
    ax_c.set_yticks(yc); ax_c.set_yticklabels([r"$\mathit{" + g + r"}$" for g in lv_ord], fontsize=8.2)
    ax_c.set_xlim(-5.2, 7.2)
    ax_c.set_xlabel(r"Liver OVXE/SC log$_2$FC (*all 11 HSC-adj FDR ≤ 0.010)", fontsize=8.3, fontweight="bold")
    ax_c.set_title("c   Liver flagship DEGs survive HSC-% adjustment (1,298 DEGs)", loc="left", fontsize=9.8, fontweight="bold", pad=8)
    ax_c.legend(loc="lower right", frameon=False, fontsize=7.6)
    despine(ax_c)

    # Panel d: TA Fast Type II %, vWAT Adipocyte %, and Bone Periosteal % per-rat trajectories
    gs_d = gs[1, 1].subgridspec(1, 3, wspace=0.40)
    grp_ord = ["SC", "SE", "OVXC", "OVXE"]
    grp_cols = {"SC": BLUE, "SE": TEAL, "OVXC": AMBER, "OVXE": RED}
    deconv_d = [
        ("TA_n12", "Type_II_Fast_Myo", "TA Fast Type II %\n(P=0.012†, q=0.092)"),
        ("vWAT_n8", "Adipocyte", "vWAT Adipocyte %\n(0/6 shifted, q=0.84)"),
        ("WholeBone_n12", "Periosteal_FibroOB", "Bone Periosteal %\n(3.2→7.5%, P=0.25)"),
    ]
    for k, (org, ct, ttl) in enumerate(deconv_d):
        ax = fig.add_subplot(gs_d[0, k])
        sub = frac[(frac["Organ"] == org) & (frac["CellType"] == ct)]
        for gi, gname in enumerate(grp_ord):
            vals = sub.loc[sub["group"] == gname, "Pct_DWLS"].values
            jit = np.linspace(-0.14, 0.14, len(vals)) if len(vals) > 1 else np.array([0.0])
            ax.scatter(gi + jit, vals, s=36, color=grp_cols[gname], edgecolor="black", lw=0.85, zorder=4)
            ax.plot([gi - 0.24, gi + 0.24], [np.median(vals), np.median(vals)], color="black", lw=1.8, zorder=5)
        ax.set_xticks(range(4)); ax.set_xticklabels(grp_ord, fontsize=7.4)
        if k == 0: ax.set_ylabel("DWLS-NNLS share (%)", fontsize=8.1, fontweight="bold")
        pref = "d   " if k == 0 else ""
        ax.set_title(f"{pref}{ttl}", loc="left", fontsize=7.8, fontweight="bold", pad=6)
        despine(ax); ax.tick_params(axis="y", labelsize=7.4)

    out_p = FIG / "FigS18_Full_Regulatory_Deconv_2026-12-29"
    finalize_figure(fig, out_p, formats=("png", "pdf"), dpi=300)
    print("Saved:", out_p)


def build_fig_s19():
    apply_publication_style(FigureStyle(font_size=9.5, axes_linewidth=1.6, tick_length=4.0, lang="en", dpi=300))
    mpl.rcParams.update({"axes.unicode_minus": True, "mathtext.fontset": "dejavusans", "axes.labelweight": "normal"})

    conc_df = pd.read_csv(TAB / "09a_Liver_CrossDuration_Concordance.csv")
    gene_df = pd.read_csv(TAB / "09c_Liver_CrossDuration_KeyGenes.csv").set_index("Gene")

    fig = plt.figure(figsize=(14.8, 9.4), facecolor="white")
    gs = fig.add_gridspec(2, 2, width_ratios=[1.35, 1.0], height_ratios=[0.78, 1.38],
                          wspace=0.25, hspace=0.40, left=0.14, right=0.955, top=0.93, bottom=0.10)

    # Panel a-c (top-left): Legacy Fig 7d/e/f Visium 9-layer & cross-contrast zonation check embedded cleanly
    # Re-label embedded subpanel markers d, e, f -> a, b, c so panel lettering is strictly sequential (a-e)!
    ax_a = fig.add_subplot(gs[0, 0])
    img_leg = plt.imread(str(FIG / "Fig7_legacy_d_e_f_600dpi.png")).copy()
    ih, iw = img_leg.shape[:2]
    # Mask original small 'd', 'e', 'f' letter glyphs at top-left of each of the 3 subpanels
    # Exact ink x-spans in 4111-px wide Fig7 bottom strip: d=16..61, e=1404..1447, f=2803..2834
    ax_a.imshow(img_leg)
    for x0_m, x1_m, xc, new_let in [(0, 95, 42, "a"), (1370, 1490, 1425, "b"), (2770, 2890, 2820, "c")]:
        ax_a.add_patch(patches.Rectangle((x0_m, 0), x1_m - x0_m, 155, facecolor="white", edgecolor="none", zorder=4))
        ax_a.text(xc, 88, new_let, fontsize=10.5, fontweight="bold", color=INK, ha="center", va="center", zorder=5)
    ax_a.axis("off")
    ax_a.set_title("a–c   Mouse Visium 9-layer polarity, 11-rat Zone Z-scores & cross-contrast check", loc="left", fontsize=9.6, fontweight="bold", pad=6)

    # Panel d (top-right): External cohort directional concordance with our 1,568 OVXE/SC Liver DEGs
    ax_b = fig.add_subplot(gs[0, 1])
    ext_c = conc_df[~conc_df["Cohort"].isin(["6wk_Our_OVXE", "6wk_Our_SE"])].copy()
    short_lbls = {
        "10d_NIAAA_M": "10d+B (M, GSE346368)",
        "10d_NIAAA_F": "10d+B (F*, GSE280478)",
        "3wk_LDC_F":   "3 wk (F, GSE221713)",
        "5wk_LDC_Rat": "5 wk (M rat, GSE33785)",
        "8wk_LDC_F":   "8 wk (F, GSE239714)",
        "16wk_WDA_M":  "16 wk WDA (GSE269058)",
        "34wk_EtOH_F": "34–40 wk (F, Willis2026)",
    }
    ext_c["s_lbl"] = ext_c["Cohort"].map(short_lbls)
    ext_c = ext_c.iloc[::-1]
    yb = np.arange(len(ext_c))
    vals_b = ext_c["rho_our_DEGs"].values
    cols_b = [TEAL if v >= 0.08 else (RED if v < -0.05 else GRAY) for v in vals_b]
    ax_b.barh(yb, vals_b, height=0.64, color=cols_b, edgecolor="black", lw=1.0)
    ax_b.axvline(0, color="black", lw=1.0)
    for yi, (_, r) in enumerate(ext_c.iterrows()):
        v = r["rho_our_DEGs"]
        ag = r["sign_agree_our_DEGs"] * 100
        if v >= 0:
            ax_b.text(v + 0.008, yi, f"{v:+.2f} ({ag:.0f}%)", va="center", ha="left", fontsize=7.6, fontweight="bold" if v > 0.09 else "normal", color=INK)
        else:
            ax_b.text(v - 0.008, yi, f"{v:+.2f} ({ag:.0f}%)", va="center", ha="right", fontsize=7.6, color=INK)
    ax_b.set_yticks(yb); ax_b.set_yticklabels(ext_c["s_lbl"], fontsize=8.0)
    ax_b.set_xlim(-0.22, 0.39)
    ax_b.set_xlabel(r"Spearman $\rho$ across 1,568 OVXE/SC DEGs (% sign agree)", fontsize=8.2, fontweight="bold")
    ax_b.set_title("d   Global OVXE-DEG concordance across cohorts", loc="left", fontsize=9.8, fontweight="bold", pad=8)
    despine(ax_b)

    # Panel e (bottom full width): Complete 9-Cohort x 31-Gene Hepatic log2FC Matrix
    ax_c = fig.add_subplot(gs[1, :])
    hm_cols = ["10d_NIAAA_M", "10d_NIAAA_F", "3wk_LDC_F", "5wk_LDC_Rat", "6wk_Our_SE", "6wk_Our_OVXE", "8wk_LDC_F", "16wk_WDA_M", "34wk_EtOH_F"]
    hm_lbls = [
        "10d+B (M) — GSE346368", "10d+B (F*) — GSE280478", "3 wk (F) — GSE221713",
        "5 wk (M rat) — GSE33785", "6 wk SE — (F rat, Ours)", "6 wk OVXE — (F rat, Ours)",
        "8 wk (F) — GSE239714", "16 wk WDA — GSE269058", "34–40 wk (F) — Willis 2026"
    ]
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
            mat[r_i, c_i] = gene_df.loc[g, cid + "_LFC"]
            qmat[r_i, c_i] = gene_df.loc[g, cid + "_q"]
    cmap = plt.cm.RdBu_r.copy(); cmap.set_bad(color="#E5E7EB")
    im = ax_c.imshow(np.clip(mat, -3, 3), cmap=cmap, norm=TwoSlopeNorm(vcenter=0, vmin=-3, vmax=3), aspect="auto")
    for r_i in range(len(hm_cols)):
        for c_i in range(len(hm_genes)):
            v, q = mat[r_i, c_i], qmat[r_i, c_i]
            if np.isnan(v):
                ax_c.add_patch(patches.Rectangle((c_i - 0.5, r_i - 0.5), 1, 1, facecolor="#E5E7EB", edgecolor="#D1D5DB", hatch="///", lw=0.4, zorder=2))
                ax_c.text(c_i, r_i, "ND", ha="center", va="center", fontsize=6.4, color="#6B7280", zorder=3)
            else:
                star = "*" if (pd.notna(q) and q < 0.05) else ""
                lbl_s = f"{v:+.1f}{star}" if abs(v) < 5.0 else f"{v:+.0f}{star}"
                ax_c.text(c_i, r_i, lbl_s, ha="center", va="center", fontsize=6.7,
                          fontweight="bold" if star else "normal", color="white" if abs(v) >= 1.9 else INK, zorder=3)
    x_cur = -0.5
    for idx_g, (gt, gl) in enumerate(hm_groups):
        if idx_g > 0: ax_c.axvline(x_cur, color="black", lw=1.9, zorder=5)
        ax_c.text(x_cur + len(gl)/2.0, -0.78, gt, ha="center", va="bottom", fontsize=8.8, fontweight="bold",
                  color="#0F4D92" if idx_g != 5 else "#6B21A8")
        x_cur += len(gl)
    ovxe_r = hm_cols.index("6wk_Our_OVXE")
    ax_c.add_patch(patches.Rectangle((-0.5, ovxe_r - 0.5), len(hm_genes), 1.0, facecolor="none", edgecolor="#111827", lw=2.3, zorder=6))
    ax_c.set_xticks(np.arange(len(hm_genes)))
    ax_c.set_xticklabels([f"${g[0] + g[1:].lower()}$" for g in hm_genes], rotation=48, ha="right", fontsize=8.5)
    ax_c.set_yticks(np.arange(len(hm_cols))); ax_c.set_yticklabels(hm_lbls, fontsize=8.4)
    ax_c.get_yticklabels()[hm_cols.index("6wk_Our_SE")].set_fontweight("bold")
    ax_c.get_yticklabels()[ovxe_r].set_fontweight("bold"); ax_c.get_yticklabels()[ovxe_r].set_color(RED)
    for sp in ax_c.spines.values(): sp.set_visible(True); sp.set_linewidth(1.6)
    cax = fig.add_axes([0.964, 0.12, 0.011, 0.36])
    cb = fig.colorbar(im, cax=cax); cb.set_label(r"log$_2$FC (±3)", fontsize=8.8, fontweight="bold")
    ax_c.set_title("e   Gene-level hepatic log$_2$FC progression across 9 cohorts (*within-cohort BH FDR < 0.05; ND = unprobed/not detected)",
                   loc="left", fontsize=10.2, fontweight="bold", pad=28)

    out_p = FIG / "FigS19_Lobular_CrossDuration_Matrix_2026-12-29"
    finalize_figure(fig, out_p, formats=("png", "pdf"), dpi=300)
    print("Saved:", out_p)


if __name__ == "__main__":
    build_fig_s18()
    build_fig_s19()
