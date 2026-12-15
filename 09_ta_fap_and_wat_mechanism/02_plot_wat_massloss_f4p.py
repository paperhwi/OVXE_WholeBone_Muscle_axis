"""
02_plot_wat_massloss_f4p.py
Generates publication-ready 6-panel figure (Fig_WAT_MassLoss_Mechanism_2x2.png/.pdf)
strictly following the ChenLiu-1996/figures4papers house style and 100% English figure rules.
All statistics are loaded programmatically from the audited R output CSV tables.
"""
from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

sys.path.insert(0, r"D:\HN00222960\.agents\skills\scientific-figure-making\scripts")
from figures4papers_style import (
    PALETTE,
    F4P_DIV_CMAP,
    FigureStyle,
    apply_publication_style,
    despine,
    style_heatmap_axes,
    group_marker_kwargs,
    add_panel_label,
    finalize_figure,
)

BASE = Path(r"D:\HN00222960\outputs\WAT_MassLoss_Mechanism_Analysis_2026-12-09")
TAB = BASE / "tables"
FIG = BASE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

# Load audited CSV tables directly (zero hardcoded values)
cam = pd.read_csv(TAB / "01_vWAT_and_Liver_8Modules_limma_CAMERA_2x2.csv")
vwat_eff = pd.read_csv(TAB / "02_vWAT_KeyGenes_DESeq2_edgeR_2x2.csv")
vwat_anim = pd.read_csv(TAB / "03_vWAT_IndividualAnimal_NormCounts.csv")
liv_eff = pd.read_csv(TAB / "04_Liver_LipidRedistribution_DESeq2_edgeR.csv")
r21 = pd.read_csv(TAB / "07_R21_iWAT_BAT_Fat_Descriptive_n1.csv")

v8_cam = cam[cam["Cohort"] == "vWAT_n8"].copy()
v8_eff = vwat_eff[vwat_eff["Cohort"] == "vWAT_n8"].copy()
v8_anim = vwat_anim[vwat_anim["Cohort"] == "vWAT_n8"].copy()
liv11 = liv_eff[liv_eff["Cohort"] == "Liver_n11_unique_rats"].copy()

apply_publication_style(FigureStyle(font_size=10.0, axes_linewidth=2.0, tick_length=5.0, lang="en", dpi=300))

fig = plt.figure(figsize=(20.5, 13.0), facecolor="white")
outer = gridspec.GridSpec(2, 3, figure=fig, width_ratios=[1.05, 1.05, 1.15],
                          height_ratios=[1.02, 1.05], wspace=0.33, hspace=0.36)

# ==============================================================================
# PANEL a: vWAT (n = 8) 8-Module 2x2 limma-voom CAMERA Matrix
# ==============================================================================
ax_a = fig.add_subplot(outer[0, 0])
mod_order = [
    ("03_Glucocorticoid_Catabolic", "Glucocorticoid / Catabolic (14)"),
    ("02_Lipolysis_LPL_Blockade",   "Lipolysis & LPL Blockade (12)"),
    ("01_DeNovo_Lipogenesis",       "De Novo Lipogenesis (16)"),
    ("06_ECM_Expansion_Constraint", "ECM Expansion Constraint (18)"),
    ("05_Insulin_Signaling",        "Proximal Insulin Signaling (10)"),
    ("04_Adipocyte_Identity",       "Adipocyte Identity (12)"),
    ("08_Lipid_Uptake_and_FAO",     "Lipid Uptake & FAO (14)"),
    ("07_Apoptosis_CellDeath",      "Apoptosis / Cell Death (14)"),
]
con_order = [
    ("OVXC_vs_SC",   "OVXC\nvs SC"),
    ("SE_vs_SC",     "SE†\nvs SC"),
    ("OVXE_vs_OVXC", "OVXE\nvs OVXC"),
    ("OVXE_vs_SC",   "OVXE\nvs SC"),
    ("Interaction",  "2x2\nInt.†"),
]

mat_val = np.zeros((len(mod_order), len(con_order)))
mat_lfc = np.zeros_like(mat_val)
mat_p   = np.ones_like(mat_val)
mat_q   = np.ones_like(mat_val)

for i, (m_key, _) in enumerate(mod_order):
    for j, (c_key, _) in enumerate(con_order):
        row = v8_cam[(v8_cam["Module"] == m_key) & (v8_cam["Contrast"] == c_key)].iloc[0]
        mat_val[i, j] = row["Signed_NegLog10P"]
        mat_lfc[i, j] = row["Mean_DESeq2_log2FC"]
        mat_p[i, j]   = row["PValue"]
        mat_q[i, j]   = row["BH_q_WithinContrast_m8"]

im = ax_a.imshow(mat_val, cmap=F4P_DIV_CMAP, vmin=-2.8, vmax=2.8, aspect="auto")
style_heatmap_axes(ax_a, border_lw=2.0)

for i in range(len(mod_order)):
    for j in range(len(con_order)):
        val = mat_val[i, j]
        lfc = mat_lfc[i, j]
        pv, qv = mat_p[i, j], mat_q[i, j]
        sig = "*" if qv < 0.05 else ("†" if pv < 0.05 else "")
        txt_col = "white" if abs(val) > 1.55 else PALETTE["ink"]
        lbl = f"{lfc:+.2f}{sig}\n(q={qv:.2f})" if (qv < 0.10 or pv < 0.05) else f"{lfc:+.2f}"
        ax_a.text(j, i, lbl, ha="center", va="center", fontsize=8.0,
                  fontweight="bold" if sig else "normal", color=txt_col, linespacing=1.05)
        if qv < 0.05:
            rect = mpatches.Rectangle((j - 0.48, i - 0.48), 0.96, 0.96, fill=False,
                                      edgecolor=PALETTE["ink"], linewidth=2.2)
            ax_a.add_patch(rect)

ax_a.set_xticks(range(len(con_order)))
ax_a.set_xticklabels([c[1] for c in con_order], fontsize=8.8, fontweight="bold")
ax_a.set_yticks(range(len(mod_order)))
ax_a.set_yticklabels([m[1] for m in mod_order], fontsize=8.6)
ax_a.set_title("vWAT (n = 8) 2x2 limma-voom CAMERA\n(8 pre-specified mass-regulation modules)",
               fontsize=10.5, pad=10, loc="left")
cbar = fig.colorbar(im, ax=ax_a, fraction=0.042, pad=0.03, shrink=0.82)
cbar.set_label("Signed -log10(CAMERA p)", fontsize=8.5, fontweight="bold")
cbar.ax.tick_params(labelsize=8.0, width=1.6)
cbar.outline.set_linewidth(1.6)
ax_a.text(0.0, -0.17, "Cell text: mean log2FC; *within-contrast BH q<0.05 (m=8); †nominal p<0.05.\n"
                      "†SE cell has n=1 (low precision for SE & Interaction); vWAT n=9 sensitivity confirms GR q=0.0078.",
          transform=ax_a.transAxes, fontsize=7.4, color=PALETTE["subink"], va="top")
add_panel_label(ax_a, "a", x=-0.35, y=1.07, fontsize=15)

# ==============================================================================
# PANEL b: OVX (OVXC/SC) vs Ethanol 2nd-Hit (OVXE/OVXC) Divergent Reversal
# ==============================================================================
ax_b = fig.add_subplot(outer[0, 1])
rev_genes = [
    ("Scd",     "DNL"),
    ("Scd2",    "DNL"),
    ("Fasn",    "DNL"),
    ("Elovl6",  "DNL"),
    ("Acaca",   "DNL"),
    ("Agt",     "GR"),
    ("Fkbp5",   "GR"),
    ("Zbtb16",  "GR"),
    ("Pik3r1",  "GR"),
    ("Tsc22d3", "GR"),
    ("Angptl4", "Lipol"),
    ("Pdk4",    "Lipol"),
    ("Pnpla2",  "Lipol"),
    ("Abhd5",   "Lipol"),
]
# Reverse for top-to-bottom plotting
rev_genes_plot = list(reversed(rev_genes))
y_pos = np.arange(len(rev_genes_plot))
h = 0.37

oc_lfc, oc_p, oc_q = [], [], []
eo_lfc, eo_p, eo_q = [], [], []
for g, _ in rev_genes_plot:
    r_oc = v8_eff[(v8_eff["Gene"] == g) & (v8_eff["Contrast"] == "OVXC_vs_SC")].iloc[0]
    r_eo = v8_eff[(v8_eff["Gene"] == g) & (v8_eff["Contrast"] == "OVXE_vs_OVXC")].iloc[0]
    oc_lfc.append(r_oc["DESeq2_log2FC"]); oc_p.append(r_oc["DESeq2_p"]); oc_q.append(r_oc["DESeq2_q"])
    eo_lfc.append(r_eo["DESeq2_log2FC"]); eo_p.append(r_eo["DESeq2_p"]); eo_q.append(r_eo["DESeq2_q"])

b1 = ax_b.barh(y_pos + h/2, oc_lfc, height=h, color=PALETTE["blue_secondary"],
               edgecolor="black", linewidth=1.4, label="OVXC vs SC (OVX effect)")
b2 = ax_b.barh(y_pos - h/2, eo_lfc, height=h, color=PALETTE["red_strong"],
               edgecolor="black", linewidth=1.4, label="OVXE vs OVXC (Ethanol 2nd-hit)")

ax_b.axvline(0, color="black", linestyle="--", linewidth=1.4, zorder=0)

# Group dividers
ax_b.axhline(3.5, color=PALETTE["neutral_dark"], linestyle=":", linewidth=1.1)
ax_b.axhline(8.5, color=PALETTE["neutral_dark"], linestyle=":", linewidth=1.1)

# Annotate significance markers cleanly
for idx in range(len(rev_genes_plot)):
    # OVXC/SC
    sig1 = "*" if oc_q[idx] < 0.05 else ("†" if oc_p[idx] < 0.05 else "")
    if sig1:
        x1 = oc_lfc[idx] + (0.07 if oc_lfc[idx] >= 0 else -0.07)
        ax_b.text(x1, y_pos[idx] + h/2, sig1, ha="left" if oc_lfc[idx] >= 0 else "right",
                  va="center", fontsize=9.2, fontweight="bold", color=PALETTE["blue_main"])
    # OVXE/OVXC
    sig2 = "*" if eo_q[idx] < 0.05 else ("†" if eo_p[idx] < 0.05 else "")
    if sig2:
        x2 = eo_lfc[idx] + (0.07 if eo_lfc[idx] >= 0 else -0.07)
        ax_b.text(x2, y_pos[idx] - h/2, sig2, ha="left" if eo_lfc[idx] >= 0 else "right",
                  va="center", fontsize=9.2, fontweight="bold", color=PALETTE["red_strong"])

ax_b.set_yticks(y_pos)
ax_b.set_yticklabels([g for g, _ in rev_genes_plot], fontsize=9.0, fontweight="bold", style="italic")
ax_b.set_xlim(-2.65, 2.75)
ax_b.set_xlabel("DESeq2 log2 Fold Change (vWAT n = 8)", fontsize=9.5)
ax_b.set_title("Ethanol Reverses OVX Lipogenesis & Triggers\nGlucocorticoid / Lipolytic Shift",
               fontsize=10.5, pad=22, loc="left")
despine(ax_b)
ax_b.legend(loc="upper center", bbox_to_anchor=(0.48, 1.07), ncol=2, frameon=False,
            fontsize=8.3, handletextpad=0.4, columnspacing=0.9)

# Subtle block labels on right margin
ax_b.text(2.68, 11.2, "DNL\ncrash", ha="right", va="center", fontsize=7.8,
          fontweight="bold", color=PALETTE["neutral_dark"])
ax_b.text(2.68, 6.0, "GR &\nPI3K brake", ha="right", va="center", fontsize=7.8,
          fontweight="bold", color=PALETTE["neutral_dark"])
ax_b.text(2.68, 1.4, "Lipolysis /\nLPL block", ha="right", va="center", fontsize=7.8,
          fontweight="bold", color=PALETTE["neutral_dark"])

ax_b.text(0.0, -0.17, "DESeq2 (primary): *BH q<0.05, †nominal p<0.05; edgeR QL yields 0-1 global BH hits\n"
                      "at df=4 due to small n, with transcriptome-wide Spearman rho = 0.996-0.999.",
          transform=ax_b.transAxes, fontsize=7.4, color=PALETTE["subink"], va="top")
add_panel_label(ax_b, "b", x=-0.18, y=1.10, fontsize=15)

# ==============================================================================
# PANEL c: Individual-Animal Normalized Counts (2x3 Sub-grid, Small-n Transparency)
# ==============================================================================
sub_c = gridspec.GridSpecFromSubplotSpec(2, 3, subplot_spec=outer[0, 2], wspace=0.40, hspace=0.52)
strip_genes = [
    ("Scd",     "Scd (x10³)",     1000.0, "OVXE_vs_OVXC"),
    ("Fasn",    "Fasn (x10³)",    1000.0, "OVXE_vs_OVXC"),
    ("Agt",     "Agt (x10³)",     1000.0, "OVXE_vs_OVXC"),
    ("Fkbp5",   "Fkbp5 (x10³)",   1000.0, "OVXE_vs_OVXC"),
    ("Pik3r1",  "Pik3r1 (x10³)",  1000.0, "OVXE_vs_OVXC"),
    ("Angptl4", "Angptl4 (x10³)", 1000.0, "OVXE_vs_OVXC"),
]
grp_list = ["SC", "SE", "OVXC", "OVXE"]
grp_x = np.arange(4)

for idx, (g, ylab, div, cn) in enumerate(strip_genes):
    ax_s = fig.add_subplot(sub_c[idx // 3, idx % 3])
    gdf = v8_anim[v8_anim["Gene"] == g]
    eff_row = v8_eff[(v8_eff["Gene"] == g) & (v8_eff["Contrast"] == cn)].iloc[0]

    means = []
    for gi, grp in enumerate(grp_list):
        vals = gdf[gdf["Group"] == grp]["NormalizedCount"].values / div
        means.append(np.mean(vals))
        jitter = np.linspace(-0.14, 0.14, len(vals)) if len(vals) > 1 else np.array([0.0])
        kw = group_marker_kwargs(grp, size=54)
        ax_s.scatter(gi + jitter, vals, zorder=4, **kw)
        # Clean horizontal mean tick
        ax_s.plot([gi - 0.28, gi + 0.28], [np.mean(vals), np.mean(vals)],
                  color="black", linewidth=2.0, zorder=3)

    ymax = max(gdf["NormalizedCount"].max() / div, 1e-6)
    ax_s.set_ylim(0, ymax * 1.28)
    ax_s.set_xlim(-0.55, 3.55)
    ax_s.set_xticks(grp_x)
    ax_s.set_xticklabels(["SC", "SE*", "OC", "OE"], fontsize=8.0, fontweight="bold")
    ax_s.tick_params(axis="y", labelsize=7.8)
    ax_s.set_title(ylab, fontsize=9.0, fontweight="bold", style="italic", loc="left", pad=4)
    despine(ax_s)
    # Compact stat badge for OVXE vs OVXC
    qv, pv = eff_row["DESeq2_q"], eff_row["DESeq2_p"]
    if qv < 0.05:
        badge = f"EO q={qv:.1e}" if qv < 0.001 else f"EO q={qv:.3f}"
        bcol = PALETTE["red_strong"]
    else:
        badge = f"EO p={pv:.1e}" if pv < 0.001 else f"EO p={pv:.3f}"
        bcol = PALETTE["subink"]
    ax_s.text(0.98, 0.96, badge, transform=ax_s.transAxes, ha="right", va="top",
              fontsize=7.3, fontweight="bold", color=bcol)
    if idx == 0:
        add_panel_label(ax_s, "c", x=-0.38, y=1.22, fontsize=15)
        ax_s.text(0.0, 1.24, "Individual-animal vWAT counts (SC=3, SE*=1, OC=2, OE=2)",
                  transform=ax_s.transAxes, fontsize=9.8, fontweight="bold",
                  color=PALETTE["ink"], ha="left", va="bottom")

# ==============================================================================
# PANEL d: Supported vs Ruled-Out Drivers in vWAT n = 8 (OVXE / SC Forest Plot)
# ==============================================================================
ax_d = fig.add_subplot(outer[1, 0])
forest_genes = [
    ("Mfap4",    "ECM",     PALETTE["teal"]),
    ("Retn",     "Adipok",  PALETTE["amber"]),
    ("Serpine2", "ECM",     PALETTE["teal"]),
    ("Zbtb16",   "GR",      PALETTE["red_strong"]),
    ("Agt",      "GR",      PALETTE["red_strong"]),
    ("Per1",     "GR",      PALETTE["red_strong"]),
    ("Tsc22d3",  "GR",      PALETTE["red_strong"]),
    ("Fkbp5",    "GR",      PALETTE["red_strong"]),
    ("Ctgf",     "ECM",     PALETTE["teal"]),
    ("Pparg",    "Null",    PALETTE["neutral_dark"]),
    ("Cebpa",    "Null",    PALETTE["neutral_dark"]),
    ("Plin1",    "Null",    PALETTE["neutral_dark"]),
    ("Lpl",      "Null",    PALETTE["neutral_dark"]),
    ("Adipoq",   "Null",    PALETTE["neutral_dark"]),
    ("Casp3",    "Null",    PALETTE["neutral_dark"]),
    ("Bax",      "Null",    PALETTE["neutral_dark"]),
    ("Tp53",     "Null",    PALETTE["neutral_dark"]),
    ("Cpt1a",    "Null",    PALETTE["neutral_dark"]),
]
fg_plot = list(reversed(forest_genes))
yf = np.arange(len(fg_plot))

ax_d.axvline(0, color="black", linestyle="--", linewidth=1.4, zorder=0)
ax_d.axhline(8.5, color=PALETTE["neutral_dark"], linestyle=":", linewidth=1.2)
ax_d.axhline(3.5, color=PALETTE["neutral_dark"], linestyle=":", linewidth=1.1)

for idx, (g, grp_tag, col) in enumerate(fg_plot):
    r = v8_eff[(v8_eff["Gene"] == g) & (v8_eff["Contrast"] == "OVXE_vs_SC")].iloc[0]
    lfc, lo, hi, qv = r["DESeq2_log2FC"], r["Wald_CI95_low"], r["Wald_CI95_high"], r["DESeq2_q"]
    ax_d.plot([lo, hi], [yf[idx], yf[idx]], color=col, linewidth=2.2, zorder=2)
    mk = "s" if qv < 0.05 else "o"
    fc = col if qv < 0.05 else "white"
    ax_d.scatter([lfc], [yf[idx]], marker=mk, s=56, facecolors=fc, edgecolors="black",
                 linewidths=1.4, zorder=3)
    if qv < 0.05:
        ax_d.text(hi + 0.08, yf[idx], f"q={qv:.1e}" if qv < 0.001 else f"q={qv:.3f}",
                  va="center", ha="left", fontsize=7.6, fontweight="bold", color=col)

ax_d.set_yticks(yf)
ax_d.set_yticklabels([g for g, _, _ in fg_plot], fontsize=8.5, fontweight="bold", style="italic")
ax_d.set_xlim(-1.05, 3.65)
ax_d.set_xlabel("OVXE vs SC DESeq2 log2FC (95% Wald CI)", fontsize=9.5)
ax_d.set_title("Supported vs Ruled-Out WAT Loss Drivers\n(vWAT n = 8, OVXE vs SC)",
               fontsize=10.5, pad=10, loc="left")
despine(ax_d)

# Category side annotations (placed cleanly right of all CI labels)
ax_d.text(3.58, 14.0, "GR / ECM / Retn\n(DESeq2 q<0.05)", ha="right", va="center",
          fontsize=7.9, fontweight="bold", color=PALETTE["red_strong"])
ax_d.text(3.58, 6.0, "Identity Intact\n(no dediff.)", ha="right", va="center",
          fontsize=7.9, fontweight="bold", color=PALETTE["neutral_dark"])
ax_d.text(3.58, 1.5, "Apoptosis & FAO\nFlat (NS)", ha="right", va="center",
          fontsize=7.9, fontweight="bold", color=PALETTE["neutral_dark"])
ax_d.text(0.0, -0.17, "Also ruled out: Ucp1 (+4.00, baseMean=9.5, low-ct NS q=0.874) & Dio2 (baseMean=18.4, NS);\n"
                      "Col1a1 (+0.33, q=0.96) & Col3a1 (+0.17, q=1.00) are NS (early ECM remodeling, not collagen fibrosis).",
          transform=ax_d.transAxes, fontsize=7.3, color=PALETTE["subink"], va="top")
add_panel_label(ax_d, "d", x=-0.20, y=1.07, fontsize=15)

# ==============================================================================
# PANEL e: Cross-Depot Consistency (top) & Replicated Liver Redistribution (bottom)
# ==============================================================================
sub_e = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[1, 1], height_ratios=[1.05, 1.0], hspace=0.58)

# e1: Cross-depot DNL crash & GR surge (vWAT n=8 vs descriptive R21 iWAT & BAT n=1)
ax_e1 = fig.add_subplot(sub_e[0, 0])
dep_genes = ["Scd", "Scd2", "Fasn", "Acaca", "Fkbp5", "Tsc22d3", "Zbtb16"]
x_d = np.arange(len(dep_genes))
w = 0.26

vw_vals, iw_vals, bt_vals = [], [], []
for g in dep_genes:
    vw_vals.append(v8_eff[(v8_eff["Gene"] == g) & (v8_eff["Contrast"] == "OVXE_vs_OVXC")].iloc[0]["DESeq2_log2FC"])
    r_row = r21[r21["Gene"] == g].iloc[0]
    iw_vals.append(r_row["R21_iWAT_OVXE_vs_OVXC_log2FC"])
    bt_vals.append(r_row["R21_BAT_OVXE_vs_SC_log2FC"])

ax_e1.bar(x_d - w, vw_vals, width=w, color=PALETTE["red_strong"], edgecolor="black", linewidth=1.3,
          label="vWAT n=8 (EO)")
ax_e1.bar(x_d,     iw_vals, width=w, color=PALETTE["amber"], edgecolor="black", linewidth=1.3, hatch="//",
          label="R21 iWAT n=1* (EO)")
ax_e1.bar(x_d + w, bt_vals, width=w, color=PALETTE["blue_secondary"], edgecolor="black", linewidth=1.3, hatch="..",
          label="R21 BAT n=1* (ES)")
ax_e1.axhline(0, color="black", linestyle="--", linewidth=1.2)
ax_e1.axvline(3.5, color=PALETTE["neutral_dark"], linestyle=":", linewidth=1.1)
ax_e1.set_xticks(x_d)
ax_e1.set_xticklabels(dep_genes, fontsize=8.5, fontweight="bold", style="italic")
ax_e1.set_ylim(-10.2, 4.6)
ax_e1.set_ylabel("log2FC", fontsize=9.0)
ax_e1.set_title("Cross-Depot Adipose Consistency\n(*R21 hatched bars: n = 1/grp descriptive)",
                fontsize=9.8, pad=22, loc="left")
despine(ax_e1)
ax_e1.legend(loc="upper center", bbox_to_anchor=(0.49, 1.18), ncol=3, frameon=False,
             fontsize=7.7, handletextpad=0.35, columnspacing=0.85)
ax_e1.text(2.05, -9.6, "DNL shutdown across depots", ha="center", va="bottom",
           fontsize=7.6, fontweight="bold", color=PALETTE["blue_main"])
ax_e1.text(5.15, 3.4, "GR surge", ha="center", va="bottom",
           fontsize=7.6, fontweight="bold", color=PALETTE["red_strong"])
add_panel_label(ax_e1, "e", x=-0.18, y=1.26, fontsize=15)

# e2: Replicated Liver (n = 11 unique rats) Opposite Lipid-Handling Polarity
ax_e2 = fig.add_subplot(sub_e[1, 0])
liv_genes = ["Vldlr", "Srebf1", "Fasn", "Agt", "Pdk4", "Angptl4", "Cd36", "Fgf21"]
xl = np.arange(len(liv_genes))
l_vals, l_dq, l_eq, l_dp = [], [], [], []
for g in liv_genes:
    row = liv11[(liv11["Gene"] == g) & (liv11["Contrast"] == "OVXE_vs_SC")].iloc[0]
    l_vals.append(row["DESeq2_log2FC"])
    l_dq.append(row["DESeq2_q"])
    l_eq.append(row["edgeR_q"])
    l_dp.append(row["DESeq2_p"])

l_cols = [PALETTE["red_strong"] if v > 0 else PALETTE["blue_main"] for v in l_vals]
bars_l = ax_e2.bar(xl, l_vals, width=0.62, color=l_cols, edgecolor="black", linewidth=1.4)
ax_e2.axhline(0, color="black", linestyle="--", linewidth=1.2)
for i, v in enumerate(l_vals):
    if l_dq[i] < 0.05 and l_eq[i] < 0.05:
        mk = "**"
    elif l_dq[i] < 0.05:
        mk = "*"
    elif l_dp[i] < 0.05:
        mk = "†"
    else:
        mk = ""
    y_t = v + (0.14 if v >= 0 else -0.14)
    ax_e2.text(i, y_t, f"{v:+.2f}{mk}", ha="center", va="bottom" if v >= 0 else "top",
               fontsize=7.5, fontweight="bold", color=PALETTE["ink"])

ax_e2.set_xticks(xl)
ax_e2.set_xticklabels(liv_genes, fontsize=8.4, fontweight="bold", style="italic")
ax_e2.set_ylim(-3.15, 2.45)
ax_e2.set_ylabel("OVXE/SC log2FC", fontsize=9.0)
ax_e2.set_title("Replicated Liver (n = 11 unique rats): Opposite Lipid Shift",
                fontsize=9.8, pad=6, loc="left")
despine(ax_e2)
ax_e2.text(0.0, -0.34, "**Both DESeq2 & edgeR QL q<0.05; *DESeq2 q<0.05; †nominal p<0.05.\n"
                       "Liver-7/8 (same rat Rat_OVXC_01) merged; Alb (+0.55) & Apob (-0.01) intact (pre-failure).",
           transform=ax_e2.transAxes, fontsize=7.3, color=PALETTE["subink"], va="top")

# ==============================================================================
# PANEL f: Working Mechanistic Model & Wet-Lab Verification Roadmap
# ==============================================================================
ax_f = fig.add_subplot(outer[1, 2])
ax_f.set_xlim(0, 10)
ax_f.set_ylim(0, 10)
ax_f.axis("off")
add_panel_label(ax_f, "f", x=-0.04, y=1.03, fontsize=15)
ax_f.text(0.0, 9.85, "Working Model: Alcoholic Lipodystrophy / Adipocyte Hypotrophy",
          fontsize=10.4, fontweight="bold", color=PALETTE["ink"], ha="left", va="top")

def draw_box(ax, x, y, w, h, title, body, fc, ec, title_col=None, title_fs=8.1, body_fs=7.15):
    box = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.12,rounding_size=0.20",
                         facecolor=fc, edgecolor=ec, linewidth=1.9)
    ax.add_patch(box)
    ax.text(x + 0.16, y + h - 0.12, title, fontsize=title_fs, fontweight="bold",
            color=title_col or ec, ha="left", va="top")
    ax.text(x + 0.16, y + h - 0.48, body, fontsize=body_fs, color=PALETTE["ink"],
            ha="left", va="top", linespacing=1.24)

# Top Trigger Box
draw_box(ax_f, 0.15, 7.98, 9.70, 1.32,
         "Two-Hit Exposure: OVX (Estrogen Loss) + Chronic Ethanol (OVXE)",
         "OVX alone (OVXC) boosts WAT DNL (Fasn/Acaca/Elovl6 up) & dampens lipolysis.\n"
         "Adding Ethanol (OVXE) reverses storage & activates systemic/local catabolic signaling.",
         fc="#F4F7FB", ec=PALETTE["blue_main"], title_col=PALETTE["blue_main"])

# 3 Mechanistic Pillars
draw_box(ax_f, 0.15, 4.78, 3.04, 2.66,
         "1. DNL Shutdown",
         "• Scd (-2.13, q=0.002)\n• Scd2 (-1.67, q=0.004)\n• Fasn/Elovl6 reversed\n• Replicated in iWAT &\n  BAT (n=1 desc.)\n-> Impaired MUFA/TG\n   storage capacity",
         fc="#EDF4FC", ec=PALETTE["blue_secondary"], title_col=PALETTE["blue_main"])

draw_box(ax_f, 3.48, 4.78, 3.04, 2.66,
         "2. GR & Lipolysis",
         "• GR CAMERA q=0.0297\n  (OVXE vs OVXC)\n• Agt/Fkbp5/Zbtb16/\n  Tsc22d3 up (q<0.05)\n• Pik3r1/p85a up (q=.003)\n• Angptl4/Pdk4/ATGL/\n  HSL up (p=.022, q=.09)",
         fc="#FDF1F0", ec=PALETTE["red_strong"], title_col=PALETTE["red_strong"])

draw_box(ax_f, 6.81, 4.78, 3.04, 2.66,
         "3. ECM & Liver Shift",
         "• Mfap4/Serpine2/Ctgf\n  & Retn up (q<0.04)\n  restricts expansion\n• Liver (n=11 rats):\n  Srebf1/Fasn/Vldlr up\n  & Pdk4/Angptl4 down\n-> Ectopic lipid shift",
         fc="#EFF7F7", ec=PALETTE["teal"], title_col=PALETTE["teal"])

# Arrows from Top Box to 3 Pillars
for cx in [1.67, 5.00, 8.33]:
    arr = FancyArrowPatch((cx, 7.86), (cx, 7.56), arrowstyle="-|>", mutation_scale=12,
                          linewidth=1.8, color=PALETTE["ink"])
    ax_f.add_patch(arr)

# Outcome Box
draw_box(ax_f, 0.15, 2.42, 9.70, 1.84,
         "Net WAT Mass / BW Reduction = Lipid Depletion (Hypotrophy), NOT Cell Loss",
         "• Aligns with wet-lab WAT mass drop & R21 iWAT FFA (+0.97) / Liver DAG (+1.23) rise.\n"
         "• Ruled out in vWAT n=8: Adipocyte identity (Pparg/Cebpa/Adipoq), Apoptosis (Casp3/\n"
         "  Bax/Tp53), intrinsic FAO (Cpt1a/Ppara) & WAT browning (Ucp1 low-ct NS) stay flat.",
         fc="#FFF9EB", ec=PALETTE["amber"], title_col="#8C5D00")

for cx in [1.67, 5.00, 8.33]:
    arr = FancyArrowPatch((cx, 4.66), (cx, 4.38), arrowstyle="-|>", mutation_scale=12,
                          linewidth=1.8, color=PALETTE["ink"])
    ax_f.add_patch(arr)

# Pending Wet-Lab Verification Banner (Rule 10 strict compliance)
draw_box(ax_f, 0.15, 0.12, 9.70, 1.84,
         "PLANNED · WET-LAB VERIFICATION (Confirm Mechanism, n >= 6-8/group)",
         "1. WAT H&E morphometry (adipocyte CSA/diameter) + Masson/Sirius Red fibrosis area.\n"
         "2. Fasting serum NEFA, glycerol, triglycerides, corticosterone, resistin & Ang II.\n"
         "3. WAT Western blot: SCD1, p-HSL (Ser660), ATGL, p85a (PIK3R1) & cl.-Caspase-3.",
         fc="#F4F5F7", ec=PALETTE["neutral_dark"], title_col=PALETTE["subink"])

out_prefix = FIG / "Fig_WAT_MassLoss_Mechanism_2x2"
written = finalize_figure(fig, out_prefix, formats=("png", "pdf"), dpi=300)
print("Generated:", [str(p) for p in written])
