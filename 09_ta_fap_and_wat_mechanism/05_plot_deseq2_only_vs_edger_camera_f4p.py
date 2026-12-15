"""
05_plot_deseq2_only_vs_edger_camera_f4p.py
Generates a 4-panel publication-ready figure comparing:
  (a) DESeq2-only gene-level FAP & MuSC profile in Macrogen TA (n = 12, OVXE vs SC)
  (b) Gene-level DESeq2 vs edgeR QL audit (identical log2FC rho=0.9998; QL F-test tail conservatism)
  (c) Module-level 4-method comparison (DESeq2 MWU r=0 vs cameraPR r=0.01 vs
      DESeq2 Animal-Z OLS df=8 vs edgeR-TMM + limma-voom CAMERA empirical r)
  (d) Mechanism of divergence: per-module empirical inter-gene correlation (r) & VIF (2.8x-8.0x)
Strictly follows ChenLiu-1996/figures4papers house style (100% English).
"""
from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

sys.path.insert(0, r"D:\HN00222960\.agents\skills\scientific-figure-making\scripts")
from figures4papers_style import (
    PALETTE,
    FigureStyle,
    apply_publication_style,
    despine,
    add_panel_label,
    finalize_figure,
)

BASE = Path(r"D:\HN00222960\outputs\TA_FAP_TierA_StateAudit_2026-12-10")
TAB = BASE / "tables"
FIG = BASE / "figures"

eff = pd.read_csv(TAB / "02_TA_FAP_Niche_DESeq2_edgeR_2x2.csv")
comp = pd.read_csv(TAB / "09_TA_DESeq2Only_vs_edgeR_CAMERA_Comparison.csv")

es_eff = eff[eff["Contrast"] == "OVXE_vs_SC"].copy()

apply_publication_style(FigureStyle(font_size=10.0, axes_linewidth=2.0, tick_length=5.0, lang="en", dpi=300))

fig = plt.figure(figsize=(19.4, 12.8), facecolor="white")
outer = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.05, 1.10],
                          height_ratios=[1.00, 1.05], wspace=0.32, hspace=0.48)

# ==============================================================================
# PANEL a: DESeq2-Only Gene-Level Summary (TA n = 12, OVXE vs SC, FAP & Niche)
# ==============================================================================
ax_a = fig.add_subplot(outer[0, 0])
# Exclude myofiber heavy chains (Myh2/4/7, Acta1) so focus stays strictly on FAP/MuSC/niche genes
sel_a = [
    "Sfrp2", "Gdf10", "Col6a6", "Sfrp4", "Cthrc1", "Mrc1", "Fap", "Col14a1", "Col3a1", "Clec3b", "Dcn",
    "Ackr3", "Lpl", "Myf5", "Dgat2", "Sdc4", "Myod1"
]
sub_a = es_eff[es_eff["Gene"].isin(sel_a)].set_index("Gene").loc[sel_a].copy()
sub_a = sub_a.sort_values("DESeq2_log2FC", ascending=True)
ya = np.arange(len(sub_a))

colors_a = []
for _, r in sub_a.iterrows():
    if r["DESeq2_q"] < 0.05:
        colors_a.append(PALETTE["red_strong"] if r["DESeq2_log2FC"] > 0 else PALETTE["blue_main"])
    else:
        colors_a.append(PALETTE["red_1"] if r["DESeq2_log2FC"] > 0 else PALETTE["blue_light"])

bars_a = ax_a.barh(ya, sub_a["DESeq2_log2FC"], height=0.68, color=colors_a,
                   edgecolor="black", linewidth=1.4, zorder=3)
# Add 95% Wald CI error whiskers
ax_a.errorbar(sub_a["DESeq2_log2FC"], ya,
              xerr=[sub_a["DESeq2_log2FC"] - sub_a["Wald_CI95_low"],
                    sub_a["Wald_CI95_high"] - sub_a["DESeq2_log2FC"]],
              fmt="none", ecolor="black", elinewidth=1.4, capsize=2.8, zorder=4)
ax_a.axvline(0, color="black", linestyle="--", linewidth=1.3, zorder=1)

for idx, (g, r) in enumerate(sub_a.iterrows()):
    qv, pv = r["DESeq2_q"], r["DESeq2_p"]
    if qv < 0.05:
        lbl = f"q={qv:.1e}*" if qv < 0.001 else f"q={qv:.3f}*"
        fw = "bold"
        col = PALETTE["red_strong"] if r["DESeq2_log2FC"] > 0 else PALETTE["blue_main"]
    else:
        lbl = f"p={pv:.3f}†"
        fw = "normal"
        col = PALETTE["subink"]
    if r["DESeq2_log2FC"] >= 0:
        ax_a.text(r["Wald_CI95_high"] + 0.08, idx, lbl, ha="left", va="center",
                  fontsize=7.7, fontweight=fw, color=col)
    else:
        ax_a.text(r["Wald_CI95_low"] - 0.08, idx, lbl, ha="right", va="center",
                  fontsize=7.7, fontweight=fw, color=col)

ax_a.set_yticks(ya)
ax_a.set_yticklabels(sub_a.index, fontsize=8.6, fontweight="bold", style="italic")
ax_a.set_xlim(-2.55, 4.45)
ax_a.set_xlabel("DESeq2 log2FC ± 95% Wald CI (Macrogen TA, OVXE vs SC)", fontsize=9.3)
ax_a.set_title("DESeq2-Only View: 7 Significant FAP/Niche DEGs\n(Solid bars: BH q<0.05; Pale bars: nominal p<0.05)",
               fontsize=10.2, pad=10, loc="left")
despine(ax_a)
ax_a.text(0.0, -0.17, "DESeq2-only (independentFiltering=FALSE, n=3/grp): Sfrp2/Col6a6/Fap up & Myod1/Sdc4/Dgat2/Ackr3 down\n"
                      "all pass BH q<0.05; Pan-FAP Pdgfra (+0.28, p=0.26), Pparg (+0.04) & Acta2 (+0.00) remain NS.",
          transform=ax_a.transAxes, fontsize=7.5, color=PALETTE["subink"], va="top")
add_panel_label(ax_a, "a", x=-0.18, y=1.07, fontsize=15)

# ==============================================================================
# PANEL b: Gene-Level DESeq2 vs edgeR QL Audit (Identical Effect Size, Different BH q)
# ==============================================================================
sub_b = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0, 1], width_ratios=[1.0, 1.08], wspace=0.36)

# b1: Scatter of DESeq2 log2FC vs edgeR QL log2FC across all 118 focus genes
ax_b1 = fig.add_subplot(sub_b[0, 0])
x_lfc = es_eff["DESeq2_log2FC"].values
y_lfc = es_eff["edgeR_log2FC"].values
sig7_mask = es_eff["DESeq2_q"] < 0.05

ax_b1.plot([-2.5, 3.0], [-2.5, 3.0], color=PALETTE["neutral_dark"], linestyle="--", linewidth=1.3, zorder=1)
ax_b1.scatter(x_lfc[~sig7_mask], y_lfc[~sig7_mask], s=26, facecolors=PALETTE["neutral"],
              edgecolors="black", linewidths=0.7, alpha=0.85, zorder=2, label="Other focus genes")
ax_b1.scatter(x_lfc[sig7_mask], y_lfc[sig7_mask], s=58, facecolors=PALETTE["red_strong"],
              edgecolors="black", linewidths=1.3, zorder=4, label="DESeq2 q<0.05 (7)")

for _, r in es_eff[sig7_mask].iterrows():
    if r["Gene"] in ("Sfrp2", "Col6a6", "Myod1", "Fap"):
        dx, dy = (0.12, -0.22) if r["DESeq2_log2FC"] > 0 else (-0.12, 0.18)
        ha = "left" if r["DESeq2_log2FC"] > 0 else "right"
        ax_b1.text(r["DESeq2_log2FC"] + dx, r["edgeR_log2FC"] + dy, r["Gene"],
                   fontsize=7.8, fontweight="bold", style="italic", ha=ha, color=PALETTE["ink"])

ax_b1.set_xlim(-2.2, 3.1)
ax_b1.set_ylim(-2.2, 3.1)
ax_b1.set_xlabel("DESeq2 log2FC", fontsize=9.2)
ax_b1.set_ylabel("edgeR QL log2FC", fontsize=9.2)
ax_b1.set_title("Effect Size Concordance\n(118 focus genes)", fontsize=9.6, pad=8, loc="left")
ax_b1.text(0.05, 0.94, "Transcriptome-wide\nSpearman rho = 0.9998\n(identical ranking!)",
           transform=ax_b1.transAxes, fontsize=7.8, fontweight="bold", va="top",
           color=PALETTE["blue_main"])
despine(ax_b1)
add_panel_label(ax_b1, "b", x=-0.26, y=1.08, fontsize=15)

# b2: -log10(BH q) side-by-side for the 7 DESeq2 q<0.05 focus genes
ax_b2 = fig.add_subplot(sub_b[0, 1])
sig7 = es_eff[sig7_mask].sort_values("DESeq2_q", ascending=False).copy()
yb2 = np.arange(len(sig7))
h2 = 0.36

dq_nl = -np.log10(sig7["DESeq2_q"].values)
eq_nl = -np.log10(sig7["edgeR_q"].values)

ax_b2.barh(yb2 + h2/2, dq_nl, height=h2, color=PALETTE["blue_main"], edgecolor="black", linewidth=1.3,
           label="DESeq2 (Wald)")
ax_b2.barh(yb2 - h2/2, eq_nl, height=h2, color=PALETTE["amber"], edgecolor="black", linewidth=1.3,
           label="edgeR QL (F-test)")
ax_b2.axvline(-np.log10(0.05), color=PALETTE["red_strong"], linestyle="--", linewidth=1.5, zorder=1)
ax_b2.text(-np.log10(0.05) + 0.08, 6.72, "BH q = 0.05", fontsize=7.6, fontweight="bold",
           color=PALETTE["red_strong"], ha="left", va="center")

for i, (_, r) in enumerate(sig7.iterrows()):
    ax_b2.text(dq_nl[i] + 0.10, i + h2/2, f"q={r['DESeq2_q']:.1e}" if r['DESeq2_q'] < 0.001 else f"q={r['DESeq2_q']:.3f}",
               va="center", ha="left", fontsize=7.3, fontweight="bold", color=PALETTE["blue_main"])
    ax_b2.text(eq_nl[i] + 0.10, i - h2/2, f"q={r['edgeR_q']:.3f} (p={r['edgeR_p']:.1e})" if r['edgeR_p'] < 0.001 else f"q={r['edgeR_q']:.2f} (p={r['edgeR_p']:.3f})",
               va="center", ha="left", fontsize=7.1, color="#8C5D00")

ax_b2.set_yticks(yb2)
ax_b2.set_yticklabels(sig7["Gene"], fontsize=8.8, fontweight="bold", style="italic")
ax_b2.set_xlim(0, 7.6)
ax_b2.set_ylim(-0.6, 7.05)
ax_b2.set_xlabel("-log10(BH q-value)", fontsize=9.2)
ax_b2.set_title("Gene-Level FDR Gap at df = 8\n(edgeR QL p<0.007, q=0.055-0.16)", fontsize=9.6, pad=26, loc="left")
despine(ax_b2)
ax_b2.legend(loc="upper center", bbox_to_anchor=(0.48, 1.075), ncol=2, frameon=False, fontsize=7.8)

# ==============================================================================
# PANEL c: Module-Level 4-Method Comparison (PROVES edgeR is NOT why CAMERA is NS!)
# ==============================================================================
ax_c = fig.add_subplot(outer[1, 0])
# Show OVXE_vs_OVXC (top 4 strongest modules) & OVXE_vs_SC (top 4 strongest modules) or all 8 in OVXE_vs_OVXC + OVXE_vs_SC!
# Cleanest: Show ALL 8 modules for OVXE vs OVXC (left? no, single clear panel for OVXE vs SC + highlight OVXE vs OVXC!)
# Even better: 2 compact stacked or side-by-side? Let's show the 8 modules in OVXE_vs_OVXC & OVXE_vs_SC key rows:
key_rows = [
    ("OVXE_vs_OVXC", "03_FAP_WntBrake_ECM_Remodeling", "Wnt-Brake / ECM [OVXE/OVXC]"),
    ("OVXE_vs_SC",   "03_FAP_WntBrake_ECM_Remodeling", "Wnt-Brake / ECM [OVXE/SC]"),
    ("OVXE_vs_OVXC", "08_Macrophage_Immune",           "Macrophage / Immune [OVXE/OVXC]"),
    ("OVXE_vs_SC",   "08_Macrophage_Immune",           "Macrophage / Immune [OVXE/SC]"),
    ("OVXE_vs_OVXC", "01_Pan_FAP_Core",                "Pan-FAP Core [OVXE/OVXC]"),
    ("OVXE_vs_SC",   "06_MuSC_Myogenesis",             "MuSC / Myogenesis [OVXE/SC]"),
    ("OVXE_vs_SC",   "05_FAP_Adipogenic_IMAT",         "FAP Adipogenic / IMAT [OVXE/SC]"),
    ("OVXE_vs_SC",   "04_FAP_Myofibroblast_Contractile","FAP Myofibroblast [OVXE/SC]"),
]
kr_plot = list(reversed(key_rows))
yc = np.arange(len(kr_plot))
bh = 0.18

vals_mwu, vals_pr, vals_z, vals_cam = [], [], [], []
q_mwu, q_pr, q_z, q_cam = [], [], [], []
for cn, mn, _ in kr_plot:
    r = comp[(comp["Contrast"] == cn) & (comp["Module"] == mn)].iloc[0]
    vals_mwu.append(-np.log10(r["DESeq2_MWU_p"]));       q_mwu.append(r["DESeq2_MWU_q_m8"])
    vals_pr.append(-np.log10(r["DESeq2_cameraPR01_p"])); q_pr.append(r["DESeq2_cameraPR01_q_m8"])
    vals_z.append(-np.log10(r["DESeq2_AnimalZ_p"]));     q_z.append(r["DESeq2_AnimalZ_q_m8"])
    vals_cam.append(-np.log10(r["edgeR_voom_CAMERA_p"]));q_cam.append(r["edgeR_voom_CAMERA_q_m8"])

ax_c.barh(yc + 1.5*bh, vals_mwu, height=bh, color=PALETTE["amber"], edgecolor="black", linewidth=1.0,
          label="DESeq2 MWU (assumes r=0)")
ax_c.barh(yc + 0.5*bh, vals_pr,  height=bh, color=PALETTE["violet"], edgecolor="black", linewidth=1.0,
          label="DESeq2 cameraPR (fixed r=0.01)")
ax_c.barh(yc - 0.5*bh, vals_z,   height=bh, color=PALETTE["blue_main"], edgecolor="black", linewidth=1.1,
          label="DESeq2-only Animal-Z ANOVA (df=8)")
ax_c.barh(yc - 1.5*bh, vals_cam, height=bh, color=PALETTE["red_strong"], edgecolor="black", linewidth=1.1,
          label="edgeR-TMM + voom CAMERA (emp. r)")

ax_c.axvline(-np.log10(0.05), color="black", linestyle="--", linewidth=1.3, zorder=1)
ax_c.text(-np.log10(0.05) + 0.12, 0.05, "p=0.05", fontsize=7.6, fontweight="bold",
          color=PALETTE["ink"], rotation=90, va="bottom")

for i in range(len(kr_plot)):
    if q_mwu[i] < 0.05:
        ax_c.text(vals_mwu[i] + 0.10, yc[i] + 1.5*bh, "*", va="center", ha="left",
                  fontsize=9.5, fontweight="bold", color="#8C5D00")
    if q_pr[i] < 0.05:
        ax_c.text(vals_pr[i] + 0.10, yc[i] + 0.5*bh, "*", va="center", ha="left",
                  fontsize=9.5, fontweight="bold", color=PALETTE["violet"])

ax_c.set_yticks(yc)
ax_c.set_yticklabels([x[2] for x in kr_plot], fontsize=8.3, fontweight="bold")
ax_c.set_xlim(0, 8.6)
ax_c.set_xlabel("-log10(Module p-value)   [* = within-contrast BH q < 0.05, m = 8]", fontsize=9.1)
ax_c.set_title("Module Test Comparison: DESeq2 Animal-Z Matches edgeR-voom CAMERA\n(Inflated hits occur ONLY when inter-gene correlation r is ignored!)",
               fontsize=9.9, pad=36, loc="left")
despine(ax_c)
ax_c.legend(loc="upper center", bbox_to_anchor=(0.48, 1.125), ncol=2, frameon=False,
            fontsize=7.8, handletextpad=0.35, columnspacing=0.9)
ax_c.text(0.0, -0.17, "Key proof: Pure DESeq2 Animal-Z ANOVA (blue, NO edgeR/limma) gives p=0.066 for Wnt-Brake/ECM\n"
                      "[OVXE/OVXC], matching edgeR-TMM+voom CAMERA (red, p=0.068). MWU (r=0) inflates it to p=3.7e-8!",
          transform=ax_c.transAxes, fontsize=7.5, color=PALETTE["subink"], va="top")
add_panel_label(ax_c, "c", x=-0.32, y=1.18, fontsize=15)

# ==============================================================================
# PANEL d: Empirical Inter-Gene Correlation (r) & Variance Inflation Factor (VIF)
# ==============================================================================
ax_d = fig.add_subplot(outer[1, 1])
es_comp = comp[comp["Contrast"] == "OVXE_vs_SC"].sort_values("Variance_Inflation_VIF", ascending=True).copy()
pretty_mod = {
    "01_Pan_FAP_Core":                  "Pan-FAP Core (11)",
    "02_FAP_Homeostatic_Dpp4_Pi16":     "FAP Homeostatic Dpp4/Pi16 (11)",
    "03_FAP_WntBrake_ECM_Remodeling":   "FAP Wnt-Brake / ECM (14)",
    "04_FAP_Myofibroblast_Contractile": "FAP Myofibroblast (12)",
    "05_FAP_Adipogenic_IMAT":           "FAP Adipogenic / IMAT (12)",
    "06_MuSC_Myogenesis":               "MuSC / Myogenesis (13)",
    "07_Endothelial_Vascular":          "Endothelial / Vascular (10)",
    "08_Macrophage_Immune":             "Macrophage / Immune (11)",
}
yd = np.arange(len(es_comp))
vifs = es_comp["Variance_Inflation_VIF"].values
rs   = es_comp["Emp_InterGene_r"].values
cols_d = [PALETTE["red_strong"] if v >= 5.0 else (PALETTE["amber"] if v >= 3.5 else PALETTE["teal"]) for v in vifs]

ax_d.barh(yd, vifs, height=0.62, color=cols_d, edgecolor="black", linewidth=1.5, zorder=3)
ax_d.axvline(1.0, color="black", linestyle="--", linewidth=1.4, zorder=1)
ax_d.text(1.14, 7.66, "VIF = 1.0 (MWU r=0 assumption)", fontsize=7.8, fontweight="bold",
          color=PALETTE["ink"], ha="left", va="center")

for i, (v, rv) in enumerate(zip(vifs, rs)):
    ax_d.text(v + 0.14, i, f"VIF = {v:.2f}x  (r = {rv:.2f})", va="center", ha="left",
              fontsize=8.3, fontweight="bold", color=PALETTE["ink"])

ax_d.set_yticks(yd)
ax_d.set_yticklabels([pretty_mod[m] for m in es_comp["Module"]], fontsize=8.6, fontweight="bold")
ax_d.set_xlim(0, 10.6)
ax_d.set_ylim(-0.6, 8.05)
ax_d.set_xlabel("Variance Inflation Factor:  VIF = 1 + (NGenes - 1) × r", fontsize=9.3)
ax_d.set_title("Why Correlation-Blind DESeq2 Rank Tests Overcall Modules\n(Co-expressed cell-type genes inflate test variance by 2.8x–8.0x)",
               fontsize=9.9, pad=10, loc="left")
despine(ax_d)
ax_d.text(0.0, -0.17, "Genes sharing one cell compartment (e.g. Macrophage r=0.70, FAP Wnt-Brake r=0.44) move as one\n"
                      "correlated block. CAMERA & Animal-Z account for this VIF; MWU/GSEA-stat treat them as independent.",
          transform=ax_d.transAxes, fontsize=7.5, color=PALETTE["subink"], va="top")
add_panel_label(ax_d, "d", x=-0.30, y=1.07, fontsize=15)

out_prefix = FIG / "Fig_TA_FAP_DESeq2Only_vs_edgeR_CAMERA"
written = finalize_figure(fig, out_prefix, formats=("png", "pdf"), dpi=300)
print("Generated:", [str(p) for p in written])
