"""
02_plot_ta_fap_tierA_f4p.py
Generates publication-ready 4-panel Tier A FAP State Audit figure
(Fig_TA_FAP_TierA_StateAudit.png / .pdf) strictly following the
ChenLiu-1996/figures4papers house style (100% English labels).
"""
from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches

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

BASE = Path(r"D:\HN00222960\outputs\TA_FAP_TierA_StateAudit_2026-12-10")
TAB = BASE / "tables"
FIG = BASE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

cam = pd.read_csv(TAB / "01_TA_8Modules_limma_CAMERA_2x2.csv")
eff = pd.read_csv(TAB / "02_TA_FAP_Niche_DESeq2_edgeR_2x2.csv")
rat = pd.read_csv(TAB / "03_TA_PerFAP_DenominatorFree_StateRatios_2x2.csv")
anim = pd.read_csv(TAB / "04_TA_IndividualAnimal_NormCounts.csv")
rat_anim = pd.read_csv(TAB / "06_TA_IndividualAnimal_PerFAP_Ratios.csv")

apply_publication_style(FigureStyle(font_size=10.0, axes_linewidth=2.0, tick_length=5.0, lang="en", dpi=300))

fig = plt.figure(figsize=(18.5, 11.8), facecolor="white")
outer = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.05, 1.12],
                          height_ratios=[1.0, 1.05], wspace=0.32, hspace=0.38)

# ==============================================================================
# PANEL a: TA (n = 12) 8-Module 2x2 limma-voom CAMERA Matrix
# ==============================================================================
ax_a = fig.add_subplot(outer[0, 0])
mod_order = [
    ("03_FAP_WntBrake_ECM_Remodeling",   "FAP Wnt-Brake / ECM (14)"),
    ("01_Pan_FAP_Core",                  "Pan-FAP Core Identity (11)"),
    ("02_FAP_Homeostatic_Dpp4_Pi16",     "FAP Homeostatic Dpp4/Pi16 (11)"),
    ("04_FAP_Myofibroblast_Contractile", "FAP Myofibroblast / Acta2 (12)"),
    ("05_FAP_Adipogenic_IMAT",           "FAP Adipogenic / IMAT (12)"),
    ("06_MuSC_Myogenesis",               "MuSC / Myogenesis (13)"),
    ("07_Endothelial_Vascular",          "Endothelial / Vascular (10)"),
    ("08_Macrophage_Immune",             "Macrophage / Immune (11)"),
]
con_order = [
    ("OVXC_vs_SC",   "OVXC\nvs SC"),
    ("SE_vs_SC",     "SE\nvs SC"),
    ("OVXE_vs_OVXC", "OVXE\nvs OVXC"),
    ("OVXE_vs_SC",   "OVXE\nvs SC"),
    ("Interaction",  "2x2\nInt."),
]

m_val = np.zeros((len(mod_order), len(con_order)))
m_lfc = np.zeros_like(m_val)
m_p   = np.ones_like(m_val)

for i, (mk, _) in enumerate(mod_order):
    for j, (ck, _) in enumerate(con_order):
        r = cam[(cam["Module"] == mk) & (cam["Contrast"] == ck)].iloc[0]
        m_val[i, j] = r["Signed_NegLog10P"]
        m_lfc[i, j] = r["Mean_DESeq2_log2FC"]
        m_p[i, j]   = r["PValue"]

im = ax_a.imshow(m_val, cmap=F4P_DIV_CMAP, vmin=-2.2, vmax=2.2, aspect="auto")
style_heatmap_axes(ax_a, border_lw=2.0)

for i in range(len(mod_order)):
    for j in range(len(con_order)):
        val, lfc, pv = m_val[i, j], m_lfc[i, j], m_p[i, j]
        txt_col = "white" if abs(val) > 1.35 else PALETTE["ink"]
        lbl = f"{lfc:+.2f}\n(p={pv:.2f})" if pv < 0.12 else f"{lfc:+.2f}"
        ax_a.text(j, i, lbl, ha="center", va="center", fontsize=8.1,
                  fontweight="bold" if pv < 0.05 else "normal", color=txt_col, linespacing=1.05)

ax_a.set_xticks(range(len(con_order)))
ax_a.set_xticklabels([c[1] for c in con_order], fontsize=8.8, fontweight="bold")
ax_a.set_yticks(range(len(mod_order)))
ax_a.set_yticklabels([m[1] for m in mod_order], fontsize=8.7)
ax_a.set_title("Macrogen TA (n = 12) 8-Module limma-voom CAMERA\n(0/40 BH q<0.05; bulk myofiber background limits module power)",
               fontsize=10.2, pad=10, loc="left")
cbar = fig.colorbar(im, ax=ax_a, fraction=0.042, pad=0.03, shrink=0.84)
cbar.set_label("Signed -log10(CAMERA p)", fontsize=8.5, fontweight="bold")
cbar.ax.tick_params(labelsize=8.0, width=1.6)
cbar.outline.set_linewidth(1.6)
ax_a.text(0.0, -0.17, "Cell text: mean DESeq2 log2FC; CAMERA inter.gene.cor=NA (FAP modules r=0.25-0.44).\n"
                      "Strongest module trend: Wnt-Brake/ECM in OVXE vs OVXC (p=0.068, BH q=0.55); Pan-FAP & IMAT flat.",
          transform=ax_a.transAxes, fontsize=7.6, color=PALETTE["subink"], va="top")
add_panel_label(ax_a, "a", x=-0.34, y=1.07, fontsize=15)

# ==============================================================================
# PANEL b: 2x2 Additive Decomposition of Key FAP & MuSC Genes (DESeq2 log2FC)
# ==============================================================================
ax_b = fig.add_subplot(outer[0, 1])
genes_b = [
    "Sfrp2", "Col6a6", "Sfrp4", "Fap", "Col14a1", "Col3a1",
    "Pdgfra", "Dpp4", "Acta2", "Postn", "Pparg",
    "Ackr3", "Dgat2", "Sdc4", "Myod1"
]
genes_b_plot = list(reversed(genes_b))
yb = np.arange(len(genes_b_plot))
bw = 0.25

oc_v, se_v, oe_v = [], [], []
oc_q, oe_q, eo_p = [], [], []
for g in genes_b_plot:
    r_oc = eff[(eff["Gene"] == g) & (eff["Contrast"] == "OVXC_vs_SC")].iloc[0]
    r_se = eff[(eff["Gene"] == g) & (eff["Contrast"] == "SE_vs_SC")].iloc[0]
    r_oe = eff[(eff["Gene"] == g) & (eff["Contrast"] == "OVXE_vs_SC")].iloc[0]
    r_eo = eff[(eff["Gene"] == g) & (eff["Contrast"] == "OVXE_vs_OVXC")].iloc[0]
    oc_v.append(r_oc["DESeq2_log2FC"]); oc_q.append(r_oc["DESeq2_q"])
    se_v.append(r_se["DESeq2_log2FC"])
    oe_v.append(r_oe["DESeq2_log2FC"]); oe_q.append(r_oe["DESeq2_q"])
    eo_p.append(r_eo["DESeq2_p"])

ax_b.barh(yb + bw, oc_v, height=bw, color=PALETTE["red_2"], edgecolor="black", linewidth=1.2,
          label="OVXC vs SC (OVX only)")
ax_b.barh(yb,      se_v, height=bw, color=PALETTE["blue_secondary"], edgecolor="black", linewidth=1.2,
          label="SE vs SC (Ethanol only)")
ax_b.barh(yb - bw, oe_v, height=bw, color=PALETTE["red_strong"], edgecolor="black", linewidth=1.2,
          label="OVXE vs SC (Two-hit)")
ax_b.axvline(0, color="black", linestyle="--", linewidth=1.3, zorder=0)
ax_b.axhline(3.5, color=PALETTE["neutral_dark"], linestyle=":", linewidth=1.1)
ax_b.axhline(8.5, color=PALETTE["neutral_dark"], linestyle=":", linewidth=1.1)

for i in range(len(genes_b_plot)):
    if oe_q[i] < 0.05:
        x_t = oe_v[i] + (0.07 if oe_v[i] >= 0 else -0.07)
        ax_b.text(x_t, yb[i] - bw, "*", ha="left" if oe_v[i] >= 0 else "right",
                  va="center", fontsize=10.5, fontweight="bold", color=PALETTE["red_strong"])
    if oc_q[i] < 0.05:
        x_t = oc_v[i] + (0.07 if oc_v[i] >= 0 else -0.07)
        ax_b.text(x_t, yb[i] + bw, "*", ha="left" if oc_v[i] >= 0 else "right",
                  va="center", fontsize=9.5, fontweight="bold", color="#8B3A3A")

ax_b.set_yticks(yb)
ax_b.set_yticklabels(genes_b_plot, fontsize=8.8, fontweight="bold", style="italic")
ax_b.set_xlim(-1.65, 3.35)
ax_b.set_xlabel("DESeq2 log2 Fold Change in Macrogen TA (n = 3/group)", fontsize=9.5)
ax_b.set_title("2x2 Factorial Decomposition: Additive Two-Hit Surge vs OVX-Driven Loss",
               fontsize=10.2, pad=22, loc="left")
despine(ax_b)
ax_b.legend(loc="upper center", bbox_to_anchor=(0.48, 1.075), ncol=3, frameon=False,
            fontsize=8.1, handletextpad=0.35, columnspacing=0.8)

ax_b.text(3.28, 11.8, "Additive 2-Hit\nWnt-brake/ECM", ha="right", va="center",
          fontsize=8.0, fontweight="bold", color=PALETTE["red_strong"])
ax_b.text(3.28, 6.0, "Pan-FAP / IMAT /\nMyofib. Flat", ha="right", va="center",
          fontsize=8.0, fontweight="bold", color=PALETTE["neutral_dark"])
ax_b.text(3.28, 1.5, "OVX/2-Hit Loss\n(MuSC & Ackr3)", ha="right", va="center",
          fontsize=8.0, fontweight="bold", color=PALETTE["blue_main"])
ax_b.text(0.0, -0.17, "*DESeq2 BH q<0.05 (TA n=12: 931 DESeq2 vs 7 edgeR QL hits in OVXE/SC; Spearman rho=0.9998).\n"
                      "Sfrp2, Col6a6 & Fap build additively across OVXC + SE -> OVXE; Ackr3 & Sdc4 are mainly OVX-driven.",
          transform=ax_b.transAxes, fontsize=7.6, color=PALETTE["subink"], va="top")
add_panel_label(ax_b, "b", x=-0.16, y=1.10, fontsize=15)

# ==============================================================================
# PANEL c: Denominator-Free Per-FAP State Ratios (Cancels Myofiber Atrophy Bias)
# ==============================================================================
ax_c = fig.add_subplot(outer[1, 0])
rat_genes = [
    "Sfrp2", "Col6a6", "Sfrp4", "Fap", "Col14a1", "Col3a1",
    "Dpp4", "Cxcl14", "Il33", "Acta2", "Pparg", "Postn", "Tgfb1", "Plin1"
]
rg_plot = list(reversed(rat_genes))
yc = np.arange(len(rg_plot))

r_pdg = rat[(rat["Denominator"] == "Pdgfra") & (rat["Contrast"] == "OVXE_vs_SC")].set_index("Gene")
r_p3  = rat[(rat["Denominator"] == "PanFAP3_Pdgfra_Cd34_Dcn") & (rat["Contrast"] == "OVXE_vs_SC")].set_index("Gene")

ax_c.axvline(0, color="black", linestyle="--", linewidth=1.3, zorder=0)

for i, g in enumerate(rg_plot):
    # Pdgfra-normalized (upper offset +0.16)
    rp = r_pdg.loc[g]
    ax_c.plot([rp["CI95_low"], rp["CI95_high"]], [yc[i] + 0.16, yc[i] + 0.16],
              color=PALETTE["blue_main"], linewidth=1.9, zorder=2)
    ax_c.scatter([rp["Delta_Log2Ratio"]], [yc[i] + 0.16], marker="o", s=46,
                 facecolors=PALETTE["blue_main"] if rp["PValue"] < 0.05 else "white",
                 edgecolors="black", linewidths=1.3, zorder=3,
                 label="Normalized to Pdgfra" if i == 0 else None)

    # PanFAP3-normalized (lower offset -0.16)
    r3 = r_p3.loc[g]
    ax_c.plot([r3["CI95_low"], r3["CI95_high"]], [yc[i] - 0.16, yc[i] - 0.16],
              color=PALETTE["red_strong"], linewidth=2.0, zorder=2)
    ax_c.scatter([r3["Delta_Log2Ratio"]], [yc[i] - 0.16], marker="s", s=48,
                 facecolors=PALETTE["red_strong"] if r3["PValue"] < 0.05 else "white",
                 edgecolors="black", linewidths=1.3, zorder=3,
                 label="Normalized to Pan-FAP3 (Pdgfra/Cd34/Dcn)" if i == 0 else None)

    if r3["BH_q_WithinContrast_m20"] < 0.05:
        if r3["Delta_Log2Ratio"] >= 0:
            ax_c.text(r3["CI95_high"] + 0.10, yc[i] - 0.16,
                      f"q={r3['BH_q_WithinContrast_m20']:.3f}*", va="center", ha="left",
                      fontsize=8.0, fontweight="bold", color=PALETTE["red_strong"])
        else:
            ax_c.text(r3["CI95_low"] - 0.10, yc[i] - 0.16,
                      f"q={r3['BH_q_WithinContrast_m20']:.3f}*", va="center", ha="right",
                      fontsize=8.0, fontweight="bold", color=PALETTE["red_strong"])
    elif r3["PValue"] < 0.05:
        if r3["Delta_Log2Ratio"] >= 0:
            ax_c.text(r3["CI95_high"] + 0.10, yc[i] - 0.16,
                      f"p={r3['PValue']:.3f}†", va="center", ha="left",
                      fontsize=7.8, fontweight="bold", color=PALETTE["subink"])
        else:
            ax_c.text(r3["CI95_low"] - 0.10, yc[i] - 0.16,
                      f"p={r3['PValue']:.3f}†", va="center", ha="right",
                      fontsize=7.8, fontweight="bold", color=PALETTE["subink"])

ax_c.set_yticks(yc)
ax_c.set_yticklabels(rg_plot, fontsize=8.8, fontweight="bold", style="italic")
ax_c.set_xlim(-2.95, 4.45)
ax_c.set_xlabel("OVXE vs SC Per-FAP Ratio Shift: Δ log2(Gene / FAP Denominator) ± 95% CI", fontsize=9.1)
ax_c.set_title("Denominator-Free Per-FAP Reprogramming Test\n(Eliminates Myofiber Atrophy Compositional Bias; df = 8)",
               fontsize=10.2, pad=22, loc="left")
despine(ax_c)
ax_c.legend(loc="upper center", bbox_to_anchor=(0.48, 1.075), ncol=2, frameon=False,
            fontsize=8.0, handletextpad=0.35, columnspacing=0.9)
ax_c.text(0.0, -0.17, "Filled markers: nominal p<0.05; *BH q<0.05 across m=20 pre-specified ratio genes (Sfrp2/PanFAP3 q=0.0292;\n"
                      "Sfrp2/Pdgfra p=0.0029, q=0.058). Tgfb1/PanFAP3 decreases (p=0.011), confirming non-canonical ECM shift.",
          transform=ax_c.transAxes, fontsize=7.6, color=PALETTE["subink"], va="top")
add_panel_label(ax_c, "c", x=-0.16, y=1.10, fontsize=15)

# ==============================================================================
# PANEL d: Individual-Animal TA Profiles (2x3 Sub-grid — Shows Replicate Spread!)
# ==============================================================================
sub_d = gridspec.GridSpecFromSubplotSpec(2, 3, subplot_spec=outer[1, 1], wspace=0.40, hspace=0.52)
strip_cfg = [
    ("Pdgfra",  "Pdgfra (x10³)",  1000.0, "OVXE_vs_SC"),
    ("Sfrp2",   "Sfrp2 (counts)", 1.0,    "OVXE_vs_SC"),
    ("Col6a6",  "Col6a6 (x10³)",  1000.0, "OVXE_vs_SC"),
    ("Fap",     "Fap (counts)",   1.0,    "OVXE_vs_SC"),
    ("Ackr3",   "Ackr3 (x10³)",   1000.0, "OVXE_vs_SC"),
    ("Myod1",   "Myod1 (x10³)",   1000.0, "OVXE_vs_SC"),
]
grp_list = ["SC", "SE", "OVXC", "OVXE"]
gx = np.arange(4)

for idx, (g, ttl, div, cn) in enumerate(strip_cfg):
    ax_s = fig.add_subplot(sub_d[idx // 3, idx % 3])
    gdf = anim[anim["Gene"] == g]
    erow = eff[(eff["Gene"] == g) & (eff["Contrast"] == cn)].iloc[0]

    for gi, grp in enumerate(grp_list):
        vals = gdf[gdf["Group"] == grp]["NormalizedCount"].values / div
        jit = np.linspace(-0.16, 0.16, len(vals))
        kw = group_marker_kwargs(grp, size=56)
        ax_s.scatter(gi + jit, vals, zorder=4, **kw)
        ax_s.plot([gi - 0.28, gi + 0.28], [np.mean(vals), np.mean(vals)],
                  color="black", linewidth=2.0, zorder=3)

    ymax = max(gdf["NormalizedCount"].max() / div, 1e-6)
    ax_s.set_ylim(0, ymax * 1.28)
    ax_s.set_xlim(-0.55, 3.55)
    ax_s.set_xticks(gx)
    ax_s.set_xticklabels(["SC", "SE", "OC", "OE"], fontsize=8.2, fontweight="bold")
    ax_s.tick_params(axis="y", labelsize=8.0)
    ax_s.set_title(ttl, fontsize=9.2, fontweight="bold", style="italic", loc="left", pad=4)
    despine(ax_s)

    qv, pv = erow["DESeq2_q"], erow["DESeq2_p"]
    if qv < 0.05:
        badge = f"ES q={qv:.1e}" if qv < 0.001 else f"ES q={qv:.3f}"
        bcol = PALETTE["red_strong"]
    else:
        badge = f"ES p={pv:.2f} NS"
        bcol = PALETTE["neutral_dark"]
    ax_s.text(0.98, 0.96, badge, transform=ax_s.transAxes, ha="right", va="top",
              fontsize=7.4, fontweight="bold", color=bcol)

    if idx == 0:
        add_panel_label(ax_s, "d", x=-0.38, y=1.22, fontsize=15)
        ax_s.text(0.0, 1.24, "Individual-animal TA counts (n = 3/grp): guides FACS/sorting design",
                  transform=ax_s.transAxes, fontsize=9.9, fontweight="bold",
                  color=PALETTE["ink"], ha="left", va="bottom")

out_prefix = FIG / "Fig_TA_FAP_TierA_StateAudit"
written = finalize_figure(fig, out_prefix, formats=("png", "pdf"), dpi=300)
print("Generated:", [str(p) for p in written])
