"""
02_generate_main_figs_5_to_7_and_supp.py
Generates Nature Metabolism Unified Manuscript Main Figures 5-7 and Extended Data Figs. 1-3:
  Fig. 5: 5-muscle differential response & muscle incomplete beta-oxidation / ceramides
  Fig. 6: Serum in-range metabolites, TA myokines & adipose hypotrophy/DNL-GR mechanism
  Fig. 7: Liver bone-coupling, spatial Zone 1 vs Zone 3, hepatokines & forensic QC pancreas metabolome
  Extended Data Fig. 1 (FigS1): DESeq2 vs edgeR QL & Clean10 / Liver n=11 / vWAT n=9 sensitivity
  Extended Data Fig. 2 (FigS2): Standard limma-voom CAMERA across vWAT/TA/Liver & common n=6 audit
  Extended Data Fig. 3 (FigS3): 630-analyte serum/tissue LOD/LLOQ/ULOQ & pancreas 3-way QC audit
Strictly follows ChenLiu-1996/figures4papers house style (100% English, 300 DPI PNG + Type-42 PDF).
"""
from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches

sys.path.insert(0, r"/home/user/redraw/work")
from figures4papers_style import (
    PALETTE,
    F4P_DIV_CMAP,
    FigureStyle,
    apply_publication_style,
    despine,
    style_heatmap_axes,
    add_panel_label,
    finalize_figure,
)

ROOT = Path(r"/mnt/user-data/uploads/HN00222960/outputs")
OUT = ROOT / "Nature_Metabolism_Unified_Manuscript_2026-12-10"
FIG = Path("/home/user/redraw/out/_orig_render")
SUP = Path("/home/user/redraw/out/_orig_render")
FIG.mkdir(parents=True, exist_ok=True)
SUP.mkdir(parents=True, exist_ok=True)

apply_publication_style(FigureStyle(font_size=10.0, axes_linewidth=2.0, tick_length=5.0, lang="en", dpi=300))


# ==============================================================================
# FIGURE 5: 5-MUSCLE DIFFERENTIAL RESPONSE & MUSCLE METABOLOMICS
# ==============================================================================
def make_fig5():
    m5  = pd.read_csv(ROOT / "FiveMuscle_BoneSecretome_Axis_Analysis_2026-12-01/tables/13_Definitive_FiveMuscle_Traits_vs_BoneAxis_Master.csv")
    m4c = pd.read_csv(ROOT / "MultiOmics_Metabolome_MultiOrgan_3Cohort_Meta_2026-12-01/tables/04c_FiveMuscle_and_Blood_MetabIndicators_log2FC_OVXE_vs_OVXC.csv").set_index("Indicator")
    em5 = pd.read_csv(ROOT / "MultiOmics_Metabolome_MultiOrgan_3Cohort_Meta_2026-12-01/tables/05_SameRat_Enzyme_Metabolite_Coupling_5Muscles.csv")

    mus_order = ["Soleus", "EDL", "TA", "Gastroc", "Femoral"]
    m5 = m5.set_index("Muscle").loc[mus_order].reset_index()

    fig = plt.figure(figsize=(19.2, 11.8), facecolor="white")
    gs = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.05, 1.05], height_ratios=[1.0, 1.05],
                           wspace=0.30, hspace=0.40)

    # Panel a: Fiber-Type Composition (Stacked Myh7/2/1/4) vs 4-Axis Concordance
    ax_a = fig.add_subplot(gs[0, 0])
    xa = np.arange(len(mus_order))
    p7 = m5["Myh7_TypeI_Pct"].values
    p2 = m5["Myh2_TypeIIa_Pct"].values
    p1 = m5["Myh1_TypeIIx_Pct"].values
    p4 = m5["Myh4_TypeIIb_Pct"].values

    ax_a.bar(xa, p7, width=0.58, color=PALETTE["red_strong"], edgecolor="black", lw=1.3, label="Myh7 (Type I red)")
    ax_a.bar(xa, p2, bottom=p7, width=0.58, color=PALETTE["amber"], edgecolor="black", lw=1.3, label="Myh2 (Type IIa)")
    ax_a.bar(xa, p1, bottom=p7+p2, width=0.58, color=PALETTE["blue_secondary"], edgecolor="black", lw=1.3, label="Myh1 (Type IIx)")
    ax_a.bar(xa, p4, bottom=p7+p2+p1, width=0.58, color=PALETTE["blue_main"], edgecolor="black", lw=1.3, label="Myh4 (Type IIb white)")
    ax_a.set_xticks(xa)
    ax_a.set_xticklabels(mus_order, fontsize=9.0, fontweight="bold")
    ax_a.set_ylim(0, 118)
    ax_a.set_ylabel("Myh Transcript Share (%)", fontsize=9.2)
    ax_a.set_title("Fiber-Type Gradient Across 5 Hindlimb Muscles (R21 n = 1/grp)\n(4-Axis TA Concordance vs Myh4: OVXE/SC rho = -0.80, OE/OC -0.70)",
                   fontsize=9.9, pad=22, loc="left")
    despine(ax_a)
    ax_a.legend(loc="upper center", bbox_to_anchor=(0.48, 1.08), ncol=4, frameon=False,
                fontsize=7.6, handletextpad=0.3, columnspacing=0.6)
    for i, r in m5.iterrows():
        ax_a.text(i, 104, f"4-Ax:\n{r['Repro_4CanonAxes_Clean_SignPct']:.0f}%", ha="center", va="bottom",
                  fontsize=7.7, fontweight="bold", color=PALETTE["ink"])
    add_panel_label(ax_a, "a", x=-0.16, y=1.10, fontsize=15)

    # Panel b: Bone-Shaft Proximity & Reference Muscle Mass Scaling
    ax_b = fig.add_subplot(gs[0, 1])
    x_mass = m5["log10_Mass_mg"].values
    y_ecm  = m5["Mod_ECM_Fibrosis_OEOC"].values
    is_shaft = m5["Direct_Periosteal_Shaft"].astype(bool).values

    ax_b.axhline(0, color="black", linestyle="--", lw=1.3, zorder=0)
    lbl_offsets = {"Soleus": (0.0, 0.28), "EDL": (0.05, -0.30), "TA": (0.0, -0.34),
                   "Gastroc": (0.0, -0.34), "Femoral": (-0.04, -0.34)}
    for i, r in m5.iterrows():
        mk = "s" if is_shaft[i] else "o"
        fc = PALETTE["red_strong"] if is_shaft[i] else PALETTE["blue_main"]
        ax_b.scatter([x_mass[i]], [y_ecm[i]], marker=mk, s=110, facecolors=fc, edgecolors="black",
                     linewidths=1.6, zorder=4)
        dx, dy = lbl_offsets.get(r["Muscle"], (0.0, 0.28))
        ax_b.text(x_mass[i] + dx, y_ecm[i] + dy, f"{r['Muscle']} ({int(r['Est_Mass_mg'])} mg)",
                  ha="center", va="center", fontsize=8.4, fontweight="bold", color=PALETTE["ink"])
    # Legend proxy handles
    ax_b.scatter([], [], marker="s", s=70, facecolors=PALETTE["red_strong"], edgecolors="black", lw=1.4,
                 label="Bone-shaft muscle (TA, Femoral)")
    ax_b.scatter([], [], marker="o", s=70, facecolors=PALETTE["blue_main"], edgecolors="black", lw=1.4,
                 label="Non-shaft muscle (Soleus, EDL, Gastroc)")
    ax_b.set_xlim(x_mass.min() - 0.28, x_mass.max() + 0.30)
    ax_b.set_ylim(min(y_ecm) - 0.85, max(y_ecm) + 0.95)
    ax_b.set_xlabel("log10(Published Rat Muscle Wet Mass, mg)", fontsize=9.2)
    ax_b.set_ylabel("Periosteal ECM Module Shift (OVXE/OVXC log2FC)", fontsize=9.2)
    ax_b.set_title("Bone-Shaft Proximity & Mass Gate ECM Divergence\n(ECM vs Mass rho = -0.90; 4-Axis Score vs Mass rho = -0.80)",
                   fontsize=9.9, pad=22, loc="left")
    despine(ax_b)
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.48, 1.075), ncol=2, frameon=False, fontsize=8.0)
    add_panel_label(ax_b, "b", x=-0.16, y=1.09, fontsize=15)

    # Panel c: Incomplete Beta-Oxidation Divergence (OVXE/OVXC, n = 1/grp)
    ax_c = fig.add_subplot(gs[1, 0])
    xc = np.arange(len(mus_order))
    w = 0.36
    lcac = [m4c.loc["AC_Long_Sum", m] for m in mus_order]
    inc  = [m4c.loc["Ratio_IncompleteBetaOx_LongAC_over_C2", m] for m in mus_order]

    ax_c.bar(xc - w/2, lcac, width=w, color=PALETTE["red_strong"], edgecolor="black", lw=1.3,
             label="Long-Chain Acylcarnitine Sum")
    ax_c.bar(xc + w/2, inc,  width=w, color=PALETTE["amber"], edgecolor="black", lw=1.3, hatch="//",
             label="Incomplete Beta-Ox Ratio (LongAC / C2)")
    ax_c.axhline(0, color="black", linestyle="--", lw=1.3, zorder=0)
    for i, (v1, v2) in enumerate(zip(lcac, inc)):
        ax_c.text(i - w/2, v1 + (0.12 if v1 >= 0 else -0.14), f"{v1:+.2f}", ha="center",
                  va="bottom" if v1 >= 0 else "top", fontsize=7.6, fontweight="bold", color=PALETTE["red_strong"])
        ax_c.text(i + w/2, v2 + (0.12 if v2 >= 0 else -0.14), f"{v2:+.2f}", ha="center",
                  va="bottom" if v2 >= 0 else "top", fontsize=7.6, fontweight="bold", color="#8C5D00")
    ax_c.set_xticks(xc)
    ax_c.set_xticklabels(mus_order, fontsize=9.0, fontweight="bold")
    ax_c.set_ylim(-2.15, 3.25)
    ax_c.set_ylabel("OVXE vs OVXC Metabolite log2FC (n = 1/grp)", fontsize=9.2)
    ax_c.set_title("Red Soleus Clears Long-Chain Acylcarnitines vs White-Muscle Trapping\n(Serum C2 <LOD in OVXE; Serum LongAC sum = -0.04 log2FC)",
                   fontsize=9.9, pad=22, loc="left")
    despine(ax_c)
    ax_c.legend(loc="upper center", bbox_to_anchor=(0.48, 1.075), ncol=2, frameon=False, fontsize=8.0)
    add_panel_label(ax_c, "c", x=-0.16, y=1.09, fontsize=15)

    # Panel d: Bone-Shaft Ceramide(d18:1/18:0) & BCAA Pools + Enzyme Coupling
    ax_d = fig.add_subplot(gs[1, 1])
    cer18 = [m4c.loc["Cer_d18_1_18_0", m] for m in mus_order]
    cer_t = [m4c.loc["Ceramide_Sum", m] for m in mus_order]
    bcaa  = [m4c.loc["BCAA_Sum", m] for m in mus_order]
    wd = 0.25
    ax_d.bar(xc - wd, cer18, width=wd, color=PALETTE["violet"], edgecolor="black", lw=1.2, label="Cer(d18:1/18:0)")
    ax_d.bar(xc,      cer_t, width=wd, color=PALETTE["red_2"], edgecolor="black", lw=1.2, label="Total Ceramides")
    ax_d.bar(xc + wd, bcaa,  width=wd, color=PALETTE["teal"], edgecolor="black", lw=1.2, label="BCAA Sum (Val/Leu/Ile)")
    ax_d.axhline(0, color="black", linestyle="--", lw=1.3, zorder=0)
    for i in range(len(mus_order)):
        if mus_order[i] in ("TA", "Femoral"):
            ax_d.text(i - wd, cer18[i] + 0.08, f"{cer18[i]:+.2f}", ha="center", va="bottom",
                      fontsize=7.6, fontweight="bold", color=PALETTE["violet"])
            ax_d.text(i + wd, bcaa[i] - 0.09, f"{bcaa[i]:+.2f}", ha="center", va="top",
                      fontsize=7.6, fontweight="bold", color=PALETTE["teal"])
    ax_d.set_xticks(xc)
    ax_d.set_xticklabels(mus_order, fontsize=9.0, fontweight="bold")
    ax_d.set_ylim(-1.38, 1.45)
    ax_d.set_ylabel("Pooled-PQN OVXE vs OVXC log2FC (n = 1/grp)", fontsize=9.2)
    ax_d.set_title("Bone-Shaft Ceramide Accumulation & BCAA Depletion (TA & Femoral)\n(Within-Muscle RNA–Metabolite: Scd–MUFA/SFA rho=+1.00; Ppargc1a–C2/C0 +0.90)",
                   fontsize=9.6, pad=22, loc="left")
    despine(ax_d)
    ax_d.legend(loc="upper center", bbox_to_anchor=(0.48, 1.075), ncol=3, frameon=False, fontsize=7.9)
    ax_d.text(0.0, -0.17, "Exploratory n = 1/grp descriptive profiles; Serum Cer(d18:1/18:0) <LOD in SC (0.042 < 0.043 uM).\n"
                          "Shaft muscles (TA & Femoral) co-accumulate C18:0 ceramide while depleting BCAA pools.",
              transform=ax_d.transAxes, fontsize=7.4, color=PALETTE["subink"], va="top")
    add_panel_label(ax_d, "d", x=-0.16, y=1.09, fontsize=15)

    finalize_figure(fig, FIG / "Fig5_FiveMuscle_Differential_Response_and_Metabolomics", formats=("png", "pdf"), dpi=300)


# ==============================================================================
# FIGURE 6: SERUM METABOLITES, MYOKINES & ADIPOSE HYPOTROPHY MECHANISM
# ==============================================================================
def make_fig6():
    b630 = pd.read_csv(ROOT / "Nature_Metabolism_Manuscript_2026-12-03/Statistical_Revision_2026-12-09/supplementary/Blood630_analytical_limits.csv")
    vwat_e = pd.read_csv(ROOT / "WAT_MassLoss_Mechanism_Analysis_2026-12-09/tables/02_vWAT_KeyGenes_DESeq2_edgeR_2x2.csv")
    r21_a  = pd.read_csv(ROOT / "WAT_MassLoss_Mechanism_Analysis_2026-12-09/tables/07_R21_iWAT_BAT_Fat_Descriptive_n1.csv")
    ta_lig = pd.read_csv(ROOT / "Nature_Metabolism_Manuscript_2026-12-03/Statistical_Revision_2026-12-09/supplementary/TA_ligand_candidate_screen.csv")
    v8_e = vwat_e[vwat_e["Cohort"] == "vWAT_n8"].copy()

    fig = plt.figure(figsize=(19.6, 12.6), facecolor="white")
    gs = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.05, 1.08], height_ratios=[1.0, 1.06],
                           wspace=0.30, hspace=0.42)

    # Panel a: In-Range Serum Kynurenine & 5 Conjugated Bile Acids + TA Myokines
    sub_a = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0, 0], width_ratios=[0.95, 1.15], wspace=0.38)
    ax_a1 = fig.add_subplot(sub_a[0, 0])
    kyn_row = b630[b630["Analyte"] == "Kynurenine"].iloc[0]
    k_vals = [kyn_row["Blood_SC_uM"], kyn_row["Blood_SE_uM"], kyn_row["Blood_OVXC_uM"], kyn_row["Blood_OVXE_uM"]]
    k_cols = [PALETTE["blue_light"], PALETTE["blue_secondary"], PALETTE["red_2"], PALETTE["red_strong"]]
    ax_a1.bar(range(4), k_vals, width=0.62, color=k_cols, edgecolor="black", lw=1.4, zorder=3)
    for i, v in enumerate(k_vals):
        ax_a1.text(i, v + 0.18, f"{v:.2f}", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    ax_a1.set_xticks(range(4))
    ax_a1.set_xticklabels(["SC", "SE", "OC", "OE"], fontsize=8.6, fontweight="bold")
    ax_a1.set_ylim(0, 6.7)
    ax_a1.set_ylabel("Serum Kynurenine (µM)", fontsize=9.0)
    ax_a1.set_title("In-Range Serum Kynurenine\n(4/4 within LLOQ–ULOQ; n=1/grp)", fontsize=9.4, pad=8, loc="left")
    despine(ax_a1)
    add_panel_label(ax_a1, "a", x=-0.28, y=1.08, fontsize=15)

    ax_a2 = fig.add_subplot(sub_a[0, 1])
    ba_list = ["GCA", "TMCA", "TCDCA", "TDCA", "TCA"]
    ba_sub = b630[b630["Analyte"].isin(ba_list)].set_index("Analyte").loc[ba_list]
    ba_lfc = np.log2(ba_sub["Blood_OVXE_uM"].values / ba_sub["Blood_SC_uM"].values)
    # Also include 4 key TA-enriched secreted DEGs below
    ta_pick = ["Wnt16", "Nppc", "Fndc5", "Pla2g2c"]
    ta_sub = ta_lig[ta_lig["Gene_Symbol"].isin(ta_pick)].set_index("Gene_Symbol").loc[ta_pick]
    comb_lbls = [f"Serum {x}" for x in ba_list] + [f"TA {x}*" for x in ta_pick]
    comb_vals = np.concatenate([ba_lfc, ta_sub["TA_OESC_lfc"].values])
    ya2 = np.arange(len(comb_lbls))
    c_a2 = [PALETTE["red_strong"] if v > 0 else PALETTE["blue_main"] for v in comb_vals]
    ax_a2.barh(ya2, comb_vals, height=0.66, color=c_a2, edgecolor="black", lw=1.2, zorder=3)
    ax_a2.axvline(0, color="black", linestyle="--", lw=1.2)
    ax_a2.axhline(4.5, color=PALETTE["neutral_dark"], linestyle=":", lw=1.1)
    for i, v in enumerate(comb_vals):
        ax_a2.text(v + (0.10 if v >= 0 else -0.10), i, f"{v:+.2f}", va="center",
                   ha="left" if v >= 0 else "right", fontsize=7.5, fontweight="bold")
    ax_a2.set_yticks(ya2)
    ax_a2.set_yticklabels(comb_lbls, fontsize=8.0, fontweight="bold")
    ax_a2.set_xlim(-4.3, 3.2)
    ax_a2.set_xlabel("OVXE vs SC log2FC", fontsize=9.0)
    ax_a2.set_title("In-Range Bile Acids & TA Myokines\n(*TA DESeq2 q<0.05; 7/8 Slc22a5 down)", fontsize=9.4, pad=8, loc="left")
    despine(ax_a2)

    # Panel b: vWAT (n = 8) OVX Lipogenesis vs Ethanol 2nd-Hit Reversal (DESeq2)
    ax_b = fig.add_subplot(gs[0, 1])
    rev_g = ["Scd", "Scd2", "Fasn", "Elovl6", "Acaca", "Agt", "Fkbp5", "Zbtb16", "Pik3r1", "Tsc22d3",
             "Angptl4", "Pdk4", "Pnpla2", "Abhd5"]
    rg_p = list(reversed(rev_g))
    yb = np.arange(len(rg_p))
    hb = 0.36
    oc_l, oc_q, eo_l, eo_q, eo_p = [], [], [], [], []
    for g in rg_p:
        r1 = v8_e[(v8_e["Gene"] == g) & (v8_e["Contrast"] == "OVXC_vs_SC")].iloc[0]
        r2 = v8_e[(v8_e["Gene"] == g) & (v8_e["Contrast"] == "OVXE_vs_OVXC")].iloc[0]
        oc_l.append(r1["DESeq2_log2FC"]); oc_q.append(r1["DESeq2_q"])
        eo_l.append(r2["DESeq2_log2FC"]); eo_q.append(r2["DESeq2_q"]); eo_p.append(r2["DESeq2_p"])

    ax_b.barh(yb + hb/2, oc_l, height=hb, color=PALETTE["blue_secondary"], edgecolor="black", lw=1.2,
              label="OVXC vs SC (OVX effect)")
    ax_b.barh(yb - hb/2, eo_l, height=hb, color=PALETTE["red_strong"], edgecolor="black", lw=1.2,
              label="OVXE vs OVXC (Ethanol 2nd-hit)")
    ax_b.axvline(0, color="black", linestyle="--", lw=1.3, zorder=0)
    ax_b.axhline(3.5, color=PALETTE["neutral_dark"], linestyle=":", lw=1.1)
    ax_b.axhline(8.5, color=PALETTE["neutral_dark"], linestyle=":", lw=1.1)
    for i in range(len(rg_p)):
        if oc_q[i] < 0.05:
            ax_b.text(oc_l[i] + (0.07 if oc_l[i] >= 0 else -0.07), i + hb/2, "*", va="center",
                      ha="left" if oc_l[i] >= 0 else "right", fontsize=9.8, fontweight="bold", color=PALETTE["blue_main"])
        if eo_q[i] < 0.05:
            ax_b.text(eo_l[i] + (0.07 if eo_l[i] >= 0 else -0.07), i - hb/2, "*", va="center",
                      ha="left" if eo_l[i] >= 0 else "right", fontsize=9.8, fontweight="bold", color=PALETTE["red_strong"])
        elif eo_p[i] < 0.05:
            ax_b.text(eo_l[i] + (0.07 if eo_l[i] >= 0 else -0.07), i - hb/2, "†", va="center",
                      ha="left" if eo_l[i] >= 0 else "right", fontsize=8.8, fontweight="bold", color=PALETTE["red_strong"])
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels(rg_p, fontsize=8.6, fontweight="bold", style="italic")
    ax_b.set_xlim(-2.65, 2.85)
    ax_b.set_xlabel("Clean vWAT (n = 8) DESeq2 log2 Fold Change", fontsize=9.2)
    ax_b.set_title("WAT Mass-Loss Mechanism: Ethanol Reverses OVX DNL & Activates GR/Lipolysis",
                   fontsize=9.9, pad=22, loc="left")
    despine(ax_b)
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.48, 1.075), ncol=2, frameon=False, fontsize=8.2)
    ax_b.text(2.78, 11.2, "DNL\ncrash", ha="right", va="center", fontsize=7.9, fontweight="bold", color=PALETTE["blue_main"])
    ax_b.text(2.78, 6.0, "GR &\nPI3K brake", ha="right", va="center", fontsize=7.9, fontweight="bold", color=PALETTE["red_strong"])
    ax_b.text(2.78, 1.4, "Lipolysis /\nLPL block", ha="right", va="center", fontsize=7.9, fontweight="bold", color=PALETTE["subink"])
    add_panel_label(ax_b, "b", x=-0.16, y=1.09, fontsize=15)

    # Panel c: Supported vs Ruled-Out vWAT Mass-Loss Drivers (OVXE vs SC Forest)
    ax_c = fig.add_subplot(gs[1, 0])
    fg = [
        ("Mfap4", PALETTE["teal"]), ("Retn", PALETTE["amber"]), ("Serpine2", PALETTE["teal"]),
        ("Zbtb16", PALETTE["red_strong"]), ("Agt", PALETTE["red_strong"]), ("Tsc22d3", PALETTE["red_strong"]),
        ("Fkbp5", PALETTE["red_strong"]), ("Ctgf", PALETTE["teal"]),
        ("Pparg", PALETTE["neutral_dark"]), ("Cebpa", PALETTE["neutral_dark"]),
        ("Plin1", PALETTE["neutral_dark"]), ("Adipoq", PALETTE["neutral_dark"]),
        ("Casp3", PALETTE["neutral_dark"]), ("Bax", PALETTE["neutral_dark"]), ("Cpt1a", PALETTE["neutral_dark"]),
    ]
    fg_p = list(reversed(fg))
    yc = np.arange(len(fg_p))
    ax_c.axvline(0, color="black", linestyle="--", lw=1.3, zorder=0)
    ax_c.axhline(6.5, color=PALETTE["neutral_dark"], linestyle=":", lw=1.1)
    for i, (g, col) in enumerate(fg_p):
        r = v8_e[(v8_e["Gene"] == g) & (v8_e["Contrast"] == "OVXE_vs_SC")].iloc[0]
        lfc, lo, hi, qv = r["DESeq2_log2FC"], r["Wald_CI95_low"], r["Wald_CI95_high"], r["DESeq2_q"]
        ax_c.plot([lo, hi], [i, i], color=col, lw=2.1, zorder=2)
        ax_c.scatter([lfc], [i], marker="s" if qv < 0.05 else "o", s=54,
                     facecolors=col if qv < 0.05 else "white", edgecolors="black", lw=1.3, zorder=3)
        if qv < 0.05:
            ax_c.text(hi + 0.08, i, f"q={qv:.1e}" if qv < 0.001 else f"q={qv:.3f}",
                      va="center", ha="left", fontsize=7.6, fontweight="bold", color=col)
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([x[0] for x in fg_p], fontsize=8.5, fontweight="bold", style="italic")
    ax_c.set_xlim(-1.05, 3.65)
    ax_c.set_xlabel("Clean vWAT (n = 8) OVXE vs SC DESeq2 log2FC ± 95% CI", fontsize=9.2)
    ax_c.set_title("Adipocyte Hypotrophy (Not Cell Death/Browning); Intact Adipoq mRNA\n(Matches Wet-Lab WAT Mass Drop & Serum HMW Down / Total Up Adiponectin)",
                   fontsize=9.6, pad=10, loc="left")
    despine(ax_c)
    ax_c.text(3.58, 10.5, "GR / ECM / Retn\n(DESeq2 q<0.05)", ha="right", va="center",
              fontsize=7.9, fontweight="bold", color=PALETTE["red_strong"])
    ax_c.text(3.58, 3.0, "Identity, Apoptosis\n& FAO Flat (NS)", ha="right", va="center",
              fontsize=7.9, fontweight="bold", color=PALETTE["neutral_dark"])
    ax_c.text(0.0, -0.17, "vWAT Ucp1 (+4.00, baseMean=9.5, q=0.874) is low-count NS; Col1a1/Col3a1 NS.\n"
                          "In-house wet-lab confirms WAT mass/BW drop & Serum HMW down / Total up adiponectin (raw ledger pending).",
              transform=ax_c.transAxes, fontsize=7.3, color=PALETTE["subink"], va="top")
    add_panel_label(ax_c, "c", x=-0.16, y=1.07, fontsize=15)

    # Panel d: Cross-Depot Adipose Consistency (vWAT n=8 vs R21 iWAT & BAT n=1 descriptive)
    ax_d = fig.add_subplot(gs[1, 1])
    dep_g = ["Scd", "Scd2", "Fasn", "Acaca", "Fkbp5", "Tsc22d3", "Zbtb16", "Dio2", "Ucp1", "Prdm16"]
    xd = np.arange(len(dep_g))
    wd = 0.26
    vw_v, iw_v, bt_v = [], [], []
    for g in dep_g:
        vw_row = v8_e[(v8_e["Gene"] == g) & (v8_e["Contrast"] == "OVXE_vs_OVXC")]
        # Mask low-count NS vWAT Ucp1 so we don't plot noisy low-count bar (Rule 3!)
        if g == "Ucp1":
            vw_v.append(np.nan)
        else:
            vw_v.append(vw_row.iloc[0]["DESeq2_log2FC"] if len(vw_row) else np.nan)
        rr = r21_a[r21_a["Gene"] == g]
        iw_v.append(rr.iloc[0]["R21_iWAT_OVXE_vs_OVXC_log2FC"] if len(rr) else np.nan)
        bt_v.append(rr.iloc[0]["R21_BAT_OVXE_vs_SC_log2FC"] if len(rr) else np.nan)

    ax_d.bar(xd - wd, np.nan_to_num(vw_v, nan=0.0), width=wd, color=PALETTE["red_strong"], edgecolor="black", lw=1.2,
             label="vWAT n=8 (OVXE/OVXC)")
    ax_d.bar(xd,      np.nan_to_num(iw_v, nan=0.0), width=wd, color=PALETTE["amber"], edgecolor="black", lw=1.2, hatch="//",
             label="R21 iWAT n=1* (OVXE/OVXC)")
    ax_d.bar(xd + wd, np.nan_to_num(bt_v, nan=0.0), width=wd, color=PALETTE["blue_secondary"], edgecolor="black", lw=1.2, hatch="..",
             label="R21 BAT n=1* (OVXE/SC)")
    ax_d.axhline(0, color="black", linestyle="--", lw=1.2)
    ax_d.axvline(3.5, color=PALETTE["neutral_dark"], linestyle=":", lw=1.1)
    ax_d.axvline(6.5, color=PALETTE["neutral_dark"], linestyle=":", lw=1.1)
    # Mark ND / low-ct explicitly on Ucp1
    ax_d.text(8 - wd, 0.35, "low-ct", ha="center", va="bottom", fontsize=6.8, rotation=90, color=PALETTE["neutral_dark"], fontweight="bold")
    ax_d.text(8,      0.35, "ND",     ha="center", va="bottom", fontsize=6.8, rotation=90, color=PALETTE["neutral_dark"], fontweight="bold")

    ax_d.set_xticks(xd)
    ax_d.set_xticklabels(dep_g, fontsize=8.3, fontweight="bold", style="italic")
    ax_d.set_ylim(-10.0, 4.6)
    ax_d.set_ylabel("log2 Fold Change", fontsize=9.2)
    ax_d.set_title("Cross-Depot DNL Shutdown & GR Surge; Exploratory BAT Thermogenic Attenuation\n(*R21 hatched: n=1/grp descriptive; BAT Prdm16 +0.74 & Ppara +1.29 preserved)",
                   fontsize=9.6, pad=22, loc="left")
    despine(ax_d)
    ax_d.legend(loc="upper center", bbox_to_anchor=(0.48, 1.075), ncol=3, frameon=False, fontsize=7.7)
    ax_d.text(1.7, -9.4, "Shared DNL shutdown", ha="center", va="bottom", fontsize=7.9, fontweight="bold", color=PALETTE["blue_main"])
    ax_d.text(5.0, 3.5, "GR surge", ha="center", va="bottom", fontsize=7.9, fontweight="bold", color=PALETTE["red_strong"])
    ax_d.text(8.3, -3.4, "BAT partial\nattenuation", ha="center", va="top", fontsize=7.7, fontweight="bold", color=PALETTE["teal"])
    add_panel_label(ax_d, "d", x=-0.16, y=1.09, fontsize=15)

    finalize_figure(fig, FIG / "Fig6_Serum_Metabolites_and_Adipose_Hypotrophy_Mechanism", formats=("png", "pdf"), dpi=300)


# ==============================================================================
# FIGURE 7: EFFECT ON LIVER & PANCREAS (FORENSICALLY AUDITED)
# ==============================================================================
def make_fig7():
    pc_liv = pd.read_csv(ROOT / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04/tables/01c_SameRat_n9_MuscleAdj_Bone_to_LiverModules_PartialCorr.csv")
    z2a    = pd.read_csv(ROOT / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04/tables/02a_Liver_CellType_Zonation_GenePanel_DE.csv")
    hep    = pd.read_csv(ROOT / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04/tables/03a_Unbiased_OVXE_Liver_Hepatokines_KW0964.csv")
    p5c    = pd.read_csv(ROOT / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04/tables/05c_Pancreas_Individual_Metabolites_2x2_Classification.csv")
    kegg_p = pd.read_csv(ROOT / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04/tables/03c_Bone_Liver_Secretome_to_Pancreas_KEGG_NicheNet_ORA.csv")

    fig = plt.figure(figsize=(19.6, 12.6), facecolor="white")
    gs = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.05, 1.08], height_ratios=[1.0, 1.05],
                           wspace=0.32, hspace=0.42)

    # Panel a: Same-Rat (n = 9) Bone-to-Liver Multi-Adjusted Partial Correlations
    ax_a = fig.add_subplot(gs[0, 0])
    # Select top LocClk BH q<0.05 pairs (audited 11 pairs!)
    top_bl = pc_liv[pc_liv["LocClk_BH_q"] < 0.05].sort_values("LocClk_p", ascending=True).head(11).iloc[::-1].copy()
    ya = np.arange(len(top_bl))
    r_lc = top_bl["LocClk_r"].values
    cols_a = [PALETTE["red_strong"] if v > 0 else PALETTE["blue_main"] for v in r_lc]
    ax_a.barh(ya, r_lc, height=0.66, color=cols_a, edgecolor="black", lw=1.3, zorder=3)
    ax_a.axvline(0, color="black", linestyle="--", lw=1.3, zorder=0)
    for i, (_, r) in enumerate(top_bl.iterrows()):
        v = r["LocClk_r"]
        ax_a.text(v + (0.03 if v >= 0 else -0.03), i, f"{v:+.2f} (q={r['LocClk_BH_q']:.3f})", va="center",
                  ha="left" if v >= 0 else "right", fontsize=7.4, fontweight="bold", color=PALETTE["ink"])
    lbls_a = [f"{r['Bone_Ligand']} -> {str(r['Liver_Module_NoLR']).replace('_NoLR','').replace('_',' ')[:22]}"
              for _, r in top_bl.iterrows()]
    ax_a.set_yticks(ya)
    ax_a.set_yticklabels(lbls_a, fontsize=8.0, fontweight="bold")
    ax_a.set_xlim(-1.42, 1.48)
    ax_a.set_xlabel("Same-Rat Partial Pearson r (Local + Clock Adjusted; n = 9 rats)", fontsize=9.1)
    ax_a.set_title("Bone-to-Liver Same-Rat Coupling (28/33 Ligands Bone-Enriched)\n(11/264 Module Pairs Pass Local+Clock BH q<0.05; Postn NicheNet q=0.044)",
                   fontsize=9.6, pad=10, loc="left")
    despine(ax_a)
    ax_a.text(0.0, -0.16, "SNP-matched n = 9 (SC=3, SE=3, OVXC=1, OVXE=2; df=5); driven primarily by between-group covariance\n"
                          "(within-group sensitivity 0/264 BH). Liver NicheNet shows 13/24-ligand polarity shift in OVXE/OVXC.",
              transform=ax_a.transAxes, fontsize=7.3, color=PALETTE["subink"], va="top")
    add_panel_label(ax_a, "a", x=-0.30, y=1.07, fontsize=15)

    # Panel b: Spatial Reference-Guided Hepatic Zone 1 vs Zone 3 Asymmetry (DESeq2 n=12)
    ax_b = fig.add_subplot(gs[0, 1])
    z1_genes = ["Sds", "Gpt", "Gls2", "Asl", "Ass1", "Cps1", "Arg1", "Fbp1"]
    z3_genes = ["Glul", "Axin2", "Cyp2e1", "Cyp1a2", "Oat", "Tbx3"]
    gh_genes = ["Lifr", "Prlr", "Socs2", "Klb", "Ghr", "Esr1"]
    pick_b = z1_genes + z3_genes + gh_genes
    # Pull from z2a + fallback for Esr1 from verified Liver audit (-0.22, q=0.721)
    z_map = z2a.drop_duplicates("Gene").set_index("Gene")
    b_rows = []
    for g in pick_b:
        if g in z_map.index:
            b_rows.append((g, float(z_map.loc[g, "OVXE_vs_SC_lfc"]), float(z_map.loc[g, "OVXE_vs_SC_q"])))
        elif g == "Esr1":
            b_rows.append(("Esr1", -0.22, 0.721))
    bdf = pd.DataFrame(b_rows, columns=["Gene", "lfc", "q"]).iloc[::-1].reset_index(drop=True)
    yb = np.arange(len(bdf))
    disp_b = np.clip(bdf["lfc"].values, -4.5, 4.0)
    cols_b = []
    for _, r in bdf.iterrows():
        if r["q"] < 0.05:
            cols_b.append(PALETTE["red_strong"] if r["lfc"] > 0 else PALETTE["blue_main"])
        else:
            cols_b.append(PALETTE["neutral"])
    ax_b.barh(yb, disp_b, height=0.68, color=cols_b, edgecolor="black", lw=1.2, zorder=3)
    ax_b.axvline(0, color="black", linestyle="--", lw=1.3, zorder=0)
    ax_b.axhline(5.5, color=PALETTE["neutral_dark"], linestyle=":", lw=1.1)
    ax_b.axhline(11.5, color=PALETTE["neutral_dark"], linestyle=":", lw=1.1)
    for i, r in bdf.iterrows():
        if r["Gene"] == "Sds":
            ax_b.text(3.92, i, "+6.21* (74x) ", va="center", ha="right", fontsize=7.4, fontweight="bold", color="white")
        elif r["q"] < 0.05:
            x_t = disp_b[i] + (0.08 if disp_b[i] >= 0 else -0.08)
            ax_b.text(x_t, i, f"{r['lfc']:+.2f}*", va="center", ha="left" if disp_b[i] >= 0 else "right",
                      fontsize=7.3, fontweight="bold", color=PALETTE["ink"])
        elif r["Gene"] in ("Esr1", "Glul", "Cyp2e1"):
            ax_b.text(max(disp_b[i], 0) + 0.08, i, "NS", va="center", ha="left", fontsize=7.2, color=PALETTE["neutral_dark"])

    ax_b.set_yticks(yb)
    ax_b.set_yticklabels(bdf["Gene"], fontsize=8.0, fontweight="bold", style="italic")
    ax_b.set_xlim(-5.1, 4.95)
    ax_b.set_xlabel("Macrogen Liver DESeq2 log2FC (OVXE vs SC; 1,754 DEGs)", fontsize=9.1)
    ax_b.set_title("Asymmetric Zone 1 Periportal Surge vs Flat Zone 3 & GH–STAT5 Collapse\n(Additive OVX+EtOH; Pre-Failure: Alb/Apob Intact; Esr1 NS)",
                   fontsize=9.6, pad=10, loc="left")
    despine(ax_b)
    ax_b.text(4.88, 15.5, "Zone 1\nPeriportal\n(q=0.022)", ha="right", va="center", fontsize=7.7, fontweight="bold", color=PALETTE["red_strong"])
    ax_b.text(4.88, 8.5, "Zone 3\nPericentral\n(NS)", ha="right", va="center", fontsize=7.7, fontweight="bold", color=PALETTE["neutral_dark"])
    ax_b.text(4.88, 2.5, "GH–STAT5\nReceptors\n(q=0.008)", ha="right", va="center", fontsize=7.7, fontweight="bold", color=PALETTE["blue_main"])
    add_panel_label(ax_b, "b", x=-0.16, y=1.07, fontsize=15)

    # Panel c: Unbiased 131 OVXE Liver Hepatokines (Additive Polarization + Second-Hit Shifts)
    ax_c = fig.add_subplot(gs[1, 0])
    hep_pick = ["Spp1", "Enpp2", "Serpinb1a", "Apoe", "Ahsg", "Ctgf", "Gdf2",
                "Inhba", "Manf", "Gas6", "Prg4", "Nucb2", "Angptl4", "Fgf21"]
    h_map = hep.drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")
    h_sub = h_map.loc[[g for g in hep_pick if g in h_map.index]].iloc[::-1]
    yc = np.arange(len(h_sub))
    hc = 0.36
    ax_c.barh(yc + hc/2, h_sub["OVXC_vs_SC_lfc"], height=hc, color=PALETTE["neutral"], edgecolor="black", lw=1.1,
              label="OVXC vs SC (OVX effect)")
    ax_c.barh(yc - hc/2, h_sub["log2FoldChange"], height=hc,
              color=[PALETTE["red_strong"] if v > 0 else PALETTE["blue_main"] for v in h_sub["log2FoldChange"]],
              edgecolor="black", lw=1.2, label="OVXE vs SC (Cumulative 2-Hit)")
    ax_c.axvline(0, color="black", linestyle="--", lw=1.3, zorder=0)
    for i, (g, r) in enumerate(h_sub.iterrows()):
        v = r["log2FoldChange"]
        tag = "†2nd-hit" if g in ("Prg4", "Ctgf") else ("*" if r["padj"] < 0.05 else "NS")
        if g == "Ctgf":
            tag = "OE/OC* (ES NS)"
        ax_c.text(v + (0.08 if v >= 0 else -0.08), i - hc/2, tag, va="center",
                  ha="left" if v >= 0 else "right", fontsize=7.3, fontweight="bold",
                  color=PALETTE["red_strong"] if v > 0 else PALETTE["blue_main"])
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels(h_sub.index, fontsize=8.4, fontweight="bold", style="italic")
    ax_c.set_xlim(-3.9, 2.75)
    ax_c.set_xlabel("Macrogen Liver DESeq2 log2FC (UniProt KW-0964 Screen)", fontsize=9.1)
    ax_c.set_title("131 Altered Hepatokines: Insulin-Resistance Up vs Beta-Cell Protective Loss\n(92% Liver Enzyme–Metabolite Concordance; #1 Blood Bridge in OVXE/OVXC)",
                   fontsize=9.6, pad=22, loc="left")
    despine(ax_c)
    ax_c.legend(loc="upper center", bbox_to_anchor=(0.48, 1.075), ncol=2, frameon=False, fontsize=8.0)
    ax_c.text(0.0, -0.17, "Additive OVX+EtOH polarization (58.5% OVX + 36.4% EtOH + 3.7% Int); Prg4 & Ctgf pass OVXE/OVXC q<0.05.\n"
                          "Opposite hepatic lipogenesis (Srebf1 +1.37*, Fasn +1.08*, Vldlr +1.67*) vs WAT DNL shutdown.",
              transform=ax_c.transAxes, fontsize=7.3, color=PALETTE["subink"], va="top")
    add_panel_label(ax_c, "c", x=-0.16, y=1.09, fontsize=15)

    # Panel d: Forensic QC Pancreas Metabolomics (High-Confidence >=LOD/LLOQ ONLY!) + KEGG Convergence
    ax_d = fig.add_subplot(gs[1, 1])
    # Strictly plot audited high-confidence >=LOD/LLOQ pancreatic metabolites (ZERO <LLOQ Kyn or <LOD C3/C5!)
    p_hi = [
        ("lysoPC a C18:2",    "Ethanol: lysoPC(18:2) [4/4 >=LOD]"),
        ("lysoPC a C20:4",    "Ethanol: lysoPC(20:4) [4/4 >=LOD]"),
        ("AABA",              "Ethanol: AABA (GSH turnover) [4/4]"),
        ("PC aa C36:4",       "Ethanol: PC aa(36:4) [4/4 >=LOD]"),
        ("alpha-AAA",         "Ethanol: alpha-AAA [4/4 >=LLOQ]"),
        ("HexCer(d18:1/24:1)","OVXE 2-Hit: HexCer(24:1) [4/4]"),
        ("HexCer(d18:1/24:0)","OVXE 2-Hit: HexCer(24:0) [4/4]"),
        ("C14",               "OVXE 2-Hit: C14 acylcarn. [4/4]"),
        ("Cys",               "OVXE 2-Hit: Cysteine (GSH) [4/4]"),
    ]
    pmap = p5c.drop_duplicates("Analyte").set_index("Analyte")
    p_rows = []
    for k, lbl in p_hi:
        if k in pmap.index:
            p_rows.append((lbl, float(pmap.loc[k, "SE_vs_SC"]), float(pmap.loc[k, "OVXE_vs_SC"]), float(pmap.loc[k, "OVXE_vs_OVXC"])))
    pdf = pd.DataFrame(p_rows, columns=["Label", "SE_SC", "OE_SC", "OE_OC"]).iloc[::-1].reset_index(drop=True)
    yd = np.arange(len(pdf))
    hd = 0.26
    ax_d.barh(yd + hd, pdf["SE_SC"], height=hd, color=PALETTE["blue_secondary"], edgecolor="black", lw=1.1, label="SE vs SC (Ethanol main)")
    ax_d.barh(yd,      pdf["OE_OC"], height=hd, color=PALETTE["amber"], edgecolor="black", lw=1.1, label="OVXE vs OVXC (2nd-hit)")
    ax_d.barh(yd - hd, pdf["OE_SC"], height=hd, color=PALETTE["red_strong"], edgecolor="black", lw=1.2, label="OVXE vs SC (Two-hit)")
    ax_d.axvline(0, color="black", linestyle="--", lw=1.3, zorder=0)
    ax_d.axhline(3.5, color=PALETTE["neutral_dark"], linestyle=":", lw=1.1)
    for i, r in pdf.iterrows():
        v = r["OE_SC"]
        ax_d.text(v + (0.09 if v >= 0 else -0.09), i - hd, f"{v:+.2f}", va="center",
                  ha="left" if v >= 0 else "right", fontsize=7.4, fontweight="bold", color=PALETTE["ink"])
    ax_d.set_yticks(yd)
    ax_d.set_yticklabels(pdf["Label"], fontsize=7.9, fontweight="bold")
    ax_d.set_xlim(-3.2, 3.6)
    ax_d.set_xlabel("Forensic Robust-PQN Pancreas log2FC (Exploratory n = 1/grp)", fontsize=9.1)
    ax_d.set_title("Forensic QC Pancreas Metabolomics (High-Confidence >=LOD/LLOQ Only)\n(Ethanol PLA2 Hydrolysis + OVXE Cysteine -63% & HexCer Accumulation)",
                   fontsize=9.5, pad=22, loc="left")
    despine(ax_d)
    ax_d.legend(loc="upper center", bbox_to_anchor=(0.48, 1.075), ncol=3, frameon=False, fontsize=7.6)
    ax_d.text(0.0, -0.17, "Pancreas RNA excluded (RIN 1.8-2.4); <LLOQ Pancreas Kyn & <LOD C3/C5 withheld (Extended Data Fig. 3).\n"
                          "Bone/Liver NicheNet KEGG converges on Sphingolipid (Dlk1 5.0x), Insulin Resistance (Ahsg/Nucb2) & MODY.",
              transform=ax_d.transAxes, fontsize=7.3, color=PALETTE["subink"], va="top")
    add_panel_label(ax_d, "d", x=-0.34, y=1.09, fontsize=15)

    finalize_figure(fig, FIG / "Fig7_Liver_Zonation_Hepatokines_and_Pancreas_Metabolome", formats=("png", "pdf"), dpi=300)


# ==============================================================================
# EXTENDED DATA FIG. 1 (FigS1): DESeq2 vs edgeR QL & CLEAN-COHORT SENSITIVITY
# ==============================================================================
def make_figs1():
    s_rna = pd.read_csv(ROOT / "Nature_Metabolism_Manuscript_2026-12-03/Statistical_Revision_2026-12-09/supplementary/RNA_method_sensitivity.csv")
    s_wat = pd.read_csv(ROOT / "WAT_MassLoss_Mechanism_Analysis_2026-12-09/tables/06_Global_DESeq2_edgeR_MethodSensitivity.csv")

    fig = plt.figure(figsize=(18.5, 10.6), facecolor="white")
    gs = gridspec.GridSpec(2, 2, figure=fig, wspace=0.30, hspace=0.42)

    # Panel a: OVXE/SC DESeq2 vs edgeR QL DEG counts across all replicated cohorts
    ax_a = fig.add_subplot(gs[0, 0])
    cohorts = [
        ("Whole Bone (n=12)",  244,  2, 0.9910),
        ("TA Muscle (n=12)",   931,  7, 0.9998),
        ("vWAT Clean (n=8)",   213,  0, 0.9965),
        ("vWAT Sens. (n=9)",   141,  0, 0.9949),
        ("Liver Libs (n=12)", 1754,725, 0.9998),
        ("Liver Rats (n=11)", 1568,548, 0.9998),
        ("Liver Clean10",     1591,516, 0.9995),
    ]
    ya = np.arange(len(cohorts))
    ha = 0.36
    d_cnt = [c[1] for c in cohorts]
    e_cnt = [c[2] for c in cohorts]
    ax_a.barh(ya + ha/2, d_cnt, height=ha, color=PALETTE["blue_main"], edgecolor="black", lw=1.3, label="DESeq2 (primary, BH q<0.05)")
    ax_a.barh(ya - ha/2, e_cnt, height=ha, color=PALETTE["amber"], edgecolor="black", lw=1.3, label="edgeR QL (conservative sensitivity)")
    for i, (nm, dc, ec, rh) in enumerate(cohorts):
        ax_a.text(dc + 25, i + ha/2, f"{dc:,} (rho={rh:.4f})", va="center", ha="left", fontsize=7.8, fontweight="bold", color=PALETTE["blue_main"])
        ax_a.text(ec + 25, i - ha/2, f"{ec:,}", va="center", ha="left", fontsize=7.8, fontweight="bold", color="#8C5D00")
    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([c[0] for c in cohorts], fontsize=8.6, fontweight="bold")
    ax_a.set_xlim(0, 2380)
    ax_a.set_xlabel("Genome-Wide OVXE vs SC DEGs at BH q < 0.05", fontsize=9.2)
    ax_a.set_title("Cross-Engine Sensitivity: DESeq2 vs edgeR QL Across All Replicated Tissues\n(High Transcriptome-Wide Rank Concordance: Spearman rho = 0.991–0.9998)",
                   fontsize=9.8, pad=22, loc="left")
    despine(ax_a)
    ax_a.legend(loc="upper center", bbox_to_anchor=(0.48, 1.075), ncol=2, frameon=False, fontsize=8.0)
    add_panel_label(ax_a, "a", x=-0.26, y=1.09, fontsize=15)

    # Panel b: Spearman rho across ALL 5 contrasts per tissue
    ax_b = fig.add_subplot(gs[0, 1])
    cons = ["OVXC_vs_SC", "SE_vs_SC", "OVXE_vs_OVXC", "OVXE_vs_SC", "Interaction"]
    con_lbls = ["OVXC/SC", "SE/SC", "OVXE/OC", "OVXE/SC", "Interact."]
    xb = np.arange(len(cons))
    series = [
        ("WholeBone_n12", s_rna, "Tissue", PALETTE["blue_main"], "o"),
        ("TA_n12",        s_rna, "Tissue", PALETTE["red_strong"], "s"),
        ("vWAT_n8",       s_rna, "Tissue", PALETTE["teal"], "^"),
        ("Liver_n11_unique_rats", s_wat, "Cohort", PALETTE["amber"], "D"),
    ]
    for name, df_s, col_k, col, mk in series:
        sub = df_s[df_s[col_k] == name].set_index("Contrast").loc[cons]
        ax_b.plot(xb, sub["log2FC_Spearman"].values, marker=mk, ms=7.5, lw=2.2, color=col,
                  markeredgecolor="black", markeredgewidth=1.2, label=name.replace("_", " "))
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels(con_lbls, fontsize=8.8, fontweight="bold")
    ax_b.set_ylim(0.980, 1.003)
    ax_b.set_ylabel("DESeq2 vs edgeR QL log2FC Spearman rho", fontsize=9.2)
    ax_b.set_title("Whole-Transcriptome Effect-Size Concordance Across 2x2 Contrasts\n(All 20 Tissue x Contrast Pairs Exceed rho = 0.987)",
                   fontsize=9.8, pad=22, loc="left")
    despine(ax_b)
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.48, 1.075), ncol=2, frameon=False, fontsize=8.0)
    add_panel_label(ax_b, "b", x=-0.16, y=1.09, fontsize=15)

    # Panel c: Liver 2x2 Additive Decomposition (58.5% OVX + 36.4% EtOH + 3.7% Interaction)
    ax_c = fig.add_subplot(gs[1, 0])
    shares = [58.5, 36.4, 3.7]
    slbls = ["OVX Main\nEffect Share", "Ethanol Main\nEffect Share", "2x2 Interaction\nShare (5 DEGs)"]
    scols = [PALETTE["red_2"], PALETTE["blue_secondary"], PALETTE["neutral_dark"]]
    bars_c = ax_c.bar(range(3), shares, width=0.56, color=scols, edgecolor="black", lw=1.5)
    for i, v in enumerate(shares):
        ax_c.text(i, v + 1.8, f"{v:.1f}%", ha="center", va="bottom", fontsize=9.5, fontweight="bold")
    ax_c.set_xticks(range(3))
    ax_c.set_xticklabels(slbls, fontsize=9.0, fontweight="bold")
    ax_c.set_ylim(0, 74)
    ax_c.set_ylabel("Median Effect-Size Share (% of 1,752 Liver DEGs)", fontsize=9.2)
    ax_c.set_title("Hepatic Remodeling Is Primarily Additive (Not Super-Additive Synergy)\n(Only 5/22,453 Official Interaction DEGs; 0/10 Cell Panels Int p<0.05)",
                   fontsize=9.8, pad=10, loc="left")
    despine(ax_c)
    add_panel_label(ax_c, "c", x=-0.16, y=1.07, fontsize=15)

    # Panel d: Cohort Deduplication & Outlier Exclusion Transparency Table
    ax_d = fig.add_subplot(gs[1, 1])
    ax_d.axis("off")
    add_panel_label(ax_d, "d", x=-0.04, y=1.03, fontsize=15)
    ax_d.text(0.0, 0.99, "Forensic Cohort Audit & Sample-Exclusion Ledger", fontsize=10.2, fontweight="bold", va="top")
    lines = [
        ("Whole Bone (n=12)", "3/3/3/3 unique rats; continuous muscle133_z covariate adjustment."),
        ("TA Muscle (n=12)",  "3/3/3/3 unique rats; 931 DESeq2 vs 7 edgeR QL OVXE/SC DEGs."),
        ("vWAT Clean (n=8)",  "3/1/2/2 rats; excludes 5F2-24/26/211 (muscle) & 5F2-27 (SNP mismatch)."),
        ("vWAT Sens. (n=9)",  "3/1/3/2 retaining 5F2-27 as sensitivity only (124 shared OVXE/SC DEGs)."),
        ("Liver Libs (n=12)", "Liver-7 & Liver-8 share Genetic_Rat_ID Rat_OVXC_01 (technical dup)."),
        ("Liver Rats (n=11)", "Merging Rat_OVXC_01 confirms 1,568 DESeq2 / 548 edgeR OVXE/SC DEGs."),
        ("Liver Clean10",     "Excludes Liver-7/8 -> SC=3, SE=3, OVXC=1, OVXE=3 (1,456 shared; 0 flips)."),
        ("R21 Clean Liver",   "Strictly n = 2 libraries (SC #390 vs OVXC #401; OVXE swapped, SE mixed)."),
        ("R21 Pancreas RNA",  "Excluded from RNA analysis (RIN 1.8-2.4, 76-99.6% chrM autolysis)."),
        ("Osteoclast XLSX",   "Conflicting 390-405 group labels on disk kept strictly excluded."),
    ]
    y0 = 0.89
    for k, v in lines:
        ax_d.text(0.01, y0, f"• {k}:", fontsize=8.3, fontweight="bold", color=PALETTE["blue_main"], va="top")
        ax_d.text(0.29, y0, v, fontsize=8.1, color=PALETTE["ink"], va="top")
        y0 -= 0.088

    finalize_figure(fig, SUP / "FigS1_edgeR_QL_and_CleanCohort_Sensitivity", formats=("png", "pdf"), dpi=300)


# ==============================================================================
# EXTENDED DATA FIG. 2 (FigS2): limma-voom CAMERA & COMMON n = 6 ORGAN AUDIT
# ==============================================================================
def make_figs2():
    vw14 = pd.read_csv(ROOT / "Nature_Metabolism_Manuscript_2026-12-03/Statistical_Revision_2026-12-09/supplementary/vWAT_camera_limma.csv")
    vw8  = pd.read_csv(ROOT / "WAT_MassLoss_Mechanism_Analysis_2026-12-09/tables/01_vWAT_and_Liver_8Modules_limma_CAMERA_2x2.csv")
    ta8  = pd.read_csv(ROOT / "TA_FAP_TierA_StateAudit_2026-12-10/tables/09_TA_DESeq2Only_vs_edgeR_CAMERA_Comparison.csv")
    cn6  = pd.read_csv(ROOT / "Nature_Metabolism_Manuscript_2026-12-03/Statistical_Revision_2026-12-09/supplementary/Organ_score_partial_correlations_common_n6.csv")

    fig = plt.figure(figsize=(19.2, 11.8), facecolor="white")
    gs = gridspec.GridSpec(2, 2, figure=fig, wspace=0.34, hspace=0.42)

    # Panel a: vWAT 14-Module Standard limma-voom CAMERA (OVXE/SC -> 0/14 BH)
    ax_a = fig.add_subplot(gs[0, 0])
    s14 = vw14[vw14["Contrast"] == "OVXE_vs_SC"].copy()
    s14["SignedNLP"] = np.where(s14["Direction"] == "Up", 1, -1) * (-np.log10(s14["PValue"]))
    s14 = s14.sort_values("SignedNLP", ascending=True)
    ya = np.arange(len(s14))
    cols_a = [PALETTE["red_strong"] if v > 0 else PALETTE["blue_main"] for v in s14["SignedNLP"]]
    ax_a.barh(ya, s14["SignedNLP"], height=0.66, color=cols_a, edgecolor="black", lw=1.2)
    ax_a.axvline(0, color="black", lw=1.1)
    ax_a.axvline(-np.log10(0.05), color=PALETTE["neutral_dark"], ls="--", lw=1.2)
    ax_a.axvline(np.log10(0.05),  color=PALETTE["neutral_dark"], ls="--", lw=1.2)
    for i, (_, r) in enumerate(s14.iterrows()):
        if r["PValue"] < 0.10:
            v = r["SignedNLP"]
            ax_a.text(v + (0.06 if v >= 0 else -0.06), i, f"q={r['FDR']:.2f}", va="center",
                      ha="left" if v >= 0 else "right", fontsize=7.6, fontweight="bold")
    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([m.replace("_", " ")[:30] for m in s14["Module"]], fontsize=7.8, fontweight="bold")
    ax_a.set_xlim(-2.4, 2.4)
    ax_a.set_xlabel("Signed -log10(limma-voom CAMERA p-value)", fontsize=9.1)
    ax_a.set_title("vWAT (n = 8) 14-Module Stress/ECM CAMERA Audit (OVXE vs SC)\n(0/14 BH q<0.05; ER response p=0.019, q=0.27; ECM p=0.081, q=0.47)",
                   fontsize=9.6, pad=10, loc="left")
    despine(ax_a)
    add_panel_label(ax_a, "a", x=-0.34, y=1.07, fontsize=15)

    # Panel b: vWAT 8-Module Mass-Loss CAMERA (OVXE/OVXC -> GR/Catabolic q = 0.0297*)
    ax_b = fig.add_subplot(gs[0, 1])
    s8 = vw8[(vw8["Cohort"] == "vWAT_n8") & (vw8["Contrast"] == "OVXE_vs_OVXC")].sort_values("Signed_NegLog10P", ascending=True)
    yb = np.arange(len(s8))
    cols_b = [PALETTE["red_strong"] if q < 0.05 else (PALETTE["red_2"] if v > 0 else PALETTE["blue_secondary"])
              for q, v in zip(s8["BH_q_WithinContrast_m8"], s8["Signed_NegLog10P"])]
    ax_b.barh(yb, s8["Signed_NegLog10P"], height=0.64, color=cols_b, edgecolor="black", lw=1.3)
    ax_b.axvline(0, color="black", lw=1.1)
    ax_b.axvline(-np.log10(0.05), color=PALETTE["neutral_dark"], ls="--", lw=1.2)
    for i, (_, r) in enumerate(s8.iterrows()):
        v = r["Signed_NegLog10P"]
        if r["PValue"] < 0.10:
            star = "*" if r["BH_q_WithinContrast_m8"] < 0.05 else "†"
            ax_b.text(v + 0.06, i, f"p={r['PValue']:.4f}, q={r['BH_q_WithinContrast_m8']:.3f}{star}",
                      va="center", ha="left", fontsize=7.8, fontweight="bold",
                      color=PALETTE["red_strong"] if star == "*" else PALETTE["subink"])
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([m.replace("_", " ") for m in s8["Module"]], fontsize=8.3, fontweight="bold")
    ax_b.set_xlim(-1.4, 3.95)
    ax_b.set_xlabel("Signed -log10(limma-voom CAMERA p-value)", fontsize=9.1)
    ax_b.set_title("vWAT (n = 8) 8-Module Mass-Loss CAMERA Audit (OVXE vs OVXC)\n(Glucocorticoid/Catabolic Passes BH q=0.0297*; vWAT n=9 q=0.0078*)",
                   fontsize=9.6, pad=10, loc="left")
    despine(ax_b)
    add_panel_label(ax_b, "b", x=-0.32, y=1.07, fontsize=15)

    # Panel c: TA 8-Module CAMERA vs DESeq2 Animal-Z vs MWU VIF Audit
    ax_c = fig.add_subplot(gs[1, 0])
    t_eo = ta8[ta8["Contrast"] == "OVXE_vs_OVXC"].sort_values("edgeR_voom_CAMERA_p", ascending=False)
    yc = np.arange(len(t_eo))
    hc = 0.26
    ax_c.barh(yc + hc, -np.log10(t_eo["DESeq2_MWU_p"]), height=hc, color=PALETTE["amber"], edgecolor="black", lw=1.0, label="DESeq2 MWU (r=0, inflated)")
    ax_c.barh(yc,      -np.log10(t_eo["DESeq2_AnimalZ_p"]), height=hc, color=PALETTE["blue_main"], edgecolor="black", lw=1.1, label="DESeq2 Animal-Z (df=8)")
    ax_c.barh(yc - hc, -np.log10(t_eo["edgeR_voom_CAMERA_p"]), height=hc, color=PALETTE["red_strong"], edgecolor="black", lw=1.1, label="edgeR-TMM+voom CAMERA")
    ax_c.axvline(-np.log10(0.05), color="black", ls="--", lw=1.2)
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([f"{m[3:].replace('_',' ')[:22]} (VIF {v:.1f}x)" for m, v in zip(t_eo["Module"], t_eo["Variance_Inflation_VIF"])],
                         fontsize=7.8, fontweight="bold")
    ax_c.set_xlim(0, 8.4)
    ax_c.set_xlabel("-log10(Module p-value, TA OVXE vs OVXC)", fontsize=9.1)
    ax_c.set_title("TA (n = 12) FAP Module VIF Audit: Animal-Z Matches CAMERA\n(0/40 BH in Both; High Inter-Gene VIF 2.8x–8.0x Inflates Rank MWU)",
                   fontsize=9.6, pad=22, loc="left")
    despine(ax_c)
    ax_c.legend(loc="upper center", bbox_to_anchor=(0.48, 1.075), ncol=3, frameon=False, fontsize=7.5)
    add_panel_label(ax_c, "c", x=-0.36, y=1.09, fontsize=15)

    # Panel d: Quad-Matched Common n = 6 Pre-Specified Competing-Organ Partial Correlations
    ax_d = fig.add_subplot(gs[1, 1])
    sub6 = cn6[cn6["Outcome_Type"].str.contains("Pre-specified", case=False, na=False)].copy()
    sub6 = sub6.sort_values("p_nominal", ascending=True).head(10).iloc[::-1]
    yd = np.arange(len(sub6))
    rv = sub6["r"].values
    cols_d = [PALETTE["red_strong"] if v > 0 else PALETTE["blue_main"] for v in rv]
    ax_d.barh(yd, rv, height=0.64, color=cols_d, edgecolor="black", lw=1.2)
    ax_d.axvline(0, color="black", ls="--", lw=1.2)
    for i, (_, r) in enumerate(sub6.iterrows()):
        v = r["r"]
        ax_d.text(v + (0.04 if v >= 0 else -0.04), i, f"r={v:+.2f} (p={r['p_nominal']:.3f})", va="center",
                  ha="left" if v >= 0 else "right", fontsize=7.5, fontweight="bold")
    lbls_d = [f"{r['Source_score'].replace('_score','')} | {r['Conditioning_score'].replace('_score','')} -> {r['Outcome']}"
              for _, r in sub6.iterrows()]
    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([s[:34] for s in lbls_d], fontsize=7.8, fontweight="bold")
    ax_d.set_xlim(-1.45, 1.55)
    ax_d.set_xlabel("Partial Pearson r on Common Quad-Matched Subset (n = 6, df = 3)", fontsize=9.0)
    ax_d.set_title("Competing-Organ Sensitivity on Shared Quad-Matched Animals (n = 6)\n(0/24 BH q<0.05 on Pre-Specified Modules; Min q=0.110; Bone|TA r=+0.53 NS)",
                   fontsize=9.4, pad=10, loc="left")
    despine(ax_d)
    add_panel_label(ax_d, "d", x=-0.36, y=1.07, fontsize=15)

    finalize_figure(fig, SUP / "FigS2_limma_voom_CAMERA_and_Common_n6_Audits", formats=("png", "pdf"), dpi=300)


# ==============================================================================
# EXTENDED DATA FIG. 3 (FigS3): 630-ANALYTE LOD/LLOQ/ULOQ & PANCREAS 3-WAY QC
# ==============================================================================
def make_figs3():
    b630 = pd.read_csv(ROOT / "Nature_Metabolism_Manuscript_2026-12-03/Statistical_Revision_2026-12-09/supplementary/Blood630_analytical_limits.csv")
    p5b  = pd.read_csv(ROOT / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04/tables/05b_Pancreas_Metabolome_3WaySensitivity_2x2Factorial.csv")
    qc44 = pd.read_csv(ROOT / "MultiOmics_Metabolome_MultiOrgan_3Cohort_Meta_2026-12-01/tables/01_Metabolomics_44Sample_QC_and_ClassTotals.csv")

    fig = plt.figure(figsize=(19.0, 11.2), facecolor="white")
    gs = gridspec.GridSpec(2, 2, figure=fig, wspace=0.32, hspace=0.40)

    # Panel a: 630 Serum Targets Analytical Range Breakdown
    ax_a = fig.add_subplot(gs[0, 0])
    ord_q = [
        ("4/4 within stated limits",             "4/4 Within LLOQ–ULOQ (In Range)", PALETTE["green_dark"]),
        ("4/4 above LLOQ; ULOQ exceeded",        "4/4 >= LLOQ, >=1 > ULOQ (e.g. HArg)", PALETTE["amber"]),
        ("4/4 above LOD; quantitation limited",  "4/4 >= LOD (Quantitation Limited)", PALETTE["blue_secondary"]),
        ("2–3 above LOD",                        "2–3 of 4 >= LOD (Partial)", PALETTE["blue_light"]),
        ("0–1 above LOD",                        "0–1 of 4 >= LOD (<LOD, e.g. C2/Cer)", PALETTE["red_2"]),
        ("Not validated",                        "Not Analytically Validated", PALETTE["neutral"]),
    ]
    vc = b630["Blood_QuantStatus"].value_counts()
    cnts = [int(vc.get(k, 0)) for k, _, _ in ord_q]
    ya = np.arange(len(ord_q))[::-1]
    ax_a.barh(ya, cnts, height=0.66, color=[x[2] for x in ord_q], edgecolor="black", lw=1.4)
    for i, c in enumerate(cnts):
        ax_a.text(c + 5, ya[i], f"{c} ({100*c/630:.1f}%)", va="center", ha="left", fontsize=8.4, fontweight="bold")
    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([x[1] for x in ord_q], fontsize=8.3, fontweight="bold")
    ax_a.set_xlim(0, 295)
    ax_a.set_xlabel("Number of Biocrates MxP Quant 500 Serum Analytes (Total = 630)", fontsize=9.1)
    ax_a.set_title("Full Analytical Range Audit of 630 Targeted Serum Analytes\n(Quantitative FCs Restricted to In-Range Targets; Flagged Ratios Withheld)",
                   fontsize=9.8, pad=10, loc="left")
    despine(ax_a)
    add_panel_label(ax_a, "a", x=-0.36, y=1.07, fontsize=15)

    # Panel b: Adipose & Pancreas Specimen Muscle-Contamination QC (Anserine / Carnosine)
    ax_b = fig.add_subplot(gs[0, 1])
    ad_qc = qc44[qc44["Tissue"].isin(["Fat", "iWAT", "BAT", "Pancreas"])].copy()
    ad_qc["Log10_Ans"] = np.log10(ad_qc["Anserine_uM"].values + 0.1)
    ad_qc = ad_qc.sort_values("Anserine_uM", ascending=True)
    yb = np.arange(len(ad_qc))
    c_b = [PALETTE["red_strong"] if a > 100 else (PALETTE["amber"] if a > 15 else PALETTE["teal"])
           for a in ad_qc["Anserine_uM"]]
    ax_b.barh(yb, ad_qc["Log10_Ans"], height=0.68, color=c_b, edgecolor="black", lw=1.1)
    ax_b.axvline(np.log10(15.1), color=PALETTE["amber"], ls="--", lw=1.4)
    ax_b.axvline(np.log10(100.1), color=PALETTE["red_strong"], ls="--", lw=1.4)
    for i, (_, r) in enumerate(ad_qc.iterrows()):
        if r["Anserine_uM"] > 15:
            tag = f"{r['Anserine_uM']:.1f} uM" + (" [EXCLUDED]" if r["Anserine_uM"] > 100 else " [flag]")
            ax_b.text(r["Log10_Ans"] + 0.05, i, tag, va="center", ha="left", fontsize=7.4, fontweight="bold",
                      color=PALETTE["red_strong"] if r["Anserine_uM"] > 100 else "#8C5D00")
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels(ad_qc["Standard_ID"], fontsize=7.6, fontweight="bold")
    ax_b.set_xlim(-1.05, 3.25)
    ax_b.set_xlabel("log10(Anserine µM + 0.1) — Skeletal-Muscle Carryover Marker", fontsize=9.1)
    ax_b.set_title("Forensic Muscle-Carryover QC Across Adipose & Pancreas Tubes\n(R21 Fat 399-F-2 = 245 uM Excluded; Pancreas Clean <=0.8 uM)",
                   fontsize=9.8, pad=10, loc="left")
    despine(ax_b)
    add_panel_label(ax_b, "b", x=-0.24, y=1.07, fontsize=15)

    # Panel c: Pancreas 3-Way Normalization Invariance (Strictly 100% Sign-Invariant Non-Flagged Indicators!)
    ax_c = fig.add_subplot(gs[1, 0])
    ind_p = ["Ratio_LysoPC_over_PCaa", "LysoPC_Sum", "AABA", "Glycosylceramides_HexCer",
             "PC_aa_Sum", "alpha_AAA", "Serine", "Ratio_C2_over_C0", "AminoAcids_Total"]
    psub = p5b[p5b["Indicator"].isin(ind_p)].set_index("Indicator").loc[ind_p].iloc[::-1]
    yc = np.arange(len(psub))
    hc = 0.25
    ax_c.barh(yc + hc, psub["RobPQN_OEOC"], height=hc, color=PALETTE["red_strong"], edgecolor="black", lw=1.1, label="Robust PQN (163 clean analytes)")
    ax_c.barh(yc,      psub["StdPQN_OEOC"], height=hc, color=PALETTE["blue_secondary"], edgecolor="black", lw=1.1, label="Standard PQN")
    ax_c.barh(yc - hc, psub["Raw_OEOC"],    height=hc, color=PALETTE["neutral"], edgecolor="black", lw=1.1, label="Raw µM")
    ax_c.axvline(0, color="black", ls="--", lw=1.2)
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([s.replace("_", " ") for s in psub.index], fontsize=8.0, fontweight="bold")
    ax_c.set_xlim(-2.2, 3.6)
    ax_c.set_xlabel("Pancreas OVXE vs OVXC log2FC Across 3 Normalizations", fontsize=9.1)
    ax_c.set_title("Pancreas 3-Way Normalization Sensitivity (100% Directional Invariance)\n(Excludes Flagged SC Bile Duct TCA & OVXC Peripancreatic DG/TG)",
                   fontsize=9.6, pad=22, loc="left")
    despine(ax_c)
    ax_c.legend(loc="upper center", bbox_to_anchor=(0.48, 1.075), ncol=3, frameon=False, fontsize=7.5)
    add_panel_label(ax_c, "c", x=-0.30, y=1.09, fontsize=15)

    # Panel d: Explicit Withheld / Out-of-Range Metabolite Audit Summary
    ax_d = fig.add_subplot(gs[1, 1])
    ax_d.axis("off")
    add_panel_label(ax_d, "d", x=-0.04, y=1.03, fontsize=15)
    ax_d.text(0.0, 0.99, "Withheld Out-of-Range / <LOD Metabolite Artifacts (Zero Fabrication)",
              fontsize=10.0, fontweight="bold", va="top")
    audit_l = [
        ("Serum HArg",         "SC 13.7 & SE 10.9 uM > ULOQ 8.75 uM -> OVXE/SC FC withheld."),
        ("Serum C2 (Acetyl)",  "OVXE 0.030 uM < LOD 0.044 uM -> Serum C2/C0 & LongAC/C2 withheld."),
        ("Serum Cer(18:0)",    "SC 0.042 uM < LOD 0.043 uM -> OVXE/SC FC withheld (OC/OE 0.090/0.082)."),
        ("Serum Cer(16:0)",    "OVXC 0.022 uM < LOD 0.057 uM -> OE/OC +3.30 artifact withheld."),
        ("Serum C16 / C18:1",  "C16 < LLOQ (0.40 uM); C18:1 no positive LLOQ -> limited quant flag."),
        ("Pancreas Kynurenine","All 4 groups < LLOQ 1.0 uM (SE 0.0 <LOD) -> OE/SE surge withheld."),
        ("Pancreas C5 & C3",   "OVXE C5 (0.032<0.040) & C3 (0.089<0.096) <LOD -> withheld."),
        ("BAT Kynurenine",     "SC 0.049 & OVXE 0.635 uM < LLOQ 1.0 uM; Liver OVXE <LOD (NA)."),
        ("High-Confidence OK", "Serum Kyn (1.89->5.38), 5 Serum BAs, Pancreas Cys (1728->525),"),
        ("",                   "LysoPC/PC_aa (5.5-6.9x), alpha-AAA, AABA & HexCer(24:1/24:0)."),
    ]
    y0 = 0.89
    for k, v in audit_l:
        if k:
            ax_d.text(0.01, y0, f"• {k}:", fontsize=8.2, fontweight="bold",
                      color=PALETTE["green_dark"] if "High-Confidence" in k else PALETTE["red_strong"], va="top")
        ax_d.text(0.31, y0, v, fontsize=8.0, color=PALETTE["ink"], va="top")
        y0 -= 0.086

    finalize_figure(fig, SUP / "FigS3_Metabolomics_630_LOD_LLOQ_ULOQ_and_QC_Audit", formats=("png", "pdf"), dpi=300)


if __name__ == "__main__":
    make_fig5()
    make_fig6()
    make_fig7()
    make_figs1()
    make_figs2()
    make_figs3()
    print("Done generating Main Figs 5-7 & Extended Data Figs S1-S3!")
