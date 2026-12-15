# -*- coding: utf-8 -*-
"""
05_plot_muscle_serum_adipose_figures_f4p.py
Generates 4 high-density publication-ready figures (300 DPI PNG + editable TrueType PDF)
following the ChenLiu-1996/figures4papers house style (100% English labels).
"""
from __future__ import annotations

import sys
import warnings
warnings.filterwarnings("ignore")

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator

sys.path.insert(0, r"D:\HN00222960\.agents\skills\scientific-figure-making\scripts")
from figures4papers_style import (
    PALETTE, F4P_DIV_CMAP, GROUP_FILLS, FigureStyle,
    apply_publication_style, despine, style_heatmap_axes,
    add_panel_label, finalize_figure, group_marker_kwargs,
)

BASE = Path(r"D:\HN00222960")
OUT_DIR = BASE / "outputs" / "Muscle_Serum_Adipose_Axis_DeepAnalysis_2026-12-09"
TAB_DIR = OUT_DIR / "tables"
FIG_DIR = OUT_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


# ==============================================================================
# FIGURE 1: Full 630-Analyte Blood Audit, Trapped LongAC vs Validated Relay, & Mediation
# ==============================================================================
def build_fig1():
    apply_publication_style(FigureStyle(font_size=10.2, axes_linewidth=2.0, tick_length=5.5, lang="en", dpi=300))

    df02a = pd.read_csv(TAB_DIR / "02a_Full630_Blood_Forensic_Audit_and_CrossOrgan_Map.csv")
    df02b = pd.read_csv(TAB_DIR / "02b_Muscle_Blood_Adipose_Relay_Candidates_Audited.csv")
    df02d = pd.read_csv(TAB_DIR / "02d_Muscle_to_Adipose_Blood_Liver_Mediation_Audit.csv")

    fig = plt.figure(figsize=(17.6, 11.6))
    gs = gridspec.GridSpec(2, 2, figure=fig, wspace=0.34, hspace=0.40,
                           left=0.095, right=0.975, top=0.895, bottom=0.080)

    # Panel a: 630-Analyte Blood Analytical Grade Breakdown by Key Metabolite Class
    ax = fig.add_subplot(gs[0, 0])
    cls_order = [
        "Aminoacids", "Aminoacids Related", "Bile Acids", "Fatty Acids",
        "Acylcarnitines", "Ceramides", "Glycosylceramides", "Sphingolipids",
        "Glycerophospholipids", "Diacylglycerols", "Cholesterol Esters", "Triacylglycerols",
    ]
    cls_short = [
        "Amino Acids (20)", "AA-Related (30)", "Bile Acids (14)", "Fatty Acids (12)",
        "Acylcarnitines (40)", "Ceramides (28)", "HexCer (34)", "Sphingomyelins (15)",
        "Phospholipids (90)", "Diacylglycerols (44)", "Cholesteryl Est. (22)", "Triacylglycerols (242)",
    ]
    grades = ["Grade_A_4of4_LLOQ", "Grade_B_4of4_LOD", "Grade_C_Partial_LOD", "Grade_D_Below_LOD", "Grade_NV_NotValidated"]
    g_cols = [PALETTE["blue_main"], PALETTE["teal"], PALETTE["amber"], PALETTE["neutral"], PALETTE["red_2"]]
    g_lbls = ["4/4 >= LLOQ (72)", "4/4 >= LOD (229)", "Partial LOD (102)", "< LOD (128)", "Not Validated (99)"]

    ct = pd.crosstab(df02a["Class"], df02a["Blood_Audit_Grade"]).reindex(index=cls_order, columns=grades, fill_value=0)
    pct = ct.div(ct.sum(axis=1), axis=0) * 100.0
    y = np.arange(len(cls_order))
    left = np.zeros(len(cls_order))
    for g, col, lbl in zip(grades, g_cols, g_lbls):
        vals = pct[g].to_numpy()
        ax.barh(y, vals, left=left, height=0.70, color=col, edgecolor="black", lw=1.0, label=lbl)
        for i, (v, cnt_v) in enumerate(zip(vals, ct[g].to_numpy())):
            if v >= 13.0:
                tc = "white" if col in (PALETTE["blue_main"], PALETTE["teal"]) else "black"
                ax.text(left[i] + v / 2.0, i, f"{cnt_v}", ha="center", va="center", fontsize=7.2, fontweight="bold", color=tc)
        left += vals

    ax.set_yticks(y)
    ax.set_yticklabels(cls_short, fontsize=8.0, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("Share of Biocrates Targets in Blood Serum (%)")
    ax.set_title("Blood/Serum Forensic Analytical Audit (630 Targets)", fontsize=10.5, pad=36)
    ax.legend(ncol=3, loc="upper center", bbox_to_anchor=(0.48, 1.135), fontsize=7.2, columnspacing=0.8, handlelength=1.1)
    despine(ax)
    add_panel_label(ax, "a", x=-0.22, y=1.15, fontsize=15)

    # Panel b: White-Muscle Local Trapping (LongAC) vs Validated Blood Relay Candidates (OVXE vs SC)
    ax = fig.add_subplot(gs[0, 1])
    spot_items = [
        ("C18:1",      "C18:1 AC (B: >=LOD)",   "OESC"),
        ("C16",        "C16 AC (B: >=LOD)",     "OESC"),
        ("C18",        "C18 AC (A: >=LLOQ)",    "OESC"),
        ("Kynurenine", "Kynurenine (A: >=LLOQ)","OESC"),
        ("AABA",       "AABA (A: >=LLOQ)",      "OESC"),
        ("HCys",       "Homocysteine (A)",      "OESC"),
        ("1-Met-His",  "1-Met-His (A)",         "OESC"),
        ("3-Met-His",  "3-Met-His (A)",         "OESC"),
        ("HArg",       "Homoarginine (A)",      "OESC"),
        ("Asn",        "Asparagine (A)",        "OESC"),
        ("TMCA",       "TMCA Bile Acid (A)",    "OESC"),
        ("GCA",        "GCA Bile Acid (A)",     "OESC"),
    ]
    sub_idx = df02a.set_index("Analyte")
    yb = np.arange(len(spot_items))
    hb = 0.25
    w4_v, bl_v, bt_v = [], [], []
    for a, _, _ in spot_items:
        w4_v.append(sub_idx.loc[a, "White4_MeanRob_OESC"])
        bl_v.append(sub_idx.loc[a, "Blood_OESC_lfc"])
        # Use BAT or iWAT whichever finite (for BAT whitening/iWAT)
        bv_t = sub_idx.loc[a, "BAT_Rob_OESC"]
        iw_t = sub_idx.loc[a, "iWAT_Rob_OESC"]
        bt_v.append(bv_t if pd.notna(bv_t) else iw_t)

    ax.barh(yb - hb, [0 if pd.isna(v) else v for v in w4_v], height=hb, color=PALETTE["blue_main"], edgecolor="black", lw=1.0, label="White4 Muscles (Mean RobPQN)")
    ax.barh(yb,      [0 if pd.isna(v) else v for v in bl_v], height=hb, color=PALETTE["red_strong"], edgecolor="black", lw=1.0, label="Blood Serum (Raw uM, 4/4 >=LOD)")
    ax.barh(yb + hb, [0 if pd.isna(v) else np.clip(v, -3.5, 3.5) for v in bt_v], height=hb, color=PALETTE["amber"], edgecolor="black", lw=1.0, label="BAT / iWAT Adipose (clipped +-3.5)")
    ax.axvline(0, color="black", lw=1.5)
    ax.axhline(2.5, color="#555555", ls="--", lw=1.2)
    ax.axhline(7.5, color="#555555", ls=":", lw=1.1)

    for i, (wv, bv, av) in enumerate(zip(w4_v, bl_v, bt_v)):
        if pd.notna(bv):
            ax.text(bv + (0.08 if bv >= 0 else -0.08), i, f"{bv:+.2f}", va="center",
                    ha="left" if bv >= 0 else "right", fontsize=6.9, fontweight="bold", color=PALETTE["red_strong"])
        if i == 3 and pd.notna(av):  # BAT Kynurenine +4.30 clipped
            ax.text(3.45, i + hb, "+4.3*", va="center", ha="right", fontsize=6.8, fontweight="bold", color="black")

    ax.text(2.85, 1.0, "Trapped in White Muscle\n(Blood flat: -0.12 to +0.02)", ha="center", va="center",
            fontsize=7.1, fontweight="bold", color=PALETTE["blue_main"],
            bbox=dict(boxstyle="round,pad=0.22", fc="#EEF4FB", ec=PALETTE["blue_main"], lw=1.0))
    ax.text(-2.25, 5.0, "Validated Blood Surge\n(Kyn #1 Muscle-Specific;\nAABA/HCys Multi-Organ)", ha="center", va="center",
            fontsize=7.0, fontweight="bold", color=PALETTE["red_strong"],
            bbox=dict(boxstyle="round,pad=0.22", fc="#FDF2F2", ec=PALETTE["red_strong"], lw=1.0))

    ax.set_yticks(yb)
    ax.set_yticklabels([x[1] for x in spot_items], fontsize=7.9, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(-3.85, 4.05)
    ax.set_xlabel("OVXE vs SC log2FC (Strict >=LOD; n = 1/grp)")
    ax.set_title("Local Muscle LongAC Trapping vs Validated Blood Relays", fontsize=10.5, pad=10)
    ax.legend(loc="lower right", fontsize=7.1, frameon=False)
    despine(ax)
    add_panel_label(ax, "b", x=-0.22, y=1.06, fontsize=15)

    # Panel c: Unbiased Relay Classification Counts Across All Altered Grade A/B Blood Analytes
    ax = fig.add_subplot(gs[1, 0])
    cat_order = [
        ("1_Muscle_Specific_to_Blood_Adipose",    "1. Muscle-Specific -> Blood -> Adipose"),
        ("2_Systemic_Muscle_Liver_Blood_Adipose", "2. Systemic (Muscle+Liver) -> Blood -> Adip."),
        ("3_Liver_Dominant_to_Blood_Adipose",     "3. Liver-Dominant -> Blood -> Adipose"),
        ("4_Adipose_Blood_Mirror_Not_Muscle",     "4. Adipose-Blood Mirror (Muscle Flat)"),
        ("5_Muscle_to_Blood_Not_Adipose",         "5. Muscle -> Blood (Not Adipose)"),
        ("6_Liver_to_Blood_Not_Adipose",          "6. Liver -> Blood (Not Adipose)"),
        ("8_Muscle_Local_Only_Blood_Flat",        "7. Muscle-Only Strong Shift (Blood Flat)"),
    ]
    ct_r = pd.crosstab(df02b["Relay_Category"], df02b["Contrast"]).reindex(index=[c[0] for c in cat_order], columns=["OESC", "OEOC"], fill_value=0)
    yc = np.arange(len(cat_order))
    hc = 0.36
    v_sc = ct_r["OESC"].to_numpy()
    v_oc = ct_r["OEOC"].to_numpy()

    b1 = ax.barh(yc - hc/2, v_sc, height=hc, color=PALETTE["blue_main"], edgecolor="black", lw=1.2, label="OVXE vs SC")
    b2 = ax.barh(yc + hc/2, v_oc, height=hc, color=PALETTE["red_strong"], edgecolor="black", lw=1.2, label="OVXE vs OVXC (2nd Hit)")
    for i, (a, b) in enumerate(zip(v_sc, v_oc)):
        ax.text(a + 0.6, i - hc/2, f"{a}", va="center", ha="left", fontsize=8.0, fontweight="bold", color=PALETTE["blue_main"])
        ax.text(b + 0.6, i + hc/2, f"{b}", va="center", ha="left", fontsize=8.0, fontweight="bold", color=PALETTE["red_strong"])

    ax.set_yticks(yc)
    ax.set_yticklabels([c[1] for c in cat_order], fontsize=7.9, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(0, 40)
    ax.set_xlabel("Number of Validated Grade A/B Analytes (|Blood log2FC| >= 0.30)")
    ax.set_title("Unbiased Organ-Origin Partition of Circulating Metabolites", fontsize=10.5, pad=10)
    ax.legend(loc="lower right", fontsize=8.0, frameon=False)
    despine(ax)
    add_panel_label(ax, "c", x=-0.34, y=1.06, fontsize=15)

    # Panel d: Mediation Audit (Raw Organ <-> Adipose vs Partial | Blood vs Partial | Liver)
    ax = fig.add_subplot(gs[1, 1])
    # Show OVXE vs SC (cleanest adipose tubes) and OVXE vs OVXC for TA, EDL, Soleus, Liver -> iWAT & BAT
    med_specs = [
        ("OESC", "TA",    "iWAT", "TA <-> iWAT (OE/SC)"),
        ("OESC", "EDL",   "iWAT", "EDL <-> iWAT (OE/SC)"),
        ("OESC", "Soleus","iWAT", "Soleus <-> iWAT (OE/SC)"),
        ("OESC", "Liver", "iWAT", "Liver <-> iWAT (OE/SC)"),
        ("OESC", "TA",    "BAT",  "TA <-> BAT (OE/SC)"),
        ("OESC", "Liver", "BAT",  "Liver <-> BAT (OE/SC)"),
        ("OEOC", "TA",    "BAT",  "TA <-> BAT (OE/OC*)"),
        ("OEOC", "Liver", "iWAT", "Liver <-> iWAT (OE/OC*)"),
        ("OEOC", "Liver", "BAT",  "Liver <-> BAT (OE/OC*)"),
    ]
    md = df02d.set_index(["Contrast", "Source_Organ", "Target_Adipose"])
    yd = np.arange(len(med_specs))
    hd = 0.26
    r_raw = [md.loc[(c, s, t), "Rho_Src_vs_Tgt_Raw"] for c, s, t, _ in med_specs]
    r_cb  = [md.loc[(c, s, t), "Rho_Src_vs_Tgt_CtrlBlood"] for c, s, t, _ in med_specs]
    r_cl  = [md.loc[(c, s, t), "Rho_Src_vs_Tgt_CtrlLiver"] for c, s, t, _ in med_specs]

    ax.barh(yd - hd, r_raw, height=hd, color=PALETTE["blue_main"], edgecolor="black", lw=1.0, label="Raw Organ <-> Adipose (Strict >=LOD)")
    ax.barh(yd,      r_cb,  height=hd, color=PALETTE["teal"], edgecolor="black", lw=1.0, label="Partial rho | Blood (Mediation Test)")
    ax.barh(yd + hd, [0 if pd.isna(v) else v for v in r_cl], height=hd, color=PALETTE["amber"], edgecolor="black", lw=1.0, label="Partial rho | Liver (Confounder Test)")
    ax.axvline(0, color="black", lw=1.4)
    ax.axhline(5.5, color="#666666", ls="--", lw=1.1)

    for i, (rr, rb) in enumerate(zip(r_raw, r_cb)):
        ax.text(rr + (0.015 if rr >= 0 else -0.015), i - hd, f"{rr:+.2f}", va="center",
                ha="left" if rr >= 0 else "right", fontsize=6.9, fontweight="bold", color=PALETTE["blue_main"])
        ax.text(rb + (0.015 if rb >= 0 else -0.015), i, f"{rb:+.2f}", va="center",
                ha="left" if rb >= 0 else "right", fontsize=6.9, fontweight="bold", color=PALETTE["teal"])

    ax.set_yticks(yd)
    ax.set_yticklabels([x[3] for x in med_specs], fontsize=7.9, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(-0.34, 0.48)
    ax.set_xlabel("Spearman rho Across Shared >=LOD Analytes (n = 109-171)")
    ax.set_title("Blood Mediation & Liver Confounder Audit (*OVXC Trace Flag)", fontsize=10.2, pad=10)
    ax.legend(loc="lower left", fontsize=7.1, frameon=False)
    despine(ax)
    add_panel_label(ax, "d", x=-0.24, y=1.06, fontsize=15)

    finalize_figure(fig, FIG_DIR / "Fig1_Full630_Blood_Audit_and_Metabolite_Relay", formats=("png", "pdf"), dpi=300)
    print("Generated Fig 1.")


# ==============================================================================
# FIGURE 2: Mechanistic Metabolic Stress Axes (Kyn-KAT-AhR, OCTN2/BA, Camera VIF, 3 Depots)
# ==============================================================================
def build_fig2():
    apply_publication_style(FigureStyle(font_size=10.2, axes_linewidth=2.0, tick_length=5.5, lang="en", dpi=300))

    df03a = pd.read_csv(TAB_DIR / "03a_MetabolicStress_Sensors_Enzymes_Muscle_to_Adipose.csv").set_index("Gene_Symbol")
    df03b = pd.read_csv(TAB_DIR / "03b_Adipose_14Modules_CameraVIF_vWAT8_iWAT_BAT.csv")
    df02e = pd.read_csv(TAB_DIR / "02e_Key_Metabolic_Stress_Species_Raw_and_LOD_Audit.csv")
    df02a = pd.read_csv(TAB_DIR / "02a_Full630_Blood_Forensic_Audit_and_CrossOrgan_Map.csv").set_index("Analyte")

    fig = plt.figure(figsize=(17.6, 11.4))
    gs = gridspec.GridSpec(2, 2, figure=fig, wspace=0.35, hspace=0.42,
                           left=0.09, right=0.975, top=0.935, bottom=0.085)

    # Panel a: Kynurenine Axis — Muscle KAT Enzymes vs Blood Kynurenine Trajectory & BAT Surge
    # Split gs[0,0] into two clean sub-axes
    gs_a = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0, 0], width_ratios=[1.25, 1.0], wspace=0.34)
    ax_a1 = fig.add_subplot(gs_a[0])
    kat_genes = ["Ppargc1a", "Kyat1", "Kyat3", "Got2", "Aadat"]
    yk = np.arange(len(kat_genes))
    hk = 0.25
    v_sol = [df03a.loc[g, "R21_Soleus_OESC"] for g in kat_genes]
    v_mta = [np.clip(df03a.loc[g, "Mac_TA_OESC_lfc"], -2.5, 2.5) for g in kat_genes]
    v_rta = [df03a.loc[g, "R21_TA_OESC"] for g in kat_genes]
    ax_a1.barh(yk - hk, v_sol, height=hk, color=PALETTE["green_dark"], edgecolor="black", lw=1.0, label="R21 Soleus (Red)")
    ax_a1.barh(yk,      v_mta, height=hk, color=PALETTE["blue_main"],  edgecolor="black", lw=1.0, label="Mac TA (n=3)")
    ax_a1.barh(yk + hk, v_rta, height=hk, color=PALETTE["red_strong"], edgecolor="black", lw=1.0, label="R21 TA (White)")
    ax_a1.axvline(0, color="black", lw=1.4)
    for i, g in enumerate(kat_genes):
        raw_mta = df03a.loc[g, "Mac_TA_OESC_lfc"]
        if abs(raw_mta) > 2.5:
            ax_a1.text(-2.45, i, f"{raw_mta:.1f}", va="center", ha="left", fontsize=6.8, fontweight="bold", color="white")
    ax_a1.set_yticks(yk)
    ax_a1.set_yticklabels(["Ppargc1a\n(PGC-1a)", "Kyat1\n(KAT1)", "Kyat3\n(KAT3)", "Got2\n(KAT4)", "Aadat\n(KAT2)"], fontsize=7.9, fontweight="bold")
    ax_a1.invert_yaxis()
    ax_a1.set_xlim(-2.65, 1.65)
    ax_a1.set_xlabel("Muscle OVXE/SC log2FC")
    ax_a1.set_title("Muscle Kyn-Clearance (KAT)", fontsize=9.8, pad=8)
    ax_a1.legend(loc="lower right", fontsize=6.9, frameon=False)
    despine(ax_a1)
    add_panel_label(ax_a1, "a", x=-0.30, y=1.06, fontsize=15)

    ax_a2 = fig.add_subplot(gs_a[1])
    kyn_b = df02e[(df02e["Analyte"] == "Kynurenine") & (df02e["Organ"] == "Blood")].iloc[0]
    g_names = ["SC", "SE", "OVXC", "OVXE"]
    g_vals  = [kyn_b["Raw_SC"], kyn_b["Raw_SE"], kyn_b["Raw_OVXC"], kyn_b["Raw_OVXE"]]
    g_fills = [GROUP_FILLS[g] for g in g_names]
    bars_k = ax_a2.bar(np.arange(4), g_vals, width=0.62, color=g_fills, edgecolor="black", lw=1.5)
    ax_a2.axhline(1.0, color=PALETTE["teal"], ls="--", lw=1.3)
    ax_a2.text(3.38, 1.12, "LLOQ=1.0", ha="right", va="bottom", fontsize=6.9, fontweight="bold", color=PALETTE["teal"])
    for i, v in enumerate(g_vals):
        ax_a2.text(i, v + 0.18, f"{v:.2f}", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    ax_a2.text(0.50, 0.95, "4/4 >= LLOQ (Grade A)\nWhite4 +1.68 | Soleus 0.00\nBAT +4.30 (Ahr +0.92)\nvWAT8 AhR: Cam p=0.42 NS",
               transform=ax_a2.transAxes, ha="center", va="top", fontsize=6.8, fontweight="bold",
               bbox=dict(boxstyle="round,pad=0.22", fc="#FFF5F4", ec=PALETTE["red_strong"], lw=1.0))
    ax_a2.set_xticks(np.arange(4))
    ax_a2.set_xticklabels(g_names, fontsize=8.3, fontweight="bold")
    ax_a2.set_ylim(0, 7.6)
    ax_a2.set_ylabel("Blood Kynurenine (uM)")
    ax_a2.set_title("Blood Kynurenine (n=1)", fontsize=9.8, pad=8)
    despine(ax_a2)

    # Panel b: Liver -> Blood Conjugated Bile Acids (4/4 >= LLOQ) & BAT Whitening Coupling
    ax = fig.add_subplot(gs[0, 1])
    ba_list = ["TCA", "TCDCA", "TMCA", "GCA", "TDCA"]
    ba_bl = [df02a.loc[b, "Blood_OESC_lfc"] for b in ba_list]
    ba_bt = [df02a.loc[b, "BAT_Rob_OESC"] for b in ba_list]
    # Add BAT Total BA (-5.23) and BAT C0 (-1.27) and BAT Slc22a5 (-0.52) / Dio2 (-1.64) / Fasn (-4.93)
    lbls_b = ["Blood TCA\n(4/4 LLOQ)", "Blood TCDCA\n(4/4 LLOQ)", "Blood TMCA\n(4/4 LLOQ)", "Blood GCA\n(4/4 LLOQ)", "Blood TDCA\n(4/4 LLOQ)",
              "BAT Total\nBile Acids", "BAT Free\nCarnitine C0", "BAT Dio2\nRNA", "BAT Fasn\nRNA", "BAT Scd\nRNA"]
    vals_b = ba_bl + [-5.23, -1.27, -1.64, -4.93, -8.36]
    cols_b = [PALETTE["blue_main"]] * 5 + [PALETTE["red_strong"], PALETTE["amber"], PALETTE["violet"], PALETTE["violet"], PALETTE["violet"]]
    xb = np.arange(len(lbls_b))
    bars_b = ax.bar(xb, [max(v, -6.2) for v in vals_b], width=0.64, color=cols_b, edgecolor="black", lw=1.3)
    ax.axhline(0, color="black", lw=1.5)
    ax.axvline(4.5, color="#555555", ls="--", lw=1.3)
    for i, v in enumerate(vals_b):
        ypos = max(v, -6.2) - 0.16
        ax.text(i, ypos, f"{v:+.2f}" if i < 5 else f"{v:+.1f}", ha="center", va="top", fontsize=7.2, fontweight="bold",
                color=PALETTE["blue_main"] if i < 5 else PALETTE["red_strong"])
    ax.text(2.0, 0.55, "Circulating Conjugated Bile Acids\n(All 5 Grade A 4/4 >= LLOQ)", ha="center", va="center",
            fontsize=7.6, fontweight="bold", color=PALETTE["blue_main"])
    ax.text(7.0, 0.55, "BAT Bile Acid / Carnitine Collapse\n& Lipogenic-Thermogenic Shutdown", ha="center", va="center",
            fontsize=7.6, fontweight="bold", color=PALETTE["red_strong"])
    ax.set_xticks(xb)
    ax.set_xticklabels(lbls_b, fontsize=7.1, fontweight="bold", rotation=32, ha="right")
    ax.set_ylim(-7.0, 1.35)
    ax.set_ylabel("OVXE vs SC (log2FC; Scd -8.4 clipped)")
    ax.set_title("Competing Liver->Blood Bile Acid Loss & BAT Whitening", fontsize=10.3, pad=10)
    despine(ax)
    add_panel_label(ax, "b", x=-0.13, y=1.06, fontsize=15)

    # Panel c: Strict Camera VIF Pathway Test in Clean vWAT (n = 8)
    ax = fig.add_subplot(gs[1, 0])
    d_cam = df03b.sort_values("vWAT8_OESC_Camera_t").reset_index(drop=True)
    yc = np.arange(len(d_cam))
    tvals = d_cam["vWAT8_OESC_Camera_t"].to_numpy()
    pvals = d_cam["vWAT8_OESC_Camera_p"].to_numpy()
    vifs  = d_cam["vWAT8_OESC_VIF"].to_numpy()
    cols_c = [
        PALETTE["red_strong"] if (t > 0 and p < 0.05) else
        PALETTE["blue_main"] if (t < 0 and p < 0.05) else
        PALETTE["red_1"] if t > 0 else PALETTE["blue_light"]
        for t, p in zip(tvals, pvals)
    ]
    ax.barh(yc, tvals, height=0.68, color=cols_c, edgecolor="black", lw=1.2)
    ax.axvline(0, color="black", lw=1.5)
    # Critical t for df=4, alpha=0.05 two-sided = 2.776
    ax.axvline(2.776, color=PALETTE["red_strong"], ls="--", lw=1.2, alpha=0.8)
    ax.axvline(-2.776, color=PALETTE["blue_main"], ls="--", lw=1.2, alpha=0.8)
    for i, (tv, pv, vf) in enumerate(zip(tvals, pvals, vifs)):
        tag = f"t={tv:+.2f} (p={pv:.3f}*)" if pv < 0.05 else f"{tv:+.2f} (VIF {vf:.1f})"
        ax.text(tv + (0.12 if tv >= 0 else -0.12), i, tag, va="center",
                ha="left" if tv >= 0 else "right", fontsize=7.0,
                fontweight="bold" if pv < 0.05 else "normal",
                color=PALETTE["ink"] if pv < 0.05 else PALETTE["subink"])
    clean_m = [m.split("_", 1)[1].replace("_", " ") for m in d_cam["Module"]]
    ax.set_yticks(yc)
    ax.set_yticklabels(clean_m, fontsize=7.8, fontweight="bold")
    ax.set_xlim(-6.7, 5.7)
    ax.set_xlabel("Camera VIF-Adjusted t-Statistic (vWAT n = 8, df = 4)")
    ax.set_title("Confirmatory vWAT Pathway Test (Inter-Gene VIF Controlled)", fontsize=10.3, pad=10)
    despine(ax)
    add_panel_label(ax, "c", x=-0.24, y=1.06, fontsize=15)

    # Panel d: Cross-Depot Metabolic Stress Sensors & Injury Genes Heatmap (vWAT8 vs iWAT vs BAT vs TA)
    ax = fig.add_subplot(gs[1, 1])
    hm_genes = [
        ("Slc22a5", "Slc22a5 (OCTN2)"), ("Cpt1b", "Cpt1b (FAO)"),
        ("Ahr", "Ahr (Kyn Sensor)"), ("Cyp1b1", "Cyp1b1 (AhR Tgt)"), ("Gpr35", "Gpr35 (KynA Rec)"),
        ("Gpr132", "Gpr132 (LysoPC)"), ("Bcat2", "Bcat2 (BCAA)"), ("Gatm", "Gatm (HArg Synth)"),
        ("Retn", "Retn (Resistin)"), ("Mfap4", "Mfap4 (ECM)"), ("Ctgf", "Ctgf (Fibrosis)"), ("Serpine2", "Serpine2 (ECM)"),
        ("Scd", "Scd (Lipogenesis)"), ("Fasn", "Fasn (DNL)"), ("Dio2", "Dio2 (Thermo)"), ("Mrc1", "Mrc1 (M2 Mac)"),
    ]
    hm_cols = ["Mac_TA_OESC_lfc", "Mac_vWAT8_OESC_lfc", "R21_iWAT_OESC", "R21_BAT_OESC"]
    mat_d = np.array([[df03a.loc[g, c] for c in hm_cols] for g, _ in hm_genes], dtype=float)
    im = ax.imshow(np.clip(mat_d, -2.5, 2.5), cmap=F4P_DIV_CMAP, vmin=-2.5, vmax=2.5, aspect="auto")
    for ri, (g, _) in enumerate(hm_genes):
        for ci, c in enumerate(hm_cols):
            v = mat_d[ri, ci]
            if np.isfinite(v):
                star = ""
                if ci == 0 and pd.notna(df03a.loc[g, "Mac_TA_OESC_q"]) and df03a.loc[g, "Mac_TA_OESC_q"] < 0.05:
                    star = "*"
                elif ci == 1:
                    if pd.notna(df03a.loc[g, "Mac_vWAT8_OESC_q"]) and df03a.loc[g, "Mac_vWAT8_OESC_q"] < 0.05:
                        star = "*"
                    elif pd.notna(df03a.loc[g, "Mac_vWAT8_OESC_p"]) and df03a.loc[g, "Mac_vWAT8_OESC_p"] < 0.05:
                        star = "†"
                tc = "white" if abs(np.clip(v, -2.5, 2.5)) >= 1.45 else "black"
                ax.text(ci, ri, f"{v:+.2f}{star}", ha="center", va="center", fontsize=6.9, fontweight="bold", color=tc)
    ax.axvline(0.5, color="black", lw=1.8)
    for hy in [1.5, 4.5, 7.5, 11.5]:
        ax.axhline(hy, color="black", lw=1.0, ls="--")
    ax.set_xticks(np.arange(4))
    ax.set_xticklabels(["Mac TA\n(n=3/grp)", "Mac vWAT\n(n=8)", "R21 iWAT\n(n=1)", "R21 BAT\n(n=1)"], fontsize=8.2, fontweight="bold")
    ax.set_yticks(np.arange(len(hm_genes)))
    ax.set_yticklabels([x[1] for x in hm_genes], fontsize=7.6, fontweight="bold")
    ax.tick_params(length=0)
    style_heatmap_axes(ax, border_lw=1.8)
    cb = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.03)
    cb.set_label("OVXE vs SC log2FC (clipped +-2.5)", fontsize=8.0, fontweight="bold")
    ax.set_title("Stress Sensors & Depot Divergence (*q<.05, †p<.05)", fontsize=10.1, pad=10)
    add_panel_label(ax, "d", x=-0.28, y=1.06, fontsize=15)

    finalize_figure(fig, FIG_DIR / "Fig2_Mechanistic_Stress_Axes_Kynurenine_OCTN2_BA_Adipose", formats=("png", "pdf"), dpi=300)
    print("Generated Fig 2.")


# ==============================================================================
# FIGURE 3: Unbiased TA Secretome Specificity & Competing-Organ NicheNet Benchmark
# ==============================================================================
def build_fig3():
    apply_publication_style(FigureStyle(font_size=10.2, axes_linewidth=2.0, tick_length=5.5, lang="en", dpi=300))

    df03c = pd.read_csv(TAB_DIR / "03c_Unbiased_TA_Muscle_Secretome_Myokines_4Organ_TPM_Audit.csv")
    df03d = pd.read_csv(TAB_DIR / "03d_Competing_Organ_Secretome_NicheNet_CameraVIF_to_Adipose.csv")
    df03e = pd.read_csv(TAB_DIR / "03e_Competing_Organ_Summary_Benchmark_to_Adipose.csv")

    fig = plt.figure(figsize=(17.6, 11.4))
    gs = gridspec.GridSpec(2, 2, figure=fig, wspace=0.35, hspace=0.42,
                           left=0.085, right=0.975, top=0.935, bottom=0.085)

    # Panel a: 4-Organ TPM Origin Specificity of 68 Altered TA Secreted Genes
    ax = fig.add_subplot(gs[0, 0])
    df03c["log2_TA_vWAT"] = np.log2(df03c["Ratio_TA_over_vWAT"])
    cls_styles = {
        "Class1_Muscle_Dominant_Myokine":              (PALETTE["red_strong"], "o", 72, "Class 1: Muscle-Dominant (18)"),
        "Class2_Muscle_gt_WAT_but_BoneOrLiver_Higher": (PALETTE["amber"],      "D", 64, "Class 2: Bone/Liver Higher (3)"),
        "Class3_Adipose_Autocrine_High":               (PALETTE["neutral_dark"],"s", 46, "Class 3: Adipose-Autocrine High (47)"),
    }
    for cls, (col, mk, sz, lbl) in cls_styles.items():
        sub = df03c[df03c["Origin_Class"] == cls]
        ax.scatter(sub["TA_OESC_lfc"], sub["log2_TA_vWAT"], s=sz, marker=mk, facecolor=col,
                   edgecolor="black", lw=1.2, alpha=0.90 if "Class1" in cls else 0.72, label=lbl, zorder=5 if "Class1" in cls else 3)
    ax.axvline(0, color="black", lw=1.3, ls="--")
    ax.axhline(np.log2(1.5), color=PALETTE["blue_main"], lw=1.4, ls="--")
    ax.text(-3.7, np.log2(1.5) + 0.22, "TA / vWAT >= 1.5x threshold", fontsize=7.4, fontweight="bold", color=PALETTE["blue_main"])

    # Clean non-overlapping labels for top Class 1 myokines
    lbl_pos = {
        "Fndc5":    (-1.32,  6.03, (-0.85,  0.85)),
        "Wnt16":    (-3.34,  6.04, ( 0.45,  0.55)),
        "Ucn":      ( 1.64,  6.51, ( 0.35,  0.35)),
        "Hspb6":    (-0.69,  5.59, ( 0.55,  0.65)),
        "Fgf13":    (-0.58,  5.45, ( 0.65, -0.55)),
        "Nppc":     (-1.50,  4.49, (-0.95,  0.20)),
        "Pla2g2c":  ( 2.22,  4.87, ( 0.35, -0.35)),
        "Pla2g12a": (-1.73,  3.11, (-0.25,  0.90)),
        "C1qtnf3":  ( 1.34,  3.25, ( 0.35,  0.65)),
        "Adam11":   ( 1.63,  3.02, ( 0.55, -0.35)),
        "Hmgb1":    ( 0.46,  1.12, ( 0.55, -0.95)),
    }
    for g, (gx, gy, (dx, dy)) in lbl_pos.items():
        ax.annotate(g, xy=(gx, gy), xytext=(gx + dx, gy + dy), fontsize=7.6, fontweight="bold", color=PALETTE["ink"],
                    arrowprops=dict(arrowstyle="-", color="#555555", lw=0.85))
    ax.set_xlim(-3.9, 3.85)
    ax.set_ylim(-6.5, 7.6)
    ax.set_xlabel("Macrogen TA OVXE vs SC (log2FC; BH q < 0.05)")
    ax.set_ylabel("log2(TA Mean TPM / vWAT Mean TPM)")
    ax.set_title("Unbiased TA Secretome Origin Audit (68 Altered Genes)", fontsize=10.4, pad=10)
    ax.legend(loc="lower right", fontsize=7.5, frameon=False)
    despine(ax)
    add_panel_label(ax, "a", x=-0.14, y=1.06, fontsize=15)

    # Panel b: Top Class-1 Muscle-Dominant Myokines Across Mac TA & 5 R21 Hindlimb Muscles
    ax = fig.add_subplot(gs[0, 1])
    c1_list = ["Fndc5", "Nppc", "Wnt16", "Pla2g12a", "Hspb6", "Cryab", "Fgf13", "Atp1b1",
               "Ucn", "Pla2g2c", "Adam11", "Lrrtm3", "C1qtnf3", "Hmgb1"]
    c1_df = df03c.set_index("Gene_Symbol").loc[c1_list]
    hm_c = ["TA_OESC_lfc", "R21_TA_OESC", "R21_EDL_OESC", "R21_Femoral_OESC", "R21_Soleus_OESC"]
    mat_b = c1_df[hm_c].to_numpy(float)
    im_b = ax.imshow(np.clip(mat_b, -2.5, 2.5), cmap=F4P_DIV_CMAP, vmin=-2.5, vmax=2.5, aspect="auto")
    for ri in range(mat_b.shape[0]):
        for ci in range(mat_b.shape[1]):
            v = mat_b[ri, ci]
            if np.isfinite(v):
                tc = "white" if abs(np.clip(v, -2.5, 2.5)) >= 1.45 else "black"
                ax.text(ci, ri, f"{v:+.2f}", ha="center", va="center", fontsize=6.9, fontweight="bold", color=tc)
    ax.axhline(7.5, color="black", lw=1.6, ls="--")
    ax.axvline(0.5, color="black", lw=1.6)
    ax.axvline(3.5, color=PALETTE["green_dark"], lw=1.8, ls="--")
    ylbls = [f"{g} ({c1_df.loc[g,'Ratio_TA_over_vWAT']:.0f}x)" for g in c1_list]
    ax.set_yticks(np.arange(len(c1_list)))
    ax.set_yticklabels(ylbls, fontsize=7.8, fontweight="bold")
    ax.set_xticks(np.arange(5))
    ax.set_xticklabels(["Mac TA\n(n=3)", "R21 TA\n(Interm.)", "R21 EDL\n(White)", "R21 Fem\n(White)", "R21 Sol\n(Red)"], fontsize=7.9, fontweight="bold")
    ax.tick_params(length=0)
    style_heatmap_axes(ax, border_lw=1.8)
    cb = fig.colorbar(im_b, ax=ax, fraction=0.045, pad=0.03)
    cb.set_label("OVXE vs SC log2FC", fontsize=8.0, fontweight="bold")
    ax.set_title("Class-1 Muscle-Dominant Myokines (TA/vWAT TPM Ratio)", fontsize=10.2, pad=10)
    add_panel_label(ax, "b", x=-0.26, y=1.06, fontsize=15)

    # Panel c: Competing Upstream Organ Secretome NicheNet + Camera VIF Benchmark -> Adipose
    ax = fig.add_subplot(gs[1, 0])
    orgs = ["Muscle_TA", "WholeBone_C33", "Liver_Hepatokines"]
    org_lbls = ["Muscle TA\n(38 ligs)", "Whole-Bone C33\n(23 ligs)", "Liver Hep.\n(61 ligs)"]
    e_idx = df03e.set_index("Source_Organ")
    metrics = [
        ("vWAT8_OESC_MWU_q05",    "vWAT8 OE/SC\nMWU q<.05",  PALETTE["blue_main"]),
        ("vWAT8_OESC_Cam_p05",    "vWAT8 OE/SC\nCam p<.05",  PALETTE["teal"]),
        ("vWAT8_OEOC_MWU_q05",    "vWAT8 OE/OC\nMWU q<.05",  PALETTE["amber"]),
        ("R21_iWAT_OEOC_MWU_q05", "iWAT OE/OC\nMWU q<.05",   PALETTE["red_strong"]),
        ("R21_BAT_OESC_MWU_q05",  "BAT OE/SC\nMWU q<.05",    PALETTE["violet"]),
    ]
    xm = np.arange(len(metrics))
    bw = 0.25
    o_cols = [PALETTE["blue_main"], PALETTE["amber"], PALETTE["red_strong"]]
    for oi, (o, olbl, ocol) in enumerate(zip(orgs, org_lbls, o_cols)):
        n_tot = e_idx.loc[o, "N_Tested_Ligands"]
        pcts = [100.0 * e_idx.loc[o, m[0]] / n_tot for m in metrics]
        cnts = [int(e_idx.loc[o, m[0]]) for m in metrics]
        offs = (oi - 1) * bw
        ax.bar(xm + offs, pcts, width=bw, color=ocol, edgecolor="black", lw=1.2, label=olbl)
        for i, (pv, cv) in enumerate(zip(pcts, cnts)):
            ax.text(i + offs, pv + 1.3, f"{cv}", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color=ocol)

    ax.text(0.50, 0.94, "Strict Camera VIF BH q < 0.05 in vWAT8 (df=4): 0/38 Muscle, 0/23 Bone, 0/61 Liver\n2nd-Hit (OE/OC) Adipose Enrichment Dominated by Liver Hepatokines",
            transform=ax.transAxes, ha="center", va="top", fontsize=7.2, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", fc="#F7F8FA", ec="#777777", lw=1.0))
    ax.set_xticks(xm)
    ax.set_xticklabels([m[1] for m in metrics], fontsize=7.9, fontweight="bold")
    ax.set_ylim(0, 79)
    ax.set_ylabel("Share of Tested Organ Ligands Passing Threshold (%)")
    ax.set_title("Competing Upstream Organ NicheNet Benchmark -> Adipose", fontsize=10.3, pad=10)
    ax.legend(loc="upper right", bbox_to_anchor=(0.99, 0.80), fontsize=7.6, frameon=False)
    despine(ax)
    add_panel_label(ax, "c", x=-0.14, y=1.06, fontsize=15)

    # Panel d: Class-1 Muscle Myokine Downstream NicheNet Target Shifts (vWAT8 Camera t vs BAT MWU Z)
    ax = fig.add_subplot(gs[1, 1])
    c1_nn = df03d[(df03d["Source_Organ"] == "Muscle_TA") & (df03d["Origin_Class"] == "Class1_Muscle_Dominant_Myokine")].copy()
    c1_nn = c1_nn.dropna(subset=["vWAT8_OESC_Cam_t"]).sort_values("vWAT8_OESC_Cam_t")
    yd = np.arange(len(c1_nn))
    hd = 0.34
    t_v8 = c1_nn["vWAT8_OESC_Cam_t"].to_numpy()
    p_v8 = c1_nn["vWAT8_OESC_Cam_p"].to_numpy()
    z_bt = c1_nn["R21_BAT_OESC_MWU_Z"].to_numpy()
    z_iw = c1_nn["R21_iWAT_OESC_MWU_Z"].to_numpy()

    ax.barh(yd - hd/2, t_v8, height=hd, color=PALETTE["blue_main"], edgecolor="black", lw=1.1, label="vWAT8 Camera VIF t (df=4)")
    ax.barh(yd + hd/2, z_bt, height=hd, color=PALETTE["red_strong"], edgecolor="black", lw=1.1, label="R21 BAT Signed MWU Z")
    ax.axvline(0, color="black", lw=1.5)
    ax.axvline(-2.776, color=PALETTE["blue_main"], ls="--", lw=1.1, alpha=0.7)
    for i, (tv, pv, zb) in enumerate(zip(t_v8, p_v8, z_bt)):
        mk = "*" if pv < 0.05 else ""
        ax.text(tv - 0.10 if tv < 0 else tv + 0.10, i - hd/2, f"{tv:+.2f}{mk}", va="center",
                ha="right" if tv < 0 else "left", fontsize=7.2, fontweight="bold", color=PALETTE["blue_main"])
        if np.isfinite(zb):
            ax.text(zb - 0.10 if zb < 0 else zb + 0.10, i + hd/2, f"{zb:+.2f}", va="center",
                    ha="right" if zb < 0 else "left", fontsize=7.0, fontweight="bold", color=PALETTE["red_strong"])
    yl_d = [f"{r['Ligand_Mouse']} (TA {r['Src_LFC_OESC']:+.1f})" for _, r in c1_nn.iterrows()]
    ax.set_yticks(yd)
    ax.set_yticklabels(yl_d, fontsize=8.0, fontweight="bold")
    ax.set_xlim(-4.75, 2.55)
    ax.set_xlabel("Downstream Target Shift in Adipose (t / Z; *Camera p < 0.05)")
    ax.set_title("Class-1 Muscle Myokine Target Shifts (Fndc5, Fgf13, Nppc)", fontsize=10.2, pad=10)
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.42), fontsize=7.6, frameon=False)
    despine(ax)
    add_panel_label(ax, "d", x=-0.28, y=1.06, fontsize=15)

    finalize_figure(fig, FIG_DIR / "Fig3_Unbiased_TA_Myokine_Secretome_and_CompetingOrgan_Benchmark", formats=("png", "pdf"), dpi=300)
    print("Generated Fig 3.")


# ==============================================================================
# FIGURE 4: Same-Rat TA<->vWAT Coupling, Competing-Organ Competition, & Audited Model
# ==============================================================================
def build_fig4():
    apply_publication_style(FigureStyle(font_size=10.2, axes_linewidth=2.0, tick_length=5.5, lang="en", dpi=300))

    df04a = pd.read_csv(TAB_DIR / "04a_SameRat_Matched_Animal_Manifest_n8_TA_vWAT.csv")
    df04b = pd.read_csv(TAB_DIR / "04b_SameRat_n8_TA_StressPrograms_to_vWAT_Modules.csv")
    df04c = pd.read_csv(TAB_DIR / "04c_SameRat_n8_Class1_Myokines_to_vWAT_WithBoneLiverControls.csv")
    df04d = pd.read_csv(TAB_DIR / "04d_Competing_Organ_Secretome_HeadToHead_to_vWAT.csv")

    vwat_nl2 = pd.read_csv(TAB_DIR / "01_NormLog2_vWAT_clean_n8.csv", index_col=0); vwat_nl2.index = vwat_nl2.index.astype(int)
    ta_nl2   = pd.read_csv(TAB_DIR / "01_NormLog2_Macrogen_TA_n12.csv", index_col=0); ta_nl2.index = ta_nl2.index.astype(int)
    ga       = pd.read_csv(BASE / "outputs/DryLab_Complete_2026-11-18/de_qc/inputs/gene_annotation.csv").set_index("Gene_ID")
    sym_to_gids = ga.groupby("Gene_Symbol").groups

    def pick_gid(sym):
        gids = [int(g) for g in sym_to_gids.get(sym, []) if int(g) in ta_nl2.index or int(g) in vwat_nl2.index]
        if not gids: return None
        return max(gids, key=lambda g: (float(ta_nl2.loc[g].mean()) if g in ta_nl2.index else 0) + (float(vwat_nl2.loc[g].mean()) if g in vwat_nl2.index else 0))

    def mod_z(nl2, samps, syms):
        gids = [g for s in syms if (g := pick_gid(s)) is not None and g in nl2.index]
        mat = nl2.loc[gids, samps].to_numpy(float)
        z = (mat - mat.mean(axis=1, keepdims=True)) / np.maximum(mat.std(axis=1, keepdims=True), 1e-8)
        return z.mean(axis=0)

    fig = plt.figure(figsize=(17.8, 11.8))
    gs = gridspec.GridSpec(2, 2, figure=fig, wspace=0.35, hspace=0.40,
                           left=0.095, right=0.975, top=0.935, bottom=0.075)

    # Panel a: Same-Rat (n = 8) TA Stress & Class-1 Myokines <-> vWAT Core Modules (CtrlLocal r)
    ax = fig.add_subplot(gs[0, 0])
    vmods = ["vWAT_ERa_Response", "vWAT_ECM_Fibrosis", "vWAT_Retn_IR_Adipokine", "vWAT_M2_MHCII"]
    vmod_short = ["vWAT\nERa Resp.", "vWAT\nECM Fibr.", "vWAT\nRetn / IR", "vWAT\nM2/MHC-II"]
    rows_a = [
        ("04b", "TA_Slc22a5_OCTN2",      "TA Slc22a5 (OCTN2)"),
        ("04b", "TA_FAO_Carnitine_Core", "TA FAO/Carnitine Core"),
        ("04b", "TA_KAT_KynClearance",   "TA KAT (Kyn Clear.)"),
        ("04b", "TA_BCAA_Catabolism",    "TA BCAA Catabolism"),
        ("04b", "TA_Fndc5_Irisin",       "TA Fndc5 (Irisin)"),
        ("04c", "Fgf13",                 "TA Fgf13 (44x)"),
        ("04c", "Hspb6",                 "TA Hspb6 (48x)"),
        ("04c", "Pla2g12a",              "TA Pla2g12a (8.6x)"),
        ("04c", "Pla2g2c",               "TA Pla2g2c (29x)"),
        ("04c", "Hmgb1",                 "TA Hmgb1 (DAMP)"),
        ("04c", "Ucn",                   "TA Ucn (91x)"),
        ("04c", "Adam11",                "TA Adam11 (8.1x)"),
        ("04c", "C1qtnf3",               "TA C1qtnf3 (9.5x, R21-)"),
    ]
    b_idx = df04b.set_index(["TA_Stress_Program", "vWAT_Target_Module"])
    c_idx = df04c.set_index(["Myokine", "vWAT_Module"])
    mat_a = np.zeros((len(rows_a), len(vmods)))
    p_a   = np.ones((len(rows_a), len(vmods)))
    loo_a = np.zeros((len(rows_a), len(vmods)))
    for ri, (src, key, _) in enumerate(rows_a):
        for ci, vm in enumerate(vmods):
            tbl = b_idx if src == "04b" else c_idx
            mat_a[ri, ci] = tbl.loc[(key, vm), "CtrlLocal_r"]
            p_a[ri, ci]   = tbl.loc[(key, vm), "CtrlLocal_p"]
            loo_a[ri, ci] = tbl.loc[(key, vm), "CtrlLocal_LOO_Flips"]

    im_a = ax.imshow(mat_a, cmap=F4P_DIV_CMAP, vmin=-1.0, vmax=1.0, aspect="auto")
    for ri in range(mat_a.shape[0]):
        for ci in range(mat_a.shape[1]):
            rv, pv, lv = mat_a[ri, ci], p_a[ri, ci], loo_a[ri, ci]
            mk = "†" if (pv < 0.05 and lv == 0) else ""
            tc = "white" if abs(rv) >= 0.62 else "black"
            ax.text(ci, ri, f"{rv:+.2f}{mk}", ha="center", va="center", fontsize=7.2,
                    fontweight="bold" if pv < 0.05 else "normal", color=tc)
    ax.axhline(3.5, color="black", lw=1.4, ls="--")
    ax.set_xticks(np.arange(len(vmods)))
    ax.set_xticklabels(vmod_short, fontsize=8.2, fontweight="bold")
    ax.set_yticks(np.arange(len(rows_a)))
    ax.set_yticklabels([r[2] for r in rows_a], fontsize=7.6, fontweight="bold")
    ax.tick_params(length=0)
    style_heatmap_axes(ax, border_lw=1.8)
    cb = fig.colorbar(im_a, ax=ax, fraction=0.045, pad=0.03)
    cb.set_label("CtrlLocal Partial r (n = 8)", fontsize=8.0, fontweight="bold")
    ax.set_title("Same-Rat TA <-> vWAT Coupling (†nom. p<.05, LOO=0; 0 FDR)", fontsize=9.8, pad=10)
    add_panel_label(ax, "a", x=-0.32, y=1.06, fontsize=15)

    # Panel b: 2x2 Sub-Scatter of Representative Same-Rat (n=8) Pairs
    gs_b = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=gs[0, 1], wspace=0.38, hspace=0.48)
    s_ta8   = df04a["TA_Sample"].tolist()
    s_vw8   = df04a["vWAT_Sample"].tolist()
    grps8   = df04a["Group"].tolist()
    y_retn  = mod_z(vwat_nl2, s_vw8, ["Retn","Serpine1","Serpine2","Zbtb16","Klf15","Mfap4"])
    y_era   = mod_z(vwat_nl2, s_vw8, ["Esr1","Padi2","Lifr","Prlr","A1bg","Greb1","Stat5a","Stat5b","Socs2","Igf1","Ghr","Pnrc1"])

    sc_specs = [
        ("Fgf13",    y_retn, "TA Fgf13 (log2 norm)",   "vWAT Retn/IR Z",  "CtrlLocal r=-0.94†\nCtrlLiv -0.72"),
        ("Hspb6",    y_retn, "TA Hspb6 (log2 norm)",   "vWAT Retn/IR Z",  "CtrlLocal r=-0.85†\nCtrlLiv -0.88"),
        ("Pla2g2c",  y_retn, "TA Pla2g2c (log2 norm)", "vWAT Retn/IR Z",  "Raw/Loc r=+0.85†\nClkAdj +0.83"),
        ("Slc22a5",  y_era,  "TA Slc22a5 (OCTN2)",     "vWAT ERa Resp Z", "CtrlLocal r=+0.80†\nWithinGrp +0.75"),
    ]
    for idx_s, (gene, yv, xl, yl, stat_txt) in enumerate(sc_specs):
        ax_s = fig.add_subplot(gs_b[idx_s // 2, idx_s % 2])
        xv = ta_nl2.loc[pick_gid(gene), s_ta8].to_numpy(float)
        zfit = np.polyfit(xv, yv, 1)
        xx = np.linspace(xv.min() - 0.15, xv.max() + 0.15, 50)
        ax_s.plot(xx, np.polyval(zfit, xx), "--", color=PALETTE["neutral_dark"], lw=1.5, zorder=2)
        for xi, yi, gi in zip(xv, yv, grps8):
            ax_s.scatter([xi], [yi], **group_marker_kwargs(gi, size=58), zorder=5)
        ax_s.set_xlabel(xl, fontsize=7.6)
        ax_s.set_ylabel(yl, fontsize=7.6)
        ax_s.tick_params(labelsize=7.3)
        pos_top_left = (idx_s == 2)
        ax_s.text(0.05 if (zfit[0] < 0 or pos_top_left) else 0.96, 0.94 if pos_top_left else 0.06, stat_txt,
                  transform=ax_s.transAxes, fontsize=6.7, fontweight="bold",
                  ha="left" if (zfit[0] < 0 or pos_top_left) else "right", va="top" if pos_top_left else "bottom",
                  bbox=dict(boxstyle="round,pad=0.20", fc="#F7F8FA", ec="#999999", lw=0.8))
        despine(ax_s)
        if idx_s == 0:
            add_panel_label(ax_s, "b", x=-0.30, y=1.14, fontsize=15)
            leg_handles = [
                Line2D([0],[0], marker="o", ls="none", mfc="white", mec=PALETTE["blue_main"], mew=1.7, ms=6, label="SC (3)"),
                Line2D([0],[0], marker="o", ls="none", mfc=PALETTE["blue_secondary"], mec="black", mew=1.2, ms=6, label="SE (1)"),
                Line2D([0],[0], marker="s", ls="none", mfc=PALETTE["red_1"], mec=PALETTE["red_strong"], mew=1.5, ms=6, label="OVXC (2)"),
                Line2D([0],[0], marker="s", ls="none", mfc=PALETTE["red_strong"], mec="black", mew=1.2, ms=6, label="OVXE (2)"),
            ]
            ax_s.legend(handles=leg_handles, ncol=4, loc="upper left", bbox_to_anchor=(-0.05, 1.32), fontsize=7.1, columnspacing=0.6, handletextpad=0.2)

    # Panel c: Head-to-Head Competing Organ Secretome Attribution (n=7 Matched Rats!)
    ax = fig.add_subplot(gs[1, 0])
    c_outs = ["vWAT_Global_OVXE_Axis", "vWAT_ECM_Fibrosis", "vWAT_Retn_IR_Adipokine"]
    c_lbls = ["vWAT Global\nOVXE Axis", "vWAT ECM\nFibrosis", "vWAT Retn / IR\nAdipokines"]
    d4 = df04d.set_index("vWAT_Outcome")
    xc = np.arange(len(c_outs))
    bw = 0.18
    # Plot 4 bars per outcome: (1) TA|Bone, (2) Bone|TA, (3) TA|Liver, (4) Liver|TA
    v_tb = [d4.loc[o, "TA_given_Bone_r"]  for o in c_outs]
    v_bt = [d4.loc[o, "Bone_given_TA_r"]  for o in c_outs]
    v_tl = [d4.loc[o, "TA_given_Liver_r"] for o in c_outs]
    v_lt = [d4.loc[o, "Liver_given_TA_r"] for o in c_outs]
    p_lt = [d4.loc[o, "Liver_given_TA_p"] for o in c_outs]
    p_bt = [d4.loc[o, "Bone_given_TA_p"]  for o in c_outs]

    ax.bar(xc - 1.5*bw, v_tb, width=bw, color=PALETTE["blue_secondary"], edgecolor="black", lw=1.2, label="TA Myokines | Bone (n=7)")
    ax.bar(xc - 0.5*bw, v_bt, width=bw, color=PALETTE["amber"],          edgecolor="black", lw=1.2, label="Bone C33 | TA (n=7)")
    ax.bar(xc + 0.5*bw, v_tl, width=bw, color=PALETTE["blue_light"],     edgecolor="black", lw=1.2, hatch="//", label="TA Myokines | Liver (n=7)")
    ax.bar(xc + 1.5*bw, v_lt, width=bw, color=PALETTE["red_strong"],     edgecolor="black", lw=1.2, label="Liver Hepatokines | TA (n=7)")
    ax.axhline(0, color="black", lw=1.5)

    for i in range(len(c_outs)):
        for off, val, pv, col in [
            (-1.5*bw, v_tb[i], 1.0,    PALETTE["blue_main"]),
            (-0.5*bw, v_bt[i], p_bt[i], "#9A6B00"),
            ( 0.5*bw, v_tl[i], 1.0,    PALETTE["subink"]),
            ( 1.5*bw, v_lt[i], p_lt[i], PALETTE["red_strong"]),
        ]:
            mk = "*" if pv < 0.05 else ("†" if pv < 0.06 else "")
            ax.text(i + off, val + (0.04 if val >= 0 else -0.05), f"{val:+.2f}{mk}",
                    ha="center", va="bottom" if val >= 0 else "top", fontsize=7.0, fontweight="bold", color=col)

    ax.text(0.50, 0.05, "Liver Hepatokines (*p=.0028 ECM, *p=.044 Global) & Bone (†p=.051 ECM)\nremain positive after adjusting for TA; TA collapses after Liver/Bone control.",
            transform=ax.transAxes, ha="center", va="bottom", fontsize=7.2, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", fc="#FDF2F2", ec=PALETTE["red_strong"], lw=1.0))
    ax.set_xticks(xc)
    ax.set_xticklabels(c_lbls, fontsize=8.4, fontweight="bold")
    ax.set_ylim(-1.28, 1.38)
    ax.set_ylabel("Conditional Partial Correlation r (Same-Rat n = 7)")
    ax.set_title("Head-to-Head Competing Organ Secretome Test -> vWAT", fontsize=10.3, pad=10)
    ax.legend(ncol=2, loc="upper center", bbox_to_anchor=(0.50, 1.00), fontsize=7.2, frameon=False)
    despine(ax)
    add_panel_label(ax, "c", x=-0.15, y=1.06, fontsize=15)

    # Panel d: Forensically Audited Systems Evidence Verdict Card Diagram
    ax = fig.add_subplot(gs[1, 1])
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis("off")
    ax.set_title("Audited Evidence Verdict: Muscle -> Serum -> Adipose Axis", fontsize=10.3, pad=10)

    def card(y0, h, title, body, fc, ec, tcol):
        ax.add_patch(FancyBboxPatch((0.15, y0), 9.7, h, boxstyle="round,pad=0.14,rounding_size=0.22",
                                    facecolor=fc, edgecolor=ec, lw=1.8))
        ax.text(0.42, y0 + h - 0.22, title, ha="left", va="top", fontsize=8.4, fontweight="bold", color=tcol)
        ax.text(0.42, y0 + h - 0.80, body, ha="left", va="top", fontsize=7.6, color=PALETTE["ink"], linespacing=1.42)

    card(6.85, 2.95,
         "1. REFUTED / NOT SUPPORTED BY CURRENT DATA (DROP CLAIMS)",
         "• White-muscle LongAC (C16/C18/C18:1 +1.4 to +2.1) is TRAPPED in muscle; Blood is flat (-0.18 to +0.07).\n"
         "• Serum LongAC/C2 (+5.48) & Cer(16:0/18:0) surges were <LOD artifacts (Blood C2 0.030 < LOD 0.044).\n"
         "• No global Blood mediation of Muscle<->Adipose metabolome (Delta rho = -0.008); TA fails vs Liver/Bone on vWAT ECM.",
         "#FFF1F0", PALETTE["red_strong"], PALETTE["red_strong"])

    card(3.45, 3.05,
         "2. SUPPORTED SPECIFIC MUSCLE CANDIDATES (FOR FOLLOW-UP VALIDATION)",
         "• Metabolite Axis (n=1, 4/4 >= LLOQ): White-muscle KAT1-4↓ (Soleus Ppargc1a/Kyat3↑ spared) -> Blood Kynurenine\n"
         "  1.89->5.38 uM (+1.51) -> BAT Kyn (+4.30) & Ahr/Cyp1a1↑ (vWAT8 AhR NS); plus systemic HArg↓ (-1.20).\n"
         "• Myokine Axis (TA n=3, 4-Organ TPM-Filtered): Lost Fndc5/Irisin (65x, -1.32*, vWAT8 Cam p=.021, BAT Z=-1.81),\n"
         "  Nppc (22x, -1.50*, BAT Z=-2.18), Fgf13/Hspb6 (same-rat r=-0.94/-0.85) & higher Pla2g2c/Ucn/Hmgb1.",
         "#EEF8F1", PALETTE["green_dark"], PALETTE["green_dark"])

    card(0.15, 2.95,
         "3. STRONGER COMPETING / PARALLEL SYSTEMIC DRIVERS OF ADIPOSE INJURY",
         "• Parallel Systemic Axis: Pan-organ ERa loss (vWAT8 Cam p=.0115) + 7/8 Slc22a5 (OCTN2) suppression drives\n"
         "  simultaneous local FAO bottlenecks in white muscles, liver, and BAT independently of serum LongAC export.\n"
         "• Liver -> Blood -> Adipose Dominates: Liver hepatokines explain vWAT ECM (Liver|TA r=+0.96, p=.0028) & 2nd-hit\n"
         "  NicheNet (21 iWAT / 8 BAT hits); Blood conjugated bile acids (4/4 >= LLOQ) drop (-0.5 to -2.4) -> BAT BA -5.23.",
         "#EEF4FB", PALETTE["blue_main"], PALETTE["blue_main"])

    add_panel_label(ax, "d", x=-0.04, y=1.06, fontsize=15)

    finalize_figure(fig, FIG_DIR / "Fig4_SameRat_Coupling_OrganCompetition_and_AuditedModel", formats=("png", "pdf"), dpi=300)
    print("Generated Fig 4.")


if __name__ == "__main__":
    build_fig1()
    build_fig2()
    build_fig3()
    build_fig4()
    print("ALL 4 FIGURES GENERATED IN:", FIG_DIR)
