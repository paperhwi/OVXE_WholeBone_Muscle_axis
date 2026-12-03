# -*- coding: utf-8 -*-
"""
generate_nm_figures_4_and_6.py
Generates bespoke 6-panel Nature Metabolism Main Figure 4 (5-Muscle Comparison:
Mass, Bone Proximity, Red vs White Axis) and Main Figure 6 (Adipose-Centered
Multi-Organ Impact: eWAT/iWAT/BAT Divergence, Beta-Oxidation Spillover, Serum
Bridge, Pan-Organ OCTN2 & Systems Model) strictly following the figures4papers
publication house style, and stages Figures 1-6 (PNG + PDF) cleanly.
"""
from __future__ import annotations

import shutil
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import FancyBboxPatch
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "06_figure_generation"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from figures4papers_style import (
    FigureStyle,
    PALETTE,
    F4P_DIV_CMAP,
    apply_publication_style,
    despine,
    style_heatmap_axes,
    add_panel_label,
    finalize_figure,
)

# Paths
OUT_ROOT = Path(r"D:\HN00222960\outputs\Nature_Metabolism_Manuscript_2026-12-03")
FIG_OUT  = OUT_ROOT / "figures"
FIG_OUT.mkdir(parents=True, exist_ok=True)

M_TAB    = Path(r"D:\HN00222960\outputs\FiveMuscle_BoneSecretome_Axis_Analysis_2026-12-01\tables")
T_TAB    = Path(r"D:\HN00222960\outputs\MultiOmics_Metabolome_MultiOrgan_3Cohort_Meta_2026-12-01\tables")

NAT_FIG  = Path(r"D:\HN00222960\outputs\Nature_Manuscript_Draft_2026-11-21\figures")
META_FIG = Path(r"D:\HN00222960\outputs\MultiOmics_Metabolome_MultiOrgan_3Cohort_Meta_2026-12-01\figures")


def stage_existing_figures():
    mapping = [
        (NAT_FIG  / "Fig2_WholeBone_Secretome_and_scRNA_Origin",
         FIG_OUT  / "Fig1_WholeBone_BulkRNA_Secretome_and_scRNA"),
        (NAT_FIG  / "Fig3_Osteoclast_OVXE_Surge_and_Pseudobulk_Validation",
         FIG_OUT  / "Fig2_InVitro_Osteoclast_OVXE_Priming"),
        (NAT_FIG  / "Fig5_TA_Muscle_Reaudit_and_Selective_Coupling",
         FIG_OUT  / "Fig3_Bone_TA_Muscle_Secretome_Interaction"),
        (META_FIG / "Fig1_FiveMuscle_Paired_Metabolome_and_Transcriptome_Integration",
         FIG_OUT  / "Fig5_Metabolomics_IncompleteBetaOx_Serum_and_Muscle"),
    ]
    for src, dst in mapping:
        for ext in (".png", ".pdf"):
            s = src.with_suffix(ext)
            d = dst.with_suffix(ext)
            assert s.exists(), f"Missing {s}"
            shutil.copy2(s, d)
    print("Staged Figures 1, 2, 3, and 5 (PNG + PDF).")


# ==============================================================================
# FIGURE 4: Five-Muscle Comparison (Red/White, Bone Proximity, Muscle Mass)
# ==============================================================================
def build_figure_4():
    apply_publication_style(FigureStyle(font_size=10.5, axes_linewidth=2.0, tick_length=5.5, lang="en", dpi=300))

    df13 = pd.read_csv(M_TAB / "13_Definitive_FiveMuscle_Traits_vs_BoneAxis_Master.csv").set_index("Muscle")
    df14 = pd.read_csv(M_TAB / "14_Trait_vs_Response_Spearman_Matrix_5Muscles.csv").set_index("Trait")
    df18 = pd.read_csv(M_TAB / "18_ZeroBatch_OEOC_Shared_and_TraitDivergent_Genes.csv").set_index("Gene_Symbol")

    fig = plt.figure(figsize=(16.8, 10.6))
    gs = gridspec.GridSpec(2, 3, figure=fig, wspace=0.32, hspace=0.40,
                           left=0.055, right=0.975, top=0.94, bottom=0.085)

    # ------------------------------------------------------------------
    # Panel a: Empirical MyHC Composition & Macrogen TA Reproduction
    # ------------------------------------------------------------------
    ax_a = fig.add_subplot(gs[0, 0])
    order_a = ["Soleus", "TA", "Gastroc", "EDL", "Femoral"]
    x_a = np.arange(len(order_a))
    t1  = df13.loc[order_a, "Myh7_TypeI_Pct"].values
    t2a = df13.loc[order_a, "Myh2_TypeIIa_Pct"].values
    t2x = df13.loc[order_a, "Myh1_TypeIIx_Pct"].values
    t2b = df13.loc[order_a, "Myh4_TypeIIb_Pct"].values

    ax_a.bar(x_a, t1,  width=0.62, color=PALETTE["red_strong"], edgecolor="black", lw=1.6, label="Type I (Myh7, Red)")
    ax_a.bar(x_a, t2a, bottom=t1, width=0.62, color=PALETTE["amber"], edgecolor="black", lw=1.6, label="Type IIa (Myh2)")
    ax_a.bar(x_a, t2x, bottom=t1+t2a, width=0.62, color=PALETTE["blue_secondary"], edgecolor="black", lw=1.6, label="Type IIx (Myh1)")
    ax_a.bar(x_a, t2b, bottom=t1+t2a+t2x, width=0.62, color=PALETTE["blue_light"], edgecolor="black", lw=1.6, label="Type IIb (Myh4, White)")

    mass_tags = ["Deep · 115 mg", "Shaft · 530 mg", "Superf. · 1450 mg", "Deep · 130 mg", "Shaft · 2200 mg"]
    for i, m in enumerate(order_a):
        ax_a.text(i, 103.5, mass_tags[i], ha="center", va="bottom", fontsize=7.6, fontweight="bold",
                  color=PALETTE["blue_main"] if "Shaft" in mass_tags[i] else PALETTE["subink"])
        if t1[i] > 20:
            ax_a.text(i, t1[i]/2, f"{t1[i]:.1f}%\nType I", ha="center", va="center", fontsize=8.0, fontweight="bold", color="white")
        if t2x[i] > 16:
            ax_a.text(i, t1[i]+t2a[i]+t2x[i]/2, f"{t2x[i]:.0f}% IIx", ha="center", va="center", fontsize=7.8, fontweight="bold", color="white")
        if t2b[i] > 25:
            ax_a.text(i, t1[i]+t2a[i]+t2x[i]+t2b[i]/2, f"{t2b[i]:.0f}% IIb", ha="center", va="center", fontsize=8.0, fontweight="bold", color=PALETTE["ink"])

    ax_a.set_xticks(x_a)
    ax_a.set_xticklabels(["Soleus\n(ρ=+0.18*)", "TA\n(ρ=+0.51***)", "Gastroc*\n(ρ=+0.15*)", "EDL†\n(OE/OC+)", "Femoral\n(ρ=-0.01)"],
                         fontsize=8.3, fontweight="bold")
    ax_a.set_ylabel("Empirical MyHC Isoform Share (%)")
    ax_a.set_ylim(0, 134)
    ax_a.set_yticks([0, 25, 50, 75, 100])
    ax_a.set_title("Empirical Fiber Composition & TA Repro", fontsize=10.5, pad=10)
    ax_a.legend(ncol=2, loc="upper center", bbox_to_anchor=(0.5, 1.015), fontsize=7.5, columnspacing=0.9, handlelength=1.1)
    despine(ax_a)
    add_panel_label(ax_a, "a", x=-0.13, y=1.06, fontsize=14.5)

    # ------------------------------------------------------------------
    # Panel b: Red vs White Fiber Axis (4-Axis Reception vs White Share)
    # ------------------------------------------------------------------
    ax_b = fig.add_subplot(gs[0, 1])
    mus_list = ["Soleus", "TA", "Gastroc", "EDL", "Femoral"]
    w_pct = df13.loc[mus_list, "Myh4_TypeIIb_Pct"].values
    y_oesc = df13.loc[mus_list, "Repro_4CanonAxes_Clean_MeanDir"].values
    y_oeoc = df13.loc[mus_list, "ZeroBatch_OEOC_4Canon_MeanDir"].values
    insr_v = df13.loc[mus_list, "Base_Insr"].values

    m_colors = {"Soleus": PALETTE["red_strong"], "TA": PALETTE["blue_main"], "Gastroc": PALETTE["amber"],
                "EDL": PALETTE["teal"], "Femoral": PALETTE["violet"]}
    m_shapes = {"Soleus": "o", "TA": "D", "Gastroc": "^", "EDL": "v", "Femoral": "s"}

    # Trendlines
    z1 = np.polyfit(w_pct, y_oesc, 1)
    z2 = np.polyfit(w_pct, y_oeoc, 1)
    xx = np.linspace(0, 84, 100)
    ax_b.plot(xx, np.polyval(z1, xx), "--", color=PALETTE["red_strong"], lw=1.8, alpha=0.8, label="OVXE/SC (ρ = -0.80)")
    ax_b.plot(xx, np.polyval(z2, xx), ":", color=PALETTE["blue_main"], lw=2.0, alpha=0.85, label="Zero-Batch OE/OC (ρ = -0.70)")
    ax_b.axhline(0, color=PALETTE["neutral_dark"], lw=1.2, ls="-")

    lbl_offsets = {
        "Soleus":  (4,   0.03),
        "TA":      (-10, 0.08),
        "Gastroc": (-11, 0.055),
        "EDL":     (-12, -0.105),
        "Femoral": (3,   0.045),
    }
    for i, m in enumerate(mus_list):
        ax_b.plot([w_pct[i], w_pct[i]], [y_oeoc[i], y_oesc[i]], "-", color=m_colors[m], lw=1.2, alpha=0.45)
        ax_b.scatter(w_pct[i], y_oesc[i], s=105, marker=m_shapes[m], facecolor=m_colors[m], edgecolor="black", lw=1.5, zorder=5)
        ax_b.scatter(w_pct[i], y_oeoc[i], s=78, marker=m_shapes[m], facecolor="white", edgecolor=m_colors[m], lw=1.8, zorder=4)
        dx, dy = lbl_offsets[m]
        extra = f"\n(Insr {insr_v[i]:.2f}, 78%)" if m == "Soleus" else f"\n(Insr {insr_v[i]:.2f})"
        ax_b.text(w_pct[i] + dx, y_oesc[i] + dy, m + extra, fontsize=7.6, fontweight="bold",
                  color=m_colors[m], ha="left" if dx >= 0 else "center")

    ax_b.text(0.57, 0.95, "Size-Matched Pair (~120 mg):\nRed Soleus (+0.48, 78%)\nvs White EDL (-0.21† / +0.12 OE/OC)",
              transform=ax_b.transAxes, fontsize=7.5, fontweight="bold", va="top", ha="center",
              bbox=dict(boxstyle="round,pad=0.32", facecolor="#F4F7FB", edgecolor=PALETTE["blue_main"], lw=1.2))

    ax_b.set_xlabel("Empirical White Fiber Share (% Type IIb Myh4)")
    ax_b.set_ylabel("4-Axis Bone–TA Concordance (log2FC)")
    ax_b.set_xlim(-6, 102)
    ax_b.set_ylim(-0.36, 0.66)
    ax_b.set_title("Red vs White Axis: Vascular/Insr Reception", fontsize=10.5, pad=10)
    ax_b.legend(loc="lower left", fontsize=7.8, handlelength=1.8)
    despine(ax_b)
    add_panel_label(ax_b, "b", x=-0.13, y=1.06, fontsize=14.5)

    # ------------------------------------------------------------------
    # Panel c: Bone Proximity Axis (Direct Shaft RMS & Local Postn Feedback)
    # ------------------------------------------------------------------
    ax_c = fig.add_subplot(gs[0, 2])
    order_c = ["TA", "Femoral", "EDL", "Soleus", "Gastroc"]
    peri_genes = ["Postn", "Col11a1", "Thbs4", "Tnmd", "Cilp2"]
    peri_means = [df18.loc[peri_genes, m].mean() for m in order_c]
    rms_vals   = [df13.loc[m, "OEOC_RMS_ZeroBatch"] for m in order_c]
    n2f_vals   = [int(df13.loc[m, "OEOC_N2F_ZeroBatch"]) for m in order_c]
    c_cols     = [PALETTE["blue_main"], PALETTE["blue_secondary"], PALETTE["teal"], PALETTE["red_strong"], PALETTE["amber"]]

    x_c = np.arange(len(order_c))
    bars_c = ax_c.bar(x_c, peri_means, width=0.60, color=c_cols, edgecolor="black", lw=1.7)
    ax_c.axhline(0, color="black", lw=1.6)
    ax_c.axvline(1.5, color=PALETTE["neutral_dark"], lw=1.3, ls="--")

    for i, (val, rms, n2f) in enumerate(zip(peri_means, rms_vals, n2f_vals)):
        y_t = val + 0.16 if val >= 0 else val - 0.18
        va_t = "bottom" if val >= 0 else "top"
        ax_c.text(i, y_t, f"{val:+.2f}", ha="center", va=va_t, fontsize=8.5, fontweight="bold", color=c_cols[i])
        ax_c.text(i, 4.78, f"RMS {rms:.2f}\n({n2f:,} ≥2×)", ha="center", va="top", fontsize=7.1, fontweight="bold",
                  color=PALETTE["blue_main"] if i < 2 else PALETTE["subink"],
                  bbox=dict(boxstyle="round,pad=0.18", facecolor="#F4F7FB" if i < 2 else "#F9F9F9",
                            edgecolor=PALETTE["blue_main"] if i < 2 else PALETTE["neutral"], lw=0.9))

    ax_c.text(0.5, 5.56, "Direct Cortical Shaft\n(Peak 2nd-Hit RMS)", ha="center", va="top", fontsize=7.9, fontweight="bold", color=PALETTE["blue_main"])
    ax_c.text(3.0, 5.56, "Non-Shaft (Deep / Superficial)", ha="center", va="top", fontsize=7.9, fontweight="bold", color=PALETTE["subink"])

    ax_c.set_xticks(x_c)
    ax_c.set_xticklabels(["TA\n(Tibial Shaft)", "Femoral\n(Femur Shaft)", "EDL\n(Deep Ant.)", "Soleus\n(Deep Post.)", "Gastroc\n(Superficial)"],
                         fontsize=8.0, fontweight="bold")
    ax_c.set_ylabel("Local Periosteal ECM Mean log2FC (OE/OC)\n(Postn, Col11a1, Thbs4, Tnmd, Cilp2)")
    ax_c.set_ylim(-3.2, 5.75)
    ax_c.set_title("Bone Proximity: Shaft Reactivity & Postn Feedback", fontsize=10.5, pad=10)
    despine(ax_c)
    add_panel_label(ax_c, "c", x=-0.14, y=1.06, fontsize=14.5)

    # ------------------------------------------------------------------
    # Panel d: Muscle Mass (SA/V) Axis (115 -> 2200 mg Monotonic Decline)
    # ------------------------------------------------------------------
    ax_d = fig.add_subplot(gs[1, 0])
    order_d = ["Soleus", "EDL", "TA", "Gastroc", "Femoral"]
    logm = df13.loc[order_d, "log10_Mass_mg"].values
    ecm_v  = df13.loc[order_d, "Mod_ECM_Fibrosis_OEOC"].values
    comp_v = df13.loc[order_d, "Mod_Complement_OEOC"].values
    ax4_v  = df13.loc[order_d, "ZeroBatch_OEOC_4Canon_MeanDir"].values

    ax_d.axhline(0, color=PALETTE["neutral_dark"], lw=1.2, ls="--")
    ax_d.plot(logm, ecm_v,  "-o", color=PALETTE["blue_main"], lw=2.4, ms=8.5, mec="black", mew=1.4, label="ECM / Collagen Fibrosis (ρ = -0.90)")
    ax_d.plot(logm, comp_v, "-s", color=PALETTE["red_strong"], lw=2.4, ms=8.0, mec="black", mew=1.4, label="Complement / Coagulation (ρ = -0.90)")
    ax_d.plot(logm, ax4_v,  "-D", color=PALETTE["teal"], lw=2.3, ms=8.0, mec="black", mew=1.4, label="4-Axis Bone Penetration (ρ = -0.80)")

    mass_lbls = [("Soleus\n(115 mg)", 2.06, 0.92), ("EDL\n(130 mg)", 2.22, 0.92), ("TA\n(530 mg)", 2.72, 0.62),
                 ("Gastroc\n(1450 mg)", 3.12, 0.62), ("Femoral\n(2200 mg)", 3.35, 0.62)]
    for lbl, lx, ly in mass_lbls:
        ax_d.text(lx, ly, lbl, ha="center", va="bottom", fontsize=7.4, fontweight="bold", color=PALETTE["subink"])

    ax_d.set_xlabel("Muscle Mass: log10(Reference Adult Rat Wet Mass, mg)")
    ax_d.set_ylabel("Zero-Batch 2nd-Hit Shift (OVXE vs OVXC, log2FC)")
    ax_d.set_xlim(1.94, 3.48)
    ax_d.set_ylim(-2.15, 1.38)
    ax_d.set_title("Muscle Mass (SA/V): Decay in Fibrosis & Penetration", fontsize=10.5, pad=10)
    ax_d.legend(loc="lower left", fontsize=7.8, handlelength=1.8)
    despine(ax_d)
    add_panel_label(ax_d, "d", x=-0.13, y=1.06, fontsize=14.5)

    # ------------------------------------------------------------------
    # Panel e: Red vs White Opposite Contractile & Protective Remodeling
    # ------------------------------------------------------------------
    ax_e = fig.add_subplot(gs[1, 1])
    slow_v = df13.loc[mus_list, "Mod_SlowContractile_OESC"].values
    fast_v = df13.loc[mus_list, "Mod_FastContractile_OESC"].values
    # Add Macrogen n=3 TA anchor (-1.71 slow, +0.52 fast)
    ax_e.axhline(0, color=PALETTE["neutral_dark"], lw=1.2, ls="--")
    ax_e.axvline(0, color=PALETTE["neutral_dark"], lw=1.2, ls="--")

    ax_e.scatter(-1.71, 0.52, s=165, marker="*", facecolor=PALETTE["amber"], edgecolor="black", lw=1.5, zorder=6)
    ax_e.text(-1.62, 0.66, "Macrogen TA\n(n = 3 Ref)", fontsize=7.8, fontweight="bold", color=PALETTE["ink"], ha="left")

    e_off = {"Soleus": (0.14, 0.08), "TA": (-0.06, -0.34), "Gastroc": (0.04, -0.34), "EDL": (0.28, 0.14), "Femoral": (-0.28, -0.36)}
    for i, m in enumerate(mus_list):
        ax_e.scatter(slow_v[i], fast_v[i], s=115, marker=m_shapes[m], facecolor=m_colors[m], edgecolor="black", lw=1.6, zorder=5)
        dx, dy = e_off[m]
        extra = "\n(Ppargc1a+1.2, Scd+2.6, Fst+1.9)" if m == "Soleus" else ""
        ax_e.text(slow_v[i] + dx, fast_v[i] + dy, m + extra, fontsize=7.8, fontweight="bold",
                  color=m_colors[m], ha="center" if m != "Soleus" else "left")

    ax_e.text(-2.12, 1.15, "Slow↓ / Fast↑\n(Canonical Glycolytic Switch)", fontsize=7.6, fontweight="bold",
              color=PALETTE["blue_main"], bbox=dict(boxstyle="round,pad=0.25", facecolor="#EEF4FB", edgecolor=PALETTE["blue_main"], lw=1.0))
    ax_e.text(0.22, -2.65, "Red Protective Polarity:\nFast-Glycolytic -2.23↓, Arrdc2 -2.75↓", fontsize=7.6, fontweight="bold",
              color=PALETTE["red_strong"], bbox=dict(boxstyle="round,pad=0.25", facecolor="#FDF2F2", edgecolor=PALETTE["red_strong"], lw=1.0))

    ax_e.set_xlabel("Slow-Oxidative Contractile Shift (Myh7/Tnni1/Tnnc1, log2FC)")
    ax_e.set_ylabel("Fast-Glycolytic Contractile Shift (Myh4/Tnni2/Pvalb)")
    ax_e.set_xlim(-2.25, 2.05)
    ax_e.set_ylim(-2.85, 1.48)
    ax_e.set_title("Red vs White Polarity: Opposite Contractile Output", fontsize=10.5, pad=10)
    despine(ax_e)
    add_panel_label(ax_e, "e", x=-0.13, y=1.06, fontsize=14.5)

    # ------------------------------------------------------------------
    # Panel f: Across-5-Muscle Trait-Outcome Coupling Heatmap
    # ------------------------------------------------------------------
    ax_f = fig.add_subplot(gs[1, 2])
    row_keys = [
        ("White/Fast Fiber Index", "White/Fast Fiber"),
        ("Bone Proximity Rank (1-3)", "Bone Proximity"),
        ("Direct Periosteal Shaft (TA/Fem)", "Direct Shaft"),
        ("Muscle Size (log10 mg)", "Muscle Mass"),
        ("Baseline Vascularity", "Vascularity"),
        ("Baseline Insr", "Baseline Insr"),
        ("Baseline Esr1", "Baseline Esr1"),
    ]
    col_keys = [
        ("Macrogen 931-DEG Repro (rho)", "Mac TA\nRepro"),
        ("4-Axis Bone-TA Dir (OVXE/SC)", "4-Axis\n(OE/SC)"),
        ("Zero-Batch 4-Axis Dir (OE/OC)", "4-Axis\n(OE/OC)"),
        ("2nd-Hit OVXE/OVXC Magnitude (RMS)", "2nd-Hit\nRMS"),
        ("ECM/Fibrosis Shift (OE/OC)", "ECM\n(OE/OC)"),
        ("Complement Shift (OE/OC)", "Complem.\n(OE/OC)"),
        ("Fast-Fiber Shift (OVXE/SC)", "Fast-Fib\nShift"),
        ("Slow-Fiber Shift (OVXE/SC)", "Slow-Fib\nShift"),
    ]
    mat = np.zeros((len(row_keys), len(col_keys)))
    for ri, (rk, _) in enumerate(row_keys):
        for ci, (ck, _) in enumerate(col_keys):
            mat[ri, ci] = df14.loc[rk, ck]

    im_f = ax_f.imshow(mat, cmap=F4P_DIV_CMAP, vmin=-1.0, vmax=1.0, aspect="auto")
    for ri in range(mat.shape[0]):
        for ci in range(mat.shape[1]):
            v = mat[ri, ci]
            ax_f.text(ci, ri, f"{v:+.2f}", ha="center", va="center", fontsize=7.3, fontweight="bold",
                      color="white" if abs(v) >= 0.58 else PALETTE["ink"])

    ax_f.set_xticks(np.arange(len(col_keys)))
    ax_f.set_xticklabels([c[1] for c in col_keys], fontsize=7.6, fontweight="bold", rotation=32, ha="right")
    ax_f.set_yticks(np.arange(len(row_keys)))
    ax_f.set_yticklabels([r[1] for r in row_keys], fontsize=8.2, fontweight="bold")
    ax_f.set_title("Trait–Outcome Coupling Map (Spearman ρ, n = 5)", fontsize=10.5, pad=10)
    style_heatmap_axes(ax_f, border_lw=1.8)
    cb = fig.colorbar(im_f, ax=ax_f, fraction=0.045, pad=0.03)
    cb.set_label("Spearman ρ", fontsize=8.5, fontweight="bold")
    cb.ax.tick_params(labelsize=7.8)
    add_panel_label(ax_f, "f", x=-0.17, y=1.06, fontsize=14.5)

    finalize_figure(fig, FIG_OUT / "Fig4_FiveMuscle_Mass_Proximity_RedWhite", formats=("png", "pdf"), dpi=300)
    print("Generated Figure 4 (PNG + PDF).")


# ==============================================================================
# FIGURE 6: Distal Organ Impact (Adipose-Centered: eWAT, iWAT, BAT) & Systems Model
# ==============================================================================
def build_figure_6():
    apply_publication_style(FigureStyle(font_size=10.5, axes_linewidth=2.0, tick_length=5.5, lang="en", dpi=300))

    df09  = pd.read_csv(T_TAB / "09_Clean_Adipose_Depot_Comparison_eWAT_iWAT_BAT.csv").set_index("Gene")
    df08  = pd.read_csv(T_TAB / "08_ThreeCohort_14Compartment_18Pathways_Matrix.csv").set_index("Pathway")
    df11  = pd.read_csv(T_TAB / "11_WholeBone_Secretome_SignedNicheNet_12PeripheralCompartments.csv").set_index("Bone_Ligand")
    df12  = pd.read_csv(T_TAB / "12_ThreeCohort_8Compartment_Systemic_MetaGenes.csv").set_index("Gene_Symbol")
    df13a = pd.read_csv(T_TAB / "13a_MultiOrgan_Metabolome_Classes_OVXE_vs_SC.csv").set_index("Unnamed: 0")
    df13b = pd.read_csv(T_TAB / "13b_MultiOrgan_Metabolome_Classes_OVXE_vs_OVXC.csv").set_index("Unnamed: 0")
    df14  = pd.read_csv(T_TAB / "14_SolidOrgan_to_BloodSerum_Metabolome_Bridge.csv")

    fig = plt.figure(figsize=(17.6, 10.9))
    gs = gridspec.GridSpec(2, 3, figure=fig, wspace=0.41, hspace=0.42,
                           left=0.055, right=0.975, top=0.94, bottom=0.085)

    # ------------------------------------------------------------------
    # Panel a: Adipose Depot Transcriptome Divergence (eWAT vs iWAT vs BAT)
    # ------------------------------------------------------------------
    ax_a = fig.add_subplot(gs[0, 0])
    genes_a = ["Scd", "Fasn", "Acaca", "Dio2", "Ucp1", "Adipoq", "Col1a1", "Col3a1", "Top2a", "Mrc1", "Adgre1"]
    ewat_v = df09.loc[genes_a, "Mac_CleanWAT_OVXE"].values
    iwat_v = df09.loc[genes_a, "R21_iWAT_OVXE"].values
    bat_v  = df09.loc[genes_a, "R21_BAT_OVXE"].values

    x_a = np.arange(len(genes_a))
    w_a = 0.27
    ax_a.bar(x_a - w_a, ewat_v, width=w_a, color=PALETTE["blue_main"], edgecolor="black", lw=1.2, label="Visceral eWAT (Mac n = 3)")
    ax_a.bar(x_a,       iwat_v, width=w_a, color=PALETTE["teal"],      edgecolor="black", lw=1.2, label="Subcut. iWAT (ρ = +0.54*** vs eWAT)")
    ax_a.bar(x_a + w_a, bat_v,  width=w_a, color=PALETTE["red_strong"],edgecolor="black", lw=1.2, label="Brown BAT (ρ = -0.27* vs eWAT)")
    ax_a.axhline(0, color="black", lw=1.4)
    ax_a.plot([5.5, 5.5], [-4.5, 5.9], color=PALETTE["neutral_dark"], lw=1.1, ls="--")
    ax_a.plot([8.5, 8.5], [-4.5, 5.9], color=PALETTE["neutral_dark"], lw=1.1, ls="--")

    ax_a.text(2.5, 5.92, "Lipogenesis & Thermogenesis\n(BAT Whitening: Scd -8.4, Fasn -4.9)", ha="center", va="top",
              fontsize=7.3, fontweight="bold", color=PALETTE["red_strong"],
              bbox=dict(boxstyle="round,pad=0.22", facecolor="#FDF2F2", edgecolor=PALETTE["red_strong"], lw=0.9))
    ax_a.text(7.0, 5.92, "Fibrosis &\nProlif.↑", ha="center", va="top", fontsize=7.3, fontweight="bold", color=PALETTE["blue_main"])
    ax_a.text(9.6, 5.92, "M2 / Mac\nCollapse↓", ha="center", va="top", fontsize=7.3, fontweight="bold", color=PALETTE["subink"])

    ax_a.set_xticks(x_a)
    ax_a.set_xticklabels(genes_a, fontsize=8.0, fontweight="bold", rotation=38, ha="right")
    ax_a.set_ylabel("OVXE vs SC Expression (log2FC)")
    ax_a.set_ylim(-9.4, 6.35)
    ax_a.set_title("Adipose Depot Divergence: iWAT Fibrosis vs BAT Whitening", fontsize=10.3, pad=10)
    ax_a.legend(loc="lower right", fontsize=7.4, handlelength=1.2)
    despine(ax_a)
    add_panel_label(ax_a, "a", x=-0.14, y=1.06, fontsize=14.5)

    # ------------------------------------------------------------------
    # Panel b: Adipose & Liver Metabolome (β-Ox Spillover & Lipid Trapping)
    # ------------------------------------------------------------------
    ax_b = fig.add_subplot(gs[0, 1])
    met_rows = [
        ("Acylcarnitines_Long",          "Long-AC (OE/OC)",        df13b),
        ("Ratio_BetaOx_C2_over_C0",      "β-Ox C2/C0 (OE/OC)",     df13b),
        ("Ratio_IncompBetaOx_LongAC_C2", "Incomp. β-Ox (OE/OC)",   df13b),
        ("Free_Carnitine_C0",            "Free Carnitine C0",      df13a),
        ("Cholesterol_Esters",           "Cholesteryl Esters",     df13a),
        ("Diacylglycerols",              "Diacylglycerols (DG)",   df13a),
        ("Free_Fatty_Acids",             "Free Fatty Acids",       df13a),
        ("Ratio_Kyn_over_Trp",           "Kynurenine / Trp",       df13a),
        ("Bile_Acids",                   "Bile Acids",             df13a),
        ("Ratio_FA18_1_over_18_0_SCD",   "FA 18:1/18:0 (SCD)",     df13a),
    ]
    org_cols = ["iWAT", "BAT", "Liver", "TA", "Soleus", "Blood"]
    m_mat = np.zeros((len(met_rows), len(org_cols)))
    for ri, (rk, _, src_df) in enumerate(met_rows):
        for ci, oc in enumerate(org_cols):
            m_mat[ri, ci] = src_df.loc[rk, oc]

    im_b = ax_b.imshow(np.clip(m_mat, -3.0, 3.0), cmap=F4P_DIV_CMAP, vmin=-3.0, vmax=3.0, aspect="auto")
    for ri in range(m_mat.shape[0]):
        for ci in range(m_mat.shape[1]):
            v = m_mat[ri, ci]
            txt = f"{v:+.1f}" if abs(v) < 9.5 else f"{v:+.0f}"
            ax_b.text(ci, ri, txt, ha="center", va="center", fontsize=7.2, fontweight="bold",
                      color="white" if abs(v) >= 1.55 else PALETTE["ink"])

    ax_b.axhline(2.5, color="black", lw=1.6, ls="--")
    ax_b.set_xticks(np.arange(len(org_cols)))
    ax_b.set_xticklabels(["iWAT", "BAT", "Liver", "TA\n(White)", "Soleus\n(Red)", "Blood\nSerum"], fontsize=8.0, fontweight="bold")
    ax_b.set_yticks(np.arange(len(met_rows)))
    ax_b.set_yticklabels([r[1] for r in met_rows], fontsize=7.9, fontweight="bold")
    ax_b.set_title("Adipose & Multi-Organ Metabolome Remodeling", fontsize=10.3, pad=10)
    style_heatmap_axes(ax_b, border_lw=1.8)
    cb_b = fig.colorbar(im_b, ax=ax_b, fraction=0.045, pad=0.03)
    cb_b.set_label("log2FC (clipped ±3)", fontsize=8.2, fontweight="bold")
    cb_b.ax.tick_params(labelsize=7.5)
    add_panel_label(ax_b, "b", x=-0.28, y=1.06, fontsize=14.5)

    # ------------------------------------------------------------------
    # Panel c: Solid-Organ to Blood Serum Metabolome Bridge (iWAT #1!)
    # ------------------------------------------------------------------
    ax_c = fig.add_subplot(gs[0, 2])
    df14_s = df14.sort_values("Class21_OEOC_rho_vs_Blood", ascending=True)
    y_c = np.arange(len(df14_s))
    h_c = 0.36
    oeoc_r = df14_s["Class21_OEOC_rho_vs_Blood"].values
    oesc_r = df14_s["Class21_OESC_rho_vs_Blood"].values
    orgs_c = [f"{r.Organ} (n={int(r.Shared_Analytes)})" for _, r in df14_s.iterrows()]

    bar_cols = [PALETTE["red_strong"] if o.startswith("iWAT") else PALETTE["blue_main"] for o in orgs_c]
    ax_c.barh(y_c + h_c/2, oeoc_r, height=h_c, color=bar_cols, edgecolor="black", lw=1.3, label="21-Class Mirror (OE/OC)")
    ax_c.barh(y_c - h_c/2, oesc_r, height=h_c, color=PALETTE["teal"], edgecolor="black", lw=1.2, alpha=0.85, label="21-Class Mirror (OVXE/SC)")
    ax_c.axvline(0, color="black", lw=1.5)

    for i, (v1, v2) in enumerate(zip(oeoc_r, oesc_r)):
        ax_c.text(v1 + (0.02 if v1 >= 0 else -0.02), i + h_c/2, f"{v1:+.2f}",
                  va="center", ha="left" if v1 >= 0 else "right", fontsize=7.6, fontweight="bold",
                  color=PALETTE["red_strong"] if orgs_c[i].startswith("iWAT") else PALETTE["ink"])
        ax_c.text(v2 + (0.02 if v2 >= 0 else -0.02), i - h_c/2, f"{v2:+.2f}",
                  va="center", ha="left" if v2 >= 0 else "right", fontsize=7.2, color=PALETTE["subink"])

    ax_c.set_yticks(y_c)
    ax_c.set_yticklabels(orgs_c, fontsize=8.0, fontweight="bold")
    ax_c.set_xlabel("Spearman ρ vs Blood Serum Metabolome Shift")
    ax_c.set_xlim(-0.28, 0.86)
    ax_c.set_title("Organ-to-Serum Bridge: iWAT & White Muscle Mirror Blood", fontsize=10.3, pad=10)
    ax_c.legend(loc="lower right", fontsize=7.5, handlelength=1.3)
    despine(ax_c)
    add_panel_label(ax_c, "c", x=-0.22, y=1.06, fontsize=14.5)

    # ------------------------------------------------------------------
    # Panel d: Pan-Organ Pathways, Postn Projection & Slc22a5 (OCTN2) Loss
    # ------------------------------------------------------------------
    ax_d = fig.add_subplot(gs[1, 0])
    # Selected key compartments showing Bone -> Fat/Liver/Muscle continuity
    comp_cols = [
        ("Mac_WholeBone_OVXE", "Whole\nBone"),
        ("Osteoclast_OVXE",    "OC\n(ExV)"),
        ("Mac_CleanWAT_OVXE",  "eWAT\n(Mac)"),
        ("R21_iWAT_OVXE",      "iWAT\n(R21)"),
        ("R21_BAT_OVXE",       "BAT\n(R21)"),
        ("Mac_Liver_OVXE",     "Liver\n(Mac)"),
        ("Mac_TA_OVXE",        "TA\n(Mac)"),
        ("R21_Soleus_OVXE",    "Soleus\n(R21)"),
    ]
    path_rows = [
        ("01_Estrogen_Response_ERa",   "ERα Estrogen Resp."),
        ("02_Lipogenesis_DeNovo_FA",   "De Novo Lipogenesis"),
        ("05_Mitochondrial_OXPHOS",    "Mito. OXPHOS"),
        ("11_ECM_Collagen_Fibrosis",   "ECM / Fibrosis"),
        ("14_MHCII_Antigen_Present",   "MHC-II / M2 Immune"),
        ("15_CellCycle_Mitosis",       "Cell Cycle / Mitosis"),
    ]
    p_mat = np.zeros((len(path_rows), len(comp_cols)))
    for ri, (pk, _) in enumerate(path_rows):
        for ci, (ck, _) in enumerate(comp_cols):
            p_mat[ri, ci] = df08.loc[pk, ck]

    im_d = ax_d.imshow(np.clip(p_mat, -1.8, 1.8), cmap=F4P_DIV_CMAP, vmin=-1.8, vmax=1.8, aspect="auto")
    for ri in range(p_mat.shape[0]):
        for ci in range(p_mat.shape[1]):
            v = p_mat[ri, ci]
            ax_d.text(ci, ri, f"{v:+.1f}", ha="center", va="center", fontsize=7.3, fontweight="bold",
                      color="white" if abs(v) >= 0.95 else PALETTE["ink"])

    ax_d.set_xticks(np.arange(len(comp_cols)))
    ax_d.set_xticklabels([c[1] for c in comp_cols], fontsize=7.6, fontweight="bold")
    ax_d.set_yticks(np.arange(len(path_rows)))
    ax_d.set_yticklabels([r[1] for r in path_rows], fontsize=8.0, fontweight="bold")
    ax_d.set_title("Systemic Pathways Across 3 Cohorts (10/10 ERα↓)", fontsize=10.3, pad=10)
    style_heatmap_axes(ax_d, border_lw=1.8)
    cb_d = fig.colorbar(im_d, ax=ax_d, fraction=0.045, pad=0.03)
    cb_d.set_label("Mean log2FC", fontsize=8.2, fontweight="bold")
    cb_d.ax.tick_params(labelsize=7.5)
    add_panel_label(ax_d, "d", x=-0.26, y=1.06, fontsize=14.5)

    # ------------------------------------------------------------------
    # Panel e: Pan-Organ Meta-Genes (OCTN2 / Slc22a5 7/8↓, Lama3/Aebp1, Wnt16)
    # ------------------------------------------------------------------
    ax_e = fig.add_subplot(gs[1, 1])
    meta_genes = ["Lama3", "Aebp1", "Cthrc1", "Serpine1", "Pnrc1", "Slc22a5", "Lipg", "Rnf212", "Wnt16"]
    meta_lbls  = ["Lama3 (8/8↑)", "Aebp1 (8/8↑)", "Cthrc1 (7/8↑)", "Serpine1 (7/8↑)",
                  "Pnrc1 (8/8↓)", "Slc22a5 (OCTN2, 7/8↓)", "Lipg (7/8↓)", "Rnf212 (8/8↓)", "Wnt16 (Bone↑)"]
    m8_cols = ["Mac_WholeBone_OVXE", "Osteoclast_OVXE", "Mac_Liver_OVXE", "Mac_CleanWAT_OVXE", "R21_iWAT_OVXE", "R21_BAT_OVXE", "Mac_TA_OVXE", "R21_Soleus_OVXE"]
    m8_short = ["Bone", "OC", "Liver", "eWAT", "iWAT", "BAT", "TA", "Soleus"]

    g_mat = df12.loc[meta_genes, m8_cols].values
    im_e = ax_e.imshow(np.clip(g_mat, -2.5, 2.5), cmap=F4P_DIV_CMAP, vmin=-2.5, vmax=2.5, aspect="auto")
    for ri in range(g_mat.shape[0]):
        for ci in range(g_mat.shape[1]):
            v = g_mat[ri, ci]
            ax_e.text(ci, ri, f"{v:+.1f}", ha="center", va="center", fontsize=7.1, fontweight="bold",
                      color="white" if abs(v) >= 1.3 else PALETTE["ink"])

    # Highlight Slc22a5 (OCTN2) row
    ax_e.axhline(4.5, color="black", lw=1.4, ls="--")
    ax_e.axhline(5.5, color="black", lw=1.4, ls="--")
    ax_e.set_xticks(np.arange(len(m8_short)))
    ax_e.set_xticklabels(m8_short, fontsize=7.8, fontweight="bold", rotation=28, ha="right")
    ax_e.set_yticks(np.arange(len(meta_lbls)))
    ax_e.set_yticklabels(meta_lbls, fontsize=7.8, fontweight="bold")
    ax_e.get_yticklabels()[5].set_color(PALETTE["red_strong"])
    ax_e.set_title("Pan-Organ Meta-Genes: 7/8 OCTN2↓ & Bone Wnt16↑", fontsize=10.3, pad=10)
    style_heatmap_axes(ax_e, border_lw=1.8)
    cb_e = fig.colorbar(im_e, ax=ax_e, fraction=0.045, pad=0.03)
    cb_e.set_label("OVXE vs SC log2FC", fontsize=8.0, fontweight="bold")
    cb_e.ax.tick_params(labelsize=7.5)
    add_panel_label(ax_e, "e", x=-0.32, y=1.06, fontsize=14.5)

    # ------------------------------------------------------------------
    # Panel f: Integrated Bone -> Muscle -> Serum -> Adipose Systems Model
    # ------------------------------------------------------------------
    ax_f = fig.add_subplot(gs[1, 2])
    ax_f.set_xlim(0, 10)
    ax_f.set_ylim(0, 10)
    ax_f.axis("off")
    ax_f.set_title("Integrated Bone–Muscle–Serum–Adipose Axis", fontsize=10.3, pad=10)

    def draw_box(x, y, w, h, title, body, fc, ec, title_col):
        box = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.18,rounding_size=0.25",
                             facecolor=fc, edgecolor=ec, linewidth=1.8)
        ax_f.add_patch(box)
        ax_f.text(x + w/2, y + h - 0.30, title, ha="center", va="top", fontsize=7.9, fontweight="bold", color=title_col)
        ax_f.text(x + w/2, y + h - 0.72, body, ha="center", va="top", fontsize=7.0, color=PALETTE["ink"], linespacing=1.24)

    # Box 1: Bone & OC Hub
    draw_box(0.3, 7.65, 9.4, 2.05,
             "1. BONE SECRETOME & OSTEOCLAST HUB (Figs. 1–2)",
             "• Whole-Bone Push–Pull: Postn/Dlk1/Gdf10/Dkk3/Wnt16↑ vs Igfbp2/Pappa2/Igf1↓\n"
             "• Cell-Autonomous OC Priming (21 d ex vivo): Car2/Acp5/Ctsk/Cthrc1/OXPHOS↑ (ρ=+0.55)",
             "#FDF2F2", PALETTE["red_strong"], PALETTE["red_strong"])

    # Box 2: Trait-Gated Skeletal Muscles
    draw_box(0.3, 4.95, 4.5, 2.05,
             "2a. RED MUSCLE (Soleus)",
             "• Peak vascularity & Insr (78% 4-axis)\n"
             "• Protective: Ppargc1a/Scd/Fst↑\n"
             "• Clears Long-AC (-1.1), blocks Kyn/Trp",
             "#EEF8F1", PALETTE["green_dark"], PALETTE["green_dark"])

    draw_box(5.2, 4.95, 4.5, 2.05,
             "2b. WHITE & SHAFT MUSCLES",
             "• TA/EDL/Gast/Fem: Incomplete β-Ox↑\n"
             "• Direct Shaft (TA/Fem): Cer(18:0)↑\n"
             "  (ρ=+0.95) & BCAA↓ (ρ=-0.95)",
             "#EEF4FB", PALETTE["blue_main"], PALETTE["blue_main"])

    # Box 3: Circulating Serum Spillover + OCTN2
    draw_box(0.3, 2.65, 9.4, 1.65,
             "3. CIRCULATING SERUM SPILLOVER & PAN-ORGAN OCTN2 LOSS (Figs. 5–6)",
             "• Blood Serum: C2/C0 (-5.7), LongAC/C2 (+5.5), Cer(18:0) (+1.0), Kyn/Trp (+1.6)\n"
             "• Systemic Slc22a5 (OCTN2)↓ in 7/8 organs (iWAT -1.03, Liver -0.61, BAT -0.52)",
             "#FFF9EB", PALETTE["amber"], "#9A6700")

    # Box 4: Distal Adipose Depots & Liver
    draw_box(0.3, 0.25, 4.5, 1.80,
             "4a. WAT (eWAT ↔ iWAT)",
             "• Fibrosis, M2↓, Postn targets (+3.0)\n"
             "• #1 Serum mirror (iWAT ρ=+0.68)\n"
             "• Kyn/Trp (+4.1), FFA (+1.0)",
             "#F3F0FA", PALETTE["violet"], PALETTE["violet"])

    draw_box(5.2, 0.25, 4.5, 1.80,
             "4b. BAT & LIVER",
             "• BAT Whitening: Scd -8.4, CE +2.4\n"
             "• BAT & Liver: Incomp. β-Ox (+1.7/+1.9)\n"
             "• BAT Free C0 -1.3; Liver Serine -47%",
             "#FDF2F2", PALETTE["red_strong"], PALETTE["red_strong"])

    # Arrows
    arr = dict(arrowstyle="-|>,head_length=0.55,head_width=0.35", lw=1.7, color=PALETTE["ink"])
    ax_f.annotate("", xy=(2.55, 7.05), xytext=(3.6, 7.62), arrowprops=arr)
    ax_f.annotate("", xy=(7.45, 7.05), xytext=(6.4, 7.62), arrowprops=arr)
    ax_f.annotate("", xy=(7.45, 4.35), xytext=(7.45, 4.92), arrowprops=dict(arrowstyle="-|>,head_length=0.55,head_width=0.35", lw=1.9, color=PALETTE["blue_main"]))
    ax_f.annotate("", xy=(2.55, 2.10), xytext=(3.5, 2.62), arrowprops=arr)
    ax_f.annotate("", xy=(7.45, 2.10), xytext=(6.5, 2.62), arrowprops=arr)

    add_panel_label(ax_f, "f", x=-0.04, y=1.06, fontsize=14.5)

    finalize_figure(fig, FIG_OUT / "Fig6_Adipose_Centered_MultiOrgan_Impact_and_SystemsModel", formats=("png", "pdf"), dpi=300)
    print("Generated Figure 6 (PNG + PDF).")


if __name__ == "__main__":
    stage_existing_figures()
    build_figure_4()
    build_figure_6()
