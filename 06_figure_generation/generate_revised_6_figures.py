# -*- coding: utf-8 -*-
"""
generate_revised_6_figures.py
Builds the revised 6-Figure Nature Metabolism package strictly adhering to the
figures4papers publication house style:
  - Fig. 1: Blank structured 5-panel placeholder for real tissue phenotyping (a-e)
  - Fig. 2: Whole-bone secretome (a-b) + Ex vivo osteoclast priming (c-e) +
            Reserved Serum ELISA confirmation slot (f: POSTN, DLK1, CTHRC1, TRAP5b/CTX-I, Free IGF-1, IGFBP2)
  - Fig. 3: Bone - TA muscle (n = 3) secretome interaction (staged verified 7-panel)
  - Fig. 4: Five-muscle comparison: Mass, Bone Proximity, Red/White (staged verified 6-panel)
  - Fig. 5: Targeted metabolomics: Incomplete beta-oxidation & local ceramide toxicity (staged verified 4-panel)
  - Fig. 6: Adipose-centered multi-organ impact (a-d) + Reserved Serum ELISA slot
            (e: PAI-1, Resistin, Insulin/HOMA-IR) + Integrated Systems Model (f)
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

OUT_ROOT = Path(r"D:\HN00222960\outputs\Nature_Metabolism_Manuscript_2026-12-03")
FIG_ORIG = OUT_ROOT / "figures"
FIG_REV  = OUT_ROOT / "figures_revised"
FIG_REV.mkdir(parents=True, exist_ok=True)

WB_TAB = Path(r"D:\HN00222960\outputs\PPTX_3Paragraph_Final_Unified_2026-11-19\tables\WholeBone_Tier1_Canonical33_Secretome.csv")
SC_TAB = Path(r"D:\HN00222960\outputs\WholeBone_scRNAseq_CellOrigin_2026-11-19\tables\Canonical33_Consensus_CellOrigin_Master.csv")
OC_M7  = Path(r"D:\HN00222960\outputs\Rat_Osteoclast_Public_Pseudobulk_vs_Real_2026-11-20\tables\06_Osteoclast_7Modules_Public_vs_Real_Bootstrap.csv")
OC_K29 = Path(r"D:\HN00222960\outputs\Rat_Osteoclast_Public_Pseudobulk_vs_Real_2026-11-20\tables\07_Key29_Mechanistic_Genes_Public_vs_Real.csv")
OC_CNT = Path(r"D:\HN00222960\outputs\Rat_BM_Osteo_OVXE_Reproducibility_2026-11-20\tables\02_Contrast_Candidate_Summary.csv")
T_TAB  = Path(r"D:\HN00222960\outputs\MultiOmics_Metabolome_MultiOrgan_3Cohort_Meta_2026-12-01\tables")


def stage_unchanged_figures():
    for src_stem, dst_stem in [
        ("Fig3_Bone_TA_Muscle_Secretome_Interaction", "Fig3_Bone_TA_Muscle_Secretome_Interaction"),
        ("Fig4_FiveMuscle_Mass_Proximity_RedWhite", "Fig4_FiveMuscle_Mass_Proximity_RedWhite"),
        ("Fig5_Metabolomics_IncompleteBetaOx_Serum_and_Muscle", "Fig5_Metabolomics_IncompleteBetaOx_Serum_and_Muscle"),
    ]:
        for ext in (".png", ".pdf"):
            shutil.copy2(FIG_ORIG / f"{src_stem}{ext}", FIG_REV / f"{dst_stem}{ext}")
    print("Staged verified Figures 3, 4, and 5 (PNG + PDF).")


# ==============================================================================
# FIGURE 1: Clean 5-Panel Blank Placeholder for Real Experimental Tissue Data
# ==============================================================================
def build_figure_1_placeholder():
    apply_publication_style(FigureStyle(font_size=11.0, axes_linewidth=1.8, tick_length=5.0, lang="en", dpi=300))

    fig = plt.figure(figsize=(16.5, 10.2))
    gs = gridspec.GridSpec(2, 6, figure=fig, wspace=0.35, hspace=0.32,
                           left=0.04, right=0.96, top=0.93, bottom=0.05)

    specs = [
        (gs[0, 0:2], "a", "Bone Micro-CT (Structural Deterioration)",
         "[INSERT EXPERIMENTAL DATA]\n\n• 3D Micro-CT reconstructions (SC, SE, OVXC, OVXE)\n"
         "• Quantitative bar/dot plots:\n  BV/TV (%), BMD, Tb.N, Tb.Sp, Ct.Th"),
        (gs[0, 2:4], "b", "Liver H&E & Fibrosis Histology",
         "[INSERT EXPERIMENTAL DATA]\n\n• Representative H&E & Masson's / Sirius Red images\n"
         "• Steatosis score & fibrotic area (%)\n  across SC, SE, OVXC, and OVXE"),
        (gs[0, 4:6], "c", "Body Weight (Calorie-Matched Diet)",
         "[INSERT EXPERIMENTAL DATA]\n\n• Longitudinal body weight curves (weeks 0–end)\n"
         "• Iso-caloric pair-fed diet intake verification\n  across SC, SE, OVXC, and OVXE"),
        (gs[1, 0:3], "d", "Skeletal Muscle H&E & Myofiber CSA",
         "[INSERT EXPERIMENTAL DATA]\n\n• Representative H&E / Laminin cross-sections (TA / Hindlimb)\n"
         "• Myofiber cross-sectional area (CSA) distribution & muscle wet mass"),
        (gs[1, 3:6], "e", "Evidence for OVXE Rat as Accelerated Aging Model",
         "[INSERT EXPERIMENTAL DATA]\n\n• Aging / senescence phenotypic hallmarks (e.g., p16/p21, SA-β-gal,\n"
         "  frailty / organ-aging indices) establishing OVXE as an accelerated aging model"),
    ]

    for gpos, lbl, title, body in specs:
        ax = fig.add_subplot(gpos)
        ax.set_xlim(0, 10)
        ax.set_ylim(0, 10)
        ax.axis("off")
        box = FancyBboxPatch((0.2, 0.25), 9.6, 9.2, boxstyle="round,pad=0.15,rounding_size=0.35",
                             facecolor="#F8FAFC", edgecolor=PALETTE["neutral_dark"], linewidth=2.0, linestyle="--")
        ax.add_patch(box)
        ax.text(5.0, 8.35, title, ha="center", va="top", fontsize=11.5, fontweight="bold", color=PALETTE["blue_main"])
        ax.plot([1.0, 9.0], [7.55, 7.55], color=PALETTE["neutral"], lw=1.2)
        ax.text(5.0, 6.75, body, ha="center", va="top", fontsize=9.8, color=PALETTE["subink"], linespacing=1.55)
        ax.text(0.0, 1.03, lbl, transform=ax.transAxes, fontsize=15.0, fontweight="bold", color=PALETTE["ink"])

    finalize_figure(fig, FIG_REV / "Fig1_Tissue_Phenotyping_Placeholder", formats=("png", "pdf"), dpi=300)
    print("Generated Figure 1 Placeholder (PNG + PDF).")


# ==============================================================================
# FIGURE 2: Whole-Bone Secretome (a-b) + Ex Vivo Osteoclast (c-e) + ELISA Slot (f)
# ==============================================================================
def build_figure_2():
    apply_publication_style(FigureStyle(font_size=10.2, axes_linewidth=2.0, tick_length=5.0, lang="en", dpi=300))

    wb  = pd.read_csv(WB_TAB).set_index("Ligand_Symbol")
    sc  = pd.read_csv(SC_TAB)
    m7  = pd.read_csv(OC_M7)
    k29 = pd.read_csv(OC_K29).set_index("Gene_Symbol")
    cnt = pd.read_csv(OC_CNT).set_index("Contrast")

    fig = plt.figure(figsize=(17.2, 10.8))
    gs = gridspec.GridSpec(2, 3, figure=fig, wspace=0.36, hspace=0.42,
                           left=0.065, right=0.975, top=0.94, bottom=0.085)

    # ------------------------------------------------------------------
    # Panel a: Whole-Bone Canonical-33 Secretome Polarization (OVXE vs SC)
    # ------------------------------------------------------------------
    ax_a = fig.add_subplot(gs[0, 0])
    # Top representative upregulated & downregulated Canonical-33 + Igf1/Tgfb1
    sel_a = [
        ("Cxcl13",  3.91, True),
        ("Postn",   2.61, True),
        ("Mmp3",    2.28, True),
        ("Wnt16",   1.90, True),
        ("Aspn",    1.77, True),
        ("Ostn",    1.60, True),
        ("Mmp2",    1.30, True),
        ("Dlk1",    1.20, True),
        ("Serpine1",1.18, True),
        ("Gdf10",   1.17, True),
        ("Dkk3",    1.10, True),
        ("Igf1†",  -0.65, False),
        ("Tgfb1†", -0.76, False),
        ("Col10a1",-0.91, True),
        ("Col2a1", -1.30, True),
        ("Ccl5",   -1.34, True),
        ("Sost",   -1.43, True),
        ("Cytl1",  -1.64, True),
        ("Ihh",    -1.66, True),
        ("Pappa2", -1.98, True),
        ("Igfbp2", -4.95, True),  # visually clipped bar with exact -11.84* label
    ]
    sel_a = sel_a[::-1]
    y_a = np.arange(len(sel_a))
    vals_a = [v for _, v, _ in sel_a]
    cols_a = [PALETTE["red_strong"] if v > 0 else PALETTE["blue_main"] for v in vals_a]
    hatches_a = ["" if strict else "///" for _, _, strict in sel_a]

    bars_a = ax_a.barh(y_a, vals_a, height=0.74, color=cols_a, edgecolor="black", lw=1.2)
    for b, h in zip(bars_a, hatches_a):
        if h:
            b.set_hatch(h)
    ax_a.axvline(0, color="black", lw=1.6)

    for i, (g, v, strict) in enumerate(sel_a):
        if g == "Igfbp2":
            ax_a.text(-2.48, i, "-11.84* (0 TPM)", ha="center", va="center", fontsize=6.9, fontweight="bold", color="white")
        elif v > 0:
            ax_a.text(v + 0.12, i, f"{v:+.2f}*", ha="left", va="center", fontsize=6.9, fontweight="bold", color=PALETTE["ink"])
        else:
            suf = "*" if strict else "†"
            ax_a.text(v - 0.12, i, f"{v:+.2f}{suf}", ha="right", va="center", fontsize=6.9, fontweight="bold", color=PALETTE["ink"])

    ax_a.set_yticks(y_a)
    ax_a.set_yticklabels([g for g, _, _ in sel_a], fontsize=7.4, fontweight="bold", style="italic")
    ax_a.set_xlim(-5.35, 5.2)
    ax_a.set_xlabel("Whole-Bone OVXE vs SC log2FC (*q < 0.05; †p < 0.05)")
    ax_a.set_title("Whole-Bone Canonical-33 Secretome (n = 3)", fontsize=10.3, pad=10)
    ax_a.text(0.03, 0.96, "Down: 13 strict*\n+ Igf1/Tgfb1/Cxcl12†", transform=ax_a.transAxes,
              fontsize=7.1, fontweight="bold", color=PALETTE["blue_main"], va="top", ha="left")
    ax_a.text(0.97, 0.05, "Up: 20 strict*", transform=ax_a.transAxes,
              fontsize=7.3, fontweight="bold", color=PALETTE["red_strong"], va="bottom", ha="right")
    despine(ax_a)
    add_panel_label(ax_a, "a", x=-0.20, y=1.06, fontsize=14.5)

    # ------------------------------------------------------------------
    # Panel b: Five-Cohort Published Whole-Bone scRNA-seq Origin Polarization
    # ------------------------------------------------------------------
    ax_b = fig.add_subplot(gs[0, 1])
    lin_map = {
        "Periosteal / Fibro-Osteoprogenitor": "Periosteal Fibro-OB",
        "Osteoblast": "Osteoblast",
        "Articular / Superficial Chondrocyte": "Superficial Chond.",
        "Osteoclast & Monocyte/Macrophage": "Myeloid / BMSC",
        "Megakaryocyte & Erythroid": "Myeloid / BMSC",
        "Growth-Plate / Hypertrophic Chondrocyte": "Growth-Plate Chond.",
        "Osteocyte (Sost+)": "Cortical Osteocyte",
        "Vascular Endothelial & Pericyte": "Vascular / Niche",
        "T / NK Lymphocyte": "T / NK Lymphocyte",
    }
    sc["ShortLin"] = sc["Consensus_Primary_Lineage"].map(lin_map)
    ct = pd.crosstab(sc["ShortLin"], sc["Direction"])
    lin_order = [
        "T / NK Lymphocyte", "Vascular / Niche", "Cortical Osteocyte",
        "Growth-Plate Chond.", "Myeloid / BMSC", "Superficial Chond.",
        "Osteoblast", "Periosteal Fibro-OB"
    ]
    up_v = [ct.loc[l, "Up"] if l in ct.index else 0 for l in lin_order]
    dn_v = [-ct.loc[l, "Down"] if l in ct.index else 0 for l in lin_order]
    y_b = np.arange(len(lin_order))

    ax_b.barh(y_b, up_v, height=0.64, color=PALETTE["red_strong"], edgecolor="black", lw=1.4, label="Upregulated (n = 20)")
    ax_b.barh(y_b, dn_v, height=0.64, color=PALETTE["blue_main"], edgecolor="black", lw=1.4, label="Downregulated (n = 13)")
    ax_b.axvline(0, color="black", lw=1.6)
    for i, (u, d) in enumerate(zip(up_v, dn_v)):
        if u > 0:
            ax_b.text(u + 0.25, i, f"{u}", va="center", ha="left", fontsize=8.0, fontweight="bold", color=PALETTE["red_strong"])
        if d < 0:
            ax_b.text(d - 0.25, i, f"{abs(d)}", va="center", ha="right", fontsize=8.0, fontweight="bold", color=PALETTE["blue_main"])

    ax_b.text(0.04, 0.78, "Published 5 whole-bone\nsc/snRNA atlases (57,994 cells)\nUp vs Down polarization:\nFisher $p = 2.0 \\times 10^{-7}$",
              transform=ax_b.transAxes, fontsize=7.4, fontweight="bold", va="top", ha="left",
              bbox=dict(boxstyle="round,pad=0.30", facecolor="#FFF9EB", edgecolor=PALETTE["amber"], lw=1.2))
    ax_b.set_yticks(y_b)
    ax_b.set_yticklabels(lin_order, fontsize=8.0, fontweight="bold")
    ax_b.set_xlim(-7.8, 13.0)
    ax_b.set_xlabel("Canonical-33 Secretome Genes (Down ← 0 → Up)")
    ax_b.set_title("Published scRNA-seq Cellular Origin Polarization", fontsize=10.3, pad=10)
    ax_b.legend(loc="lower right", fontsize=7.6)
    despine(ax_b)
    add_panel_label(ax_b, "b", x=-0.26, y=1.06, fontsize=14.5)

    # ------------------------------------------------------------------
    # Panel c: Ex Vivo Cultured Osteoclast 3.3x OVXE Surge
    # ------------------------------------------------------------------
    ax_c = fig.add_subplot(gs[0, 2])
    c_labels = ["OVXC/SC\n(OVX only)", "SE/SC\n(EtOH only)", "OVXE/SC\n(2-Hit)", "OVXE/OVXC\n(+EtOH)", "OVXE/SE\n(+OVX)", "3-Way Core\nExtreme"]
    up_c = [int(cnt.loc["OVXC_vs_SC", "Up_2Fold_BothGe10"]),
            int(cnt.loc["SE_vs_SC", "Up_2Fold_BothGe10"]),
            int(cnt.loc["OVXE_vs_SC", "Up_2Fold_BothGe10"]),
            int(cnt.loc["OVXE_vs_OVXC", "Up_2Fold_BothGe10"]),
            int(cnt.loc["OVXE_vs_SE", "Up_2Fold_BothGe10"]),
            180]
    dn_c = [int(cnt.loc["OVXC_vs_SC", "Down_2Fold_BothGe10"]),
            int(cnt.loc["SE_vs_SC", "Down_2Fold_BothGe10"]),
            int(cnt.loc["OVXE_vs_SC", "Down_2Fold_BothGe10"]),
            int(cnt.loc["OVXE_vs_OVXC", "Down_2Fold_BothGe10"]),
            int(cnt.loc["OVXE_vs_SE", "Down_2Fold_BothGe10"]),
            164]
    tot_c = [u + d for u, d in zip(up_c, dn_c)]
    x_c = np.arange(len(c_labels))
    ax_c.bar(x_c, up_c, width=0.58, color=PALETTE["red_strong"], edgecolor="black", lw=1.4, label="Up (log2FC ≥ +1)")
    ax_c.bar(x_c, dn_c, bottom=up_c, width=0.58, color=PALETTE["blue_main"], edgecolor="black", lw=1.4, label="Down (log2FC ≤ -1)")
    for i, t in enumerate(tot_c):
        ax_c.text(i, t + 14, f"{t}", ha="center", va="bottom", fontsize=8.2, fontweight="bold", color=PALETTE["ink"])

    ax_c.annotate("3.3× vs OVXC/SC", xy=(2, 602), xytext=(2.45, 705), ha="center", fontsize=7.8, fontweight="bold",
                  color=PALETTE["red_strong"], arrowprops=dict(arrowstyle="->", color=PALETTE["red_strong"], lw=1.5))
    ax_c.text(0.02, 0.97, "21-d M-CSF+RANKL OC\nscRNA purity $p < 10^{-18}$\nNon-OC: 0–3 reads",
              transform=ax_c.transAxes, fontsize=6.9, fontweight="bold", va="top", ha="left",
              bbox=dict(boxstyle="round,pad=0.22", facecolor="#F4F7FB", edgecolor=PALETTE["blue_main"], lw=1.0))

    ax_c.set_xticks(x_c)
    ax_c.set_xticklabels(c_labels, fontsize=7.5, fontweight="bold")
    ax_c.set_ylabel("≥2-Fold Candidate Genes (Count ≥ 10)")
    ax_c.set_ylim(0, 860)
    ax_c.set_title("Ex Vivo Cultured Osteoclast OVXE Surge", fontsize=10.3, pad=10)
    ax_c.legend(loc="upper right", fontsize=7.4)
    despine(ax_c)
    add_panel_label(ax_c, "c", x=-0.15, y=1.06, fontsize=14.5)

    # ------------------------------------------------------------------
    # Panel d: Osteoclast 7-Module Benchmarking vs In Vivo Rat OVX scRNA-seq
    # ------------------------------------------------------------------
    ax_d = fig.add_subplot(gs[1, 0])
    x_d = np.arange(len(m7))
    wd = 0.20
    ax_d.bar(x_d - 1.5*wd, m7["Pub_T1_MatureOC_H1vH0_lfc"], width=wd, color=PALETTE["teal"], edgecolor="black", lw=1.0, label="In Vivo OVX 4wk (GSE343407)")
    ax_d.bar(x_d - 0.5*wd, m7["Real_SE_vs_SC_lfc"],         width=wd, color=PALETTE["neutral"], edgecolor="black", lw=1.0, label="Ex Vivo SE/SC")
    ax_d.bar(x_d + 0.5*wd, m7["Real_OVXC_vs_SC_lfc"],       width=wd, color=PALETTE["blue_secondary"], edgecolor="black", lw=1.0, label="Ex Vivo OVXC/SC (washout)")
    ax_d.bar(x_d + 1.5*wd, m7["Real_OVXE_vs_SC_lfc"],       width=wd, color=PALETTE["red_strong"], edgecolor="black", lw=1.1, label="Ex Vivo OVXE/SC (lock-in)")
    ax_d.axhline(0, color="black", lw=1.4)

    ax_d.text(0.03, 0.96, "In Vivo M1–M5 Concordance:\nOVXC/SC ρ = -0.01 (washout)\nOVXE/SC ρ = +0.55 ($p = 2.6 \\times 10^{-5}$)",
              transform=ax_d.transAxes, fontsize=7.2, fontweight="bold", va="top", ha="left",
              color=PALETTE["red_strong"], bbox=dict(boxstyle="round,pad=0.25", facecolor="#FDF2F2", edgecolor=PALETTE["red_strong"], lw=1.0))

    ax_d.set_xticks(x_d)
    ax_d.set_xticklabels(["M1\nResorp.", "M2\nAcidif.", "M3\nFusion", "M4\nOXPHOS", "M5\nMitotic", "M6\nRANK", "M7\nMHC-II"],
                         fontsize=7.4, fontweight="bold")
    ax_d.set_ylabel("Module Mean log2FC")
    ax_d.set_ylim(-3.1, 2.55)
    ax_d.set_title("Osteoclast Priming: In Vivo Lock-In vs Washout", fontsize=10.3, pad=10)
    ax_d.legend(loc="lower left", fontsize=6.9, ncol=1, handlelength=1.1)
    despine(ax_d)
    add_panel_label(ax_d, "d", x=-0.16, y=1.06, fontsize=14.5)

    # ------------------------------------------------------------------
    # Panel e: Osteoclast Key Resorption, Secreted & MHC-II Gene Heatmap
    # ------------------------------------------------------------------
    ax_e = fig.add_subplot(gs[1, 1])
    hm_genes = ["Ctsk", "Acp5", "Car2", "Slc9b2", "Mmp9", "Tfrc", "Ccnd1", "Id3", "RT1-Db1", "RT1-Da", "Cd74", "Ciita"]
    cols_e = ["Pub_T1_lfc_H1vH0", "Real_lfc_SE_vs_SC", "Real_lfc_OVXC_vs_SC", "Real_lfc_OVXE_vs_SC"]
    mat_e = k29.loc[hm_genes, cols_e].values

    im_e = ax_e.imshow(np.clip(mat_e, -4.2, 4.2), cmap=F4P_DIV_CMAP, vmin=-4.2, vmax=4.2, aspect="auto")
    for ri in range(mat_e.shape[0]):
        for ci in range(mat_e.shape[1]):
            v = mat_e[ri, ci]
            ax_e.text(ci, ri, f"{v:+.1f}", ha="center", va="center", fontsize=7.3, fontweight="bold",
                      color="white" if abs(v) >= 2.0 else PALETTE["ink"])
    ax_e.axhline(7.5, color="black", lw=1.6, ls="--")
    ax_e.set_xticks(np.arange(4))
    ax_e.set_xticklabels(["In Vivo\nOVX4w", "Ex Vivo\nSE/SC", "Ex Vivo\nOVXC/SC", "Ex Vivo\nOVXE/SC"], fontsize=7.8, fontweight="bold")
    ax_e.set_yticks(np.arange(len(hm_genes)))
    ax_e.set_yticklabels(hm_genes, fontsize=8.0, fontweight="bold", style="italic")
    ax_e.set_title("Osteoclast Resorption, Metabolic & MHC-II Markers", fontsize=10.3, pad=10)
    style_heatmap_axes(ax_e, border_lw=1.8)
    cb_e = fig.colorbar(im_e, ax=ax_e, fraction=0.048, pad=0.03)
    cb_e.set_label("log2FC (clipped ±4.2)", fontsize=8.0, fontweight="bold")
    cb_e.ax.tick_params(labelsize=7.5)
    add_panel_label(ax_e, "e", x=-0.22, y=1.06, fontsize=14.5)

    # ------------------------------------------------------------------
    # Panel f: RESERVED BLUE DASHED SLOT — Serum ELISA Confirmation (Skeletal Hub)
    # ------------------------------------------------------------------
    ax_f = fig.add_subplot(gs[1, 2])
    ax_f.set_xlim(0, 10)
    ax_f.set_ylim(0, 10)
    ax_f.axis("off")
    ax_f.set_title("Serum ELISA Confirmation: Skeletal Secretome & OC", fontsize=10.3, pad=10, color="#0052CC")

    outer = FancyBboxPatch((0.15, 0.2), 9.7, 9.5, boxstyle="round,pad=0.12,rounding_size=0.30",
                           facecolor="#F0F6FF", edgecolor="#0052CC", linewidth=2.0, linestyle="--")
    ax_f.add_patch(outer)
    ax_f.text(5.0, 9.35, "[RESERVED SPACE FOR SERUM ELISA DATA]", ha="center", va="top",
              fontsize=8.6, fontweight="bold", color="#0052CC")
    ax_f.text(5.0, 8.70, "Tier 1 Circulating Protein Validation (SC, SE, OVXC, OVXE; n = [X]/grp)",
              ha="center", va="top", fontsize=7.4, style="italic", color=PALETTE["subink"])

    slots = [
        (0.55, 5.75, 4.25, 2.40, "POSTN ↑", "Periosteal push\n(Bone +2.61*, OC +3.89)"),
        (5.20, 5.75, 4.25, 2.40, "DLK1 (Pref-1) ↑", "Notch inhibitor push\n(Bone +1.20*, 6× TA)"),
        (0.55, 3.10, 4.25, 2.40, "CTHRC1 ↑", "OC-to-systemic hub\n(OC +3.27, 7/8 organs↑)"),
        (5.20, 3.10, 4.25, 2.40, "TRAP5b / CTX-I ↑", "In vivo OC hyper-resorption\n(Acp5 +2.52, Ctsk +2.14)"),
        (0.55, 0.45, 4.25, 2.40, "Free IGF-1 ↓", "Anabolic pull collapse\n(Pappa2 -1.98*, Igf1†)"),
        (5.20, 0.45, 4.25, 2.40, "IGFBP2 ↓", "Vascular-niche loss\n(Bone -11.84*, 0 TPM)"),
    ]
    for sx, sy, sw, sh, stit, ssub in slots:
        col_c = PALETTE["red_strong"] if "↑" in stit else PALETTE["blue_main"]
        sb = FancyBboxPatch((sx, sy), sw, sh, boxstyle="round,pad=0.08,rounding_size=0.20",
                            facecolor="white", edgecolor="#0052CC", linewidth=1.2, linestyle=":")
        ax_f.add_patch(sb)
        ax_f.text(sx + sw/2, sy + sh - 0.35, stit, ha="center", va="top", fontsize=8.3, fontweight="bold", color=col_c)
        ax_f.text(sx + sw/2, sy + sh - 1.00, ssub, ha="center", va="top", fontsize=6.9, color=PALETTE["subink"], linespacing=1.25)

    add_panel_label(ax_f, "f", x=-0.06, y=1.06, fontsize=14.5)

    finalize_figure(fig, FIG_REV / "Fig2_WholeBone_Osteoclast_and_SerumELISA", formats=("png", "pdf"), dpi=300)
    print("Generated Figure 2 (PNG + PDF).")


# ==============================================================================
# FIGURE 6: Adipose-Centered Impact (a-d) + Systemic ELISA Slot (e) + Model (f)
# ==============================================================================
def build_figure_6_revised():
    apply_publication_style(FigureStyle(font_size=10.5, axes_linewidth=2.0, tick_length=5.5, lang="en", dpi=300))

    df09  = pd.read_csv(T_TAB / "09_Clean_Adipose_Depot_Comparison_eWAT_iWAT_BAT.csv").set_index("Gene")
    df12  = pd.read_csv(T_TAB / "12_ThreeCohort_8Compartment_Systemic_MetaGenes.csv").set_index("Gene_Symbol")
    df13a = pd.read_csv(T_TAB / "13a_MultiOrgan_Metabolome_Classes_OVXE_vs_SC.csv").set_index("Unnamed: 0")
    df13b = pd.read_csv(T_TAB / "13b_MultiOrgan_Metabolome_Classes_OVXE_vs_OVXC.csv").set_index("Unnamed: 0")
    df14  = pd.read_csv(T_TAB / "14_SolidOrgan_to_BloodSerum_Metabolome_Bridge.csv")

    fig = plt.figure(figsize=(17.6, 10.9))
    gs = gridspec.GridSpec(2, 3, figure=fig, wspace=0.40, hspace=0.42,
                           left=0.055, right=0.975, top=0.94, bottom=0.085)

    # Panel a: Adipose Depot Transcriptome Divergence
    ax_a = fig.add_subplot(gs[0, 0])
    genes_a = ["Scd", "Fasn", "Acaca", "Dio2", "Ucp1", "Adipoq", "Col1a1", "Col3a1", "Top2a", "Mrc1", "Adgre1"]
    ewat_v = df09.loc[genes_a, "Mac_CleanWAT_OVXE"].values
    iwat_v = df09.loc[genes_a, "R21_iWAT_OVXE"].values
    bat_v  = df09.loc[genes_a, "R21_BAT_OVXE"].values

    x_a = np.arange(len(genes_a))
    w_a = 0.27
    ax_a.bar(x_a - w_a, ewat_v, width=w_a, color=PALETTE["blue_main"], edgecolor="black", lw=1.2, label="Visceral eWAT (n = 3)")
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

    # Panel b: Multi-Organ Metabolome Remodeling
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

    # Panel c: Organ-to-Serum Metabolome Bridge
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

    # Panel d: Pan-Organ Meta-Genes (7/8 OCTN2↓, ERα 10/10↓, Bone Wnt16↑)
    ax_d = fig.add_subplot(gs[1, 0])
    meta_genes = ["Lama3", "Aebp1", "Cthrc1", "Serpine1", "Pnrc1", "Slc22a5", "Lipg", "Rnf212", "Wnt16"]
    meta_lbls  = ["Lama3 (8/8↑)", "Aebp1 (8/8↑)", "Cthrc1 (7/8↑)", "Serpine1 (7/8↑)",
                  "Pnrc1 (8/8↓)", "Slc22a5 (OCTN2, 7/8↓)", "Lipg (7/8↓)", "Rnf212 (8/8↓)", "Wnt16 (Bone↑)"]
    m8_cols  = ["Mac_WholeBone_OVXE", "Osteoclast_OVXE", "Mac_Liver_OVXE", "Mac_CleanWAT_OVXE", "R21_iWAT_OVXE", "R21_BAT_OVXE", "Mac_TA_OVXE", "R21_Soleus_OVXE"]
    m8_short = ["Bone", "OC", "Liver", "eWAT", "iWAT", "BAT", "TA", "Soleus"]

    g_mat = df12.loc[meta_genes, m8_cols].values
    im_d = ax_d.imshow(np.clip(g_mat, -2.5, 2.5), cmap=F4P_DIV_CMAP, vmin=-2.5, vmax=2.5, aspect="auto")
    for ri in range(g_mat.shape[0]):
        for ci in range(g_mat.shape[1]):
            v = g_mat[ri, ci]
            ax_d.text(ci, ri, f"{v:+.1f}", ha="center", va="center", fontsize=7.1, fontweight="bold",
                      color="white" if abs(v) >= 1.3 else PALETTE["ink"])
    ax_d.axhline(4.5, color="black", lw=1.4, ls="--")
    ax_d.axhline(5.5, color="black", lw=1.4, ls="--")
    ax_d.set_xticks(np.arange(len(m8_short)))
    ax_d.set_xticklabels(m8_short, fontsize=7.8, fontweight="bold", rotation=28, ha="right")
    ax_d.set_yticks(np.arange(len(meta_lbls)))
    ax_d.set_yticklabels(meta_lbls, fontsize=7.7, fontweight="bold")
    ax_d.get_yticklabels()[5].set_color(PALETTE["red_strong"])
    ax_d.set_title("Pan-Organ Meta-Genes: 7/8 OCTN2↓ & 10/10 ERα↓", fontsize=10.3, pad=10)
    style_heatmap_axes(ax_d, border_lw=1.8)
    cb_d = fig.colorbar(im_d, ax=ax_d, fraction=0.045, pad=0.03)
    cb_d.set_label("OVXE vs SC log2FC", fontsize=8.0, fontweight="bold")
    cb_d.ax.tick_params(labelsize=7.5)
    add_panel_label(ax_d, "d", x=-0.34, y=1.06, fontsize=14.5)

    # Panel e: RESERVED BLUE DASHED SLOT — Serum ELISA Confirmation (Systemic & Adipose)
    ax_e = fig.add_subplot(gs[1, 1])
    ax_e.set_xlim(0, 10)
    ax_e.set_ylim(0, 10)
    ax_e.axis("off")
    ax_e.set_title("Serum ELISA Confirmation: Adipokines & Metabolic Damage", fontsize=10.1, pad=10, color="#0052CC")

    outer_e = FancyBboxPatch((0.15, 0.2), 9.7, 9.5, boxstyle="round,pad=0.12,rounding_size=0.30",
                             facecolor="#F0F6FF", edgecolor="#0052CC", linewidth=2.0, linestyle="--")
    ax_e.add_patch(outer_e)
    ax_e.text(5.0, 9.35, "[RESERVED SPACE FOR SERUM ELISA / MULTIPLEX DATA]", ha="center", va="top",
              fontsize=8.2, fontweight="bold", color="#0052CC")
    ax_e.text(5.0, 8.70, "Tier 1 Systemic & Adipose Protein Validation (SC, SE, OVXC, OVXE)",
              ha="center", va="top", fontsize=7.3, style="italic", color=PALETTE["subink"])

    eslots = [
        (0.55, 5.75, 8.9, 2.40, "PAI-1 (SERPINE1) ↑",
         "Pan-organ fibrotic & metabolic stress marker\n(7/8 organs↑: Bone +1.18*, OC +1.51, iWAT +0.87, BAT +0.84)"),
        (0.55, 3.10, 8.9, 2.40, "Resistin (RETN) ↑",
         "Adipose-derived insulin resistance signal\n(Clean visceral eWAT +1.38*, subcutaneous iWAT +0.83)"),
        (0.55, 0.45, 8.9, 2.40, "Fasting Insulin & HOMA-IR ↑  (+ Adiponectin↓)",
         "Systemic insulin resistance confirming TA Insr↓,\nbone-shaft Cer(18:0)↑, serum LongAC/C2↑ & BAT whitening"),
    ]
    for sx, sy, sw, sh, stit, ssub in eslots:
        sb = FancyBboxPatch((sx, sy), sw, sh, boxstyle="round,pad=0.08,rounding_size=0.20",
                            facecolor="white", edgecolor="#0052CC", linewidth=1.2, linestyle=":")
        ax_e.add_patch(sb)
        ax_e.text(sx + sw/2, sy + sh - 0.30, stit, ha="center", va="top", fontsize=8.1, fontweight="bold", color=PALETTE["red_strong"])
        ax_e.text(sx + sw/2, sy + sh - 0.96, ssub, ha="center", va="top", fontsize=6.7, color=PALETTE["subink"], linespacing=1.28)

    add_panel_label(ax_e, "e", x=-0.06, y=1.06, fontsize=14.5)

    # Panel f: Integrated Bone-Muscle-Serum-Adipose Systems Model
    ax_f = fig.add_subplot(gs[1, 2])
    ax_f.set_xlim(0, 10)
    ax_f.set_ylim(0, 10)
    ax_f.axis("off")
    ax_f.set_title("Integrated Bone–Muscle–Serum–Adipose Axis", fontsize=10.3, pad=10)

    def draw_box(x, y, w, h, title, body, fc, ec, title_col):
        box = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.18,rounding_size=0.25",
                             facecolor=fc, edgecolor=ec, linewidth=1.8)
        ax_f.add_patch(box)
        ax_f.text(x + w/2, y + h - 0.28, title, ha="center", va="top", fontsize=7.8, fontweight="bold", color=title_col)
        ax_f.text(x + w/2, y + h - 0.70, body, ha="center", va="top", fontsize=6.9, color=PALETTE["ink"], linespacing=1.22)

    draw_box(0.25, 7.65, 9.5, 2.05,
             "1. TISSUE DAMAGE, BONE SECRETOME & OC PRIMING (Figs. 1–2)",
             "• Structural bone/liver/muscle aging (Fig. 1) + Push–Pull bone secretome & OC priming\n"
             "• Serum ELISA (Fig. 2f): POSTN/DLK1/CTHRC1/TRAP5b↑, Free IGF-1/IGFBP2↓",
             "#FDF2F2", PALETTE["red_strong"], PALETTE["red_strong"])

    draw_box(0.25, 4.95, 4.55, 2.05,
             "2a. RED MUSCLE (Soleus)",
             "• Peak vascularity & Insr (78% 4-axis)\n"
             "• Protective: Ppargc1a/Scd/Fst↑\n"
             "• Clears Long-AC (-1.1), blocks Kyn/Trp",
             "#EEF8F1", PALETTE["green_dark"], PALETTE["green_dark"])

    draw_box(5.20, 4.95, 4.55, 2.05,
             "2b. WHITE & SHAFT MUSCLES",
             "• TA/EDL/Gast/Fem: Incomplete β-Ox↑\n"
             "• Direct Shaft (TA/Fem): Cer(18:0)↑\n"
             "  (ρ=+0.95) & BCAA↓ (ρ=-0.95)",
             "#EEF4FB", PALETTE["blue_main"], PALETTE["blue_main"])

    draw_box(0.25, 2.65, 9.5, 1.65,
             "3. SERUM SPILLOVER, OCTN2 LOSS & METABOLIC ELISA (Figs. 5–6)",
             "• Serum: C2/C0 -5.7, LongAC/C2 +5.5, Cer(18:0) +1.0, Kyn/Trp +1.6; PAI-1/Retn/Ins↑\n"
             "• Systemic Slc22a5 (OCTN2)↓ in 7/8 organs (iWAT -1.03, Liver -0.61, BAT -0.52)",
             "#FFF9EB", PALETTE["amber"], "#9A6700")

    draw_box(0.25, 0.25, 4.55, 1.80,
             "4a. WAT (eWAT ↔ iWAT)",
             "• Fibrosis, M2↓, Postn targets (+3.0)\n"
             "• #1 Serum mirror (iWAT ρ=+0.68)\n"
             "• Kyn/Trp (+4.1), FFA (+1.0)",
             "#F3F0FA", PALETTE["violet"], PALETTE["violet"])

    draw_box(5.20, 0.25, 4.55, 1.80,
             "4b. BAT & LIVER",
             "• BAT Whitening: Scd -8.4, CE +2.4\n"
             "• BAT & Liver: Incomp. β-Ox (+1.7/+1.9)\n"
             "• BAT Free C0 -1.3; Liver Serine -47%",
             "#FDF2F2", PALETTE["red_strong"], PALETTE["red_strong"])

    arr = dict(arrowstyle="-|>,head_length=0.55,head_width=0.35", lw=1.7, color=PALETTE["ink"])
    ax_f.annotate("", xy=(2.55, 7.05), xytext=(3.6, 7.62), arrowprops=arr)
    ax_f.annotate("", xy=(7.45, 7.05), xytext=(6.4, 7.62), arrowprops=arr)
    ax_f.annotate("", xy=(7.45, 4.35), xytext=(7.45, 4.92), arrowprops=dict(arrowstyle="-|>,head_length=0.55,head_width=0.35", lw=1.9, color=PALETTE["blue_main"]))
    ax_f.annotate("", xy=(2.55, 2.10), xytext=(3.5, 2.62), arrowprops=arr)
    ax_f.annotate("", xy=(7.45, 2.10), xytext=(6.5, 2.62), arrowprops=arr)
    add_panel_label(ax_f, "f", x=-0.04, y=1.06, fontsize=14.5)

    finalize_figure(fig, FIG_REV / "Fig6_Adipose_MultiOrgan_SystemicELISA_and_Model", formats=("png", "pdf"), dpi=300)
    print("Generated Revised Figure 6 (PNG + PDF).")


if __name__ == "__main__":
    stage_unchanged_figures()
    build_figure_1_placeholder()
    build_figure_2()
    build_figure_6_revised()
