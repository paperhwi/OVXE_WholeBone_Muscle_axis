# -*- coding: utf-8 -*-
"""
render_all_standalone_panels.py
Renders every individual panel of Figures 2-6 (26 standalone 300-DPI PNGs,
NO baked-in panel letters a-g so letters remain editable native PPT textboxes)
in large-font Nature Metabolism / figures4papers publication style with zero
text-over-data overlap.
"""
from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
from matplotlib.colors import TwoSlopeNorm

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "06_figure_generation"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from figures4papers_style import (
    FigureStyle,
    PALETTE,
    F4P_DIV_CMAP,
    apply_publication_style,
    despine,
    style_heatmap_axes,
    finalize_figure,
)

OUT_PANELS = Path(r"D:\HN00222960\outputs\Nature_Metabolism_Manuscript_2026-12-03\ppt_panels")
for sub in ("Fig2", "Fig3", "Fig4", "Fig5", "Fig6"):
    (OUT_PANELS / sub).mkdir(parents=True, exist_ok=True)

# Authoritative data paths
SC_TAB = Path(r"D:\HN00222960\outputs\WholeBone_scRNAseq_CellOrigin_2026-11-19\tables\Canonical33_Consensus_CellOrigin_Master.csv")
OC_M7  = Path(r"D:\HN00222960\outputs\Rat_Osteoclast_Public_Pseudobulk_vs_Real_2026-11-20\tables\06_Osteoclast_7Modules_Public_vs_Real_Bootstrap.csv")
OC_K29 = Path(r"D:\HN00222960\outputs\Rat_Osteoclast_Public_Pseudobulk_vs_Real_2026-11-20\tables\07_Key29_Mechanistic_Genes_Public_vs_Real.csv")
OC_CNT = Path(r"D:\HN00222960\outputs\Rat_BM_Osteo_OVXE_Reproducibility_2026-11-20\tables\02_Contrast_Candidate_Summary.csv")
TA_ORG = Path(r"D:\HN00222960\outputs\TA_Muscle_Bone_Secretome_Reaudit_2026-11-20\tables\01a_Canonical33_Bone_vs_TA_TPM_Origin.csv")
TA_GO  = Path(r"D:\HN00222960\outputs\TA_Muscle_Bone_Secretome_Reaudit_2026-11-20\tables\04_GO_Enrichment_LR_Responsive_TA_DEGs.csv")
M_TAB  = Path(r"D:\HN00222960\outputs\FiveMuscle_BoneSecretome_Axis_Analysis_2026-12-01\tables")
T_TAB  = Path(r"D:\HN00222960\outputs\MultiOmics_Metabolome_MultiOrgan_3Cohort_Meta_2026-12-01\tables")


def nm_style(fs: float = 13.0, lw: float = 2.3):
    apply_publication_style(FigureStyle(font_size=fs, axes_linewidth=lw, tick_length=6.0, lang="en", dpi=300))


def save_panel(fig: plt.Figure, folder: str, stem: str):
    finalize_figure(fig, OUT_PANELS / folder / stem, formats=("png",), dpi=300, pad_inches=0.08, close=True)


# ==============================================================================
# FIGURE 2 PANELS (a-e)
# ==============================================================================
def render_fig2_panels():
    # --- Fig 2a: Whole-Bone Canonical-33 Secretome ---
    nm_style(12.5, 2.2)
    fig, ax = plt.subplots(figsize=(6.4, 5.4))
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
        ("Igfbp2", -4.90, True),
    ][::-1]
    y = np.arange(len(sel_a))
    vals = [v for _, v, _ in sel_a]
    cols = [PALETTE["red_strong"] if v > 0 else PALETTE["blue_main"] for v in vals]
    bars = ax.barh(y, vals, height=0.74, color=cols, edgecolor="black", lw=1.3)
    for b, (_, _, st) in zip(bars, sel_a):
        if not st:
            b.set_hatch("///")
    ax.axvline(0, color="black", lw=1.8)
    for i, (g, v, st) in enumerate(sel_a):
        if g == "Igfbp2":
            ax.text(-2.45, i, "-11.84* (0 TPM)", ha="center", va="center", fontsize=9.2, fontweight="bold", color="white")
        elif v > 0:
            ax.text(v + 0.14, i, f"{v:+.2f}*", ha="left", va="center", fontsize=9.2, fontweight="bold")
        else:
            ax.text(v - 0.14, i, f"{v:+.2f}{'*' if st else '†'}", ha="right", va="center", fontsize=9.2, fontweight="bold")
    ax.set_yticks(y)
    ax.set_yticklabels([g for g, _, _ in sel_a], fontsize=10.0, fontweight="bold", style="italic")
    ax.set_xlim(-5.4, 5.4)
    ax.set_xlabel("Whole-Bone OVXE vs SC log2FC (*q < 0.05; †p < 0.05)", fontsize=11.5)
    ax.set_title("Whole-Bone Canonical-33 Secretome (n = 3)", fontsize=13.0, pad=10)
    ax.text(0.03, 0.96, "Down: 13 strict*\n+ Igf1/Tgfb1/Cxcl12†", transform=ax.transAxes,
            fontsize=9.5, fontweight="bold", color=PALETTE["blue_main"], va="top")
    ax.text(0.97, 0.04, "Up: 20 strict*", transform=ax.transAxes,
            fontsize=9.8, fontweight="bold", color=PALETTE["red_strong"], va="bottom", ha="right")
    despine(ax)
    save_panel(fig, "Fig2", "Fig2_a_WholeBone_Canonical33")

    # --- Fig 2b: Published 5-Cohort scRNA-seq Cellular Origin ---
    nm_style(13.0, 2.3)
    sc = pd.read_csv(SC_TAB)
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
        "Osteoblast", "Periosteal Fibro-OB",
    ]
    up_v = [ct.loc[l, "Up"] if l in ct.index else 0 for l in lin_order]
    dn_v = [-ct.loc[l, "Down"] if l in ct.index else 0 for l in lin_order]
    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    y = np.arange(len(lin_order))
    ax.barh(y, up_v, height=0.64, color=PALETTE["red_strong"], edgecolor="black", lw=1.5, label="Upregulated (n = 20)")
    ax.barh(y, dn_v, height=0.64, color=PALETTE["blue_main"], edgecolor="black", lw=1.5, label="Downregulated (n = 13)")
    ax.axvline(0, color="black", lw=1.8)
    for i, (u, d) in enumerate(zip(up_v, dn_v)):
        if u > 0:
            ax.text(u + 0.30, i, f"{u}", va="center", ha="left", fontsize=11.0, fontweight="bold", color=PALETTE["red_strong"])
        if d < 0:
            ax.text(d - 0.30, i, f"{abs(d)}", va="center", ha="right", fontsize=11.0, fontweight="bold", color=PALETTE["blue_main"])
    ax.text(0.97, 0.48, "Published 5 whole-bone\nsc/snRNA atlases (57,994 cells)\nFisher $p = 2.0 \\times 10^{-7}$",
            transform=ax.transAxes, fontsize=9.6, fontweight="bold", va="center", ha="right",
            bbox=dict(boxstyle="round,pad=0.32", facecolor="#FFF9EB", edgecolor=PALETTE["amber"], lw=1.3))
    ax.set_yticks(y)
    ax.set_yticklabels(lin_order, fontsize=10.8, fontweight="bold")
    ax.set_xlim(-8.5, 13.5)
    ax.set_xlabel("Canonical-33 Genes (Down ← 0 → Up)", fontsize=12.0)
    ax.set_title("Published scRNA-seq Cellular Origin", fontsize=13.5, pad=10)
    ax.legend(loc="lower right", fontsize=10.2)
    despine(ax)
    save_panel(fig, "Fig2", "Fig2_b_Published_scRNA_Origin")

    # --- Fig 2c: Ex Vivo Cultured Osteoclast OVXE Surge ---
    nm_style(13.0, 2.3)
    cnt = pd.read_csv(OC_CNT).set_index("Contrast")
    c_labels = ["OVXC/SC\n(OVX)", "SE/SC\n(EtOH)", "OVXE/SC\n(2-Hit)", "OVXE/OVXC\n(+EtOH)", "OVXE/SE\n(+OVX)", "3-Way\nCore"]
    up_c = [int(cnt.loc[k, "Up_2Fold_BothGe10"]) for k in ["OVXC_vs_SC", "SE_vs_SC", "OVXE_vs_SC", "OVXE_vs_OVXC", "OVXE_vs_SE"]] + [180]
    dn_c = [int(cnt.loc[k, "Down_2Fold_BothGe10"]) for k in ["OVXC_vs_SC", "SE_vs_SC", "OVXE_vs_SC", "OVXE_vs_OVXC", "OVXE_vs_SE"]] + [164]
    tot_c = [u + d for u, d in zip(up_c, dn_c)]
    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    x = np.arange(len(c_labels))
    ax.bar(x, up_c, width=0.58, color=PALETTE["red_strong"], edgecolor="black", lw=1.5, label="Up (log2FC ≥ +1)")
    ax.bar(x, dn_c, bottom=up_c, width=0.58, color=PALETTE["blue_main"], edgecolor="black", lw=1.5, label="Down (log2FC ≤ -1)")
    for i, t in enumerate(tot_c):
        ax.text(i, t + 16, f"{t}", ha="center", va="bottom", fontsize=11.0, fontweight="bold")
    ax.annotate("3.3× vs OVXC/SC", xy=(2, 608), xytext=(2.45, 735), ha="center", fontsize=10.5, fontweight="bold",
                color=PALETTE["red_strong"], arrowprops=dict(arrowstyle="->", color=PALETTE["red_strong"], lw=1.8))
    ax.text(0.02, 0.97, "21-d M-CSF+RANKL OC\nscRNA purity $p < 10^{-18}$\nNon-OC: 0–3 reads",
            transform=ax.transAxes, fontsize=9.4, fontweight="bold", va="top",
            bbox=dict(boxstyle="round,pad=0.28", facecolor="#F4F7FB", edgecolor=PALETTE["blue_main"], lw=1.2))
    ax.set_xticks(x)
    ax.set_xticklabels(c_labels, fontsize=10.0, fontweight="bold")
    ax.set_ylabel("≥2-Fold Candidate Genes (Count ≥ 10)", fontsize=12.0)
    ax.set_ylim(0, 880)
    ax.set_title("Ex Vivo Cultured Osteoclast OVXE Surge", fontsize=13.5, pad=10)
    ax.legend(loc="upper right", fontsize=9.8)
    despine(ax)
    save_panel(fig, "Fig2", "Fig2_c_ExVivo_Osteoclast_Surge")

    # --- Fig 2d: Osteoclast 7-Module Lock-In vs Washout ---
    nm_style(12.8, 2.3)
    m7 = pd.read_csv(OC_M7)
    fig, ax = plt.subplots(figsize=(6.6, 5.2))
    x = np.arange(len(m7))
    w = 0.20
    ax.bar(x - 1.5*w, m7["Pub_T1_MatureOC_H1vH0_lfc"], width=w, color=PALETTE["teal"], edgecolor="black", lw=1.2, label="In Vivo OVX 4wk (GSE343407)")
    ax.bar(x - 0.5*w, m7["Real_SE_vs_SC_lfc"],         width=w, color=PALETTE["neutral"], edgecolor="black", lw=1.2, label="Ex Vivo SE/SC")
    ax.bar(x + 0.5*w, m7["Real_OVXC_vs_SC_lfc"],       width=w, color=PALETTE["blue_secondary"], edgecolor="black", lw=1.2, label="Ex Vivo OVXC/SC (washout)")
    ax.bar(x + 1.5*w, m7["Real_OVXE_vs_SC_lfc"],       width=w, color=PALETTE["red_strong"], edgecolor="black", lw=1.3, label="Ex Vivo OVXE/SC (lock-in)")
    ax.axhline(0, color="black", lw=1.7)
    ax.text(0.03, 0.96, "M1–M5 Concordance vs In Vivo:\nOVXC/SC ρ = -0.01 (washout)\nOVXE/SC ρ = +0.55 ($p = 2.6 \\times 10^{-5}$)",
            transform=ax.transAxes, fontsize=9.6, fontweight="bold", va="top", color=PALETTE["red_strong"],
            bbox=dict(boxstyle="round,pad=0.30", facecolor="#FDF2F2", edgecolor=PALETTE["red_strong"], lw=1.2))
    ax.set_xticks(x)
    ax.set_xticklabels(["M1\nResorp.", "M2\nAcidif.", "M3\nFusion", "M4\nOXPHOS", "M5\nMitotic", "M6\nRANK", "M7\nMHC-II"],
                       fontsize=9.8, fontweight="bold")
    ax.set_ylabel("Module Mean log2FC", fontsize=12.0)
    ax.set_ylim(-3.1, 2.75)
    ax.set_title("Osteoclast Priming: In Vivo Lock-In vs Washout", fontsize=13.2, pad=10)
    ax.legend(loc="lower left", fontsize=9.2)
    despine(ax)
    save_panel(fig, "Fig2", "Fig2_d_Osteoclast_7Modules_LockIn")

    # --- Fig 2e: Osteoclast Key Genes Heatmap ---
    nm_style(12.8, 2.2)
    k29 = pd.read_csv(OC_K29).set_index("Gene_Symbol")
    hm_genes = ["Ctsk", "Acp5", "Car2", "Slc9b2", "Mmp9", "Tfrc", "Ccnd1", "Id3", "RT1-Db1", "RT1-Da", "Cd74", "Ciita"]
    mat_e = k29.loc[hm_genes, ["Pub_T1_lfc_H1vH0", "Real_lfc_SE_vs_SC", "Real_lfc_OVXC_vs_SC", "Real_lfc_OVXE_vs_SC"]].values
    fig, ax = plt.subplots(figsize=(5.8, 5.4))
    im = ax.imshow(np.clip(mat_e, -4.2, 4.2), cmap=F4P_DIV_CMAP, vmin=-4.2, vmax=4.2, aspect="auto")
    for r in range(mat_e.shape[0]):
        for c in range(mat_e.shape[1]):
            v = mat_e[r, c]
            ax.text(c, r, f"{v:+.1f}", ha="center", va="center", fontsize=10.2, fontweight="bold",
                    color="white" if abs(v) >= 2.0 else "black")
    ax.axhline(7.5, color="black", lw=2.0, ls="--")
    ax.set_xticks(range(4))
    ax.set_xticklabels(["In Vivo\nOVX4w", "Ex Vivo\nSE/SC", "Ex Vivo\nOVXC/SC", "Ex Vivo\nOVXE/SC"], fontsize=10.2, fontweight="bold")
    ax.set_yticks(range(len(hm_genes)))
    ax.set_yticklabels(hm_genes, fontsize=10.8, fontweight="bold", style="italic")
    ax.set_title("Osteoclast Resorption & MHC-II Genes", fontsize=13.0, pad=10)
    style_heatmap_axes(ax, border_lw=2.0)
    cb = fig.colorbar(im, ax=ax, fraction=0.055, pad=0.04)
    cb.set_label("log2FC (clipped ±4.2)", fontsize=10.8, fontweight="bold")
    save_panel(fig, "Fig2", "Fig2_e_Osteoclast_KeyGenes_Heatmap")
    print("Rendered Fig 2 panels (a-e).")


# ==============================================================================
# FIGURE 3 PANELS (a-g) — TA Muscle Secretome Interaction
# ==============================================================================
def render_fig3_panels():
    ta_org = pd.read_csv(TA_ORG)
    ta_go  = pd.read_csv(TA_GO)

    # --- Fig 3a: Bone vs TA TPM Origin ---
    nm_style(12.5, 2.2)
    sel_ligs = ["Sost", "Col2a1", "Mmp3", "Ihh", "Col10a1", "Igfbp2", "Cxcl13", "Ccl5",
                "Pappa2", "Dlk1", "Postn", "Gdf10", "Dkk3", "Mmp2", "Col3a1", "Dcn", "Wnt16", "Ostn"]
    sub = ta_org[ta_org["Ligand"].isin(sel_ligs)].copy()
    sub["log10_ratio"] = np.log10(sub["BM_over_TA_TPM_Ratio"].clip(lower=0.05))
    sub = sub.sort_values("log10_ratio", ascending=True)
    fig, ax = plt.subplots(figsize=(6.3, 5.2))
    y = np.arange(len(sub))
    cols = [PALETTE["blue_main"] if r >= 1.5 else PALETTE["neutral_dark"] for r in sub["BM_over_TA_TPM_Ratio"]]
    ax.barh(y, sub["log10_ratio"], height=0.72, color=cols, edgecolor="black", lw=1.2)
    ax.axvline(np.log10(1.5), color=PALETTE["red_strong"], ls="--", lw=1.7)
    ax.axvline(0, color="black", lw=1.5)
    for i, (_, row) in enumerate(sub.iterrows()):
        rat = row["BM_over_TA_TPM_Ratio"]
        lv = row["log10_ratio"]
        lbl = f"{rat:.0f}×" if rat >= 10 else f"{rat:.1f}×"
        ax.text(lv + 0.08 if lv >= 0 else lv - 0.08, i, lbl, va="center",
                ha="left" if lv >= 0 else "right", fontsize=9.6, fontweight="bold")
    ax.set_yticks(y)
    ax.set_yticklabels(sub["Ligand"], fontsize=10.2, style="italic", fontweight="bold")
    ax.set_xlabel("log10(Whole-Bone TPM / TA TPM)", fontsize=11.8)
    ax.set_xlim(-1.8, 4.35)
    ax.set_title("Bone-Dominant vs TA Autocrine Ligands", fontsize=13.0, pad=10)
    ax.text(0.43, 0.05, "Bone-Dominant: 22/33 (≥1.5×)\n+ Relaxed Igf1, Tgfb1, Cxcl12†",
            transform=ax.transAxes, fontsize=9.4, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.28", facecolor="#EEF4FA", edgecolor=PALETTE["blue_main"], lw=1.1))
    despine(ax)
    save_panel(fig, "Fig3", "Fig3_a_Bone_vs_TA_TPM_Ratio")

    # --- Fig 3b: Sign-Aware NicheNet Z ---
    nm_style(12.5, 2.2)
    reg_ligs = [
        ("Postn (+2.61*)",       +4.04, "q=4.9e-4*"),
        ("Serpine1 (+1.18*)",    -2.01, "p=0.044†"),
        ("Dkk3 (+1.10*)",        -2.48, "q=0.049*"),
        ("Gdf10 (+1.17*)",       -2.62, "q=0.037*"),
        ("Mmp2 (+1.30*)",        -2.63, "q=0.037*"),
        ("Dlk1 (+1.20*)",        -2.69, "q=0.035*"),
        ("Igf1/Pappa2/Igfbp2",   -4.93, "q=8.1e-6*"),
        ("Cxcl12† (-0.49†)",     -5.33, "q=3.0e-6*"),
    ][::-1]
    fig, ax = plt.subplots(figsize=(6.8, 5.2))
    y = np.arange(len(reg_ligs))
    zv = [r[1] for r in reg_ligs]
    cz = [PALETTE["red_strong"] if z > 0 else PALETTE["blue_main"] for z in zv]
    bz = ax.barh(y, zv, height=0.64, color=cz, edgecolor="black", lw=1.4)
    for b, r in zip(bz, reg_ligs):
        if "†" in r[2]:
            b.set_hatch("//")
    ax.axvline(0, color="black", lw=1.8)
    ax.axvline(-1.96, color="#666666", ls="--", lw=1.3)
    ax.axvline(1.96, color="#666666", ls="--", lw=1.3)
    for i, (_, z, note) in enumerate(reg_ligs):
        ax.text(z + (0.18 if z > 0 else -0.18), i, f"Z={z:+.2f}\n({note})",
                va="center", ha="left" if z > 0 else "right", fontsize=8.8, fontweight="bold")
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in reg_ligs], fontsize=10.2, fontweight="bold")
    ax.set_xlabel("TA NicheNet Weighted Z (Unsigned = 0/19)", fontsize=11.5)
    ax.set_xlim(-8.8, 7.6)
    ax.set_title("Sign-Aware NicheNet Regulons in TA", fontsize=13.0, pad=10)
    ax.text(0.55, 0.06, "63 BM ligands in TA:\n17/63 Weighted-Z q<0.05*\n24/63 Signed MWU p<0.05†",
            transform=ax.transAxes, fontsize=9.1, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.28", facecolor="#FFF8F0", edgecolor=PALETTE["amber"], lw=1.1))
    despine(ax)
    save_panel(fig, "Fig3", "Fig3_b_Signed_NicheNet_TA")

    # --- Fig 3c: GO Enrichment of 84 LR-Responsive TA DEGs ---
    nm_style(12.5, 2.2)
    target_terms = [
        "transforming growth factor beta receptor",
        "enzyme-linked receptor protein signaling",
        "striated muscle tissue development",
        "regulation of apoptotic signaling pathway",
        "extracellular matrix organization",
        "myoblast differentiation",
        "response to insulin",
        "ubiquitin-like protein ligase binding",
        "regulation of Wnt signaling pathway",
        "autophagosome assembly",
    ]
    rows_go = []
    for kw in target_terms:
        m = ta_go[ta_go["Description"].str.lower().str.contains(kw.lower(), regex=False)]
        if len(m) > 0:
            rows_go.append(m.iloc[0])
    df_go = pd.DataFrame(rows_go).drop_duplicates(subset=["GO_Term"]).head(10)
    df_go["neglogq"] = -np.log10(df_go["BH_q_LR84"].clip(lower=1e-12))
    df_go = df_go.sort_values("neglogq", ascending=True)
    fig, ax = plt.subplots(figsize=(6.8, 5.2))
    y = np.arange(len(df_go))
    ax.barh(y, df_go["neglogq"], height=0.66, color=PALETTE["teal"], edgecolor="black", lw=1.4)
    ax.axvline(-np.log10(0.05), color=PALETTE["red_strong"], ls="--", lw=1.6)
    for i, (_, row) in enumerate(df_go.iterrows()):
        dag = "†" if row["BH_q_Unbiased_NN70"] < 0.05 else ""
        ax.text(row["neglogq"] + 0.14, i, f"{row['Fold_Enrichment_LR84']:.1f}×{dag}",
                va="center", ha="left", fontsize=10.0, fontweight="bold")
    clean_go_labels = {
        "transforming growth factor beta receptor": "TGF-β receptor signaling",
        "enzyme-linked receptor protein signaling": "Enzyme-linked receptor signaling",
        "striated muscle tissue development": "Striated muscle development",
        "regulation of apoptotic signaling pathway": "Apoptotic signaling regulation",
        "extracellular matrix": "Pos. reg. of ECM organization",
        "myoblast differentiation": "Myoblast differentiation",
        "response to insulin": "Response to insulin",
        "ubiquitin-like protein ligase": "Ubiquitin-like ligase binding",
        "regulation of wnt signaling": "Wnt signaling regulation",
        "autophagosome assembly": "Autophagosome assembly",
    }
    def map_go_label(desc: str) -> str:
        dl = desc.lower()
        for k, v in clean_go_labels.items():
            if k in dl:
                return v
        return desc[:32]
    short_d = [map_go_label(d) for d in df_go["Description"]]
    ax.set_yticks(y)
    ax.set_yticklabels(short_d, fontsize=10.2, fontweight="bold")
    ax.set_xlabel("-log10(BH q) in 84 LR-Responsive TA DEGs", fontsize=11.5)
    ax.set_xlim(0, df_go["neglogq"].max() * 1.28)
    ax.set_title("GO Enrichment of LR-Responsive TA DEGs", fontsize=13.0, pad=10)
    despine(ax)
    save_panel(fig, "Fig3", "Fig3_c_GO_Enrichment_TA_DEGs")

    # --- Fig 3d: TA Receptor & Cascade Shifts ---
    nm_style(12.0, 2.2)
    ta_cas = [
        ("Sfrp2 [Wnt brake]", +2.64, False),
        ("Col6a6 [POSTN→ECM]", +1.18, False),
        ("Pdcd4 [Transl. brake]", +0.47, False),
        ("Igf1r† [Compensatory]", +0.26, True),
        ("Smad5† [BMP R-Smad]", -0.28, True),
        ("Akt1† [PI3K kinase]", -0.30, True),
        ("Bmpr2† [BMP Type II]", -0.30, True),
        ("Rbpj [Notch TF]", -0.38, False),
        ("Bmpr1a [BMP Type I]", -0.40, False),
        ("Smad4 [Co-SMAD]", -0.40, False),
        ("Insr [Insulin/IGF rec.]", -0.44, False),
        ("Pik3ca [PI3K p110α]", -0.50, False),
        ("Rgmb [BMP co-rec.]", -0.60, False),
        ("Irs2† [Insulin adapt.]", -0.61, True),
        ("Lrp5 [Wnt co-rec.]", -0.63, False),
        ("Myf5† [Myogenic]", -0.84, True),
        ("Smad3 [TGFβ/SMAD]", -0.88, False),
        ("Myod1 [Myogenic]", -1.15, False),
        ("Hey2 [Notch target]", -1.38, False),
    ][::-1]
    fig, ax = plt.subplots(figsize=(6.8, 5.4))
    y = np.arange(len(ta_cas))
    vc = [t[1] for t in ta_cas]
    cc = [PALETTE["amber"] if (v > 0 and rel) else PALETTE["red_strong"] if v > 0 else PALETTE["teal"] if rel else PALETTE["blue_main"] for _, v, rel in ta_cas]
    bc = ax.barh(y, vc, height=0.72, color=cc, edgecolor="black", lw=1.2)
    for b, (_, _, rel) in zip(bc, ta_cas):
        if rel:
            b.set_hatch("//")
    ax.axvline(0, color="black", lw=1.8)
    for i, (_, v, rel) in enumerate(ta_cas):
        ax.text(v + (0.07 if v > 0 else -0.07), i, f"{v:+.2f}{'†' if rel else '*'}",
                va="center", ha="left" if v > 0 else "right", fontsize=9.0, fontweight="bold")
    ax.set_yticks(y)
    ax.set_yticklabels([t[0] for t in ta_cas], fontsize=9.6, fontweight="bold")
    ax.set_xlabel("TA OVXE vs SC log2FC (*q < 0.05; †p < 0.05)", fontsize=11.3)
    ax.set_xlim(-2.25, 3.55)
    ax.set_title("TA Receptor & Intracellular Cascade Collapse", fontsize=12.8, pad=10)
    ax.text(0.49, 0.05, "Solid (*): FDR q < 0.05\nHatched (†): p < 0.05",
            transform=ax.transAxes, fontsize=9.3, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.28", facecolor="#F5F7FA", edgecolor="#999999", lw=1.0))
    despine(ax)
    save_panel(fig, "Fig3", "Fig3_d_TA_Receptor_Cascade")

    # --- Fig 3e: Multi-Tier Same-Rat Coupling Counts ---
    nm_style(12.5, 2.2)
    tiers_lbl = [
        "Tier 1: Multi-Control\n(Local q<.05 & Clk/WG)",
        "Tier 1+2: Local-Ctrl FDR\n(BH q < 0.05, LOO = 0)",
        "Tier 1–3: Relaxed\n(Nominal p < 0.05)",
        "All 923 TA DEGs:\nClock-Adj q < 0.20",
        "All 923 TA DEGs:\nClock-Adj p < 0.05",
    ]
    tiers_cnt = [21, 55, 75, 311, 233]
    tiers_col = [PALETTE["red_strong"], PALETTE["blue_main"], PALETTE["teal"], PALETTE["violet"], PALETTE["blue_secondary"]]
    fig, ax = plt.subplots(figsize=(6.6, 4.9))
    y = np.arange(len(tiers_lbl))
    ax.barh(y, tiers_cnt, height=0.62, color=tiers_col, edgecolor="black", lw=1.4)
    for i, c in enumerate(tiers_cnt):
        pct = f" ({c/218*100:.0f}%)" if i < 3 else f" ({c/923*100:.0f}%)"
        ax.text(c + 7, i, f"{c}{pct}", va="center", ha="left", fontsize=10.5, fontweight="bold")
    ax.set_yticks(y)
    ax.set_yticklabels(tiers_lbl, fontsize=9.8, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlabel("Coupled Same-Rat Bone–TA Pairs (n = 10)", fontsize=11.5)
    ax.set_xlim(0, 420)
    ax.set_title("Multi-Tier Same-Rat Coupling Counts", fontsize=13.0, pad=10)
    despine(ax)
    save_panel(fig, "Fig3", "Fig3_e_SameRat_Coupling_Tiers")

    # --- Fig 3f: Representative Same-Rat Partial Correlations ---
    nm_style(12.5, 2.2)
    pairs = [
        "BM Pappa2 → TA Insr",
        "BM Pappa2 → TA Ube2h",
        "BM Dlk1 → TA Rbpj",
        "BM Dlk1 → TA Myod1†",
        "BM Gdf10 → TA Rgmb",
        "BM Postn → TA Itgb5†",
        "BM Mmp2 → TA Grb10",
    ]
    ctrl_loc = [0.933, 0.932, -0.808, -0.740, -0.901, -0.713, -0.952]
    within_g = [0.880, 0.844, -0.812, -0.590, -0.465, -0.125, -0.883]
    fig, ax = plt.subplots(figsize=(6.8, 4.9))
    y = np.arange(len(pairs))
    h = 0.36
    ax.barh(y - h/2, ctrl_loc, h, color=PALETTE["blue_main"], edgecolor="black", lw=1.3, label="Ctrl TA-Ligand r")
    ax.barh(y + h/2, within_g, h, color=PALETTE["red_strong"], edgecolor="black", lw=1.3, label="Within-Group Residual r")
    ax.axvline(0, color="black", lw=1.7)
    for i, (cl, wg) in enumerate(zip(ctrl_loc, within_g)):
        mk = "†" if "†" in pairs[i] else "*"
        ax.text(cl + (0.04 if cl > 0 else -0.04), i - h/2, f"{cl:+.2f}{mk}",
                va="center", ha="left" if cl > 0 else "right", fontsize=9.2, fontweight="bold", color=PALETTE["blue_main"])
        if abs(wg) >= 0.80:
            ax.text(wg + (0.04 if wg > 0 else -0.04), i + h/2, f"{wg:+.2f}*",
                    va="center", ha="left" if wg > 0 else "right", fontsize=9.2, fontweight="bold", color=PALETTE["red_strong"])
    ax.set_yticks(y)
    ax.set_yticklabels(pairs, fontsize=10.0, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlabel("Same-Rat Partial Correlation r (n = 10; 0/10 LOO flips)", fontsize=11.2)
    ax.set_xlim(-1.32, 1.32)
    ax.set_title("Same-Rat Partial Correlation (Autocrine-Controlled)", fontsize=12.6, pad=10)
    ax.legend(loc="upper left", fontsize=9.2)
    despine(ax)
    save_panel(fig, "Fig3", "Fig3_f_SameRat_Partial_Correlations")

    # --- Fig 3g: Push-Pull Sign-of-Action Convergence Schematic (Clean Large-Font Banner) ---
    nm_style(12.5, 2.0)
    fig, ax = plt.subplots(figsize=(14.0, 3.1))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 26)
    ax.axis("off")

    headers_g = [(1, 22, "1. Whole-Bone Secretome + ELISA"),
                 (26, 22, "2. TA Muscle Receptor Gate"),
                 (51, 22, "3. TA Intracellular Cascade"),
                 (76, 23, "4. Convergent TA Outcome")]
    for hx, hw, htxt in headers_g:
        ax.text(hx + hw/2, 24.8, htxt, ha="center", va="center", fontsize=11.0, fontweight="bold", color=PALETTE["ink"])

    rows_g = [
        (16.8, "#FDF2F2", PALETTE["red_strong"],
         "PUSH · NOTCH INHIBITOR\nDlk1↑ (+1.20*) | Serum DLK1↑",
         "Notch1–4 Intact (ns)\nBlocked by soluble DLK1",
         "Notch / Myogenic Collapse\nRbpj -0.38*, Hey2 -1.38*, Myod1 -1.15*",
         "PATHWAY GO DOWN↓\nNotch (8.6×) & Myoblast Diff. (17×)"),
        (8.8, "#FDF2F2", PALETTE["red_strong"],
         "PUSH · BMP ANTAGONIST\nGdf10↑ (+1.17*, 5.7× TA)",
         "BMP Branch Selectively Down↓\nBmpr1a -0.40*, Rgmb -0.60*, Bmpr2†",
         "SMAD Cascade Suppressed\nSmad3 -0.88*, Smad4 -0.40*, Smad5†",
         "PATHWAY GO DOWN↓\nTGF-β/BMP Signaling (13.7×, q=5.5e-7)"),
        (0.8, "#EEF4FB", PALETTE["blue_main"],
         "PULL · ANABOLIC LOSS\nIgfbp2 -11.8*, Pappa2 -2.0*, Free IGF-1↓",
         "Insulin/IGF Gate Collapse\nInsr -0.44* (BM Pappa2 r=+0.88)",
         "PI3K–AKT & Autophagy↓\nPik3ca -0.50*, Irs2†, Akt1†, Ulk1↓",
         "PATHWAY GO DOWN↓\nInsulin Resp. (5.4×) & Autophagy (9.0×)"),
    ]
    for ry, fc, ec, t1, t2, t3, t4 in rows_g:
        for (bx, bw, _), txt, bfc, bec, tc in [
            (headers_g[0], t1, fc, ec, ec),
            (headers_g[1], t2, "#F8FAFC", PALETTE["neutral_dark"], PALETTE["ink"]),
            (headers_g[2], t3, "#F8FAFC", PALETTE["neutral_dark"], PALETTE["ink"]),
            (headers_g[3], t4, PALETTE["blue_main"], "black", "white"),
        ]:
            box = FancyBboxPatch((bx, ry), bw, 6.4, boxstyle="round,pad=0.25,rounding_size=0.45",
                                 facecolor=bfc, edgecolor=bec, linewidth=1.6)
            ax.add_patch(box)
            ax.text(bx + bw/2, ry + 3.2, txt, ha="center", va="center", fontsize=8.8, fontweight="bold", color=tc, linespacing=1.35)
        for ax1, ax2 in [(23.3, 25.7), (48.3, 50.7), (73.3, 75.7)]:
            ax.annotate("", xy=(ax2, ry + 3.2), xytext=(ax1, ry + 3.2),
                        arrowprops=dict(arrowstyle="-|>,head_length=0.55,head_width=0.35", lw=1.8, color=ec))

    save_panel(fig, "Fig3", "Fig3_g_PushPull_Mechanism")
    print("Rendered Fig 3 panels (a-g).")


# ==============================================================================
# FIGURE 4 PANELS (a-f) — Five-Muscle Comparison (Large Nature Metabolism Fonts)
# ==============================================================================
def render_fig4_panels():
    df13 = pd.read_csv(M_TAB / "13_Definitive_FiveMuscle_Traits_vs_BoneAxis_Master.csv").set_index("Muscle")
    df14 = pd.read_csv(M_TAB / "14_Trait_vs_Response_Spearman_Matrix_5Muscles.csv").set_index("Trait")
    df18 = pd.read_csv(M_TAB / "18_ZeroBatch_OEOC_Shared_and_TraitDivergent_Genes.csv").set_index("Gene_Symbol")

    m_colors = {"Soleus": PALETTE["red_strong"], "TA": PALETTE["blue_main"], "Gastroc": PALETTE["amber"],
                "EDL": PALETTE["teal"], "Femoral": PALETTE["violet"]}
    m_shapes = {"Soleus": "o", "TA": "D", "Gastroc": "^", "EDL": "v", "Femoral": "s"}

    # --- Fig 4a: Empirical MyHC Composition ---
    nm_style(13.0, 2.3)
    order_a = ["Soleus", "TA", "Gastroc", "EDL", "Femoral"]
    t1  = df13.loc[order_a, "Myh7_TypeI_Pct"].values
    t2a = df13.loc[order_a, "Myh2_TypeIIa_Pct"].values
    t2x = df13.loc[order_a, "Myh1_TypeIIx_Pct"].values
    t2b = df13.loc[order_a, "Myh4_TypeIIb_Pct"].values
    fig, ax = plt.subplots(figsize=(6.5, 5.3))
    x = np.arange(len(order_a))
    ax.bar(x, t1, width=0.62, color=PALETTE["red_strong"], edgecolor="black", lw=1.6, label="Type I (Red)")
    ax.bar(x, t2a, bottom=t1, width=0.62, color=PALETTE["amber"], edgecolor="black", lw=1.6, label="Type IIa")
    ax.bar(x, t2x, bottom=t1+t2a, width=0.62, color=PALETTE["blue_secondary"], edgecolor="black", lw=1.6, label="Type IIx")
    ax.bar(x, t2b, bottom=t1+t2a+t2x, width=0.62, color=PALETTE["blue_light"], edgecolor="black", lw=1.6, label="Type IIb (White)")
    tags = ["Deep\n115 mg", "Shaft\n530 mg", "Superf.\n1450 mg", "Deep\n130 mg", "Shaft\n2200 mg"]
    for i in range(len(order_a)):
        ax.text(i, 102.5, tags[i], ha="center", va="bottom", fontsize=9.0, fontweight="bold",
                color=PALETTE["blue_main"] if "Shaft" in tags[i] else PALETTE["subink"])
        if t1[i] > 20:
            ax.text(i, t1[i]/2, f"{t1[i]:.1f}%\nType I", ha="center", va="center", fontsize=10.2, fontweight="bold", color="white")
        if t2x[i] > 16:
            ax.text(i, t1[i]+t2a[i]+t2x[i]/2, f"{t2x[i]:.0f}% IIx", ha="center", va="center", fontsize=9.6, fontweight="bold", color="white")
        if t2b[i] > 25:
            ax.text(i, t1[i]+t2a[i]+t2x[i]+t2b[i]/2, f"{t2b[i]:.0f}% IIb", ha="center", va="center", fontsize=10.0, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(["Soleus\n(ρ=+0.18*)", "TA\n(ρ=+0.51***)", "Gastroc*\n(ρ=+0.15*)", "EDL†\n(OE/OC+)", "Femoral\n(ρ=-0.01)"],
                       fontsize=9.6, fontweight="bold")
    ax.set_ylabel("Empirical MyHC Isoform Share (%)", fontsize=12.0)
    ax.set_ylim(0, 142)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_title("Empirical Fiber Composition & TA Repro", fontsize=13.2, pad=10)
    ax.legend(ncol=2, loc="upper center", bbox_to_anchor=(0.5, 1.015), fontsize=9.6, columnspacing=1.0)
    despine(ax)
    save_panel(fig, "Fig4", "Fig4_a_MyHC_Fiber_Composition")

    # --- Fig 4b: Red vs White Axis ---
    nm_style(13.0, 2.3)
    w_pct  = df13.loc[order_a, "Myh4_TypeIIb_Pct"].values
    y_oesc = df13.loc[order_a, "Repro_4CanonAxes_Clean_MeanDir"].values
    y_oeoc = df13.loc[order_a, "ZeroBatch_OEOC_4Canon_MeanDir"].values
    insr_v = df13.loc[order_a, "Base_Insr"].values
    fig, ax = plt.subplots(figsize=(6.5, 5.3))
    xx = np.linspace(0, 84, 100)
    ax.plot(xx, np.polyval(np.polyfit(w_pct, y_oesc, 1), xx), "--", color=PALETTE["red_strong"], lw=2.2, label="OVXE/SC (ρ = -0.80)")
    ax.plot(xx, np.polyval(np.polyfit(w_pct, y_oeoc, 1), xx), ":", color=PALETTE["blue_main"], lw=2.4, label="Zero-Batch OE/OC (ρ = -0.70)")
    ax.axhline(0, color=PALETTE["neutral_dark"], lw=1.3)
    offs = {"Soleus": (4, 0.03), "TA": (-4, 0.165), "Gastroc": (-5, 0.11), "EDL": (-13, -0.125), "Femoral": (3.5, 0.055)}
    for i, m in enumerate(order_a):
        ax.plot([w_pct[i], w_pct[i]], [y_oeoc[i], y_oesc[i]], "-", color=m_colors[m], lw=1.4, alpha=0.5)
        ax.scatter(w_pct[i], y_oesc[i], s=145, marker=m_shapes[m], facecolor=m_colors[m], edgecolor="black", lw=1.7, zorder=5)
        ax.scatter(w_pct[i], y_oeoc[i], s=105, marker=m_shapes[m], facecolor="white", edgecolor=m_colors[m], lw=2.0, zorder=4)
        dx, dy = offs[m]
        ex = f"\n(Insr {insr_v[i]:.2f}, 78%)" if m == "Soleus" else f"\n(Insr {insr_v[i]:.2f})"
        ax.text(w_pct[i]+dx, y_oesc[i]+dy, m+ex, fontsize=9.3, fontweight="bold", color=m_colors[m], ha="left" if dx >= 0 else "center")
    ax.text(0.58, 0.96, "Size-Matched (~120 mg):\nRed Soleus (+0.48, 78%)\nvs White EDL (-0.21†/+0.12)",
            transform=ax.transAxes, fontsize=9.1, fontweight="bold", va="top", ha="center",
            bbox=dict(boxstyle="round,pad=0.30", facecolor="#F4F7FB", edgecolor=PALETTE["blue_main"], lw=1.2))
    ax.set_xlabel("Empirical White Fiber Share (% Type IIb)", fontsize=12.0)
    ax.set_ylabel("4-Axis Bone–TA Concordance (log2FC)", fontsize=12.0)
    ax.set_xlim(-6, 106)
    ax.set_ylim(-0.38, 0.68)
    ax.set_title("Red vs White Axis: Vascular/Insr Reception", fontsize=13.2, pad=10)
    ax.legend(loc="lower left", fontsize=9.8)
    despine(ax)
    save_panel(fig, "Fig4", "Fig4_b_Red_vs_White_Axis")

    # --- Fig 4c: Bone Proximity Axis ---
    nm_style(13.0, 2.3)
    order_c = ["TA", "Femoral", "EDL", "Soleus", "Gastroc"]
    peri_g = ["Postn", "Col11a1", "Thbs4", "Tnmd", "Cilp2"]
    pm = [df18.loc[peri_g, m].mean() for m in order_c]
    rmsv = [df13.loc[m, "OEOC_RMS_ZeroBatch"] for m in order_c]
    n2fv = [int(df13.loc[m, "OEOC_N2F_ZeroBatch"]) for m in order_c]
    cc = [PALETTE["blue_main"], PALETTE["blue_secondary"], PALETTE["teal"], PALETTE["red_strong"], PALETTE["amber"]]
    fig, ax = plt.subplots(figsize=(6.6, 5.3))
    x = np.arange(len(order_c))
    ax.bar(x, pm, width=0.58, color=cc, edgecolor="black", lw=1.7)
    ax.axhline(0, color="black", lw=1.8)
    ax.axvline(1.5, color=PALETTE["neutral_dark"], lw=1.5, ls="--")
    for i, (val, rms, n2f) in enumerate(zip(pm, rmsv, n2fv)):
        ax.text(i, val + (0.18 if val >= 0 else -0.20), f"{val:+.2f}", ha="center",
                va="bottom" if val >= 0 else "top", fontsize=10.5, fontweight="bold", color=cc[i])
        ax.text(i, 5.00, f"RMS {rms:.2f}\n({n2f:,})", ha="center", va="top", fontsize=8.6, fontweight="bold",
                color=PALETTE["blue_main"] if i < 2 else PALETTE["subink"],
                bbox=dict(boxstyle="round,pad=0.20", facecolor="#F4F7FB" if i < 2 else "#F9F9F9",
                          edgecolor=PALETTE["blue_main"] if i < 2 else PALETTE["neutral"], lw=1.0))
    ax.text(0.5, 5.82, "Direct Cortical Shaft", ha="center", va="top", fontsize=9.8, fontweight="bold", color=PALETTE["blue_main"])
    ax.text(3.0, 5.82, "Non-Shaft (Deep / Superficial)", ha="center", va="top", fontsize=9.8, fontweight="bold", color=PALETTE["subink"])
    ax.set_xticks(x)
    ax.set_xticklabels(["TA\n(Tibia)", "Femoral\n(Femur)", "EDL\n(Deep Ant.)", "Soleus\n(Deep Post.)", "Gastroc\n(Superf.)"],
                       fontsize=9.6, fontweight="bold")
    ax.set_ylabel("Local Periosteal ECM log2FC (OE/OC)\n(Postn, Col11a1, Thbs4, Tnmd, Cilp2)", fontsize=11.0)
    ax.set_ylim(-3.3, 6.05)
    ax.set_title("Bone Proximity: Shaft Reactivity & Postn Feedback", fontsize=12.8, pad=10)
    despine(ax)
    save_panel(fig, "Fig4", "Fig4_c_Bone_Proximity_Postn_Feedback")

    # --- Fig 4d: Muscle Mass (SA/V) Axis ---
    nm_style(13.0, 2.3)
    order_d = ["Soleus", "EDL", "TA", "Gastroc", "Femoral"]
    logm = df13.loc[order_d, "log10_Mass_mg"].values
    fig, ax = plt.subplots(figsize=(6.5, 5.2))
    ax.axhline(0, color=PALETTE["neutral_dark"], lw=1.3, ls="--")
    ax.plot(logm, df13.loc[order_d, "Mod_ECM_Fibrosis_OEOC"].values, "-o", color=PALETTE["blue_main"], lw=2.8, ms=10, mec="black", mew=1.6, label="ECM Fibrosis (ρ = -0.90)")
    ax.plot(logm, df13.loc[order_d, "Mod_Complement_OEOC"].values, "-s", color=PALETTE["red_strong"], lw=2.8, ms=9.5, mec="black", mew=1.6, label="Complement (ρ = -0.90)")
    ax.plot(logm, df13.loc[order_d, "ZeroBatch_OEOC_4Canon_MeanDir"].values, "-D", color=PALETTE["teal"], lw=2.6, ms=9.5, mec="black", mew=1.6, label="4-Axis Penetration (ρ = -0.80)")
    for lbl, lx, ly in [("Soleus\n(115 mg)", 2.04, 0.96), ("EDL\n(130 mg)", 2.26, 0.96), ("TA\n(530 mg)", 2.72, 0.65),
                        ("Gastroc\n(1450 mg)", 3.10, 0.65), ("Femoral\n(2200 mg)", 3.36, 0.65)]:
        ax.text(lx, ly, lbl, ha="center", va="bottom", fontsize=9.0, fontweight="bold", color=PALETTE["subink"])
    ax.set_xlabel("Muscle Mass: log10(Ref. Adult Rat Mass, mg)", fontsize=11.8)
    ax.set_ylabel("Zero-Batch 2nd-Hit Shift (log2FC)", fontsize=11.8)
    ax.set_xlim(1.92, 3.50)
    ax.set_ylim(-2.2, 1.48)
    ax.set_title("Muscle Mass (SA/V): Decay in Fibrosis & Penetration", fontsize=12.8, pad=10)
    ax.legend(loc="lower left", fontsize=9.8)
    despine(ax)
    save_panel(fig, "Fig4", "Fig4_d_Muscle_Mass_SAV_Decay")

    # --- Fig 4e: Opposite Red vs White Contractile Polarity ---
    nm_style(13.0, 2.3)
    slow_v = df13.loc[order_a, "Mod_SlowContractile_OESC"].values
    fast_v = df13.loc[order_a, "Mod_FastContractile_OESC"].values
    fig, ax = plt.subplots(figsize=(6.5, 5.2))
    ax.axhline(0, color=PALETTE["neutral_dark"], lw=1.3, ls="--")
    ax.axvline(0, color=PALETTE["neutral_dark"], lw=1.3, ls="--")
    ax.scatter(-1.71, 0.52, s=220, marker="*", facecolor=PALETTE["amber"], edgecolor="black", lw=1.6, zorder=6)
    ax.text(-1.58, 0.68, "Macrogen TA (n=3)", fontsize=9.6, fontweight="bold", ha="left")
    eoff = {"Soleus": (0.16, 0.08), "TA": (-0.06, -0.38), "Gastroc": (0.04, -0.38), "EDL": (0.30, 0.16), "Femoral": (-0.30, -0.40)}
    for i, m in enumerate(order_a):
        ax.scatter(slow_v[i], fast_v[i], s=155, marker=m_shapes[m], facecolor=m_colors[m], edgecolor="black", lw=1.7, zorder=5)
        dx, dy = eoff[m]
        ex = "\n(Ppargc1a+1.2, Scd+2.6)" if m == "Soleus" else ""
        ax.text(slow_v[i]+dx, fast_v[i]+dy, m+ex, fontsize=9.5, fontweight="bold", color=m_colors[m],
                ha="left" if m == "Soleus" else "center")
    ax.text(-2.18, 1.18, "Slow↓ / Fast↑\n(Glycolytic Switch)", fontsize=9.2, fontweight="bold", color=PALETTE["blue_main"],
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#EEF4FB", edgecolor=PALETTE["blue_main"], lw=1.1))
    ax.text(2.08, -2.72, "Red Protection: Fast -2.23↓, Arrdc2 -2.75↓", fontsize=9.0, fontweight="bold",
            color=PALETTE["red_strong"], ha="right",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#FDF2F2", edgecolor=PALETTE["red_strong"], lw=1.1))
    ax.set_xlabel("Slow-Oxidative Shift (Myh7/Tnni1, log2FC)", fontsize=11.5)
    ax.set_ylabel("Fast-Glycolytic Shift (Myh4/Tnni2)", fontsize=11.5)
    ax.set_xlim(-2.30, 2.15)
    ax.set_ylim(-2.95, 1.55)
    ax.set_title("Red vs White Polarity: Contractile Output", fontsize=13.2, pad=10)
    despine(ax)
    save_panel(fig, "Fig4", "Fig4_e_Contractile_Polarity_Red_vs_White")

    # --- Fig 4f: Trait-Outcome Spearman Heatmap ---
    nm_style(12.5, 2.2)
    rkeys = [
        ("White/Fast Fiber Index", "White/Fast Fiber"),
        ("Bone Proximity Rank (1-3)", "Bone Proximity"),
        ("Direct Periosteal Shaft (TA/Fem)", "Direct Shaft"),
        ("Muscle Size (log10 mg)", "Muscle Mass"),
        ("Baseline Vascularity", "Vascularity"),
        ("Baseline Insr", "Baseline Insr"),
        ("Baseline Esr1", "Baseline Esr1"),
    ]
    ckeys = [
        ("Macrogen 931-DEG Repro (rho)", "TA Repro"),
        ("4-Axis Bone-TA Dir (OVXE/SC)", "4-Axis\n(OE/SC)"),
        ("Zero-Batch 4-Axis Dir (OE/OC)", "4-Axis\n(OE/OC)"),
        ("2nd-Hit OVXE/OVXC Magnitude (RMS)", "2nd-Hit\nRMS"),
        ("ECM/Fibrosis Shift (OE/OC)", "ECM\n(OE/OC)"),
        ("Complement Shift (OE/OC)", "Complem.\n(OE/OC)"),
        ("Fast-Fiber Shift (OVXE/SC)", "Fast-Fib"),
        ("Slow-Fiber Shift (OVXE/SC)", "Slow-Fib"),
    ]
    mat = np.array([[df14.loc[rk, ck] for ck, _ in ckeys] for rk, _ in rkeys])
    fig, ax = plt.subplots(figsize=(6.8, 5.2))
    im = ax.imshow(mat, cmap=F4P_DIV_CMAP, vmin=-1.0, vmax=1.0, aspect="auto")
    for r in range(mat.shape[0]):
        for c in range(mat.shape[1]):
            v = mat[r, c]
            ax.text(c, r, f"{v:+.2f}", ha="center", va="center", fontsize=9.2, fontweight="bold",
                    color="white" if abs(v) >= 0.58 else "black")
    ax.set_xticks(range(len(ckeys)))
    ax.set_xticklabels([c[1] for c in ckeys], fontsize=9.4, fontweight="bold", rotation=30, ha="right")
    ax.set_yticks(range(len(rkeys)))
    ax.set_yticklabels([r[1] for r in rkeys], fontsize=10.2, fontweight="bold")
    ax.set_title("Trait–Outcome Coupling (Spearman ρ, n = 5)", fontsize=13.0, pad=10)
    style_heatmap_axes(ax, border_lw=2.0)
    cb = fig.colorbar(im, ax=ax, fraction=0.048, pad=0.03)
    cb.set_label("Spearman ρ", fontsize=10.5, fontweight="bold")
    save_panel(fig, "Fig4", "Fig4_f_Trait_Outcome_Spearman_Map")
    print("Rendered Fig 4 panels (a-f).")


# ==============================================================================
# FIGURE 5 PANELS (a-d) — Paired Metabolomics (Large Nature Metabolism Fonts)
# ==============================================================================
def render_fig5_panels():
    met_oesc = pd.read_csv(T_TAB / "04a_FiveMuscle_and_Blood_MetabIndicators_log2FC_OVXE_vs_SC.csv").set_index("Indicator")
    met_oeoc = pd.read_csv(T_TAB / "04c_FiveMuscle_and_Blood_MetabIndicators_log2FC_OVXE_vs_OVXC.csv").set_index("Indicator")
    ord_wb = ["Soleus", "TA", "Gastroc", "EDL", "Femoral", "Blood"]
    ord_pr = ["TA", "Femoral", "EDL", "Soleus", "Gastroc"]

    # --- Fig 5a: Acylcarnitine Beta-Ox Bottleneck ---
    nm_style(13.0, 2.3)
    fig, ax = plt.subplots(figsize=(7.6, 5.2))
    x = np.arange(len(ord_wb))
    bw = 0.25
    v_long = met_oeoc.loc["AC_Long_Sum", ord_wb].values
    v_c2c0 = met_oeoc.loc["Ratio_BetaOx_C2_over_C0", ord_wb].values
    v_inc  = met_oeoc.loc["Ratio_IncompleteBetaOx_LongAC_over_C2", ord_wb].values
    ax.bar(x - bw, v_long, width=bw, color=PALETTE["blue_main"], edgecolor="black", lw=1.4, label="Long-Chain AC (C14–C18)")
    ax.bar(x,      v_c2c0, width=bw, color=PALETTE["teal"], edgecolor="black", lw=1.4, label="Complete β-Ox (C2 / C0)")
    ax.bar(x + bw, v_inc,  width=bw, color=PALETTE["red_strong"], edgecolor="black", lw=1.4, label="Incomplete β-Ox (LongAC / C2)")
    ax.axhline(0, color="black", lw=1.7)
    ax.axvline(4.5, color="#666666", ls="--", lw=1.5)
    for off, vals, col in [(-bw, v_long, PALETTE["blue_main"]), (0, v_c2c0, PALETTE["teal"]), (bw, v_inc, PALETTE["red_strong"])]:
        for i, v in enumerate(vals):
            if i == 4 and off == 0:
                ax.text(i + off, -0.30, f"{v:+.1f}", ha="center", va="top", fontsize=9.0, fontweight="bold", color=col)
            elif i == 5 and off == -bw:
                ax.text(i + off - 0.03, 0.25, f"{v:+.1f}", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color=col)
            else:
                ax.text(i + off, v + (0.20 if v >= 0 else -0.22), f"{v:+.1f}", ha="center",
                        va="bottom" if v >= 0 else "top", fontsize=9.0, fontweight="bold", color=col)
    ax.annotate("Red Soleus:\nClears Long-AC (-1.1)\n& Boosts C2/C0 (+0.4)", xy=(bw, -2.1), xytext=(1.5, -4.8),
                fontsize=9.8, fontweight="bold", color=PALETTE["red_strong"], ha="center",
                arrowprops=dict(arrowstyle="->", color=PALETTE["red_strong"], lw=1.7),
                bbox=dict(boxstyle="round,pad=0.28", facecolor="#FFF0EE", edgecolor=PALETTE["red_strong"], lw=1.2))
    ax.set_xticks(x)
    ax.set_xticklabels(["Soleus\n(Red)", "TA\n(Interm.)", "Gastroc\n(White)", "EDL\n(White)", "Femoral\n(White)", "Blood\nSerum"],
                       fontsize=10.5, fontweight="bold")
    ax.set_ylabel("2nd-Hit Shift: OVXE vs OVXC (log2FC)", fontsize=12.0)
    ax.set_ylim(-6.9, 7.1)
    ax.yaxis.set_major_locator(MultipleLocator(2.0))
    ax.set_title("Acylcarnitine β-Oxidation Bottleneck: Red vs White & Serum", fontsize=13.0, pad=10)
    ax.legend(loc="upper left", fontsize=9.8)
    despine(ax)
    save_panel(fig, "Fig5", "Fig5_a_Acylcarnitine_BetaOx_Bottleneck")

    # --- Fig 5b: 5-Muscle & Serum Metabolome Heatmap ---
    nm_style(12.2, 2.2)
    ind_rows = [
        ("AC_Long_Sum", "Long-Chain AC (C14–18)"),
        ("Ratio_IncompleteBetaOx_LongAC_over_C2", "Incomplete β-Ox (Long/C2)"),
        ("BCAA_Sum", "BCAA (Val+Leu+Ile)"),
        ("Ratio_BCAA_Catab_C3C5_over_BCAA", "BCAA Catab. (C3+C5/BCAA)"),
        ("Ratio_Kyn_over_Trp", "Kynurenine / Trp (IDO)"),
        ("Taurine", "Taurine (Osmolyte)"),
        ("t4_OH_Pro", "t4-OH-Pro (Collagen)"),
        ("Succinate", "Succinate (TCA)"),
        ("DG_Total_Sum", "Diacylglycerols (DG)"),
        ("PC_ae_Plasmalogen_Sum", "PC ae Plasmalogens"),
        ("LysoPC_Sum", "LysoPC (Size ρ=+0.9)"),
        ("Cer_d18_1_18_0", "Cer(d18:1/18:0) (IR Lipid)"),
        ("Ratio_SCD_FA18_1_over_18_0", "Free FA 18:1/18:0 (SCD)"),
    ]
    mat_b = met_oesc.loc[[r[0] for r in ind_rows], ord_wb].values
    mat_c = np.clip(mat_b, -2.5, 2.5)
    fig, ax = plt.subplots(figsize=(7.4, 5.4))
    im = ax.imshow(mat_c, cmap=F4P_DIV_CMAP, vmin=-2.5, vmax=2.5, aspect="auto")
    ax.axvline(4.5, color="black", lw=2.2)
    for r in range(mat_b.shape[0]):
        for c in range(mat_b.shape[1]):
            v = mat_b[r, c]
            txt = f"{v:+.1f}" if abs(v) < 8 else f"{v:+.0f}*"
            ax.text(c, r, txt, ha="center", va="center", fontsize=9.4, fontweight="bold",
                    color="white" if abs(mat_c[r, c]) >= 1.45 else "black")
    ax.set_xticks(range(len(ord_wb)))
    ax.set_xticklabels(["Soleus", "TA", "Gastroc", "EDL", "Femoral", "Blood"], rotation=25, ha="right", fontsize=10.5, fontweight="bold")
    ax.set_yticks(range(len(ind_rows)))
    ax.set_yticklabels([r[1] for r in ind_rows], fontsize=9.8, fontweight="bold")
    ax.set_title("5-Muscle & Serum Metabolome (OVXE vs SC)", fontsize=13.0, pad=10)
    style_heatmap_axes(ax, border_lw=2.0)
    cb = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.03)
    cb.set_label("log2FC (clipped ±2.5)", fontsize=10.5, fontweight="bold")
    save_panel(fig, "Fig5", "Fig5_b_FiveMuscle_Serum_Metabolome_Heatmap")

    # --- Fig 5c: Bone-Shaft Ceramide Lipotoxicity & BCAA Burn ---
    nm_style(13.0, 2.3)
    fig, ax = plt.subplots(figsize=(7.6, 5.2))
    x = np.arange(len(ord_pr))
    bw = 0.23
    gap = 0.26
    v_cer  = met_oeoc.loc["Ceramide_Sum", ord_pr].values
    v_c18  = met_oeoc.loc["Cer_d18_1_18_0", ord_pr].values
    v_bcaa = met_oeoc.loc["BCAA_Sum", ord_pr].values
    ax.bar(x - gap, v_cer,  width=bw, color=PALETTE["red_strong"], edgecolor="black", lw=1.4, label="Total Ceramides (Prox ρ=+0.95)")
    ax.bar(x,       v_c18,  width=bw, color=PALETTE["violet"], edgecolor="black", lw=1.4, label="Cer(d18:1/18:0) (Prox ρ=+0.95)")
    ax.bar(x + gap, v_bcaa, width=bw, color=PALETTE["blue_secondary"], edgecolor="black", lw=1.4, label="Intramuscular BCAA (ρ=-0.95)")
    ax.axhline(0, color="black", lw=1.7)
    ax.axvline(1.5, color=PALETTE["blue_main"], ls="--", lw=1.5, alpha=0.75)
    ax.axvline(3.5, color=PALETTE["amber"], ls="--", lw=1.5, alpha=0.75)
    for i in range(len(ord_pr)):
        v1, v2, v3 = v_cer[i], v_c18[i], v_bcaa[i]
        ax.text(i - 0.15, v1 + (0.06 if v1 >= 0 else -0.07), f"{v1:+.2f}", ha="right",
                va="bottom" if v1 >= 0 else "top", fontsize=8.8, fontweight="bold", color=PALETTE["red_strong"])
        ax.text(i - 0.08, v2 + (0.06 if v2 >= 0 else -0.07), f"{v2:+.2f}", ha="left",
                va="bottom" if v2 >= 0 else "top", fontsize=8.8, fontweight="bold", color=PALETTE["violet"])
        ax.text(i + gap,  v3 + (0.06 if v3 >= 0 else -0.07), f"{v3:+.2f}", ha="center",
                va="bottom" if v3 >= 0 else "top", fontsize=8.8, fontweight="bold", color=PALETTE["blue_main"])
    ax.text(0.5, 1.56, "Direct Bone Shaft\n(Ceramide↑, BCAA↓)", ha="center", va="center", fontsize=10.0, fontweight="bold", color=PALETTE["blue_main"])
    ax.text(2.5, 1.56, "Deep Crural\n(Cer↓, BCAA↑)", ha="center", va="center", fontsize=10.0, fontweight="bold", color=PALETTE["teal"])
    ax.text(4.0, 1.56, "Superficial\n(Cer↓↓)", ha="center", va="center", fontsize=10.0, fontweight="bold", color="#9A6B00")
    ax.set_xticks(x)
    ax.set_xticklabels(["TA\n(Tibial Shaft)", "Femoral\n(Femur Shaft)", "EDL\n(Deep Ant.)", "Soleus\n(Deep Post.)", "Gastroc\n(Superficial)"],
                       fontsize=9.8, fontweight="bold")
    ax.set_ylabel("2nd-Hit Shift: OVXE vs OVXC (log2FC)", fontsize=11.8)
    ax.set_ylim(-1.60, 1.92)
    ax.yaxis.set_major_locator(MultipleLocator(0.5))
    ax.set_title("Bone-Shaft Ceramide Lipotoxicity & BCAA Burn", fontsize=13.0, pad=10)
    ax.legend(loc="lower left", fontsize=9.2)
    despine(ax)
    save_panel(fig, "Fig5", "Fig5_c_BoneShaft_Ceramide_BCAA")

    # --- Fig 5d: Same-Rat Enzyme <-> Metabolite Coupling ---
    nm_style(12.5, 2.2)
    top_pairs = [
        ("Scd → TG MUFA/SFA (Base)", 1.00, PALETTE["blue_main"]),
        ("Fasn → Total TG (Base)", 0.90, PALETTE["blue_main"]),
        ("Ppargc1a → β-Ox C2/C0 (OE/SC)", 0.90, PALETTE["red_strong"]),
        ("Fasn → Diacylglycerols (OE/SC)", 0.70, PALETTE["red_strong"]),
        ("Scd → TG MUFA/SFA (OE/OC)", 0.70, PALETTE["teal"]),
        ("Cpt1b → CPT1 Ratio (OE/OC)", 0.70, PALETTE["teal"]),
        ("Carns1 → Carnosine (OE/OC)", 0.70, PALETTE["teal"]),
        ("Acadm → Med-Chain AC (OE/OC)", 0.60, PALETTE["teal"]),
        ("Col1a1 → t4-OH-Pro (OE/SC)", 0.60, PALETTE["red_strong"]),
        ("Bcat2 → BCAA Pool (OE/SC)", 0.60, PALETTE["red_strong"]),
        ("Trim63 → Free AA Pool (OE/SC)", 0.60, PALETTE["red_strong"]),
    ]
    fig, ax = plt.subplots(figsize=(7.4, 5.2))
    y = np.arange(len(top_pairs))
    ax.barh(y, [p[1] for p in top_pairs], height=0.66, color=[p[2] for p in top_pairs], edgecolor="black", lw=1.4)
    for i, (_, val, col) in enumerate(top_pairs):
        ax.text(val + 0.03, i, f"ρ = +{val:.2f}", va="center", ha="left", fontsize=10.2, fontweight="bold", color=col)
    ax.set_yticks(y)
    ax.set_yticklabels([p[0] for p in top_pairs], fontsize=10.0, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlabel("Same-Rat Across-5-Muscle Spearman ρ", fontsize=11.8)
    ax.set_xlim(0, 1.32)
    ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.spines["bottom"].set_bounds(0.0, 1.0)
    ax.set_title("Same-Rat RNA Enzyme ↔ Metabolite Coupling", fontsize=13.0, pad=10)
    leg_d = [
        Line2D([0], [0], color="none", marker="s", mfc=PALETTE["blue_main"], mec="black", ms=9, label="Baseline"),
        Line2D([0], [0], color="none", marker="s", mfc=PALETTE["red_strong"], mec="black", ms=9, label="OVXE vs SC"),
        Line2D([0], [0], color="none", marker="s", mfc=PALETTE["teal"], mec="black", ms=9, label="Zero-Batch OE/OC"),
    ]
    ax.legend(handles=leg_d, loc="lower right", fontsize=9.8)
    despine(ax)
    save_panel(fig, "Fig5", "Fig5_d_SameRat_Enzyme_Metabolite_Coupling")
    print("Rendered Fig 5 panels (a-d).")


# ==============================================================================
# FIGURE 6 PANELS (a-d) — Adipose-Centered Multi-Organ Impact (Large Fonts)
# ==============================================================================
def render_fig6_panels():
    df09  = pd.read_csv(T_TAB / "09_Clean_Adipose_Depot_Comparison_eWAT_iWAT_BAT.csv").set_index("Gene")
    df12  = pd.read_csv(T_TAB / "12_ThreeCohort_8Compartment_Systemic_MetaGenes.csv").set_index("Gene_Symbol")
    df13a = pd.read_csv(T_TAB / "13a_MultiOrgan_Metabolome_Classes_OVXE_vs_SC.csv").set_index("Unnamed: 0")
    df13b = pd.read_csv(T_TAB / "13b_MultiOrgan_Metabolome_Classes_OVXE_vs_OVXC.csv").set_index("Unnamed: 0")
    df14  = pd.read_csv(T_TAB / "14_SolidOrgan_to_BloodSerum_Metabolome_Bridge.csv")

    # --- Fig 6a: Adipose Depot Divergence ---
    nm_style(12.8, 2.3)
    genes_a = ["Scd", "Fasn", "Acaca", "Dio2", "Ucp1", "Adipoq", "Col1a1", "Col3a1", "Top2a", "Mrc1", "Adgre1"]
    fig, ax = plt.subplots(figsize=(6.8, 5.2))
    x = np.arange(len(genes_a))
    w = 0.27
    ax.bar(x - w, df09.loc[genes_a, "Mac_CleanWAT_OVXE"].values, width=w, color=PALETTE["blue_main"], edgecolor="black", lw=1.3, label="Visceral eWAT (n = 3)")
    ax.bar(x,     df09.loc[genes_a, "R21_iWAT_OVXE"].values,     width=w, color=PALETTE["teal"], edgecolor="black", lw=1.3, label="Subcut. iWAT (ρ=+0.54***)")
    ax.bar(x + w, df09.loc[genes_a, "R21_BAT_OVXE"].values,      width=w, color=PALETTE["red_strong"], edgecolor="black", lw=1.3, label="Brown BAT (ρ=-0.27*)")
    ax.axhline(0, color="black", lw=1.6)
    ax.plot([5.5, 5.5], [-4.5, 6.0], color=PALETTE["neutral_dark"], lw=1.2, ls="--")
    ax.plot([8.5, 8.5], [-4.5, 6.0], color=PALETTE["neutral_dark"], lw=1.2, ls="--")
    ax.text(2.5, 6.05, "Lipogenesis & Thermogenesis\n(BAT Whitening: Scd -8.4, Fasn -4.9)", ha="center", va="top",
            fontsize=8.9, fontweight="bold", color=PALETTE["red_strong"],
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#FDF2F2", edgecolor=PALETTE["red_strong"], lw=1.0))
    ax.text(7.0, 6.05, "Fibrosis &\nProlif.↑", ha="center", va="top", fontsize=9.0, fontweight="bold", color=PALETTE["blue_main"])
    ax.text(9.6, 6.05, "M2 / Mac\nCollapse↓", ha="center", va="top", fontsize=9.0, fontweight="bold", color=PALETTE["subink"])
    ax.set_xticks(x)
    ax.set_xticklabels(genes_a, fontsize=10.0, fontweight="bold", style="italic", rotation=36, ha="right")
    ax.set_ylabel("OVXE vs SC Expression (log2FC)", fontsize=11.8)
    ax.set_ylim(-9.4, 6.6)
    ax.set_title("Adipose Divergence: iWAT Fibrosis vs BAT Whitening", fontsize=12.6, pad=10)
    ax.legend(loc="lower right", fontsize=9.3)
    despine(ax)
    save_panel(fig, "Fig6", "Fig6_a_Adipose_Depot_Divergence")

    # --- Fig 6b: Adipose & Multi-Organ Metabolome ---
    nm_style(12.2, 2.2)
    met_rows = [
        ("Acylcarnitines_Long",          "Long-AC (OE/OC)",      df13b),
        ("Ratio_BetaOx_C2_over_C0",      "β-Ox C2/C0 (OE/OC)",   df13b),
        ("Ratio_IncompBetaOx_LongAC_C2", "Incomp. β-Ox (OE/OC)", df13b),
        ("Free_Carnitine_C0",            "Free Carnitine C0",    df13a),
        ("Cholesterol_Esters",           "Cholesteryl Esters",   df13a),
        ("Diacylglycerols",              "Diacylglycerols",      df13a),
        ("Free_Fatty_Acids",             "Free Fatty Acids",     df13a),
        ("Ratio_Kyn_over_Trp",           "Kynurenine / Trp",     df13a),
        ("Bile_Acids",                   "Bile Acids",           df13a),
        ("Ratio_FA18_1_over_18_0_SCD",   "FA 18:1/18:0 (SCD)",   df13a),
    ]
    org_cols = ["iWAT", "BAT", "Liver", "TA", "Soleus", "Blood"]
    mat = np.array([[src.loc[rk, oc] for oc in org_cols] for rk, _, src in met_rows])
    fig, ax = plt.subplots(figsize=(6.8, 5.2))
    im = ax.imshow(np.clip(mat, -3.0, 3.0), cmap=F4P_DIV_CMAP, vmin=-3.0, vmax=3.0, aspect="auto")
    for r in range(mat.shape[0]):
        for c in range(mat.shape[1]):
            v = mat[r, c]
            txt = f"{v:+.1f}" if abs(v) < 9.5 else f"{v:+.0f}"
            ax.text(c, r, txt, ha="center", va="center", fontsize=9.4, fontweight="bold",
                    color="white" if abs(v) >= 1.55 else "black")
    ax.axhline(2.5, color="black", lw=2.0, ls="--")
    ax.set_xticks(range(len(org_cols)))
    ax.set_xticklabels(["iWAT", "BAT", "Liver", "TA\n(White)", "Soleus\n(Red)", "Blood\nSerum"], fontsize=9.8, fontweight="bold")
    ax.set_yticks(range(len(met_rows)))
    ax.set_yticklabels([r[1] for r in met_rows], fontsize=9.8, fontweight="bold")
    ax.set_title("Adipose & Multi-Organ Metabolome Remodeling", fontsize=12.6, pad=10)
    style_heatmap_axes(ax, border_lw=2.0)
    cb = fig.colorbar(im, ax=ax, fraction=0.048, pad=0.03)
    cb.set_label("log2FC (clipped ±3)", fontsize=10.2, fontweight="bold")
    save_panel(fig, "Fig6", "Fig6_b_Adipose_MultiOrgan_Metabolome")

    # --- Fig 6c: Solid-Organ to Serum Bridge ---
    nm_style(12.8, 2.3)
    df14_s = df14.sort_values("Class21_OEOC_rho_vs_Blood", ascending=True)
    y = np.arange(len(df14_s))
    h = 0.36
    r1 = df14_s["Class21_OEOC_rho_vs_Blood"].values
    r2 = df14_s["Class21_OESC_rho_vs_Blood"].values
    orgs = [f"{r.Organ} (n={int(r.Shared_Analytes)})" for _, r in df14_s.iterrows()]
    fig, ax = plt.subplots(figsize=(6.6, 5.2))
    bcols = [PALETTE["red_strong"] if o.startswith("iWAT") else PALETTE["blue_main"] for o in orgs]
    ax.barh(y + h/2, r1, height=h, color=bcols, edgecolor="black", lw=1.4, label="21-Class Mirror (OE/OC)")
    ax.barh(y - h/2, r2, height=h, color=PALETTE["teal"], edgecolor="black", lw=1.3, alpha=0.88, label="21-Class Mirror (OVXE/SC)")
    ax.axvline(0, color="black", lw=1.7)
    for i, (v1, v2) in enumerate(zip(r1, r2)):
        ax.text(v1 + (0.025 if v1 >= 0 else -0.025), i + h/2, f"{v1:+.2f}", va="center",
                ha="left" if v1 >= 0 else "right", fontsize=9.6, fontweight="bold",
                color=PALETTE["red_strong"] if orgs[i].startswith("iWAT") else "black")
        ax.text(v2 + (0.025 if v2 >= 0 else -0.025), i - h/2, f"{v2:+.2f}", va="center",
                ha="left" if v2 >= 0 else "right", fontsize=9.0, color=PALETTE["subink"])
    ax.set_yticks(y)
    ax.set_yticklabels(orgs, fontsize=10.2, fontweight="bold")
    ax.set_xlabel("Spearman ρ vs Blood Serum Metabolome Shift", fontsize=11.5)
    ax.set_xlim(-0.30, 0.90)
    ax.set_title("Organ-to-Serum Bridge: iWAT #1 Mirror", fontsize=13.0, pad=10)
    ax.legend(loc="lower right", fontsize=9.4)
    despine(ax)
    save_panel(fig, "Fig6", "Fig6_c_Organ_to_Serum_Bridge")

    # --- Fig 6d: Pan-Organ Meta-Genes (7/8 OCTN2↓ & 10/10 ERα↓) ---
    nm_style(12.2, 2.2)
    mgenes = ["Lama3", "Aebp1", "Cthrc1", "Serpine1", "Pnrc1", "Slc22a5", "Lipg", "Rnf212", "Wnt16"]
    mlbls  = ["Lama3 (8/8↑)", "Aebp1 (8/8↑)", "Cthrc1 (7/8↑)", "Serpine1 (7/8↑)",
              "Pnrc1 (8/8↓)", "Slc22a5 (OCTN2, 7/8↓)", "Lipg (7/8↓)", "Rnf212 (8/8↓)", "Wnt16 (Bone↑)"]
    m8c = ["Mac_WholeBone_OVXE", "Osteoclast_OVXE", "Mac_Liver_OVXE", "Mac_CleanWAT_OVXE", "R21_iWAT_OVXE", "R21_BAT_OVXE", "Mac_TA_OVXE", "R21_Soleus_OVXE"]
    m8s = ["Bone", "OC", "Liver", "eWAT", "iWAT", "BAT", "TA", "Soleus"]
    gmat = df12.loc[mgenes, m8c].values
    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    im = ax.imshow(np.clip(gmat, -2.5, 2.5), cmap=F4P_DIV_CMAP, vmin=-2.5, vmax=2.5, aspect="auto")
    for r in range(gmat.shape[0]):
        for c in range(gmat.shape[1]):
            v = gmat[r, c]
            ax.text(c, r, f"{v:+.1f}", ha="center", va="center", fontsize=9.2, fontweight="bold",
                    color="white" if abs(v) >= 1.3 else "black")
    ax.axhline(4.5, color="black", lw=1.6, ls="--")
    ax.axhline(5.5, color="black", lw=1.6, ls="--")
    ax.set_xticks(range(len(m8s)))
    ax.set_xticklabels(m8s, fontsize=9.8, fontweight="bold", rotation=28, ha="right")
    ax.set_yticks(range(len(mlbls)))
    ax.set_yticklabels(mlbls, fontsize=9.8, fontweight="bold")
    ax.get_yticklabels()[5].set_color(PALETTE["red_strong"])
    ax.set_title("Pan-Organ Meta-Genes: 7/8 OCTN2↓ & 10/10 ERα↓", fontsize=12.4, pad=10)
    style_heatmap_axes(ax, border_lw=2.0)
    cb = fig.colorbar(im, ax=ax, fraction=0.048, pad=0.03)
    cb.set_label("OVXE vs SC log2FC", fontsize=10.2, fontweight="bold")
    save_panel(fig, "Fig6", "Fig6_d_PanOrgan_MetaGenes_OCTN2")
    print("Rendered Fig 6 panels (a-d).")


if __name__ == "__main__":
    render_fig2_panels()
    render_fig3_panels()
    render_fig4_panels()
    render_fig5_panels()
    render_fig6_panels()
    print("ALL 26 STANDALONE LARGE-FONT PANELS RENDERED.")
