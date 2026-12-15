"""
Stage audited Main Fig. 7 (Visium Spatial Zonation) and build/stage ALL 10
Extended Data Figures (FigS1-FigS10) in editable vector PDF + 300 DPI PNG
following figures4papers house style.
"""
import sys
import shutil
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import FancyBboxPatch

STYLE_DIR = Path(r"D:\HN00222960\.agents\skills\scientific-figure-making\scripts")
sys.path.insert(0, str(STYLE_DIR))
from figures4papers_style import FigureStyle, PALETTE, apply_publication_style, finalize_figure, add_panel_label

ROOT = Path(r"D:\HN00222960\outputs")
BASE = ROOT / "Nature_Metabolism_Unified_Manuscript_2026-12-10"
FIG_DIR = BASE / "figures"
SUP_DIR = BASE / "supplementary_figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)
SUP_DIR.mkdir(parents=True, exist_ok=True)

apply_publication_style(FigureStyle(font_size=9.0, axes_linewidth=1.9, tick_length=4.8, lang="en", dpi=300))


def stage_pair(src_no_ext: Path, dst_no_ext: Path):
    for ext in (".png", ".pdf"):
        s = src_no_ext.with_suffix(ext)
        d = dst_no_ext.with_suffix(ext)
        if not s.exists():
            raise FileNotFoundError(f"Missing {s}")
        if s.resolve() != d.resolve():
            shutil.copy2(s, d)


def stage_preaudited_figures():
    # First move existing QA'd FigS1 -> FigS7 and FigS3 -> FigS9 before removing old files
    if (SUP_DIR / "FigS1_edgeR_QL_and_CleanCohort_Sensitivity.png").exists():
        stage_pair(SUP_DIR / "FigS1_edgeR_QL_and_CleanCohort_Sensitivity",
                   SUP_DIR / "FigS7_edgeR_QL_and_CleanCohort_Sensitivity")
    if (SUP_DIR / "FigS3_Metabolomics_630_LOD_LLOQ_ULOQ_and_QC_Audit.png").exists():
        stage_pair(SUP_DIR / "FigS3_Metabolomics_630_LOD_LLOQ_ULOQ_and_QC_Audit",
                   SUP_DIR / "FigS9_Metabolomics_630_LOD_LLOQ_ULOQ_and_QC_Audit")

    # Remove old superseded filenames cleanly
    stale_figs = [
        FIG_DIR / "Fig2_WholeBone_Secretome_Alteration",
        FIG_DIR / "Fig3_HSC_Primed_Osteoclast_Resorption_Phenotype",
        FIG_DIR / "Fig5_FiveMuscle_Differential_Response_and_Metabolomics",
        FIG_DIR / "Fig7_Liver_Zonation_Hepatokines_and_Pancreas_Metabolome",
        SUP_DIR / "FigS1_edgeR_QL_and_CleanCohort_Sensitivity",
        SUP_DIR / "FigS2_limma_voom_CAMERA_and_Common_n6_Audits",
        SUP_DIR / "FigS3_Metabolomics_630_LOD_LLOQ_ULOQ_and_QC_Audit",
    ]
    for st in stale_figs:
        for ext in (".png", ".pdf"):
            p = st.with_suffix(ext)
            if p.exists():
                p.unlink()

    # Main Fig 7: Real 10x Visium Spatial Transcriptomics Hepatocyte Lobular Zonation (GSE192741)
    stage_pair(
        ROOT / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04/figures_manuscript/Fig3_Spatial_Reference_Hepatic_Lobular_Zonation",
        FIG_DIR / "Fig7_Visium_Spatial_Hepatocyte_Lobular_Zonation"
    )
    # FigS4: 5-Muscle 16 Functional Modules & Conserved Core/Red-White/Myokine/ECM Heatmap
    stage_pair(
        ROOT / "FiveMuscle_BoneSecretome_Axis_Analysis_2026-12-01/figures/Fig3_Divergent_Programs_ContractileSwitch_TwoStage_and_Myokines",
        SUP_DIR / "FigS4_FiveMuscle_16Modules_and_Conserved_Core_Heatmap"
    )
    # FigS5: Bone-to-Liver NicheNet, Same-Rat n=9 Module Heatmap & 31-Gene KEGG/Reactome ORA
    stage_pair(
        ROOT / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04/figures_manuscript/Fig2_Liver_BoneSecretome_ReAudit",
        SUP_DIR / "FigS5_Bone_to_Liver_NicheNet_SameRat_n9_and_ORA"
    )
    # FigS10: OVXE vs Natural Aging (GSE132040) Distinct-Mechanism Audit
    stage_pair(
        ROOT / "OVXE_Accelerated_Aging_Audit_2026-12-09/figures/Fig_OVXE_Accelerated_Aging_Feasibility_Audit",
        SUP_DIR / "FigS10_OVXE_vs_Natural_Aging_GSE132040_Audit"
    )
    print("Staged Main Fig 7 & Extended Data Figs S4, S5, S7, S9, S10!")


# =============================================================================
# EXTENDED DATA FIG S1: All-244 Whole-Bone DEGs Dual-Compartment & Rat OVX 4wk scRNA
# =============================================================================
def build_figS1():
    f239 = pd.read_csv(ROOT / "WholeBone_scRNAseq_CellOrigin_2026-11-19/tables/AllOVXE239_BroadLineage_UpVsDown_FisherTable_noH4.csv")
    f239 = f239[~f239["Consensus_Broad_Lineage"].str.contains("Unmapped", case=False, na=False)].copy()
    m5   = pd.read_csv(ROOT / "WholeBone_scRNAseq_CellOrigin_2026-11-19/tables/CellType_ModuleScore_Enrichment_All5Cohorts.csv")
    dyn  = pd.read_csv(ROOT / "WholeBone_scRNAseq_CellOrigin_2026-11-19/tables/Rat_GSE343407_OVX_CellProportion_Dynamics_noH4.csv").set_index("stage_code")

    fig = plt.figure(figsize=(16.2, 10.6))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.36, wspace=0.32)

    # Panel a: All 244 Whole-Bone DEGs split into Mesenchymal + Lymphoid
    ax_a = fig.add_subplot(gs[0, 0])
    f239["net"] = f239["Up"] - f239["Down"]
    f_ord = f239.sort_values("net", ascending=True)
    ya = np.arange(len(f_ord))
    ax_a.barh(ya, f_ord["Up"], height=0.65, color=PALETTE["red_strong"], edgecolor="black", lw=1.1, label="OVXE Up DEGs")
    ax_a.barh(ya, -f_ord["Down"], height=0.65, color=PALETTE["blue_main"], edgecolor="black", lw=1.1, label="OVXE Down DEGs")
    ax_a.axvline(0, color="black", lw=1.6)
    for yv, (_, r) in zip(ya, f_ord.iterrows()):
        st = "***" if r["Fisher_twosided_p"] < 0.001 else ("**" if r["Fisher_twosided_p"] < 0.01 else ("*" if r["Fisher_twosided_p"] < 0.05 else ""))
        if r["Up"] > 0:
            ax_a.text(r["Up"] + 0.8, yv, f"+{int(r['Up'])}{st if r['net']>0 else ''}", va="center", ha="left", fontsize=7.2, color=PALETTE["red_strong"], fontweight="bold" if st and r["net"]>0 else "normal")
        if r["Down"] > 0:
            ax_a.text(-r["Down"] - 0.8, yv, f"-{int(r['Down'])}{st if r['net']<0 else ''}", va="center", ha="right", fontsize=7.2, color=PALETTE["blue_main"], fontweight="bold" if st and r["net"]<0 else "normal")
    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([str(x)[:32] for x in f_ord["Consensus_Broad_Lineage"]], fontsize=7.5)
    ax_a.set_xlim(-44, 52)
    ax_a.set_xlabel("Number of Whole-Bone OVXE vs SC DEGs (DESeq2 q < 0.05)")
    ax_a.set_title("All 244 Whole-Bone DEGs: Dual Mesenchymal\n& Lymphoid Shift (*Fisher P < 0.05)", fontsize=9.4)
    ax_a.legend(loc="lower right", frameon=False, fontsize=7.4)
    add_panel_label(ax_a, "a", x=-0.34, y=1.08)

    # Panel b: 2D Cellular Module Landscape (Rat GSE280407 + Mouse snRNA Osteocyte)
    ax_b = fig.add_subplot(gs[0, 1])
    g280 = m5[m5["Cohort"] == "Rat_WholeFemoralHead_GSE280407"]
    up_s = g280[g280["GeneSet"] == "AllOVXE_Up117"].set_index("Cell_Type")["Cohens_d"]
    dn_s = g280[g280["GeneSet"] == "AllOVXE_Down122"].set_index("Cell_Type")["Cohens_d"]
    m325 = m5[m5["Cohort"] == "Mouse_PulverizedBone_snRNA_GSE325591"]
    up_ost = m325[m325["GeneSet"] == "AllOVXE_Up117"].set_index("Cell_Type")["Cohens_d"]
    dn_ost = m325[m325["GeneSet"] == "AllOVXE_Down122"].set_index("Cell_Type")["Cohens_d"]
    common_ct = sorted(set(up_s.index) & set(dn_s.index))
    ax_b.axhline(0, color="gray", ls="--", lw=1.1); ax_b.axvline(0, color="gray", ls="--", lw=1.1)
    ax_b.plot([-2.4, 3.3], [-2.4, 3.3], color="lightgray", ls=":", lw=1.2)
    for ct in common_ct:
        xv, yv = up_s[ct], dn_s[ct]
        col = PALETTE["red_strong"] if (xv > 0.35 and xv > yv) else (PALETTE["blue_main"] if (yv > 0.8 and yv > xv) else PALETTE["neutral"])
        ax_b.scatter(xv, yv, s=85, color=col, edgecolor="black", lw=1.2, zorder=5)
        short_lbl = ct.split("(")[0].strip()[:20]
        if abs(xv) > 0.45 or abs(yv) > 0.75:
            dy = 0.28 if yv >= 0 else -0.30
            if "Mature" in ct: dy = -0.34
            ax_b.text(xv, yv + dy, short_lbl, ha="center", va="center", fontsize=6.9,
                      color=col if col != PALETTE["neutral"] else "black", fontweight="bold" if col != PALETTE["neutral"] else "normal")
    ost_k = [k for k in up_ost.index if "Osteocyte" in k]
    if ost_k:
        ox, oy = up_ost[ost_k[0]], dn_ost[ost_k[0]]
        ax_b.scatter(ox, oy, s=95, marker="D", color=PALETTE["neutral"], edgecolor="black", lw=1.3, zorder=6)
        ax_b.text(ox + 0.14, oy + 0.25, "Osteocyte (snRNA*)", ha="left", va="center", fontsize=6.9, fontweight="bold")
    ax_b.set_xlim(-2.4, 3.2); ax_b.set_ylim(-2.2, 4.1)
    ax_b.set_xlabel("All-OVXE Upregulated Module Enrichment (Cohen's d)")
    ax_b.set_ylabel("All-OVXE Downregulated Module Enrichment (Cohen's d)")
    ax_b.set_title("2D Cellular Module Landscape in Intact Rat Femur\n(GSE280407 Whole-Bone Single-Cell Atlas)", fontsize=9.4)
    add_panel_label(ax_b, "b", x=-0.16, y=1.08)

    # Panel c: Rat Femur 4-Wk OVX Single-Cell Cell-Fraction Dynamics (GSE343407 H0 vs H1)
    ax_c = fig.add_subplot(gs[1, 0])
    tracks = [
        ("Periosteal / Fibro-Osteoprogenitor", "Periosteal Fibro-OB", "s", PALETTE["red_strong"], "-"),
        ("Osteoblast (Bglap+/Ibsp+/Dmp1+)", "Osteoblast Bglap+", "o", PALETTE["amber"], "-"),
        ("Osteoclast (Acp5+/Ctsk+/Atp6v0d2+)", "Osteoclast Acp5+", "^", PALETTE["violet"], "--"),
        ("Pro-B / Pre-B Progenitor (Cycling)", "Cycling Pro-B/Pre-B", "D", "#C88A00", "-"),
        ("Hypertrophic / Pre-HT Chondrocyte (Col10a1+/Ihh+)", "HT Chondrocyte", "v", PALETTE["blue_main"], "-"),
    ]
    ax_c.axhline(1.0, color="gray", ls="--", lw=1.2)
    for col_n, lbl, mk, col, ls in tracks:
        if col_n not in dyn.columns: continue
        h0 = dyn.loc["H0", col_n]
        h1 = dyn.loc["H1", col_n]
        ratio = h1 / h0 if h0 > 0 else 1.0
        ax_c.plot([0, 1], [1.0, ratio], ls=ls, color=col, lw=2.3, marker=mk, markersize=8, markeredgecolor="black", markeredgewidth=1.1, label=f"{lbl} ({ratio:.1f}x)")
        tag = f"{ratio:.1f}x {lbl.split()[0]}" if ratio >= 1 else f"{(ratio-1)*100:.0f}% {lbl.split()[0]}"
        ax_c.text(1.04, ratio, tag, va="center", ha="left", fontsize=7.5, color=col, fontweight="bold")
    ax_c.set_xticks([0, 1]); ax_c.set_xticklabels(["Pre-OVX\n(H0, n=9,251)", "OVX 4wk\n(H1, n=14,273)"], fontsize=8.4)
    ax_c.set_xlim(-0.15, 1.48); ax_c.set_ylim(0, 8.8)
    ax_c.set_ylabel("Relative Cell Fraction vs Pre-OVX (H0 = 1.0x)")
    ax_c.set_title("Rat Femur 4-Wk OVX Single-Cell Dynamics\n(GSE343407 H0 vs H1; H4 Excluded)", fontsize=9.4)
    ax_c.legend(loc="upper left", frameon=False, fontsize=7.3)
    add_panel_label(ax_c, "c", x=-0.16, y=1.08)

    # Panel d: Cycling Pro-B / Pre-B Surge at 4wk OVX (Explains Rag1/Dntt/Ebf1/Pax5 DEGs)
    ax_d = fig.add_subplot(gs[1, 1])
    c_cyc = [dyn.loc["H0", "Pro-B / Pre-B Progenitor (Cycling)"], dyn.loc["H1", "Pro-B / Pre-B Progenitor (Cycling)"]]
    c_rst = [dyn.loc["H0", "Pro-B / Pre-B Progenitor"], dyn.loc["H1", "Pro-B / Pre-B Progenitor"]]
    c_mat = [dyn.loc["H0", "Immature / Mature B Cell"], dyn.loc["H1", "Immature / Mature B Cell"]]
    xd = np.array([0, 1])
    ax_d.bar(xd, c_cyc, width=0.45, color=PALETTE["red_strong"], edgecolor="black", lw=1.2, label="Cycling Pro-B/Pre-B (Ebf1+/Mki67+)")
    ax_d.bar(xd, c_rst, bottom=c_cyc, width=0.45, color=PALETTE["red_1"], edgecolor="black", lw=1.2, label="Resting Pro-B/Pre-B (Rag1+/Pax5+)")
    ax_d.bar(xd, c_mat, bottom=np.array(c_cyc)+np.array(c_rst), width=0.45, color=PALETTE["neutral"], edgecolor="black", lw=1.2, hatch="///", label="Immature / Mature B (Cd79a+/Ighm+)")
    for xi in [0, 1]:
        tot = c_cyc[xi] + c_rst[xi] + c_mat[xi]
        ax_d.text(xi, tot + 1.2, f"{tot:.1f}%\n(Cyc {c_cyc[xi]:.1f}%)", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    ax_d.set_xticks(xd); ax_d.set_xticklabels(["Pre-OVX\n(H0, n=9,251)", "OVX 4wk\n(H1, n=14,273)"], fontsize=8.4)
    ax_d.set_xlim(-0.55, 1.55); ax_d.set_ylim(0, 52)
    ax_d.set_ylabel("% of Total Proximal Femur Cells")
    ax_d.set_title("Cycling Pro-B / Pre-B Surge at 4-Wk OVX\n(Explains Whole-Bone Rag1/Dntt/Ebf1/Pax5 Up DEGs)", fontsize=9.4)
    ax_d.legend(loc="upper right", frameon=False, fontsize=7.2)
    add_panel_label(ax_d, "d", x=-0.16, y=1.08)

    finalize_figure(fig, SUP_DIR / "FigS1_WholeBone_All244_scRNA_and_RatOVX4wk_Validation", formats=("png", "pdf"), dpi=300)
    plt.close(fig)


# =============================================================================
# EXTENDED DATA FIG S2: Osteoclast scRNA Purity Heatmap, 22-Gene & 8-Gene Stepwise
# =============================================================================
def build_figS2():
    m13 = pd.read_csv(ROOT / "Rat_Osteoclast_Public_Pseudobulk_vs_Real_2026-11-20/tables/05_Master_Public_Pseudobulk_vs_Real4OC_All13909Genes.csv")
    k29 = pd.read_csv(ROOT / "Rat_Osteoclast_Public_Pseudobulk_vs_Real_2026-11-20/tables/07_Key29_Mechanistic_Genes_Public_vs_Real.csv").set_index("Gene_Symbol")

    fig = plt.figure(figsize=(16.5, 11.4))
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[1.15, 1.0], hspace=0.40, wspace=0.34)

    # Panel a: Canonical OC Markers vs Zero OB/Chondro/B-Cell Carryover Heatmap
    ax_a = fig.add_subplot(gs[0, 0])
    m13_i = m13.drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")
    mk_genes = ["Ctsk", "Acp5", "Atp6v0d2", "Tcirg1", "Car2", "Mmp9",
                "Csf1r", "Cd68", "Tyrobp", "Tnfrsf11a",
                "Bglap", "Sost", "Ihh", "Cd79a"]
    mk_use = [g for g in mk_genes if g in m13_i.index]
    cpm_cols = ["Pub_T1_CPM_H0", "Pub_T1_CPM_H1", "Pub_T2_CPM_H0", "Pub_T2_CPM_H1",
                "Pub_GSE280407_NC_T2_CPM", "Pub_GSE341138_Sham_T2_CPM",
                "Real_CPM_SC", "Real_CPM_SE", "Real_CPM_OVXC", "Real_CPM_OVXE"]
    col_lbls = ["Pub H0\nT1 OC", "Pub H1\nT1 OC", "Pub H0\nT2 Lin", "Pub H1\nT2 Lin",
                "GSE280407\nT2", "GSE341138\nT2",
                "Real SC\n(#390)", "Real SE\n(#393)", "Real OVXC\n(#405)", "Real OVXE\n(#396)"]
    mat_a = np.log2(m13_i.loc[mk_use, cpm_cols].fillna(0).values + 1.0)
    im_a = ax_a.imshow(mat_a, aspect="auto", cmap="Blues", vmin=0, vmax=12.0)
    for sp in ax_a.spines.values():
        sp.set_visible(True); sp.set_linewidth(1.5); sp.set_color("black")
    ax_a.axhline(5.5, color="black", lw=1.6); ax_a.axhline(9.5, color="black", lw=1.6)
    ax_a.axvline(5.5, color=PALETTE["red_strong"], ls="--", lw=1.6)
    for ri in range(mat_a.shape[0]):
        for ci in range(mat_a.shape[1]):
            v = mat_a[ri, ci]
            ax_a.text(ci, ri, f"{v:.1f}", ha="center", va="center", fontsize=6.4,
                      color="white" if v > 6.2 else "black", fontweight="bold" if ri >= 10 and ci >= 6 else "normal")
    ax_a.set_yticks(np.arange(len(mk_use))); ax_a.set_yticklabels(mk_use, fontstyle="italic", fontsize=7.6)
    ax_a.set_xticks(np.arange(len(col_lbls))); ax_a.set_xticklabels(col_lbls, rotation=38, ha="right", fontsize=6.8)
    cbar_a = fig.colorbar(im_a, ax=ax_a, fraction=0.04, pad=0.02)
    cbar_a.set_label("log2(CPM + 1)", fontsize=7.6)
    ax_a.set_title("Canonical OC Markers vs Zero Osteoblast /\nChondrocyte / B-Cell Carryover", fontsize=9.3)
    add_panel_label(ax_a, "a", x=-0.18, y=1.08)

    # Panel b: 22-Gene Matched Public In-Vivo OVX vs Real 4-Group Culture Heatmap
    ax_b = fig.add_subplot(gs[0, 1])
    hm_genes = ["Ctsk", "Acp5", "Car2", "Slc9b2", "Atp6v0d2", "Myo1d", "Flt1", "Mt3",
                "Tfrc", "Mmp9", "Ccnd1", "Id3", "Top2a", "Fdps",
                "Csf1r", "Cd68", "Tyrobp", "Tcirg1",
                "RT1-Da", "RT1-Db1", "Cd74", "Adgre1"]
    hm_use = [g for g in hm_genes if g in k29.index]
    lfc_cols = ["Pub_T1_lfc_H1vH0", "Pub_T2_lfc_H1vH0", "Pub_T2_lfc_H4vH0",
                "Real_lfc_SE_vs_SC", "Real_lfc_OVXC_vs_SC", "Real_lfc_OVXE_vs_SC", "Real_lfc_OVXE_vs_OVXC"]
    lfc_lbls = ["Pub T1\nOVX4w/H0", "Pub T2\nOVX4w/H0", "Pub T2\nOVX16w/H0",
                "Real\nSE/SC", "Real\nOVXC/SC", "Real\nOVXE/SC", "Real\nOVXE/OVXC"]
    mat_b = k29.loc[hm_use, lfc_cols].values
    im_b = ax_b.imshow(np.clip(mat_b, -4.5, 4.5), aspect="auto", cmap="RdBu_r", vmin=-4.5, vmax=4.5)
    for sp in ax_b.spines.values():
        sp.set_visible(True); sp.set_linewidth(1.5); sp.set_color("black")
    ax_b.axvline(2.5, color="black", ls="--", lw=1.6)
    ax_b.axhline(7.5, color="black", lw=1.2); ax_b.axhline(13.5, color="black", lw=1.2); ax_b.axhline(17.5, color="black", lw=1.2)
    for ri in range(mat_b.shape[0]):
        for ci in range(mat_b.shape[1]):
            v = mat_b[ri, ci]
            ax_b.text(ci, ri, f"{v:+.2f}", ha="center", va="center", fontsize=6.1,
                      color="white" if abs(v) > 2.3 else "black")
    ax_b.set_yticks(np.arange(len(hm_use))); ax_b.set_yticklabels(hm_use, fontstyle="italic", fontsize=7.4)
    ax_b.set_xticks(np.arange(len(lfc_lbls))); ax_b.set_xticklabels(lfc_lbls, rotation=28, ha="right", fontsize=7.0)
    cbar_b = fig.colorbar(im_b, ax=ax_b, fraction=0.04, pad=0.02)
    cbar_b.set_label("log2 Fold Change", fontsize=7.6)
    ax_b.set_title("Matched Gene log2FC: Public In-Vivo OVX\nvs Real 21-Day 4-Group Culture", fontsize=9.3)
    add_panel_label(ax_b, "b", x=-0.18, y=1.08)

    # Panel c: 8-Gene Stepwise Profiles (2x4 subgrid across bottom row)
    sub_c = gridspec.GridSpecFromSubplotSpec(2, 4, subplot_spec=gs[1, :], hspace=0.55, wspace=0.32)
    step_genes = [
        ("Ctsk", "Cathepsin K"), ("Acp5", "TRAP Phosphatase"), ("Car2", "Carbonic Anhydrase II"), ("Atp6v0d2", "V-ATPase d2"),
        ("Tfrc", "Transferrin Receptor"), ("Mmp9", "Gelatinase B"), ("Ccnd1", "Cyclin D1"), ("RT1-Db1", "MHC-II Beta (Niche Split)")
    ]
    bar_cols = [PALETTE["violet"], PALETTE["teal"], PALETTE["blue_main"], PALETTE["red_1"], PALETTE["red_strong"]]
    x_lbls = ["OVX4w\nT1", "OVX4w\nT2", "Real\nSE", "Real\nOVXC", "Real\nOVXE"]
    for idx_g, (g, sub_t) in enumerate(step_genes):
        ax_s = fig.add_subplot(sub_c[idx_g // 4, idx_g % 4])
        if g not in k29.index: continue
        r = k29.loc[g]
        vals = [r["Pub_T1_lfc_H1vH0"], r["Pub_T2_lfc_H1vH0"], r["Real_lfc_SE_vs_SC"], r["Real_lfc_OVXC_vs_SC"], r["Real_lfc_OVXE_vs_SC"]]
        xs = np.arange(5)
        ax_s.bar(xs, vals, width=0.66, color=bar_cols, edgecolor="black", lw=1.0)
        ax_s.axhline(0, color="black", lw=1.0)
        ax_s.axvline(1.5, color="gray", ls=":", lw=1.1)
        ymax = max(max(vals), 0.5) * 1.28
        ymin = min(min(vals), 0.0) * 1.28 - (0.3 if min(vals) < 0 else 0.1)
        ax_s.set_ylim(ymin, ymax)
        for xi, v in enumerate(vals):
            if abs(v) >= 0.25:
                ax_s.text(xi, v + (0.12 if v >= 0 else -0.15), f"{v:+.1f}", ha="center",
                          va="bottom" if v >= 0 else "top", fontsize=6.4, fontweight="bold" if xi in (0, 4) else "normal")
        ax_s.set_xticks(xs); ax_s.set_xticklabels(x_lbls, fontsize=6.6)
        ax_s.set_title(f"{g} ({sub_t})", fontsize=8.0, pad=3)
        if idx_g % 4 == 0:
            ax_s.set_ylabel("log2FC vs Ctrl", fontsize=7.6)
        if idx_g == 0:
            add_panel_label(ax_s, "c", x=-0.30, y=1.22)

    finalize_figure(fig, SUP_DIR / "FigS2_Osteoclast_Public_scRNA_Purity_and_Stepwise_Profiles", formats=("png", "pdf"), dpi=300)
    plt.close(fig)


# =============================================================================
# EXTENDED DATA FIG S3: Audited Bone->TA Push-Pull & Full TA FAP DESeq2 Profile
# =============================================================================
def build_figS3():
    ta_fap = pd.read_csv(ROOT / "TA_FAP_TierA_StateAudit_2026-12-10/tables/02_TA_FAP_Niche_DESeq2_edgeR_2x2.csv")
    ta_rat = pd.read_csv(ROOT / "TA_FAP_TierA_StateAudit_2026-12-10/tables/03_TA_PerFAP_DenominatorFree_StateRatios_2x2.csv")
    ta_cnt = pd.read_csv(ROOT / "TA_FAP_TierA_StateAudit_2026-12-10/tables/04_TA_FAP_IndividualAnimal_Counts.csv") if (ROOT / "TA_FAP_TierA_StateAudit_2026-12-10/tables/04_TA_FAP_IndividualAnimal_Counts.csv").exists() else None

    fig = plt.figure(figsize=(16.5, 11.4))
    gs = gridspec.GridSpec(2, 2, figure=fig, height_ratios=[0.95, 1.15], hspace=0.35, wspace=0.30)

    # Panel a (top spanning): Forensically Audited Push-Pull Sign-of-Action Convergence
    ax_top = fig.add_subplot(gs[0, :])
    ax_top.axis("off")
    ax_top.set_xlim(0, 100); ax_top.set_ylim(0, 100)
    ax_top.text(50, 96, "Forensically Audited Sign-of-Action Convergence: Bone Inhibitory Surge (Push) + Anabolic Loss (Pull) -> TA Suppression",
                ha="center", va="top", fontsize=10.5, fontweight="bold")
    cols_x = [2, 27, 52, 76]
    col_w  = [21, 21, 21, 22]
    headers = ["1. Whole-Bone Secretome (DESeq2)", "2. TA Muscle Receptor Gate", "3. TA Intracellular DEGs & Same-Rat", "4. TA 7,305-Term GO & NicheNet"]
    for cx, cw, h in zip(cols_x, col_w, headers):
        ax_top.text(cx + cw/2, 87, h, ha="center", va="center", fontsize=8.5, fontweight="bold")
        ax_top.plot([cx, cx+cw], [83, 83], color="black", lw=1.4)

    rows_data = [
        (60, PALETTE["red_strong"], "#FFF5F5",
         "PUSH · NOTCH ANTAGONIST\nDlk1 +1.20 (q=0.0053) | Postn +2.61\nBone 6.0x TA | Periosteal origin",
         "Notch1-4 & Itgb1 Intact\nNotch1 (+0.06), Notch2 (+0.09) NS\nReceptor-competent TA muscle",
         "Notch / Myogenic Suppression\nRbpj -0.38*, Hey2 -1.38*, Myod1 -1.15*\nSame-rat Dlk1-Rbpj within-grp r=-0.81†",
         "GO DOWN (7,305-term BH):\nNotch signaling (q=0.0327)\nMyoblast diff. (17.0x) | Postn NN q=0.0013*"),
        (34, PALETTE["red_strong"], "#FFF5F5",
         "PUSH · BMP ANTAGONIST\nGdf10 +1.17 (q=3.1e-4) | Mmp2 +1.30\nBone 5.7x TA | Periosteal origin",
         "BMP Receptors Decreased\nBmpr1a -0.40*, Rgmb -0.60***\nTgfbr1/2 intact; BMP arm blunted",
         "SMAD Cascade & FAP Rewiring\nSmad3 -0.88***, Smad4 -0.40**\nSfrp2 +2.64*, Col6a6 +1.18*, Fap +0.88*",
         "GO DOWN / REWIRED:\nTGF-beta rec. (13.7x, q=5.0e-6)\nSMAD binding (15.1x) | ECM org. (17-29x)"),
        (8, PALETTE["blue_main"], "#F0F5FF",
         "PULL · ANABOLIC LOSS\nIgfbp2 -11.84 (q=4e-9) | Pappa2 -1.98*\nPappa2 Bone 9.5x TA; edgeR Igfbp2*",
         "Insr & Local Pappa2 Reduced\nInsr -0.44*, TA Pappa2 -2.09*\nIgf1r +0.26 (compensatory)",
         "PI3K-AKT & Autophagy Blunted\nPik3ca -0.50***, Irs2 -0.61*, Grb10↑\nSame-rat Pappa2-Insr r=+0.88† (Mmp2-Grb10 -0.88†)",
         "GO DOWN (7,305-term BH):\nResponse to insulin stimulus\nAutophagosome | Striated muscle dev. (6.9x)"),
    ]
    for ry, ec, fc, t1, t2, t3, t4 in rows_data:
        for ci, txt in enumerate([t1, t2, t3, t4]):
            bg_c = fc if ci == 0 else ("#0F4D92" if ci == 3 else ("white" if ci == 1 else "#F7FAFC"))
            fg_c = "white" if ci == 3 else "black"
            box_ec = ec if ci == 0 else ("#0F4D92" if ci == 3 else "black")
            box = FancyBboxPatch((cols_x[ci], ry), col_w[ci], 21, boxstyle="round,pad=0.6", fc=bg_c, ec=box_ec, lw=1.6)
            ax_top.add_patch(box)
            ax_top.text(cols_x[ci] + col_w[ci]/2, ry + 10.5, txt, ha="center", va="center", fontsize=7.2, color=fg_c,
                        fontweight="bold" if ci in (0, 3) else "normal")
        # Arrows
        ax_top.annotate("", xy=(cols_x[1]-0.4, ry+10.5), xytext=(cols_x[0]+col_w[0]+0.4, ry+10.5),
                        arrowprops=dict(arrowstyle="-|>" if ry == 8 else "|-|", color=ec, lw=2.0, ls="--" if ry == 8 else "-"))
        ax_top.annotate("", xy=(cols_x[2]-0.4, ry+10.5), xytext=(cols_x[1]+col_w[1]+0.4, ry+10.5),
                        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue_main"], lw=1.8))
        ax_top.annotate("", xy=(cols_x[3]-0.4, ry+10.5), xytext=(cols_x[2]+col_w[2]+0.4, ry+10.5),
                        arrowprops=dict(arrowstyle="-|>", color=PALETTE["blue_main"], lw=1.8))
    ax_top.text(50, 1.5, "Audited note: Signed NicheNet across 24 ligand sets yields Postn BH q=0.00133 (only global BH hit); Dlk1/Gdf10/Pappa2 links supported by DESeq2, 7,305-term GO, & same-rat n=10 (*DESeq2 q<0.05; †within-group p<0.05).",
                ha="center", va="center", fontsize=7.2, color="#333333")
    add_panel_label(ax_top, "a", x=-0.02, y=1.02)

    # Panel b: TA FAP 2x2 Factorial Decomposition
    ax_b = fig.add_subplot(gs[1, 0])
    fgenes = ["Sfrp2", "Col6a6", "Sfrp4", "Fap", "Col14a1", "Pdgfra", "Acta2", "Pparg", "Ackr3", "Dgat2", "Sdc4", "Myod1"]
    yb = np.arange(len(fgenes))[::-1]
    h = 0.26
    for off, con, col, lbl in [
        (h, "OVXC_vs_SC", PALETTE["red_1"], "OVXC vs SC"),
        (0, "SE_vs_SC", PALETTE["blue_secondary"], "SE vs SC"),
        (-h, "OVXE_vs_SC", PALETTE["red_strong"], "OVXE vs SC"),
    ]:
        sub = ta_fap[(ta_fap["Contrast"] == con) & (ta_fap["Gene"].isin(fgenes))].set_index("Gene").reindex(fgenes)
        ax_b.barh(yb + off, sub["DESeq2_log2FC"].values, height=h, color=col, edgecolor="black", lw=0.9, label=lbl)
        if con == "OVXE_vs_SC":
            for yv, (val, qv) in zip(yb, zip(sub["DESeq2_log2FC"].values, sub["DESeq2_q" if "DESeq2_q" in sub.columns else "DESeq2_padj"].values)):
                if qv < 0.05:
                    ax_b.text(val + (0.08 if val >= 0 else -0.08), yv - h, "*", va="center",
                              ha="left" if val >= 0 else "right", fontsize=9.5, color=PALETTE["red_strong"], fontweight="bold")
    ax_b.axvline(0, color="black", lw=1.3)
    ax_b.axhline(6.5, color="gray", ls=":", lw=1.1); ax_b.axhline(3.5, color="gray", ls=":", lw=1.1)
    ax_b.set_yticks(yb); ax_b.set_yticklabels(fgenes, fontstyle="italic", fontsize=8.0)
    ax_b.set_xlim(-1.6, 3.2)
    ax_b.set_xlabel("DESeq2 log2 Fold Change (Macrogen TA, n = 3/group)")
    ax_b.set_title("TA FAP & Niche 2x2 Factorial Decomposition\n(Additive Sfrp2/Col6a6/Fap vs Flat Pdgfra/Acta2/Pparg)", fontsize=9.2)
    ax_b.legend(loc="lower right", frameon=False, fontsize=7.4)
    add_panel_label(ax_b, "b", x=-0.16, y=1.06)

    # Panel c: Denominator-Free Per-FAP Shift (Normalized to Pdgfra vs PanFAP3)
    ax_c = fig.add_subplot(gs[1, 1])
    rgenes = ["Sfrp2", "Col6a6", "Sfrp4", "Fap", "Col14a1", "Col3a1", "Dpp4", "Acta2", "Pparg", "Postn", "Tgfb1"]
    denoms = ta_rat["Denominator"].unique().tolist()
    d_pan = [d for d in denoms if "Pan" in d or "3" in d][0]
    r_pdg = ta_rat[(ta_rat["Contrast"] == "OVXE_vs_SC") & (ta_rat["Denominator"] == "Pdgfra")].set_index("Gene")
    r_pan = ta_rat[(ta_rat["Contrast"] == "OVXE_vs_SC") & (ta_rat["Denominator"] == d_pan)].set_index("Gene")
    r_use = [g for g in rgenes if g in r_pan.index]
    r_pdg = r_pdg.reindex(r_use)
    r_pan = r_pan.reindex(r_use)
    yc = np.arange(len(r_use))[::-1]
    ax_c.axvline(0, color="black", ls="--", lw=1.3)
    vp = r_pdg["Delta_Log2Ratio"].values
    ax_c.errorbar(vp, yc + 0.14, xerr=[vp - r_pdg["CI95_low"].values, r_pdg["CI95_high"].values - vp],
                  fmt="o", color=PALETTE["blue_main"], markerfacecolor="white", markeredgecolor=PALETTE["blue_main"],
                  markeredgewidth=1.4, ecolor=PALETTE["blue_secondary"], elinewidth=1.3, capsize=2.5, markersize=5.8, label="Normalized to Pdgfra")
    v3 = r_pan["Delta_Log2Ratio"].values
    ax_c.errorbar(v3, yc - 0.14, xerr=[v3 - r_pan["CI95_low"].values, r_pan["CI95_high"].values - v3],
                  fmt="s", color=PALETTE["red_strong"], markeredgecolor="black", markeredgewidth=1.1,
                  ecolor=PALETTE["red_strong"], elinewidth=1.5, capsize=2.5, markersize=6.0, label="Normalized to PanFAP3 (Pdgfra/Cd34/Dcn)")
    for yv, (g, v, pv, qv) in zip(yc, zip(r_use, v3, r_pan["PValue"].values, r_pan["BH_q_WithinContrast_m20"].values)):
        if qv < 0.05:
            ax_c.text(r_pan.loc[g, "CI95_high"] + 0.12, yv - 0.14, f"q={qv:.3f}*", va="center", fontsize=7.3, color=PALETTE["red_strong"], fontweight="bold")
        elif pv < 0.05:
            ax_c.text(r_pan.loc[g, "CI95_high"] + 0.12, yv - 0.14, f"p={pv:.3f}†", va="center", fontsize=7.0, color="#444444")
    ax_c.set_yticks(yc); ax_c.set_yticklabels(r_use, fontstyle="italic", fontsize=8.0)
    ax_c.set_xlim(-2.6, 4.6)
    ax_c.set_xlabel("Denominator-Free Per-FAP Shift: Delta log2(Gene / FAP Denom.) +/- 95% CI")
    ax_c.set_title("Per-FAP Ratio Cancels Myofiber Atrophy Bias\n(Sfrp2/PanFAP3 +2.30, BH q = 0.0292*)", fontsize=9.2)
    ax_c.legend(loc="lower right", frameon=False, fontsize=7.0)
    add_panel_label(ax_c, "c", x=-0.16, y=1.06)

    finalize_figure(fig, SUP_DIR / "FigS3_TA_Audited_PushPull_and_Full_FAP_DESeq2", formats=("png", "pdf"), dpi=300)
    plt.close(fig)


# =============================================================================
# EXTENDED DATA FIG S6: 92-BAM Germline SNP Forensic Identity & Circadian Sync
# =============================================================================
def build_figS6():
    gt48 = pd.read_csv(ROOT / "BM_First_Cumulative_Hypothesis_2026-11-13/tables/BAM_SNP_GT_Concordance_48x48.csv", index_col=0)
    clk  = pd.read_csv(ROOT / "BM_First_Cumulative_Hypothesis_2026-11-13/tables/Animal_Matched_Clock_Correlations.csv")
    r21m = pd.read_csv(ROOT / "R21FNQ0722_40Tissue_Alignment_Quant_SNP_2026-12-01/tables/01_R21FNQ0722_40Sample_Alignment_Quant_SNP_Master.csv")

    fig = plt.figure(figsize=(16.5, 10.6))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.38, wspace=0.32)

    # Panel a: 48-BAM Macrogen Germline SNP Identity Matrix
    ax_a = fig.add_subplot(gs[0, 0])
    vals = gt48.values.astype(float)
    if np.nanmax(vals) <= 1.05:
        vals = vals * 100.0
    im_a = ax_a.imshow(vals, cmap="Blues", vmin=25, vmax=100, aspect="auto")
    for sp in ax_a.spines.values():
        sp.set_visible(True); sp.set_linewidth(1.5); sp.set_color("black")
    for b in [11.5, 23.5, 35.5]:
        ax_a.axhline(b, color="black", ls="--", lw=1.1); ax_a.axvline(b, color="black", ls="--", lw=1.1)
    ax_a.set_xticks([5.5, 17.5, 29.5, 41.5]); ax_a.set_xticklabels(["SC (12)", "SE (12)", "OVXC (12)", "OVXE (12)"], fontsize=8.2)
    ax_a.set_yticks([5.5, 17.5, 29.5, 41.5]); ax_a.set_yticklabels(["SC (12)", "SE (12)", "OVXC (12)", "OVXE (12)"], fontsize=8.2)
    cbar_a = fig.colorbar(im_a, ax=ax_a, fraction=0.045, pad=0.02)
    cbar_a.set_label("Germline Genotype Concordance (%)", fontsize=7.8)
    ax_a.set_title("48-BAM Macrogen Germline SNP Identity Matrix\n(Zero-Ambiguity Gap 82-93%; 61 Same-Rat Pairs >=93.3%)", fontsize=9.3)
    add_panel_label(ax_a, "a", x=-0.16, y=1.08)

    # Panel b: Within-Animal Necropsy Circadian Synchronization
    ax_b = fig.add_subplot(gs[0, 1])
    y_clk = np.arange(len(clk))[::-1]
    lbls_clk = [f"{r['Tissue_1']} <-> {r['Tissue_2']} (n={int(r['N_Matched_Rats'])})" for _, r in clk.iterrows()]
    ax_b.barh(y_clk + 0.16, clk["Overall_Pearson_r"], height=0.32, color=PALETTE["blue_main"], edgecolor="black", lw=1.1, label="Overall Same-Rat Pearson r")
    ax_b.barh(y_clk - 0.16, clk["WithinGroup_Residual_r"], height=0.32, color=PALETTE["teal"], edgecolor="black", lw=1.1, label="Within-Group Residual r")
    ax_b.axvline(0, color="black", lw=1.2)
    for yv, (ro, po, rw) in zip(y_clk, zip(clk["Overall_Pearson_r"], clk["Overall_p"], clk["WithinGroup_Residual_r"])):
        st = "***" if po < 0.001 else ("**" if po < 0.01 else ("*" if po < 0.05 else ""))
        ax_b.text(ro + 0.02, yv + 0.16, f"+{ro:.2f}{st}", va="center", fontsize=7.4, color=PALETTE["blue_main"], fontweight="bold")
        ax_b.text(max(rw, 0) + 0.02, yv - 0.16, f"{rw:+.2f}", va="center", fontsize=7.1, color=PALETTE["teal"])
    ax_b.set_yticks(y_clk); ax_b.set_yticklabels(lbls_clk, fontsize=7.8)
    ax_b.set_xlim(-0.12, 1.18)
    ax_b.set_xlabel("Necropsy Circadian Clock Phase Correlation (r)")
    ax_b.set_title("Within-Animal Circadian Synchronization Proves\nBiological Donor Matching Across Organs", fontsize=9.3, pad=18)
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.50, 1.07), ncol=2, frameon=False, fontsize=7.2)
    add_panel_label(ax_b, "b", x=-0.26, y=1.08)

    # Panel c: R21FNQ0722 Sample-Level SNP Integrity & Chimeric/Swap Audit
    ax_c = fig.add_subplot(gs[1, 0])
    # Focus on flagged vs clean R21 samples
    r_nonp = r21m[r21m["Tissue_Code"] != "Pancreas"].copy()
    r_show = r_nonp.sort_values("Median_SameRat_GT_Concordance", ascending=True).head(12)
    yc = np.arange(len(r_show))
    med_v = r_show["Median_SameRat_GT_Concordance"].values
    if np.nanmax(med_v) <= 1.05:
        med_v = med_v * 100.0
    vcols = [PALETTE["red_strong"] if ("SWAP" in str(v).upper() or "MIX" in str(v).upper() or m < 80) else
             (PALETTE["amber"] if m < 92 else PALETTE["green_3"]) for v, m in zip(r_show["SNP_Identity_Verdict"], med_v)]
    ax_c.barh(yc, med_v, height=0.66, color=vcols, edgecolor="black", lw=1.0)
    ax_c.axvline(90, color=PALETTE["blue_main"], ls="--", lw=1.3, label="90% Same-Rat Threshold")
    for yv, (m, vd) in enumerate(zip(med_v, r_show["SNP_Identity_Verdict"])):
        tag = " [SWAP=#397!]" if "SWAP" in str(vd).upper() else (" [MIX!]" if "MIX" in str(vd).upper() else "")
        ax_c.text(min(m + 1.2, 102), yv, f"{m:.1f}%{tag}", va="center", fontsize=6.9,
                  color=PALETTE["red_strong"] if tag else "black", fontweight="bold" if tag else "normal")
    ax_c.set_yticks(yc); ax_c.set_yticklabels(r_show["Standard_Sample_ID"], fontsize=7.3)
    ax_c.set_xlim(0, 126)
    ax_c.set_xlabel("Median Same-Rat Germline GT Concordance (%)")
    ax_c.set_title("R21FNQ0722 Forensic Audit: Swap (OVXE_399_Liver)\n& Chimeric Mixtures (SE_397 Muscles/Liver)", fontsize=9.3)
    ax_c.legend(loc="lower right", frameon=False, fontsize=7.2)
    add_panel_label(ax_c, "c", x=-0.26, y=1.08)

    # Panel d: 92-BAM Cross-Cohort Linkage Proof
    ax_d = fig.add_subplot(gs[1, 1])
    links = [
        ("R21 SC #390 <-> Osteoclast_SC", 100.0, PALETTE["green_3"], "Identical Donor (#390)"),
        ("R21 SE #397 <-> Macrogen 5F2-27 (OVXC-1!)", 100.0, PALETTE["red_strong"], "Mislabeled Tube Excluded!"),
        ("Osteoclast_OVXE <-> Macrogen Rat_OVXE_01", 97.1, PALETTE["green_3"], "Single Master Cohort"),
        ("2021 OVXE #405 <-> 2024 Rat_OVXE_01", 94.6, PALETTE["blue_main"], "Cross-Year Cohort Link"),
        ("R21 OVXC #401 <-> Best Other Match", 62.2, PALETTE["neutral"], "Distinct Rat (<82%)"),
        ("R21 OVXE #399 <-> Best Other Match", 60.0, PALETTE["neutral"], "Distinct Rat (<82%)"),
    ]
    yd = np.arange(len(links))[::-1]
    ax_d.barh(yd, [x[1] for x in links], height=0.62, color=[x[2] for x in links], edgecolor="black", lw=1.2)
    ax_d.axvline(90, color=PALETTE["red_strong"], ls="--", lw=1.3)
    for yv, (_, val, col, note) in zip(yd, links):
        ax_d.text(val + 1.5, yv, f"{val:.1f}% ({note})", va="center", fontsize=7.1,
                  color=PALETTE["red_strong"] if "Excluded" in note else "black", fontweight="bold" if val >= 90 else "normal")
    ax_d.set_yticks(yd); ax_d.set_yticklabels([x[0] for x in links], fontsize=7.4)
    ax_d.set_xlim(0, 152)
    ax_d.set_xlabel("Cross-Cohort Germline SNP Concordance (%)")
    ax_d.set_title("92-BAM Cross-Cohort Linkage Unifies Master Cohort\n& Identifies Mislabeled vWAT 5F2-27 (= Rat #397 SE)", fontsize=9.3)
    add_panel_label(ax_d, "d", x=-0.34, y=1.08)

    finalize_figure(fig, SUP_DIR / "FigS6_Germline_SNP_92BAM_Identity_and_Circadian_Sync", formats=("png", "pdf"), dpi=300)
    plt.close(fig)


# =============================================================================
# EXTENDED DATA FIG S8: limma-voom CAMERA, Individual vWAT Counts, Liver Lipo & Common n=6
# =============================================================================
def build_figS8():
    vw14 = pd.read_csv(ROOT / "Nature_Metabolism_Manuscript_2026-12-03/Statistical_Revision_2026-12-09/supplementary/vWAT_camera_limma.csv")
    vw8  = pd.read_csv(ROOT / "WAT_MassLoss_Mechanism_Analysis_2026-12-09/tables/01_vWAT_and_Liver_8Modules_limma_CAMERA_2x2.csv")
    ta8  = pd.read_csv(ROOT / "TA_FAP_TierA_StateAudit_2026-12-10/tables/09_TA_DESeq2Only_vs_edgeR_CAMERA_Comparison.csv")
    cn6  = pd.read_csv(ROOT / "Nature_Metabolism_Manuscript_2026-12-03/Statistical_Revision_2026-12-09/supplementary/Organ_score_partial_correlations_common_n6.csv")
    vw_c = pd.read_csv(ROOT / "WAT_MassLoss_Mechanism_Analysis_2026-12-09/tables/03_vWAT_IndividualAnimal_NormCounts.csv")
    liv  = pd.read_csv(ROOT / "WAT_MassLoss_Mechanism_Analysis_2026-12-09/tables/04_Liver_LipidRedistribution_DESeq2_edgeR.csv")

    fig = plt.figure(figsize=(17.0, 12.2))
    gs = gridspec.GridSpec(3, 2, figure=fig, hspace=0.42, wspace=0.34)

    # Panel a: vWAT 14-module CAMERA (0/14 BH)
    ax_a = fig.add_subplot(gs[0, 0])
    v14_oe = vw14[vw14["Contrast"] == "OVXE_vs_SC"].sort_values("PValue", ascending=False)
    ya = np.arange(len(v14_oe))
    signed_p = -np.log10(np.clip(v14_oe["PValue"].values, 1e-6, 1.0)) * np.where(v14_oe["Direction"] == "Up", 1, -1)
    acols = [PALETTE["red_strong"] if (p < 0.05 and d == "Up") else (PALETTE["blue_main"] if (p < 0.05 and d == "Down") else PALETTE["neutral"])
             for p, d in zip(v14_oe["PValue"], v14_oe["Direction"])]
    ax_a.barh(ya, signed_p, height=0.66, color=acols, edgecolor="black", lw=1.0)
    ax_a.axvline(0, color="black", lw=1.2)
    ax_a.axvline(1.301, color="gray", ls="--", lw=1.0); ax_a.axvline(-1.301, color="gray", ls="--", lw=1.0)
    for yv, (sp_v, qv) in zip(ya, zip(signed_p, v14_oe["FDR"])):
        if abs(sp_v) > 1.0:
            ax_a.text(sp_v + (0.08 if sp_v >= 0 else -0.08), yv, f"q={qv:.2f}", va="center",
                      ha="left" if sp_v >= 0 else "right", fontsize=6.8)
    ax_a.set_yticks(ya); ax_a.set_yticklabels([str(m).replace("_", " ")[:26] for m in v14_oe["Module"]], fontsize=7.0)
    ax_a.set_xlim(-2.6, 2.6)
    ax_a.set_xlabel("Signed -log10(CAMERA P) [Dashed: nominal P = 0.05]")
    ax_a.set_title("vWAT (n = 8) 14 Broad Modules limma-voom CAMERA\n(0/14 BH q < 0.05; ER q=0.27, ECM q=0.47)", fontsize=9.1)
    add_panel_label(ax_a, "a", x=-0.28, y=1.08)

    # Panel b: vWAT 8 Mass-Loss Modules CAMERA (GR q = 0.0297*)
    ax_b = fig.add_subplot(gs[0, 1])
    v8_sub = vw8[(vw8["Cohort"] == "vWAT_n8") & (vw8["Contrast"] == "OVXE_vs_OVXC")].sort_values("PValue", ascending=False)
    yb = np.arange(len(v8_sub))
    sp8 = -np.log10(np.clip(v8_sub["PValue"].values, 1e-6, 1.0)) * np.where(v8_sub["Direction"] == "Up", 1, -1)
    bcols = [PALETTE["red_strong"] if q < 0.05 else (PALETTE["red_2"] if p < 0.05 else PALETTE["neutral"])
             for p, q in zip(v8_sub["PValue"], v8_sub["BH_q_WithinContrast_m8"])]
    ax_b.barh(yb, sp8, height=0.64, color=bcols, edgecolor="black", lw=1.1)
    ax_b.axvline(0, color="black", lw=1.2); ax_b.axvline(1.301, color="gray", ls="--", lw=1.0)
    for yv, (sv, qv) in zip(yb, zip(sp8, v8_sub["BH_q_WithinContrast_m8"])):
        ax_b.text(sv + (0.08 if sv >= 0 else -0.08), yv, f"q={qv:.3f}{'*' if qv<0.05 else ''}", va="center",
                  ha="left" if sv >= 0 else "right", fontsize=7.1, fontweight="bold" if qv < 0.05 else "normal",
                  color=PALETTE["red_strong"] if qv < 0.05 else "black")
    ax_b.set_yticks(yb); ax_b.set_yticklabels([str(m).split("_", 1)[-1].replace("_", " ") for m in v8_sub["Module"]], fontsize=7.4)
    ax_b.set_xlim(-1.2, 3.4)
    ax_b.set_xlabel("Signed -log10(CAMERA P) [OVXE vs OVXC]")
    ax_b.set_title("vWAT (n = 8) 8 Mass-Loss Modules CAMERA\n(GR/Catabolic BH q = 0.0297*; vWAT n=9 q = 0.0078*)", fontsize=9.1)
    add_panel_label(ax_b, "b", x=-0.28, y=1.08)

    # Panel c: TA 8 FAP Modules — DESeq2 Animal-Z ANOVA vs edgeR-voom CAMERA (VIF 2.8-8.0x)
    ax_c = fig.add_subplot(gs[1, 0])
    ta_oe = ta8[ta8["Contrast"] == "OVXE_vs_SC"].copy()
    yc = np.arange(len(ta_oe))[::-1]
    ax_c.barh(yc + 0.17, -np.log10(np.clip(ta_oe["DESeq2_AnimalZ_p"].values, 1e-6, 1.0)), height=0.33, color=PALETTE["blue_main"], edgecolor="black", lw=1.0, label="DESeq2 Animal-Z ANOVA")
    ax_c.barh(yc - 0.17, -np.log10(np.clip(ta_oe["edgeR_voom_CAMERA_p"].values, 1e-6, 1.0)), height=0.33, color=PALETTE["teal"], edgecolor="black", lw=1.0, label="edgeR/limma-voom CAMERA")
    ax_c.axvline(1.301, color=PALETTE["red_strong"], ls="--", lw=1.2, label="Nominal P = 0.05")
    for yv, vif in zip(yc, ta_oe["Variance_Inflation_VIF"].values):
        ax_c.text(2.26, yv, f"VIF {vif:.1f}x", ha="right", va="center", fontsize=6.7, color="#444444")
    ax_c.set_yticks(yc); ax_c.set_yticklabels([str(m).split("_", 1)[-1].replace("_", " ")[:24] for m in ta_oe["Module"]], fontsize=7.2)
    ax_c.set_xlim(0, 2.38)
    ax_c.set_xlabel("-log10(P value) [0/40 BH Across All 5 Contrasts]")
    ax_c.set_title("TA 8 FAP Modules: DESeq2 Animal-Z vs CAMERA\n(Concordant Null at Module Level; VIF = 2.8-8.0x)", fontsize=9.1)
    ax_c.legend(loc="upper center", bbox_to_anchor=(0.64, 0.99), frameon=False, fontsize=6.9)
    add_panel_label(ax_c, "c", x=-0.28, y=1.08)

    # Panel d: Quad-Matched Common n = 6 Competing-Organ Partial Correlations
    ax_d = fig.add_subplot(gs[1, 1])
    pre_n6 = cn6[cn6["q_BH_24_prespecified"].notna()].copy()
    top_n6 = pre_n6.reindex(pre_n6["r"].abs().sort_values(ascending=True).index).tail(10)
    yd = np.arange(len(top_n6))
    d_lbls = [f"{r['Source_score']}|{r['Conditioning_score']} -> {str(r['Outcome']).replace('vWAT_','')[:16]}" for _, r in top_n6.iterrows()]
    d_vals = top_n6["r"].values
    ax_d.barh(yd, d_vals, height=0.64, color=[PALETTE["red_2"] if v > 0 else PALETTE["blue_secondary"] for v in d_vals], edgecolor="black", lw=1.0)
    ax_d.axvline(0, color="black", lw=1.2)
    for yv, (v, qv) in zip(yd, zip(d_vals, top_n6["q_BH_24_prespecified"].values)):
        ax_d.text(v + (0.04 if v >= 0 else -0.04), yv, f"{v:+.2f} (q={qv:.2f})", va="center",
                  ha="left" if v >= 0 else "right", fontsize=6.8)
    ax_d.set_yticks(yd); ax_d.set_yticklabels(d_lbls, fontsize=6.8)
    ax_d.set_xlim(-1.28, 1.42)
    ax_d.set_xlabel("Partial Pearson r on Exact Shared Quad-Matched Subset (n = 6, df = 3)")
    ax_d.set_title("Competing-Organ Audit on Common n = 6 Intersection\n(0/24 BH on Pre-Specified Modules; min q = 0.110)", fontsize=9.1)
    add_panel_label(ax_d, "d", x=-0.32, y=1.08)

    # Panel e: Individual-Animal Clean vWAT n = 8 Counts (6 key genes)
    sub_e = gridspec.GridSpecFromSubplotSpec(2, 3, subplot_spec=gs[2, 0], hspace=0.55, wspace=0.38)
    vw8_c = vw_c[vw_c["Cohort"] == "vWAT_n8"].copy()
    vgenes = ["Scd", "Fasn", "Agt", "Fkbp5", "Pik3r1", "Angptl4"]
    g_ord = ["SC", "SE", "OVXC", "OVXE"]
    g_sh  = ["SC", "SE*", "OC", "OE"]
    g_fc  = {"SC": "white", "SE": PALETTE["blue_secondary"], "OVXC": PALETTE["red_1"], "OVXE": PALETTE["red_strong"]}
    g_ec  = {"SC": PALETTE["blue_main"], "SE": "black", "OVXC": PALETTE["red_strong"], "OVXE": "black"}
    g_mk  = {"SC": "o", "SE": "o", "OVXC": "s", "OVXE": "s"}
    for gi, g in enumerate(vgenes):
        axi = fig.add_subplot(sub_e[gi // 3, gi % 3])
        sg = vw8_c[vw8_c["Gene"] == g]
        if len(sg) == 0: continue
        vals_all = sg["NormalizedCount"].values
        sc = 1000.0 if np.nanmax(vals_all) >= 2000 else 1.0
        for xi, grp in enumerate(g_ord):
            gv = sg[sg["Group"] == grp]["NormalizedCount"].values / sc
            if len(gv) == 0: continue
            jit = np.linspace(-0.14, 0.14, len(gv)) if len(gv) > 1 else [0.0]
            axi.scatter(xi + np.array(jit), gv, s=34, marker=g_mk[grp], facecolor=g_fc[grp], edgecolor=g_ec[grp], lw=1.2, zorder=4)
            axi.plot([xi - 0.24, xi + 0.24], [np.median(gv), np.median(gv)], color="black", lw=1.6, zorder=5)
        axi.set_xticks(range(4)); axi.set_xticklabels(g_sh, fontsize=7.0)
        axi.set_title(f"{g} {'(x10³)' if sc>1 else '(cts)'}", fontstyle="italic", fontsize=8.0, pad=2)
        axi.set_ylim(0, max(np.nanmax(vals_all)/sc * 1.25, 0.5))
        if gi == 0:
            add_panel_label(axi, "e", x=-0.45, y=1.28)
    fig.text(0.11, 0.342, "Individual-Animal Clean vWAT (n = 8; SC=3, SE*=1, OC=2, OE=2) Counts", fontsize=8.8, fontweight="bold")

    # Panel f: Replicated Liver (n = 11 Unique Rats) Opposite Lipid Shift
    ax_f = fig.add_subplot(gs[2, 1])
    lgenes = ["Vldlr", "Srebf1", "Fasn", "Agt", "Pdk4", "Angptl4", "Cd36", "Fgf21"]
    liv_oe = liv[(liv["Contrast"] == "OVXE_vs_SC") & (liv["Gene"].isin(lgenes))].drop_duplicates("Gene").set_index("Gene").reindex(lgenes)
    xf = np.arange(len(lgenes))
    lv = liv_oe["DESeq2_log2FC"].values
    ax_f.bar(xf, lv, width=0.62, color=[PALETTE["red_strong"] if v > 0 else PALETTE["blue_main"] for v in lv], edgecolor="black", lw=1.2)
    ax_f.axhline(0, color="black", lw=1.2)
    for xi, (v, qd, qe) in enumerate(zip(lv, liv_oe["DESeq2_q"].values, liv_oe["edgeR_q"].values)):
        st = "**" if (qd < 0.05 and qe < 0.05) else ("*" if qd < 0.05 else "†")
        ax_f.text(xi, v + (0.10 if v >= 0 else -0.14), f"{v:+.2f}{st}", ha="center",
                  va="bottom" if v >= 0 else "top", fontsize=7.2, fontweight="bold")
    ax_f.set_xticks(xf); ax_f.set_xticklabels(lgenes, fontstyle="italic", fontsize=8.0)
    ax_f.set_ylim(-3.1, 2.35)
    ax_f.set_ylabel("Liver OVXE/SC DESeq2 log2FC")
    ax_f.set_title("Replicated Liver (n = 11 Unique Rats): Opposite Lipogenesis\n(**DESeq2 & edgeR q<0.05; *DESeq2 q<0.05; Alb/Apob Intact)", fontsize=9.0)
    add_panel_label(ax_f, "f", x=-0.16, y=1.08)

    finalize_figure(fig, SUP_DIR / "FigS8_limma_voom_CAMERA_vWAT_Counts_and_Common_n6", formats=("png", "pdf"), dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    stage_preaudited_figures()
    build_figS1()
    print("Built Extended Data Fig S1!")
    build_figS2()
    print("Built Extended Data Fig S2!")
    build_figS3()
    print("Built Extended Data Fig S3!")
    build_figS6()
    print("Built Extended Data Fig S6!")
    build_figS8()
    print("Built Extended Data Fig S8!")
    print("ALL 8 MAIN + 10 EXTENDED DATA FIGURES COMPLETE!")
