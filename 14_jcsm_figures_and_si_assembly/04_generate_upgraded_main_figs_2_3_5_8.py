"""
Generate Upgraded Main Figures 2, 3, 5, and 8 (figures4papers house style)
Integrating ALL usable prior single-cell, multi-muscle contractile/two-stage,
hepatic hepatokine-to-bone scRNA feedback, 92% enzyme-metabolite coupling,
9-organ blood bridge, and forensically audited pancreas metabolome/KEGG panels.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
from matplotlib.colors import TwoSlopeNorm

STYLE_DIR = Path(r"D:\HN00222960\.agents\skills\scientific-figure-making\scripts")
sys.path.insert(0, str(STYLE_DIR))
from figures4papers_style import FigureStyle, PALETTE, apply_publication_style, finalize_figure, add_panel_label

ROOT = Path(r"D:\HN00222960\outputs")
OUT_FIG = ROOT / "Nature_Metabolism_Unified_Manuscript_2026-12-10" / "figures"
OUT_FIG.mkdir(parents=True, exist_ok=True)

apply_publication_style(FigureStyle(font_size=9.2, axes_linewidth=2.0, tick_length=5.0, lang="en", dpi=300))


# =============================================================================
# MAIN FIG 2: Whole-Bone Secretome & Multi-Atlas Single-Cell Origin (UPGRADED)
# =============================================================================
def build_fig2():
    mat4 = pd.read_csv(ROOT / "WholeBone_scRNAseq_CellOrigin_2026-11-19/tables/Canonical33_BroadLineage_4WholeBoneCohorts_Matrix.csv")
    m4c  = pd.read_csv(ROOT / "WholeBone_scRNAseq_CellOrigin_2026-11-19/tables/Canonical33_Consensus_CellOrigin_Master_4WholeBoneCohorts.csv")
    sc5  = pd.read_csv(ROOT / "WholeBone_scRNAseq_CellOrigin_2026-11-19/tables/Canonical33_Consensus_CellOrigin_Master.csv")
    cmod = pd.read_csv(ROOT / "WholeBone_scRNAseq_CellOrigin_2026-11-19/tables/CellType_ModuleScore_Enrichment_4WholeBoneCohorts.csv")
    anim = pd.read_csv(ROOT / "Nature_Metabolism_Manuscript_2026-12-03/Statistical_Revision_2026-12-09/supplementary/RNA_selected_animal_counts.csv")
    eff  = pd.read_csv(ROOT / "Nature_Metabolism_Manuscript_2026-12-03/Statistical_Revision_2026-12-09/supplementary/RNA_selected_effects.csv")

    fig = plt.figure(figsize=(16.5, 11.8))
    outer = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.35, 1.0], height_ratios=[1.15, 1.0],
                              hspace=0.32, wspace=0.28)

    # --- Panel a: 33x12 Single-Cell Heatmap + Bulk OVXE/SC DESeq2 Bars ---
    sub_a = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[:, 0], width_ratios=[3.6, 1.25], wspace=0.06)
    ax_hm = fig.add_subplot(sub_a[0, 0])
    ax_bar = fig.add_subplot(sub_a[0, 1], sharey=ax_hm)

    lin_order = [
        "Periosteal / Fibro-Osteoprogenitor", "Osteoblast", "Articular / Superficial Chondrocyte",
        "Growth-Plate / Hypertrophic Chondrocyte", "Osteocyte (Sost+)", "CAR / LepR+ BMSC",
        "Vascular Endothelial & Pericyte", "Schwann / Glial Niche", "Osteoclast & Monocyte/Macrophage",
        "Pro-B / Pre-B & B Cell", "T / NK Lymphocyte", "Megakaryocyte & Erythroid"
    ]
    lin_short = [
        "Periosteal / Fibro-OB", "Osteoblast (Bglap+)", "Superficial Chondro",
        "Growth-Plate / HT", "Osteocyte (Sost+)", "CAR / LepR+ BMSC",
        "Vascular EC / Pericyte", "Schwann / Glial", "Osteoclast & Mac",
        "Pro-B / Pre-B / B", "T / NK Lymphocyte", "Mega / Erythroid"
    ]
    piv = mat4.pivot_table(index="Gene_Symbol", columns="Broad_Lineage", values="Rel_Share", aggfunc="mean").fillna(0.0)
    cols_use = [c for c in lin_order if c in piv.columns]
    col_labels = [lin_short[lin_order.index(c)] for c in cols_use]
    piv = piv[cols_use]
    # normalize row max to 1
    row_max = piv.max(axis=1).replace(0, 1.0)
    piv_norm = piv.div(row_max, axis=0)

    # order genes: Up (20) ordered by primary lineage then bulk LFC; Down (13) ordered by primary lineage
    m4c_idx = m4c.set_index("Gene_Symbol")
    def lin_rank(g):
        pl = m4c_idx.loc[g, "Consensus_Primary_Lineage"] if g in m4c_idx.index else ""
        return cols_use.index(pl) if pl in cols_use else 99
    up_genes = sorted([g for g in m4c_idx.index if m4c_idx.loc[g, "Direction"] == "Up"],
                      key=lambda g: (lin_rank(g), -m4c_idx.loc[g, "Bulk_WholeBone_log2FC"]))
    dn_genes = sorted([g for g in m4c_idx.index if m4c_idx.loc[g, "Direction"] == "Down"],
                      key=lambda g: (lin_rank(g), m4c_idx.loc[g, "Bulk_WholeBone_log2FC"]))
    gene_order = up_genes + dn_genes
    piv_ord = piv_norm.loc[gene_order]

    im = ax_hm.imshow(piv_ord.values, aspect="auto", cmap="Blues", vmin=0, vmax=1.0)
    for sp in ax_hm.spines.values():
        sp.set_visible(True); sp.set_linewidth(1.8); sp.set_color("black")
    ax_hm.set_xticks(np.arange(len(cols_use)))
    ax_hm.set_xticklabels(col_labels, rotation=42, ha="right", fontsize=7.8)
    ax_hm.set_yticks(np.arange(len(gene_order)))
    ax_hm.set_yticklabels(gene_order, fontstyle="italic", fontsize=8.0)
    for tick, g in zip(ax_hm.get_yticklabels(), gene_order):
        tick.set_color(PALETTE["red_strong"] if g in up_genes else PALETTE["blue_main"])
        tick.set_fontweight("bold")
    ax_hm.axhline(len(up_genes) - 0.5, color="black", lw=2.0)

    # Plot white star if Rat & Mouse top-1 agree, else white dot on consensus top-1
    for ri, g in enumerate(gene_order):
        rinfo = m4c_idx.loc[g]
        pl = rinfo["Consensus_Primary_Lineage"]
        if pl in cols_use:
            ci = cols_use.index(pl)
            same_rm = (str(rinfo["Rat_Top1_Lineage"]) == str(rinfo["Mouse_Top1_Lineage"]))
            if same_rm:
                ax_hm.scatter(ci, ri, marker="*", s=55, color="white", edgecolor="none", zorder=5)
            else:
                ax_hm.scatter(ci, ri, marker="o", s=20, color="white", edgecolor="none", zorder=5)

    ax_hm.set_title("Canonical-33 Secretome Single-Cell Origin Atlas (4 Whole-Bone Cohorts)\n(White star: Rat & Mouse top-1 concordant; dot: consensus top-1)", fontsize=9.2, pad=8)
    cbar = fig.colorbar(im, ax=ax_hm, orientation="horizontal", fraction=0.032, pad=0.14, aspect=30)
    cbar.set_label("Relative per-cell expression (row-max = 1.0)", fontsize=8.0)

    # Bulk DESeq2 bars aligned to heatmap rows
    lfcs = np.array([m4c_idx.loc[g, "Bulk_WholeBone_log2FC"] for g in gene_order])
    plot_lfcs = np.clip(lfcs, -4.2, 4.4)
    y_pos = np.arange(len(gene_order))
    bcols = [PALETTE["red_strong"] if v > 0 else PALETTE["blue_main"] for v in lfcs]
    ax_bar.barh(y_pos, plot_lfcs, height=0.72, color=bcols, edgecolor="black", lw=1.1)
    ax_bar.axvline(0, color="black", lw=1.4)
    ax_bar.axhline(len(up_genes) - 0.5, color="black", ls="--", lw=1.4)
    for yi, (raw, plv) in enumerate(zip(lfcs, plot_lfcs)):
        if raw < -4.2:
            ax_bar.text(plv + 0.12, yi, "-11.8//", va="center", ha="left", fontsize=6.8, color="white", fontweight="bold")
        elif raw > 0:
            ax_bar.text(plv + 0.10, yi, f"+{raw:.2f}", va="center", ha="left", fontsize=6.8, color=PALETTE["red_strong"])
        else:
            ax_bar.text(plv - 0.10, yi, f"{raw:.2f}", va="center", ha="right", fontsize=6.8, color=PALETTE["blue_main"])
    ax_bar.set_xlim(-4.6, 5.4)
    ax_bar.set_xlabel("Whole-Bone DESeq2\nlog2FC (OVXE/SC)", fontsize=8.5)
    ax_bar.set_title("Bulk OVXE\nvs SC (244 DEGs)", fontsize=9.0, pad=8)
    plt.setp(ax_bar.get_yticklabels(), visible=False)
    ax_bar.tick_params(axis="y", length=0)
    add_panel_label(ax_hm, "a", x=-0.22, y=1.04)

    # --- Panel b: 5-Atlas Lineage Polarization (17/20 Up vs 0/13 Down) ---
    ax_b = fig.add_subplot(outer[0, 1])
    sub_b = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[0, 1], height_ratios=[1.25, 1.0], hspace=0.45)
    ax_b.remove()
    ax_b1 = fig.add_subplot(sub_b[0, 0])
    ax_b2 = fig.add_subplot(sub_b[1, 0])

    top3 = ["Periosteal / Fibro-Osteoprogenitor", "Osteoblast", "Articular / Superficial Chondrocyte"]
    other_lins = [c for c in sc5["Consensus_Primary_Lineage"].unique() if c not in top3]
    other_lins = sorted(other_lins, key=lambda x: -int((sc5["Consensus_Primary_Lineage"] == x).sum()))
    ordered_5 = top3 + other_lins
    short_5 = {
        "Periosteal / Fibro-Osteoprogenitor": "Periosteal / Fibro-OP",
        "Osteoblast": "Osteoblast (Bglap+)",
        "Articular / Superficial Chondrocyte": "Superficial Chondro",
        "Growth-Plate / Hypertrophic Chondrocyte": "Growth-Plate / HT",
        "Vascular Endothelial & Pericyte": "Vascular EC / Pericyte",
        "Osteoclast & Monocyte/Macrophage": "Osteoclast / Mac",
        "T / NK Lymphocyte": "T / NK Lymphocyte",
        "Osteocyte (Sost+)": "Osteocyte (Sost+)",
        "Megakaryocyte & Erythroid": "Mega / Erythroid",
    }
    ups = [int(((sc5["Consensus_Primary_Lineage"] == l) & (sc5["Direction"] == "Up")).sum()) for l in ordered_5]
    dns = [int(((sc5["Consensus_Primary_Lineage"] == l) & (sc5["Direction"] == "Down")).sum()) for l in ordered_5]
    yb = np.arange(len(ordered_5))[::-1]
    ax_b1.barh(yb + 0.18, ups, height=0.36, color=PALETTE["red_strong"], edgecolor="black", lw=1.2, label="OVXE Up (n=20)")
    ax_b1.barh(yb - 0.18, dns, height=0.36, color=PALETTE["blue_main"], edgecolor="black", lw=1.2, label="OVXE Down (n=13)")
    ax_b1.axhline(len(ordered_5) - 3.5, color=PALETTE["red_strong"], ls=":", lw=1.4)
    for yv, u, d in zip(yb, ups, dns):
        if u > 0: ax_b1.text(u + 0.2, yv + 0.18, str(u), va="center", fontsize=7.5, color=PALETTE["red_strong"], fontweight="bold")
        if d > 0: ax_b1.text(d + 0.2, yv - 0.18, str(d), va="center", fontsize=7.5, color=PALETTE["blue_main"], fontweight="bold")
    ax_b1.text(12.2, len(ordered_5) - 2.0, "17/20 Up vs 0/13 Down\n5-Atlas Fisher P = 9.8e-7", ha="right", va="center",
               fontsize=7.8, fontweight="bold", color=PALETTE["red_strong"],
               bbox=dict(boxstyle="round,pad=0.25", fc="#FFF5F5", ec=PALETTE["red_strong"], lw=1.0))
    ax_b1.set_yticks(yb)
    ax_b1.set_yticklabels([short_5.get(l, l) for l in ordered_5], fontsize=7.6)
    ax_b1.set_xlim(0, 12.8)
    ax_b1.set_xlabel("Canonical-33 Genes (5-Atlas Consensus, 57,994 Cells)", fontsize=8.2)
    ax_b1.set_title("5-Atlas Bone/Marrow Lineage Polarization", fontsize=9.2)
    ax_b1.legend(loc="lower right", frameon=False, fontsize=7.5)
    add_panel_label(ax_b1, "b", x=-0.34, y=1.10)

    # --- Panel c: 4-Cohort Cross-Species Net Secretome Score (Up20 - Down13 Cohen's d) ---
    # Compute net score = Up20 Cohen's d - Down13 Cohen's d per cohort & broad cell type
    up_d = cmod[cmod["GeneSet"] == "Canonical33_Up20"].copy()
    dn_d = cmod[cmod["GeneSet"] == "Canonical33_Down13"].copy()
    def map_ct(s):
        s = str(s)
        if "Periosteal" in s or "Fibro" in s: return "Periosteal / Fibro-OB"
        if "Osteoblast" in s: return "Osteoblast (Bglap+)"
        if "Articular" in s or "Superficial" in s: return "Superficial Chondro"
        if "Growth-Plate" in s or "Hypertrophic" in s: return "Growth-Plate / HT"
        if "Osteocyte" in s: return "Osteocyte (Sost+)"
        if "Vascular" in s or "Endothelial" in s or "Pericyte" in s: return "Vascular EC / Pericyte"
        if "T / NK" in s or "T cell" in s: return "T / NK Lymphocyte"
        return None
    up_d["CT"] = up_d["Cell_Type"].map(map_ct)
    dn_d["CT"] = dn_d["Cell_Type"].map(map_ct)
    m_net = pd.merge(
        up_d.dropna(subset=["CT"]).groupby(["Cohort", "CT"])["Cohens_d"].mean().reset_index(name="d_up"),
        dn_d.dropna(subset=["CT"]).groupby(["Cohort", "CT"])["Cohens_d"].mean().reset_index(name="d_dn"),
        on=["Cohort", "CT"]
    )
    m_net["net_d"] = m_net["d_up"] - m_net["d_dn"]
    ct_ord = ["Periosteal / Fibro-OB", "Osteoblast (Bglap+)", "Superficial Chondro",
              "Vascular EC / Pericyte", "T / NK Lymphocyte", "Osteocyte (Sost+)", "Growth-Plate / HT"]
    ct_means = [m_net[m_net["CT"] == ct]["net_d"].mean() for ct in ct_ord]
    yc = np.arange(len(ct_ord))[::-1]
    ax_b2.barh(yc, ct_means, height=0.62,
               color=[PALETTE["red_2"] if v > 0 else PALETTE["blue_secondary"] for v in ct_means],
               alpha=0.65, edgecolor="black", lw=1.2)
    cohort_styles = {
        "Rat_WholeFemoralHead_GSE280407":       ("o", PALETTE["red_strong"], "Rat Femoral (GSE280407)"),
        "Rat_ShamSubchondral_GSE341138":        ("D", PALETTE["violet"],     "Rat Subchondral (GSE341138)"),
        "Mouse_CrushedBoneStroma_GSE128423":    ("^", PALETTE["blue_main"],  "Mouse Bone (GSE128423)"),
        "Mouse_PulverizedBone_snRNA_GSE325591": ("v", PALETTE["teal"],       "Mouse snRNA (GSE325591)"),
    }
    for coh, (mk, col, lbl) in cohort_styles.items():
        sub_c = m_net[m_net["Cohort"] == coh]
        xs, ys = [], []
        for idx_ct, ct in enumerate(ct_ord):
            row_ct = sub_c[sub_c["CT"] == ct]
            if len(row_ct):
                xs.append(row_ct["net_d"].values[0])
                ys.append(yc[idx_ct])
        if xs:
            ax_b2.scatter(xs, ys, marker=mk, s=42, color=col, edgecolor="black", lw=0.9, label=lbl, zorder=5)
    ax_b2.axvline(0, color="black", ls="--", lw=1.3)
    ax_b2.set_yticks(yc)
    ax_b2.set_yticklabels(ct_ord, fontsize=7.6)
    ax_b2.set_xlabel("Net Secretome Score (Up20 - Down13, Cohen's d)", fontsize=8.2)
    ax_b2.set_title("Cross-Species Single-Cell Replication (Rat + Mouse)", fontsize=9.2)
    ax_b2.legend(loc="lower right", frameon=False, fontsize=6.7, ncol=1)
    add_panel_label(ax_b2, "c", x=-0.34, y=1.12)

    # --- Panel d: Individual-Animal Whole-Bone Counts (n=3/grp) ---
    sub_d = gridspec.GridSpecFromSubplotSpec(2, 3, subplot_spec=outer[1, 1], hspace=0.52, wspace=0.40)
    genes_d = ["Postn", "Wnt16", "Dlk1", "Gdf10", "Pappa2", "Igfbp2"]
    g_order = ["SC", "SE", "OVXC", "OVXE"]
    g_short = ["SC", "SE", "OC", "OE"]
    g_cols  = {"SC": "white", "SE": PALETTE["blue_secondary"], "OVXC": PALETTE["red_1"], "OVXE": PALETTE["red_strong"]}
    g_ecols = {"SC": PALETTE["blue_main"], "SE": "black", "OVXC": PALETTE["red_strong"], "OVXE": "black"}
    g_mk    = {"SC": "o", "SE": "o", "OVXC": "s", "OVXE": "s"}

    wb_anim = anim[anim["Tissue"] == "WholeBone_n12"].copy()
    wb_eff  = eff[(eff["Tissue"] == "WholeBone_n12") & (eff["Contrast"] == "OVXE_vs_SC")].set_index("Gene")

    for gi, gene in enumerate(genes_d):
        ax_i = fig.add_subplot(sub_d[gi // 3, gi % 3])
        sub_g = wb_anim[wb_anim["Gene"] == gene]
        vals_all = sub_g["NormalizedCount"].values
        scale = 1000.0 if np.nanmax(vals_all) >= 2000 else 1.0
        unit_lbl = " (x10³)" if scale > 1 else " (cts)"
        for xi, grp in enumerate(g_order):
            gv = sub_g[sub_g["Group"] == grp]["NormalizedCount"].values / scale
            if len(gv) == 0: continue
            jit = np.linspace(-0.14, 0.14, len(gv)) if len(gv) > 1 else [0.0]
            ax_i.scatter(xi + np.array(jit), gv, s=38, marker=g_mk[grp],
                         facecolor=g_cols[grp], edgecolor=g_ecols[grp], lw=1.3, zorder=4)
            ax_i.plot([xi - 0.24, xi + 0.24], [np.median(gv), np.median(gv)], color="black", lw=1.8, zorder=5)
        ax_i.set_xticks(range(4))
        ax_i.set_xticklabels(g_short, fontsize=7.5)
        ax_i.set_title(f"{gene}{unit_lbl}", fontstyle="italic", fontsize=8.5, pad=3)
        ymax = max(np.nanmax(vals_all) / scale * 1.25, 0.5)
        ax_i.set_ylim(0, ymax)
        if gene in wb_eff.index:
            qv = wb_eff.loc[gene, "DESeq2_q"]
            q_str = f"q={qv:.1e}" if qv < 0.001 else f"q={qv:.3f}"
            ax_i.text(0.97, 0.92, q_str, transform=ax_i.transAxes, ha="right", va="top",
                      fontsize=7.0, color=PALETTE["red_strong"], fontweight="bold")
        if gi == 0:
            add_panel_label(ax_i, "d", x=-0.48, y=1.34)

    fig.text(0.585, 0.455, "Individual-Animal Whole-Bone Counts (Macrogen n = 3/group; DESeq2 OVXE/SC q)",
             ha="left", fontsize=9.0, fontweight="bold")

    finalize_figure(fig, OUT_FIG / "Fig2_WholeBone_Secretome_and_SingleCell_Origin", formats=("png", "pdf"), dpi=300)
    plt.close(fig)


# =============================================================================
# MAIN FIG 3: HSC/Myeloid Osteoclast Single-Cell Reference & Hyper-Resorption
# =============================================================================
def build_fig3():
    pca   = pd.read_csv(ROOT / "Rat_Osteoclast_Public_Pseudobulk_vs_Real_2026-11-20/cache/GSE343407_MPS_OC_PCA_Coords.csv")
    prop  = pd.read_csv(ROOT / "Rat_Osteoclast_Public_Pseudobulk_vs_Real_2026-11-20/tables/02_GSE343407_OVX_Osteoclast_Proportion_Tests.csv").set_index("Subpopulation")
    corr  = pd.read_csv(ROOT / "Rat_Osteoclast_Public_Pseudobulk_vs_Real_2026-11-20/tables/04_Lineage_Specific_Pseudobulk_Correlation_vs_Real4OC.csv")
    csum  = pd.read_csv(ROOT / "Rat_BM_Osteo_OVXE_Reproducibility_2026-11-20/tables/02_Contrast_Candidate_Summary.csv")
    coord = pd.read_csv(ROOT / "Rat_Osteoclast_Public_Pseudobulk_vs_Real_2026-11-20/tables/09_CrossPlatform_Osteoclast_State_Coordinates.csv").set_index("Sample_ID")
    mod7  = pd.read_csv(ROOT / "Rat_Osteoclast_Public_Pseudobulk_vs_Real_2026-11-20/tables/06_Osteoclast_7Modules_Public_vs_Real_Bootstrap.csv")

    fig = plt.figure(figsize=(17.2, 10.8))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.40, wspace=0.42)

    # --- Panel a: GSE343407 Rat Femur Single-Cell MPS + OC PCA ---
    ax_a = fig.add_subplot(gs[0, 0])
    bg = pca[~pca["is_T2_OC_Lineage"] & ~pca["is_T1_Mature_OC"]]
    t2 = pca[pca["is_T2_OC_Lineage"] & ~pca["is_T1_Mature_OC"]]
    t1 = pca[pca["is_T1_Mature_OC"]]
    ax_a.scatter(bg["PC1"], bg["PC2"], s=10, color="#D4D8DE", alpha=0.55, edgecolors="none", label=f"Other MPS Macrophages (n={len(bg):,})")
    ax_a.scatter(t2["PC1"], t2["PC2"], s=24, color=PALETTE["blue_secondary"], edgecolor="black", lw=0.6, alpha=0.88, label=f"Tier 2 Pre-OC (Csf1r+/RANK+, n={len(t2)})")
    ax_a.scatter(t1["PC1"], t1["PC2"], s=60, marker="s", color=PALETTE["red_strong"], edgecolor="black", lw=1.0, zorder=5, label=f"Tier 1 Mature OC (Acp5+/Ctsk+, n={len(t1)})")
    ax_a.set_xlabel("Principal Component 1 (Standardized HVGs)")
    ax_a.set_ylabel("Principal Component 2 (Standardized HVGs)")
    ax_a.set_title("Single-Cell Isolation of Rat Femur\nOsteoclast Lineage (GSE343407)", fontsize=9.5)
    ax_a.legend(loc="upper left", frameon=False, fontsize=7.2)
    ax_a.text(0.97, 0.56, "Unsupervised MPS+OC:\nSilhouette = 0.466\nBglap=0, Pax5=0", transform=ax_a.transAxes,
              ha="right", va="top", fontsize=7.2, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="black", lw=1.0))
    add_panel_label(ax_a, "a", x=-0.16, y=1.08)

    # --- Panel b: In-Vivo 4-Wk OVX Expands OC Lineage (2.17x, p=6.2e-9) ---
    ax_b = fig.add_subplot(gs[0, 1])
    stages = ["Pre-OVX\n(H0, 9.3k)", "OVX 4wk\n(H1, 14.3k)", "OVX 16wk\n(H4, 6.0k)", "Flushed BM\n(GSE137869)"]
    t2_pcts = [prop.loc["T2_OC_Lineage", "H0_Pct"], prop.loc["T2_OC_Lineage", "H1_Pct"],
               prop.loc["T2_OC_Lineage", "H4_Pct"], 1.23]
    t1_pcts = [prop.loc["T1_Mature_OC", "H0_Pct"] * 10, prop.loc["T1_Mature_OC", "H1_Pct"] * 10,
               prop.loc["T1_Mature_OC", "H4_Pct"] * 10, 0.0]
    xb = np.arange(4)
    w = 0.36
    ax_b.bar(xb - w/2, t2_pcts, width=w, color=PALETTE["blue_secondary"], edgecolor="black", lw=1.3, label="Tier 2 OC Lin (%)")
    ax_b.bar(xb + w/2, t1_pcts, width=w, color=PALETTE["red_strong"], edgecolor="black", lw=1.3, hatch="///", label="Tier 1 Mat. OC (% x10)")
    for xi, (v2, v1) in enumerate(zip(t2_pcts, t1_pcts)):
        ax_b.text(xi - w/2, v2 + 0.04, f"{v2:.2f}%", ha="center", va="bottom", fontsize=7.2, color=PALETTE["blue_main"], fontweight="bold")
        ax_b.text(xi + w/2, v1 + 0.04, f"{v1/10:.2f}%", ha="center", va="bottom", fontsize=7.2, color=PALETTE["red_strong"], fontweight="bold")
    ax_b.plot([0 - w/2, 0 - w/2, 1 - w/2, 1 - w/2], [1.72, 1.84, 1.84, 1.72], color=PALETTE["red_strong"], lw=1.5)
    ax_b.text(0.5 - w/2, 1.88, "2.17x OVX surge (P = 6.2e-9)\nMature OC: 2.27x", ha="center", va="bottom",
              fontsize=7.4, color=PALETTE["red_strong"], fontweight="bold")
    ax_b.axvline(2.5, color="gray", ls="--", lw=1.2)
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels(stages, fontsize=7.6)
    ax_b.set_ylim(0, 2.32)
    ax_b.set_ylabel("Cell Fraction (% of QC Cells)")
    ax_b.set_title("Active 4-Wk OVX Expands Osteoclast\nLineage In Vivo (>2.1x)", fontsize=9.5)
    ax_b.legend(loc="upper right", frameon=False, fontsize=7.0)
    add_panel_label(ax_b, "b", x=-0.16, y=1.08)

    # --- Panel c: Real 4 Cultured OCs Exclusively Match Public OC Pseudobulks ---
    ax_c = fig.add_subplot(gs[0, 2])
    c_ord = corr.sort_values("Mean_Spearman_Real4OC", ascending=False).head(12)
    label_map = {
        "GSE280407_NC_T2_OC_Lineage": "GSE280407: OC Lineage (T2)",
        "GSE343407_T2_OC_Lineage": "GSE343407 All: OC Lineage (T2)",
        "GSE343407_Pre_OC_Only": "GSE343407: Pre-OC Only",
        "GSE343407_H0_T2_OC_Lineage": "GSE343407 Pre-OVX: OC Lin",
        "GSE343407_H1_T2_OC_Lineage": "GSE343407 OVX 4wk: OC Lin",
        "GSE343407_T1_Mature_OC": "GSE343407: Mature OC (T1)",
        "NonOC_Neutrophil": "Neutrophil / Granulocyte",
        "NonOC_Monocyte": "Inflammatory Monocyte",
        "NonOC_Erythroid": "Erythroid (Hba+)",
        "NonOC_Vascular_EC": "Vascular EC & Pericyte",
        "NonOC_B_Cell": "Pro-B / Mature B Cell",
        "NonOC_Osteoblast": "Osteoblast & Periosteal",
        "NonOC_Chondrocyte": "Articular & GP Chondrocyte",
        "NonOC_T_NK": "T / NK Lymphocyte",
    }
    yc = np.arange(len(c_ord))[::-1]
    is_oc = [any(k in str(x) for k in ["OC_", "Pre_OC", "Mature_OC"]) for x in c_ord["Public_Pseudobulk_Lineage"]]
    bar_c = [PALETTE["blue_main"] if flag else PALETTE["neutral"] for flag in is_oc]
    ax_c.barh(yc, c_ord["Mean_Spearman_Real4OC"], height=0.65, color=bar_c, edgecolor="black", lw=1.1)
    for col_s, mk, fc, ec, lbl in [
        ("Spearman_SC", "o", "white", PALETTE["blue_main"], "SC"),
        ("Spearman_SE", "o", PALETTE["blue_secondary"], "black", "SE"),
        ("Spearman_OVXC", "s", PALETTE["red_1"], PALETTE["red_strong"], "OVXC"),
        ("Spearman_OVXE", "s", PALETTE["red_strong"], "black", "OVXE"),
    ]:
        ax_c.scatter(c_ord[col_s], yc, s=22, marker=mk, facecolor=fc, edgecolor=ec, lw=0.9, label=lbl, zorder=5)
    ax_c.axvline(0, color="black", ls="--", lw=1.2)
    n_oc_rows = sum(is_oc)
    ax_c.axhline(len(c_ord) - n_oc_rows - 0.5, color=PALETTE["red_strong"], ls=":", lw=1.4)
    for yv, val in zip(yc, c_ord["Mean_Spearman_Real4OC"]):
        ax_c.text(max(val, 0) + 0.08 if val > 0.25 else val + 0.03, yv, f"{val:+.2f}", va="center", fontsize=6.8)
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([label_map.get(x, x.replace("_", " ")) for x in c_ord["Public_Pseudobulk_Lineage"]], fontsize=7.0)
    ax_c.set_xlim(-0.12, 0.62)
    ax_c.set_xlabel("Spearman rho (553 Bone Lineage Genes)")
    ax_c.set_title("Real 4 Cultured OCs Exclusively\nMatch Public OC Pseudobulks", fontsize=9.5)
    ax_c.legend(loc="lower right", frameon=False, fontsize=6.8, ncol=2)
    add_panel_label(ax_c, "c", x=-0.38, y=1.08)

    # --- Panel d: 21-Day Ex Vivo HSC/Myeloid OVXE Cell-Autonomous Surge ---
    ax_d = fig.add_subplot(gs[1, 0])
    c_col = [c for c in csum.columns if "contrast" in c.lower()][0]
    u_col = [c for c in csum.columns if "up" in c.lower()][0]
    d_col = [c for c in csum.columns if "down" in c.lower()][0]
    want_c = ["OVXC_vs_SC", "SE_vs_SC", "OVXE_vs_SC", "OVXE_vs_OVXC", "OVXE_vs_SE"]
    cs_sub = csum[csum[c_col].isin(want_c)].set_index(c_col).loc[want_c]
    xd = np.arange(len(want_c))
    ax_d.bar(xd - 0.19, cs_sub[u_col], width=0.38, color=PALETTE["red_strong"], edgecolor="black", lw=1.2, label="Up (>=2-fold)")
    ax_d.bar(xd + 0.19, cs_sub[d_col], width=0.38, color=PALETTE["blue_main"], edgecolor="black", lw=1.2, label="Down (<=0.5-fold)")
    for xi, (u, d) in enumerate(zip(cs_sub[u_col], cs_sub[d_col])):
        ax_d.text(xi, max(u, d) + 14, f"Total\n{int(u+d)}", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax_d.set_xticks(xd)
    ax_d.set_xticklabels([x.replace("_vs_", "\nvs ") for x in want_c], fontsize=7.6)
    ax_d.set_ylim(0, 420)
    ax_d.set_ylabel("Genes with >=2-Fold Shift (Counts >= 10)")
    ax_d.set_title("21-Day Ex Vivo HSC/Myeloid Imprinting\n(n = 1 animal/group descriptive)", fontsize=9.5)
    ax_d.legend(loc="upper left", frameon=False, fontsize=7.4)
    add_panel_label(ax_d, "d", x=-0.16, y=1.08)

    # --- Panel e: 2D Resorption vs Extrinsic MHC-II Divergence Vector ---
    ax_e = fig.add_subplot(gs[1, 1])
    ax_e.axhline(0, color="gray", ls="--", lw=1.1)
    ax_e.axvline(0, color="gray", ls="--", lw=1.1)
    # Plot trajectories from origin (0,0)
    pts = [
        ("Pub_GSE343407_H1_T1", "^", PALETTE["violet"], 95, "Pub OVX 4wk (T1)\n(+0.46, +1.61)"),
        ("Pub_GSE343407_H1_T2", "D", PALETTE["teal"], 65, "Pub OVX 4wk (T2)"),
        ("Real_OVXC_405", "s", PALETTE["red_1"], 65, "Real OVXC (+0.11)"),
        ("Real_SE_393", "o", PALETTE["blue_secondary"], 65, "Real SE"),
        ("Real_OVXE_396", "s", PALETTE["red_strong"], 105, "Real OVXE\n(+1.04, -2.44)"),
    ]
    for sid, mk, col, sz, lbl in pts:
        if sid not in coord.index: continue
        x_v = coord.loc[sid, "Delta_Resorption_Acid_vs_Ctrl"]
        y_v = coord.loc[sid, "Delta_MHCII_Niche_vs_Ctrl"]
        if sid in ("Pub_GSE343407_H1_T1", "Real_OVXE_396"):
            ax_e.annotate("", xy=(x_v, y_v), xytext=(0, 0),
                          arrowprops=dict(arrowstyle="-|>", color=col, lw=2.2, shrinkA=4, shrinkB=7))
        ax_e.scatter(x_v, y_v, s=sz, marker=mk, color=col, edgecolor="black", lw=1.3, zorder=6)
        dx, dy, ha = (0.04, 0.30, "center") if sid == "Pub_GSE343407_H1_T1" else \
                     (-0.08, -0.35, "right") if sid == "Real_OVXE_396" else \
                     (-0.08, 0.25, "right") if sid == "Pub_GSE343407_H1_T2" else \
                     (0.10, 0.14, "left") if sid == "Real_OVXC_405" else (-0.08, 0.26, "right")
        ax_e.text(x_v + dx, y_v + dy, lbl, fontsize=7.2, color=col if sid != "Real_OVXC_405" else PALETTE["red_strong"],
                  fontweight="bold" if sid in ("Pub_GSE343407_H1_T1", "Real_OVXE_396") else "normal", ha=ha, va="center")
    ax_e.scatter(0, 0, s=65, marker="o", facecolor="white", edgecolor=PALETTE["blue_main"], lw=1.8, zorder=7)
    ax_e.text(-0.05, -0.30, "Sham / Pre-OVX\n(H0 & Real SC)", ha="right", fontsize=7.0, color=PALETTE["blue_main"])
    ax_e.set_xlim(-0.48, 1.32)
    ax_e.set_ylim(-3.1, 2.35)
    ax_e.set_xlabel("Delta Intrinsic Resorption & Acidification (log2FC)")
    ax_e.set_ylabel("Delta Extrinsic MHC-II Niche (log2FC)")
    ax_e.set_title("Conserved Resorptive Trajectory vs\nEx Vivo MHC-II Collapse", fontsize=9.5)
    add_panel_label(ax_e, "e", x=-0.16, y=1.08)

    # --- Panel f: M1-M7 Module Concordance & MHC-II Niche Split ---
    ax_f = fig.add_subplot(gs[1, 2])
    m_short = {
        "M1_Resorption_Proteases": "M1: Resorption Proteases (11)",
        "M2_Acidification_ProtonPump": "M2: Acidification / V-ATPase (14)",
        "M3_Fusion_Podia_Cytoskeleton": "M3: Fusion & Sealing Ring (8)",
        "M4_Iron_OXPHOS_Mevalonate": "M4: Iron / OXPHOS / Meval. (12)",
        "M5_CellCycle_Proliferation": "M5: Precursor Cell Cycle (8)",
        "M6_RANK_CSF1R_ITAM_TFs": "M6: RANK / CSF1R / TFs (11)",
        "M7_MHCII_Osteoimmune_Niche": "M7: MHC-II Osteoimmune (11)",
    }
    yf = np.arange(len(mod7))[::-1]
    h = 0.26
    ax_f.barh(yf + h, mod7["Pub_T1_MatureOC_H1vH0_lfc"], height=h, color=PALETTE["violet"], edgecolor="black", lw=1.0, label="Pub OVX 4wk (T1)")
    ax_f.barh(yf,     mod7["Real_OVXC_vs_SC_lfc"] if "Real_OVXC_vs_SC_lfc" in mod7.columns else mod7.iloc[:, -3],
              height=h, color=PALETTE["red_1"], edgecolor="black", lw=1.0, hatch="///", label="Real OVXC/SC")
    # check exact column names dynamically
    ovxc_col = [c for c in mod7.columns if "OVXC" in c and "lfc" in c.lower()][0]
    ovxe_col = [c for c in mod7.columns if "OVXE" in c and "SC" in c and "lfc" in c.lower()][0]
    ax_f.clear()
    ax_f.barh(yf + h, mod7["Pub_T1_MatureOC_H1vH0_lfc"], height=h, color=PALETTE["violet"], edgecolor="black", lw=1.0, label="Pub OVX 4wk (T1)")
    ax_f.barh(yf,     mod7[ovxc_col], height=h, color=PALETTE["red_1"], edgecolor="black", lw=1.0, hatch="///", label="Real OVXC/SC")
    ax_f.barh(yf - h, mod7[ovxe_col], height=h, color=PALETTE["red_strong"], edgecolor="black", lw=1.0, label="Real OVXE/SC")
    ax_f.axvline(0, color="black", lw=1.3)
    ax_f.axhline(1.5, color=PALETTE["blue_main"], ls=":", lw=1.3)
    ax_f.set_yticks(yf)
    ax_f.set_yticklabels([m_short.get(x, x) for x in mod7["Module_Code"]], fontsize=7.3)
    ax_f.set_xlim(-3.0, 2.35)
    ax_f.set_xlabel("Module Mean log2 Fold Change")
    ax_f.set_title("M1-M5 Concordant Surge (rho=+0.548)\nvs M7 MHC-II Divergence", fontsize=9.3, pad=18)
    ax_f.legend(loc="upper center", bbox_to_anchor=(0.48, 1.07), ncol=3, frameon=False, fontsize=6.6, handlelength=1.2, columnspacing=0.8)
    ax_f.text(0.98, 0.96, "52-gene M1-M5:\nOVXE/SC rho=+0.548 (p=2.6e-5)\nOVXC/SC rho=-0.012",
              transform=ax_f.transAxes, ha="right", va="top", fontsize=6.7,
              bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="black", lw=0.9))
    add_panel_label(ax_f, "f", x=-0.38, y=1.08)

    finalize_figure(fig, OUT_FIG / "Fig3_HSC_Primed_Osteoclast_scRNA_and_Resorption_Phenotype", formats=("png", "pdf"), dpi=300)
    plt.close(fig)


# =============================================================================
# MAIN FIG 5: 5-Muscle Fiber-Type, Opposite Contractile Switch & Metabolomics
# =============================================================================
def build_fig5():
    m5   = pd.read_csv(ROOT / "FiveMuscle_BoneSecretome_Axis_Analysis_2026-12-01/tables/13_Definitive_FiveMuscle_Traits_vs_BoneAxis_Master.csv")
    mod16 = pd.read_csv(ROOT / "FiveMuscle_BoneSecretome_Axis_Analysis_2026-12-01/tables/12_Definitive_16Modules_NucDESeq2_5Muscles.csv").set_index("Module")
    rep  = pd.read_csv(ROOT / "FiveMuscle_BoneSecretome_Axis_Analysis_2026-12-01/tables/10_Definitive_NucDESeq2_BoneTA_Reproduction_5Muscles.csv")
    m4c  = pd.read_csv(ROOT / "MultiOmics_Metabolome_MultiOrgan_3Cohort_Meta_2026-12-01/tables/04c_FiveMuscle_and_Blood_MetabIndicators_log2FC_OVXE_vs_OVXC.csv").set_index("Indicator")

    fig = plt.figure(figsize=(16.5, 10.6))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.38, wspace=0.30)
    m_order = ["Soleus", "EDL", "TA", "Gastroc", "Femoral"]
    m5i = m5.set_index("Muscle").loc[m_order]

    # --- Panel a: Fiber-type stacked share ---
    ax_a = fig.add_subplot(gs[0, 0])
    x = np.arange(5)
    s7 = m5i["Myh7_TypeI_Pct"].values
    s2 = m5i["Myh2_TypeIIa_Pct"].values
    s1 = m5i["Myh1_TypeIIx_Pct"].values
    s4 = m5i["Myh4_TypeIIb_Pct"].values
    ax_a.bar(x, s7, width=0.62, color=PALETTE["red_strong"], edgecolor="black", lw=1.2, label="Myh7 (Type I red)")
    ax_a.bar(x, s2, bottom=s7, width=0.62, color=PALETTE["amber"], edgecolor="black", lw=1.2, label="Myh2 (Type IIa)")
    ax_a.bar(x, s1, bottom=s7+s2, width=0.62, color=PALETTE["blue_secondary"], edgecolor="black", lw=1.2, label="Myh1 (Type IIx)")
    ax_a.bar(x, s4, bottom=s7+s2+s1, width=0.62, color=PALETTE["blue_main"], edgecolor="black", lw=1.2, label="Myh4 (Type IIb white)")
    concs = m5i["Repro_4CanonAxes_Clean_SignPct"].values
    for xi, cval in enumerate(concs):
        ax_a.text(xi, 103, f"4-Ax:\n{cval:.0f}%", ha="center", va="bottom", fontsize=7.4, fontweight="bold")
    ax_a.set_xticks(x); ax_a.set_xticklabels(m_order, fontsize=8.2)
    ax_a.set_ylim(0, 122); ax_a.set_ylabel("Myh Transcript Share (%)")
    ax_a.set_title("Fiber-Type Gradient (R21 n=1/grp)\n(4-Axis vs Myh4: rho=-0.80 OE/SC)", fontsize=9.3)
    ax_a.legend(loc="upper center", bbox_to_anchor=(0.5, 1.02), ncol=2, frameon=False, fontsize=6.9)
    add_panel_label(ax_a, "a", x=-0.16, y=1.10)

    # --- Panel b: Red vs White Opposite Contractile Switch ---
    ax_b = fig.add_subplot(gs[0, 1])
    slow_row = [idx for idx in mod16.index if "Slow" in idx][0]
    fast_row = [idx for idx in mod16.index if "Fast" in idx and "Contractile" in idx][0]
    pts_b = [
        ("Macrogen TA\n(n=3 Ref)", mod16.loc[slow_row, "Mac_TA_OESC"], mod16.loc[fast_row, "Mac_TA_OESC"], "*", PALETTE["amber"], 170, (0.0, 0.30)),
        ("Gastroc* (BAdj)", mod16.loc[slow_row, "Gastroc_BAdj_OESC"], mod16.loc[fast_row, "Gastroc_BAdj_OESC"], "o", PALETTE["amber"], 70, (0.0, -0.35)),
        ("TA (R21)", mod16.loc[slow_row, "TA_OESC"], mod16.loc[fast_row, "TA_OESC"], "D", PALETTE["blue_main"], 75, (0.05, -0.32)),
        ("EDL (White)", mod16.loc[slow_row, "EDL_SensAdj_OESC"], mod16.loc[fast_row, "EDL_SensAdj_OESC"], "s", PALETTE["violet"], 75, (-0.10, -0.38)),
        ("Femoral (White)", mod16.loc[slow_row, "Femoral_OESC"], mod16.loc[fast_row, "Femoral_OESC"], "^", PALETTE["teal"], 80, (0.05, 0.36)),
        ("Soleus (Red)", mod16.loc[slow_row, "Soleus_OESC"], mod16.loc[fast_row, "Soleus_OESC"], "o", PALETTE["red_strong"], 95, (-0.15, 0.34)),
    ]
    ax_b.axhline(0, color="gray", ls="--", lw=1.2)
    ax_b.axvline(0, color="gray", ls="--", lw=1.2)
    for lbl, xv, yv, mk, col, sz, (dx, dy) in pts_b:
        ax_b.scatter(xv, yv, s=sz, marker=mk, color=col, edgecolor="black", lw=1.2, zorder=5)
        ax_b.text(xv + dx, yv + dy, lbl, ha="center", va="center", fontsize=7.3, fontweight="bold" if "Soleus" in lbl or "Macrogen" in lbl else "normal",
                  color=col if col != PALETTE["amber"] else "#8A6000")
    ax_b.text(-2.15, 1.32, "Slow↓ / Fast↑\n(Glycolytic Switch)", fontsize=7.4, color=PALETTE["blue_main"],
              bbox=dict(boxstyle="round,pad=0.25", fc="#F0F5FF", ec=PALETTE["blue_main"], lw=1.0))
    ax_b.text(1.55, -2.50, "Slow↑ / Fast↓↓\n(Red Protective Retention)", ha="right", fontsize=7.4, color=PALETTE["red_strong"],
              bbox=dict(boxstyle="round,pad=0.25", fc="#FFF5F5", ec=PALETTE["red_strong"], lw=1.0))
    ax_b.set_xlim(-2.3, 1.75); ax_b.set_ylim(-2.85, 1.70)
    ax_b.set_xlabel("Slow-Oxidative Shift (Myh7/Tnni1/Tnnc1, log2FC)")
    ax_b.set_ylabel("Fast-Glycolytic Shift (Myh4/Tnni2/Pvalb, log2FC)")
    ax_b.set_title("Red vs White Polarity: Opposite\nContractile Remodeling (OVXE/SC)", fontsize=9.3)
    add_panel_label(ax_b, "b", x=-0.16, y=1.10)

    # --- Panel c: Two-Stage Dissection (1st Hit OVX vs 2nd Hit EtOH) ---
    ax_c = fig.add_subplot(gs[0, 2])
    r_sub = rep[rep["Gene_Set"] == "01_All_TA_DEGs_NoClk"]
    r_oc = r_sub[r_sub["Contrast"] == "OVXC_vs_SC"].set_index("Muscle_Col")["rho"]
    r_oe = r_sub[r_sub["Contrast"] == "OVXE_vs_OVXC_ZeroBatch"].set_index("Muscle_Col")["rho"]
    ax_c.axvspan(0, 0.45, ymin=0.42, ymax=1.0, color=PALETTE["green_1"], alpha=0.45)
    ax_c.axhline(0, color="black", ls="--", lw=1.1)
    ax_c.axvline(0, color="black", ls="--", lw=1.1)
    m_st = {
        "TA": ("D", PALETTE["blue_main"], (0.0, -0.065)),
        "Soleus": ("o", PALETTE["red_strong"], (0.0, -0.065)),
        "EDL": ("^", PALETTE["teal"], (0.0, 0.060)),
        "Gastroc": ("v", PALETTE["amber"], (0.0, -0.065)),
        "Femoral": ("s", PALETTE["violet"], (0.0, 0.060)),
    }
    for m in m_order:
        if m in r_oc.index and m in r_oe.index:
            xv, yv = r_oc[m], r_oe[m]
            mk, col, (dx, dy) = m_st[m]
            ax_c.scatter(xv, yv, s=85, marker=mk, color=col, edgecolor="black", lw=1.2, zorder=5)
            ax_c.text(xv + dx, yv + dy, f"{m}\n({xv:+.2f}, {yv:+.2f})", ha="center", va="center",
                      fontsize=7.3, fontweight="bold", color=col if col != PALETTE["amber"] else "#8A6000")
    ax_c.text(0.02, 0.37, "Cumulative Two-Hit\n(OVX + EtOH Align)", fontsize=7.2, color="#1B5E20", fontweight="bold")
    ax_c.text(0.42, -0.26, "OVX-Aligned -> EtOH\nReversal (Decoupling)", ha="right", fontsize=7.1, color=PALETTE["violet"], fontweight="bold")
    ax_c.set_xlim(-0.26, 0.44); ax_c.set_ylim(-0.30, 0.42)
    ax_c.set_xlabel("1st Hit (OVXC/SC) Macrogen TA Concordance (rho)")
    ax_c.set_ylabel("2nd Hit (OVXE/OVXC) TA Concordance (rho)")
    ax_c.set_title("Two-Stage Dissection: TA & Soleus\nAmplify; Femoral Reverses on EtOH", fontsize=9.3)
    add_panel_label(ax_c, "c", x=-0.16, y=1.10)

    # --- Panel d: Bone-Shaft Proximity & Mass Gate ECM Divergence ---
    ax_d = fig.add_subplot(gs[1, 0])
    masses = {"Soleus": 115, "EDL": 130, "TA": 530, "Gastroc": 1450, "Femoral": 2200}
    shaft  = {"TA", "Femoral"}
    ecm_row = [idx for idx in mod16.index if "ECM" in idx][0]
    for m in m_order:
        xv = np.log10(masses[m])
        yv = mod16.loc[ecm_row, f"{m}_OEOC"]
        is_sh = m in shaft
        ax_d.scatter(xv, yv, s=95, marker="s" if is_sh else "o",
                     color=PALETTE["red_strong"] if is_sh else PALETTE["blue_main"], edgecolor="black", lw=1.3, zorder=5)
        dy = 0.25 if m == "Soleus" else (-0.28 if m in ("EDL", "TA", "Gastroc", "Femoral") else 0.22)
        ax_d.text(xv, yv + dy, f"{m} ({masses[m]} mg)", ha="center", va="center", fontsize=7.4, fontweight="bold")
    ax_d.axhline(0, color="black", ls="--", lw=1.2)
    ax_d.scatter([], [], s=80, marker="s", color=PALETTE["red_strong"], edgecolor="black", label="Bone-shaft (TA, Femoral)")
    ax_d.scatter([], [], s=80, marker="o", color=PALETTE["blue_main"], edgecolor="black", label="Non-shaft (Soleus, EDL, Gastroc)")
    ax_d.set_xlim(1.85, 3.55); ax_d.set_ylim(-2.25, 1.25)
    ax_d.set_xlabel("log10(Published Rat Muscle Wet Mass, mg)")
    ax_d.set_ylabel("Periosteal ECM Shift (OVXE/OVXC log2FC)")
    ax_d.set_title("Bone-Shaft Proximity & Mass Gate\nECM Divergence (rho = -0.90)", fontsize=9.3)
    ax_d.legend(loc="upper right", frameon=False, fontsize=7.1)
    add_panel_label(ax_d, "d", x=-0.16, y=1.08)

    # --- Panel e: Red Soleus Acylcarnitine Clearance vs White Trapping ---
    ax_e = fig.add_subplot(gs[1, 1])
    lac_row = "AC_Long_Sum"
    rat_row = "Ratio_IncompleteBetaOx_LongAC_over_C2"
    v_lac = [m4c.loc[lac_row, m] for m in m_order]
    v_rat = [m4c.loc[rat_row, m] for m in m_order]
    ax_e.bar(x - 0.19, v_lac, width=0.38, color=PALETTE["red_strong"], edgecolor="black", lw=1.2, label="Long-Chain AC Sum")
    ax_e.bar(x + 0.19, v_rat, width=0.38, color=PALETTE["amber"], edgecolor="black", lw=1.2, hatch="///", label="Incomplete Beta-Ox (LongAC/C2)")
    ax_e.axhline(0, color="black", ls="--", lw=1.2)
    for xi, (a, b) in enumerate(zip(v_lac, v_rat)):
        ax_e.text(xi - 0.19, a + (0.09 if a >= 0 else -0.10), f"{a:+.2f}", ha="center", va="bottom" if a >= 0 else "top", fontsize=7.0, color=PALETTE["red_strong"], fontweight="bold")
        ax_e.text(xi + 0.19, b + (0.09 if b >= 0 else -0.10), f"{b:+.2f}", ha="center", va="bottom" if b >= 0 else "top", fontsize=7.0, color="#8A6000", fontweight="bold")
    ax_e.set_xticks(x); ax_e.set_xticklabels(m_order, fontsize=8.2)
    ax_e.set_ylim(-2.0, 3.15); ax_e.set_ylabel("OVXE vs OVXC log2FC (n = 1/grp)")
    ax_e.set_title("Red Soleus Clears Acylcarnitines\nvs White-Muscle Trapping", fontsize=9.3)
    ax_e.legend(loc="upper left", frameon=False, fontsize=7.2)
    add_panel_label(ax_e, "e", x=-0.16, y=1.08)

    # --- Panel f: Bone-Shaft Ceramide (C18:0) & BCAA Depletion ---
    ax_f = fig.add_subplot(gs[1, 2])
    c18_row = "Cer_d18_1_18_0"
    ctot_row = "Ceramide_Sum"
    bcaa_row = "BCAA_Sum"
    v1 = [m4c.loc[c18_row, m] for m in m_order]
    v2 = [m4c.loc[ctot_row, m] for m in m_order]
    v3 = [m4c.loc[bcaa_row, m] for m in m_order]
    ax_f.bar(x - 0.26, v1, width=0.25, color=PALETTE["violet"], edgecolor="black", lw=1.1, label="Cer(d18:1/18:0)")
    ax_f.bar(x,        v2, width=0.25, color=PALETTE["red_2"], edgecolor="black", lw=1.1, label="Total Ceramides")
    ax_f.bar(x + 0.26, v3, width=0.25, color=PALETTE["teal"], edgecolor="black", lw=1.1, label="BCAA Sum (Val/Leu/Ile)")
    ax_f.axhline(0, color="black", ls="--", lw=1.2)
    for xi in [2, 4]:
        ax_f.text(xi - 0.26, v1[xi] + 0.06, f"{v1[xi]:+.2f}", ha="center", va="bottom", fontsize=7.0, color=PALETTE["violet"], fontweight="bold")
        ax_f.text(xi + 0.26, v3[xi] - 0.06, f"{v3[xi]:+.2f}", ha="center", va="top", fontsize=7.0, color=PALETTE["teal"], fontweight="bold")
    ax_f.set_xticks(x); ax_f.set_xticklabels(m_order, fontsize=8.2)
    ax_f.set_ylim(-1.38, 1.42); ax_f.set_ylabel("Pooled-PQN OVXE/OVXC log2FC")
    ax_f.set_title("Bone-Shaft C18:0 Ceramide Surge\n& BCAA Depletion (TA & Femoral)", fontsize=9.3)
    ax_f.legend(loc="upper left", frameon=False, fontsize=7.0)
    add_panel_label(ax_f, "f", x=-0.16, y=1.08)

    finalize_figure(fig, OUT_FIG / "Fig5_FiveMuscle_FiberType_ContractileSwitch_and_Metabolomics", formats=("png", "pdf"), dpi=300)
    plt.close(fig)


# =============================================================================
# MAIN FIG 8: Liver Hepatokines, Bone scRNA Feedback, 92% Blood Bridge & Pancreas
# =============================================================================
def build_fig8():
    hep  = pd.read_csv(ROOT / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04/tables/03a_Unbiased_OVXE_Liver_Hepatokines_KW0964.csv")
    hrec = pd.read_csv(ROOT / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04/tables/03b_Liver_Hepatokines_to_WholeBone_scRNA_ReceptorAtlas.csv")
    enz  = pd.read_csv(ROOT / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04/tables/04a_Liver_EnzymeRNA_vs_Metabolite_Coupling.csv")
    br_c = pd.read_csv(ROOT / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04/tables/04b_Liver_to_Blood_Metabolome_Bridge_ByClass.csv")
    org9 = pd.read_csv(ROOT / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04/tables/05d_TenOrgan_Metabolome_Bridge_InclPancreas.csv")
    p5c  = pd.read_csv(ROOT / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04/tables/05c_Pancreas_Individual_Metabolites_2x2_Classification.csv")
    kegg = pd.read_csv(ROOT / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04/tables/03c_Bone_Liver_Secretome_to_Pancreas_KEGG_NicheNet_ORA.csv")

    fig = plt.figure(figsize=(17.0, 12.6))
    gs = gridspec.GridSpec(3, 2, figure=fig, hspace=0.42, wspace=0.34, height_ratios=[1.05, 1.05, 1.0])

    # --- Panel a: Unbiased 131 Hepatokines (Audited Additive vs True 2nd-Hit; ZERO OVXE-only artifact!) ---
    ax_a = fig.add_subplot(gs[0, 0])
    hep["log10TPM"] = np.log10(hep["Liver_Mean_TPM"] + 1.0)
    is_2hit = hep["OVXE_vs_OVXC_q"] < 0.05
    is_up   = hep["log2FoldChange"] > 0
    for mask, col, lbl, sz, mk in [
        (is_up & ~is_2hit, PALETTE["red_2"], "Additive Up (OVXE/SC q<0.05)", 34, "o"),
        (~is_up & ~is_2hit, PALETTE["blue_secondary"], "Additive Down (OVXE/SC q<0.05)", 34, "o"),
        (is_up & is_2hit, PALETTE["red_strong"], "2nd-Hit Up (OE/OC q<0.05)", 65, "s"),
        (~is_up & is_2hit, PALETTE["blue_main"], "2nd-Hit Down (OE/OC q<0.05)", 65, "s"),
    ]:
        sub = hep[mask]
        ax_a.scatter(sub["log2FoldChange"], sub["log10TPM"], s=sz, marker=mk, color=col, edgecolor="black", lw=0.8, label=lbl, zorder=4 if "2nd" in lbl else 3)
    ax_a.axvline(0, color="black", ls="--", lw=1.2)
    ann_h = {
        "Ahsg": (0.85, 0.22), "Apoe": (0.95, -0.35), "Enpp2": (1.15, 0.22), "Spp1": (0.85, 0.35),
        "Ctgf": (1.25, 0.35), "Nucb2": (-1.35, 0.15), "Gas6": (-1.35, 0.22), "Manf": (-0.95, 0.42),
        "Prg4": (-1.30, -0.45), "Fgf21": (-1.1, -0.35), "A1bg": (-0.35, -0.42)
    }
    hep_idx = hep.set_index("Gene_Symbol")
    for g, (dx, dy) in ann_h.items():
        if g in hep_idx.index:
            xv = hep_idx.loc[g, "log2FoldChange"]
            yv = hep_idx.loc[g, "log10TPM"]
            ax_a.annotate(g, xy=(xv, yv), xytext=(xv + dx, yv + dy),
                          fontsize=7.3, fontstyle="italic", fontweight="bold" if g in ("Prg4", "Ctgf", "Ahsg", "Nucb2") else "normal",
                          arrowprops=dict(arrowstyle="-", color="gray", lw=0.8), ha="center")
    ax_a.set_xlim(-6.8, 4.0); ax_a.set_ylim(0, 4.35)
    ax_a.set_xlabel("Liver OVXE vs SC log2FC (Macrogen n = 3/grp; Pre-Failure Alb/Apob Intact)")
    ax_a.set_ylabel("Liver Abundance, log10(Mean TPM + 1)")
    ax_a.set_title("Unbiased 131 Hepatokines (Audited Additive vs True 2nd-Hit)\n(58.5% OVX + 36.4% EtOH; GH-STAT5 Down, Esr1 NS)", fontsize=9.2)
    ax_a.legend(loc="upper left", frameon=False, fontsize=6.7)
    add_panel_label(ax_a, "a", x=-0.13, y=1.08)

    # --- Panel b: Liver Hepatokine Receptors in 5 Whole-Bone scRNA Cohorts ---
    ax_b = fig.add_subplot(gs[0, 1])
    expr_cols = [c for c in hrec.columns if c.startswith("Expr_")]
    keep_cols = [c for c in expr_cols if any(k in c for k in ["Periosteal", "Osteoblast", "Osteocyte", "Articular", "Growth-Plate", "CAR", "Vascular", "Osteoclast"])]
    col_lbls = ["Periost.", "OB", "Osteoc.", "Art.Chon", "GP.Chon", "CAR-BMSC", "Vasc.EC", "OC/Mac"][:len(keep_cols)]
    sub_hr = hrec.head(14).copy()
    mat_hr = sub_hr[keep_cols].values
    rmax = np.where(mat_hr.max(axis=1, keepdims=True) > 0, mat_hr.max(axis=1, keepdims=True), 1.0)
    mat_norm = mat_hr / rmax
    im_b = ax_b.imshow(mat_norm, aspect="auto", cmap="Blues", vmin=0, vmax=1.0)
    for sp in ax_b.spines.values():
        sp.set_visible(True); sp.set_linewidth(1.6); sp.set_color("black")
    row_lbls = [f"{r['Bone_Receptor']} ({str(r['Liver_Hepatokine']).split()[0]})" for _, r in sub_hr.iterrows()]
    ax_b.set_yticks(np.arange(len(row_lbls))); ax_b.set_yticklabels(row_lbls, fontsize=7.3)
    ax_b.set_xticks(np.arange(len(col_lbls))); ax_b.set_xticklabels(col_lbls, rotation=32, ha="right", fontsize=7.6)
    for ri in range(len(sub_hr)):
        ci = int(np.argmax(mat_hr[ri]))
        ax_b.text(ci, ri, f"{mat_hr[ri, ci]:.2f}", ha="center", va="center", fontsize=6.5, color="white", fontweight="bold")
    cbar_b = fig.colorbar(im_b, ax=ax_b, fraction=0.04, pad=0.02)
    cbar_b.set_label("Row-Scaled Expr.\n(Peak log1pCP10K)", fontsize=7.4)
    ax_b.set_title("Bidirectional Liver -> Bone Feedback:\nHepatokine Receptors in 5 Bone scRNA Cohorts", fontsize=9.2)
    add_panel_label(ax_b, "b", x=-0.24, y=1.08)

    # --- Panel c: Liver Enzyme RNA vs Direct Metabolite Coupling (23/25 = 92%) ---
    ax_c = fig.add_subplot(gs[1, 0])
    ez_show = enz[enz["Biochemically_Concordant_OESC"] == True].head(16).copy()
    yc = np.arange(len(ez_show))[::-1]
    ax_c.barh(yc + 0.18, ez_show["RNA_OVXE_lfc"], height=0.35, color=PALETTE["blue_main"], edgecolor="black", lw=1.0, label="Liver Enzyme RNA (OVXE/SC)")
    ax_c.barh(yc - 0.18, ez_show["Metab_OESC_lfc"], height=0.35, color=PALETTE["red_strong"], edgecolor="black", lw=1.0, label="Direct Metabolite (PQN OVXE/SC)")
    ax_c.axvline(0, color="black", lw=1.3)
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([f"{r['Enzyme_Gene']} -> {r['Metabolite_Metric']}" for _, r in ez_show.iterrows()], fontsize=7.2)
    ax_c.set_xlim(-4.3, 7.3)
    for yv in yc:
        ax_c.text(7.15, yv, "OK", ha="right", va="center", fontsize=6.5, color="#1B5E20", fontweight="bold")
    ax_c.set_xlabel("log2 Fold Change (OVXE vs SC)")
    ax_c.set_title("Liver Enzyme RNA vs Direct Metabolite Coupling\n(23/25 = 92% Biochemical Concordance)", fontsize=9.2)
    ax_c.legend(loc="center right", bbox_to_anchor=(0.90, 0.42), frameon=False, fontsize=7.0)
    add_panel_label(ax_c, "c", x=-0.22, y=1.08)

    # --- Panel d: 9-Organ Blood Bridge (#1 Liver OVXE/OVXC) + Class Correlations ---
    sub_d = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 1], wspace=0.52)
    ax_d1 = fig.add_subplot(sub_d[0, 0])
    ax_d2 = fig.add_subplot(sub_d[0, 1])

    o_oeoc = org9[org9["Contrast"] == "OVXE_vs_OVXC"].sort_values("Spearman_vs_Blood", ascending=True)
    yo = np.arange(len(o_oeoc))
    ocols = [PALETTE["red_strong"] if o == "Liver" else (PALETTE["violet"] if o == "Pancreas" else PALETTE["blue_secondary"]) for o in o_oeoc["Organ"]]
    ax_d1.barh(yo, o_oeoc["Spearman_vs_Blood"], height=0.65, color=ocols, edgecolor="black", lw=1.1)
    for yv, (val, pv) in enumerate(zip(o_oeoc["Spearman_vs_Blood"], o_oeoc["p_vs_Blood"])):
        st = "***" if pv < 0.001 else ("**" if pv < 0.01 else ("*" if pv < 0.05 else " ns"))
        ax_d1.text(val + 0.015, yv, f"+{val:.2f}{st}", va="center", fontsize=6.8, fontweight="bold" if val > 0.35 else "normal")
    ax_d1.set_yticks(yo); ax_d1.set_yticklabels(o_oeoc["Organ"], fontsize=7.4)
    ax_d1.set_xlim(0, 0.56)
    ax_d1.set_xlabel("Organ-Blood rho (OE/OC)")
    ax_d1.set_title("9-Organ Blood Bridge\n(OE/OC #1 Liver; OE/SC #3)", fontsize=8.5)
    add_panel_label(ax_d1, "d", x=-0.42, y=1.08)

    bc_sub = br_c[(br_c["Contrast"] == "OVXE_vs_OVXC") & (~br_c["Class"].str.contains("ALL"))].sort_values("Spearman_rho", ascending=True)
    ybc = np.arange(len(bc_sub))
    bcols_c = [PALETTE["red_strong"] if (r >= 0.45 and p < 0.05) else (PALETTE["amber"] if p < 0.05 else PALETTE["neutral"])
               for r, p in zip(bc_sub["Spearman_rho"], bc_sub["p_value"])]
    ax_d2.barh(ybc, bc_sub["Spearman_rho"], height=0.65, color=bcols_c, edgecolor="black", lw=1.0)
    ax_d2.axvline(0, color="black", lw=1.1)
    for yv, (val, pv) in enumerate(zip(bc_sub["Spearman_rho"], bc_sub["p_value"])):
        st = "***" if pv < 0.001 else ("**" if pv < 0.01 else ("*" if pv < 0.05 else ""))
        ax_d2.text(val + (0.03 if val >= 0 else -0.03), yv, f"{val:+.2f}{st}",
                   ha="left" if val >= 0 else "right", va="center", fontsize=6.6)
    ax_d2.set_yticks(ybc)
    ax_d2.set_yticklabels([f"{c[:13]} ({n})" for c, n in zip(bc_sub["Class"], bc_sub["N_Analytes"])], fontsize=6.8)
    ax_d2.set_xlim(-0.35, 1.25)
    ax_d2.set_xlabel("Liver-Blood rho (OE/OC)")
    ax_d2.set_title("Liver -> Blood Bridge\nby Metabolite Class", fontsize=8.5)

    # --- Panel e: Forensically Audited Pancreas 2x2 Metabolomics (>=LOD/LLOQ ONLY!) ---
    ax_e = fig.add_subplot(gs[2, 0])
    p_want = ["lysoPC a C18:2", "AABA", "lysoPC a C20:4", "HexCer(d18:1/24:1)", "HexCer(d18:1/24:0)",
              "Cys", "alpha-AAA", "C14", "PC aa C36:4"]
    psub = p5c[p5c["Analyte"].isin(p_want)].set_index("Analyte").loc[p_want]
    ye = np.arange(len(p_want))[::-1]
    ax_e.barh(ye + 0.18, psub["SE_vs_SC"], height=0.35, color=PALETTE["blue_secondary"], edgecolor="black", lw=1.0, label="SE vs SC (Ethanol main)")
    ax_e.barh(ye - 0.18, psub["OVXE_vs_OVXC"], height=0.35, color=PALETTE["red_strong"], edgecolor="black", lw=1.0, label="OVXE vs OVXC (2nd-hit)")
    ax_e.axvline(0, color="black", lw=1.3)
    ax_e.axhline(len(p_want) - 3.5, color="gray", ls=":", lw=1.2)
    for yv, (a, v_oe) in zip(ye, zip(p_want, psub["OVXE_vs_OVXC"])):
        tag = " [1,728->525 uM]" if a == "Cys" else (" [4/4>=LOD]" if "HexCer" in a else "")
        ax_e.text(v_oe + (0.08 if v_oe >= 0 else -0.08), yv - 0.18, f"{v_oe:+.2f}{tag}",
                  ha="left" if v_oe >= 0 else "right", va="center", fontsize=6.8, color=PALETTE["red_strong"], fontweight="bold")
    ax_e.set_yticks(ye); ax_e.set_yticklabels(p_want, fontsize=7.6)
    ax_e.set_xlim(-3.2, 4.1)
    ax_e.set_xlabel("Pancreas Robust-PQN log2FC (n = 1/grp; 4/4 >= LOD/LLOQ ONLY)")
    ax_e.set_title("Forensically Audited Pancreas Metabolome\n(Ethanol LysoPC/AABA + 2-Hit Cys -63% & HexCer; <LLOQ Kyn Withheld)", fontsize=9.0)
    ax_e.legend(loc="lower right", frameon=False, fontsize=7.0)
    add_panel_label(ax_e, "e", x=-0.22, y=1.08)

    # --- Panel f: Bone + Liver Secretome NicheNet -> Pancreas/Diabetes KEGG ---
    ax_f = fig.add_subplot(gs[2, 1])
    kegg["LigTag"] = np.where(kegg["Secretome_Source"].str.contains("Bone", case=False), "[B] ", "[L] ") + kegg["Ligand"].astype(str)
    pw_want = [
        ("Insulin resistance", "Insulin\nResist."),
        ("Insulin signaling pathway", "Insulin\nSignal."),
        ("Type II diabetes mellitus", "T2DM"),
        ("Insulin secretion", "Insulin\nSecret."),
        ("Glucagon signaling pathway", "Glucagon\nSignal."),
        ("Maturity onset diabetes of the young", "MODY"),
        ("Sphingolipid signaling pathway", "Sphingo.\nSignal."),
        ("Protein processing in endoplasmic reticulum", "ER\nProcess."),
    ]
    pw_keys = [p[0] for p in pw_want]
    pw_lbls = [p[1] for p in pw_want]
    ksub = kegg[kegg["KEGG_Pathway"].isin(pw_keys)]
    k_piv_q = ksub.pivot_table(index="LigTag", columns="KEGG_Pathway", values="BH_q", aggfunc="min").reindex(columns=pw_keys).fillna(1.0)
    k_piv_f = ksub.pivot_table(index="LigTag", columns="KEGG_Pathway", values="Fold_Enrichment", aggfunc="max").reindex(columns=pw_keys).fillna(0.0)
    lig_order_pref = [
        "[B] Postn", "[B] Dlk1", "[B] Gdf10", "[B] Sema3g", "[B] Dkk3", "[B] Sost", "[B] Ccl5",
        "[L] Ahsg", "[L] Nucb2", "[L] Spp1", "[L] Gas6", "[L] Apoe"
    ]
    keep_ligs = [l for l in lig_order_pref if l in k_piv_q.index]
    if len(keep_ligs) < 6:
        keep_ligs = [l for l in k_piv_q.index if (k_piv_q.loc[l] < 0.05).any()][:12]
    k_piv_q = k_piv_q.loc[keep_ligs]
    k_piv_f = k_piv_f.loc[keep_ligs]
    score_m = -np.log10(np.clip(k_piv_q.values, 1e-8, 1.0))
    im_f = ax_f.imshow(score_m, aspect="auto", cmap="Blues", vmin=0, vmax=6.0)
    for sp in ax_f.spines.values():
        sp.set_visible(True); sp.set_linewidth(1.6); sp.set_color("black")
    ax_f.set_yticks(np.arange(len(keep_ligs))); ax_f.set_yticklabels(keep_ligs, fontsize=7.3)
    ax_f.set_xticks(np.arange(len(pw_lbls))); ax_f.set_xticklabels(pw_lbls, rotation=28, ha="right", fontsize=7.2)
    for ri in range(len(keep_ligs)):
        for ci in range(len(pw_lbls)):
            if k_piv_q.values[ri, ci] < 0.05:
                val_f = k_piv_f.values[ri, ci]
                col_t = "white" if score_m[ri, ci] > 3.2 else "black"
                ax_f.text(ci, ri, f"{val_f:.1f}x", ha="center", va="center", fontsize=6.5, color=col_t, fontweight="bold")
    cbar_f = fig.colorbar(im_f, ax=ax_f, fraction=0.04, pad=0.02)
    cbar_f.set_label("-log10(BH q)", fontsize=7.5)
    ax_f.set_title("Bone + Liver Secretome NicheNet -> Pancreas KEGG\n(Fold-Enrichment Shown if BH q < 0.05; R21 Pancreas RNA Excl.)", fontsize=9.0)
    add_panel_label(ax_f, "f", x=-0.24, y=1.08)

    finalize_figure(fig, OUT_FIG / "Fig8_Liver_Hepatokines_BloodBridge_and_Pancreas_Metabolome", formats=("png", "pdf"), dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    build_fig2()
    print("Built Main Fig 2!")
    build_fig3()
    print("Built Main Fig 3!")
    build_fig5()
    print("Built Main Fig 5!")
    build_fig8()
    print("Built Main Fig 8!")
