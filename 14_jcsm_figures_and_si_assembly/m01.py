"""
01_generate_main_figs_1_to_4.py
Generates Nature Metabolism Unified Manuscript Main Figures 1-4:
  Fig. 1: Empty structured placeholder for early bone deterioration (micro-CT) & multi-organ H&E
  Fig. 2: Whole-bone secretome alteration (DESeq2 n=3/grp, Canonical-33, 5-atlas scRNA origin)
  Fig. 3: HSC/myeloid-primed osteoclast resorption-skewed phenotype (21-day ex vivo cultures, M1-M5)
  Fig. 4: Bone secretome & skeletal muscle (TA) interaction + DESeq2 TA FAP state reprogramming
Strictly follows ChenLiu-1996/figures4papers house style (100% English, 300 DPI PNG + Type-42 PDF).
"""
from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import FancyBboxPatch

sys.path.insert(0, r"/home/user/redraw/work")
from figures4papers_style import (
    PALETTE,
    FigureStyle,
    apply_publication_style,
    despine,
    group_marker_kwargs,
    add_panel_label,
    finalize_figure,
)

ROOT = Path(r"/mnt/user-data/uploads/HN00222960/outputs")
OUT = ROOT / "Nature_Metabolism_Unified_Manuscript_2026-12-10"
FIG = Path("/home/user/redraw/out/_orig_render")
FIG.mkdir(parents=True, exist_ok=True)

apply_publication_style(FigureStyle(font_size=10.0, axes_linewidth=2.0, tick_length=5.0, lang="en", dpi=300))

# ==============================================================================
# FIGURE 1: EMPTY WET-LAB PLACEHOLDER (Early Bone Micro-CT & Multi-Organ H&E)
# ==============================================================================
def make_fig1():
    fig = plt.figure(figsize=(18.5, 11.4), facecolor="white")
    gs = gridspec.GridSpec(2, 3, figure=fig, wspace=0.18, hspace=0.22)
    panels = [
        ("a", "Early Bone Deterioration (Femur / Vertebra Micro-CT)",
         "RESERVED FOR EXPERIMENTAL DATA\n(PLANNED · DATA PENDING)\n\n"
         "• 3D cortical & trabecular reconstructions\n"
         "  across SC, SE, OVXC, OVXE\n"
         "• Quantitative BV/TV, Tb.N, Tb.Th, Tb.Sp, Ct.Th\n"
         "• Experimental unit: Animal (2-Way ANOVA)"),
        ("b", "Bone & Marrow Histopathology (H&E / TRAP)",
         "RESERVED FOR EXPERIMENTAL DATA\n(PLANNED · DATA PENDING)\n\n"
         "• Distal femur / tibia H&E architecture\n"
         "• Endocortical / trabecular TRAP+ osteoclasts\n"
         "  (N.Oc/B.Pm, Oc.S/BS)\n"
         "• Experimental unit: Animal (section-averaged)"),
        ("c", "Skeletal Muscle Histology (TA & Soleus H&E)",
         "RESERVED FOR EXPERIMENTAL DATA\n(PLANNED · DATA PENDING)\n\n"
         "• TA (fast/shaft) vs Soleus (red/oxidative) H&E\n"
         "• Myofiber cross-sectional area (CSA) distribution\n"
         "• PDGFRa+ FAP density & SFRP2/COL6A6 IF\n"
         "• Experimental unit: Animal (nested fibers)"),
        ("d", "Adipose Depot Histology & Mass (vWAT / iWAT / BAT)",
         "RESERVED FOR EXPERIMENTAL DATA\n(PLANNED · DATA PENDING)\n\n"
         "• WAT total mass / BW (in-house OVXE decrease;\n"
         "  raw individual-rat ledger pending)\n"
         "• vWAT/iWAT adipocyte CSA & Masson/Sirius Red\n"
         "• BAT H&E droplet morphology & UCP1/DIO2 IHC"),
        ("e", "Liver & Pancreas Histopathology (H&E / Special Stains)",
         "RESERVED FOR EXPERIMENTAL DATA\n(PLANNED · DATA PENDING)\n\n"
         "• Liver H&E, Oil Red O, Sirius Red & Zone 1/3 IF\n"
         "  (ASS1/SDS vs GLUL/CYP2E1; pre-failure stage)\n"
         "• Pancreas H&E & Insulin/Glucagon/BiP/CHOP IHC\n"
         "• Experimental unit: Animal"),
        ("f", "Systemic Metabolic Phenotyping & Serum Validation",
         "RESERVED FOR EXPERIMENTAL DATA\n(PLANNED · DATA PENDING)\n\n"
         "• Longitudinal body weight & pair-fed intake\n"
         "• IP-GTT, IP-ITT, fasting glucose & insulin\n"
         "• Serum adipokines: HMW (down) vs Total (up)\n"
         "  adiponectin, PAI-1, Resistin & osteo/hepatokines"),
    ]
    for idx, (lbl, ttl, txt) in enumerate(panels):
        ax = fig.add_subplot(gs[idx // 3, idx % 3])
        ax.set_xlim(0, 10)
        ax.set_ylim(0, 10)
        ax.axis("off")
        box = FancyBboxPatch((0.25, 0.35), 9.5, 8.75, boxstyle="round,pad=0.12,rounding_size=0.25",
                             facecolor="#FAFBFC", edgecolor=PALETTE["neutral_dark"],
                             linewidth=2.0, linestyle="--")
        ax.add_patch(box)
        ax.text(0.35, 9.60, ttl, fontsize=10.2, fontweight="bold", color=PALETTE["ink"], ha="left", va="top")
        ax.text(5.0, 4.72, txt, fontsize=8.8, color=PALETTE["subink"], ha="center", va="center", linespacing=1.42)
        add_panel_label(ax, lbl, x=-0.03, y=0.96, fontsize=15)

    finalize_figure(fig, FIG / "Fig1_Planned_Bone_MicroCT_and_MultiOrgan_Histology_Empty", formats=("png", "pdf"), dpi=300)


# ==============================================================================
# FIGURE 2: WHOLE-BONE SECRETOME ALTERATION (DESeq2 n=3/grp + 5-Atlas scRNA)
# ==============================================================================
def make_fig2():
    c33 = pd.read_csv(ROOT / "PPTX_3Paragraph_Final_Unified_2026-11-19/tables/WholeBone_Tier1_Canonical33_Secretome.csv")
    sc  = pd.read_csv(ROOT / "WholeBone_scRNAseq_CellOrigin_2026-11-19/tables/Canonical33_Consensus_CellOrigin_Master.csv")
    anim = pd.read_csv(ROOT / "Nature_Metabolism_Manuscript_2026-12-03/Statistical_Revision_2026-12-09/supplementary/RNA_selected_animal_counts.csv")
    eff  = pd.read_csv(ROOT / "Nature_Metabolism_Manuscript_2026-12-03/Statistical_Revision_2026-12-09/supplementary/RNA_selected_effects.csv")

    fig = plt.figure(figsize=(19.2, 12.0), facecolor="white")
    gs = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.12, 1.0], height_ratios=[1.05, 1.0],
                           wspace=0.30, hspace=0.40)

    # Panel a: Canonical-33 Muscle-Adjusted Whole-Bone Secretome (DESeq2 OVXE vs SC)
    ax_a = fig.add_subplot(gs[0, 0])
    c33_s = c33.sort_values("BM_OVXE_vs_SC_lfc", ascending=True).copy()
    # Clip Igfbp2 visually at -4.5 with broken-bar callout (-11.84) so all 33 bars stay legible
    disp_lfc = np.clip(c33_s["BM_OVXE_vs_SC_lfc"].values, -4.4, 3.6)
    ya = np.arange(len(c33_s))
    cols = [PALETTE["red_strong"] if v > 0 else PALETTE["blue_main"] for v in disp_lfc]
    ax_a.barh(ya, disp_lfc, height=0.72, color=cols, edgecolor="black", linewidth=1.0, zorder=3)
    ax_a.axvline(0, color="black", linestyle="--", linewidth=1.3, zorder=1)
    for i, (_, r) in enumerate(c33_s.iterrows()):
        raw_v = r["BM_OVXE_vs_SC_lfc"]
        if raw_v < -4.4:
            ax_a.text(-4.35, i, f" {raw_v:.2f} (15.8->0.0 TPM)", va="center", ha="left",
                      fontsize=7.3, fontweight="bold", color="white")
        elif r["Ligand_Symbol"] in ("Postn", "Mmp3", "Wnt16", "Dlk1", "Gdf10", "Pappa2", "Sost", "Sema3g"):
            x_t = disp_lfc[i] + (0.08 if disp_lfc[i] >= 0 else -0.08)
            ax_a.text(x_t, i, f"{raw_v:+.2f}", va="center", ha="left" if disp_lfc[i] >= 0 else "right",
                      fontsize=7.4, fontweight="bold", color=PALETTE["ink"])

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels(c33_s["Ligand_Symbol"], fontsize=7.6, fontweight="bold", style="italic")
    ax_a.set_xlim(-4.75, 3.65)
    ax_a.set_xlabel("Muscle-Carryover-Adjusted DESeq2 log2FC (Whole Bone, OVXE vs SC)", fontsize=9.2)
    ax_a.set_title("Canonical-33 Polarized Whole-Bone Secretome (20 Up / 13 Down)\n(Macrogen Whole Bone n = 3/grp; 244 DESeq2 DEGs at BH q < 0.05)",
                   fontsize=10.0, pad=10, loc="left")
    despine(ax_a)
    ax_a.text(0.0, -0.15, "All 33 secreted/ECM transcripts pass DESeq2 BH q < 0.05 (~muscle133_z + ovx*alcohol).\n"
                          "Igfbp2 bar truncated at -4.40 (actual -11.84, q=4.0e-9; edgeR QL sensitivity in Extended Data Fig. 1).",
              transform=ax_a.transAxes, fontsize=7.4, color=PALETTE["subink"], va="top")
    add_panel_label(ax_a, "a", x=-0.16, y=1.06, fontsize=15)

    # Panel b: 5-Atlas Rodent Bone scRNA/snRNA Lineage Origin (Exact Consensus_Primary_Lineage -> 17/20 vs 0/13!)
    ax_b = fig.add_subplot(gs[0, 1])
    ct = pd.crosstab(sc["Consensus_Primary_Lineage"], sc["Direction"])
    for col_k in ("Up", "Down"):
        if col_k not in ct.columns:
            ct[col_k] = 0
    # Order so the 3 Periosteal/Osteoblast/Articular-Superficial lineages (11+3+3 = 17/20 Up vs 0/13 Down) sit cleanly at top
    top3 = ["Periosteal / Fibro-Osteoprogenitor", "Osteoblast", "Articular / Superficial Chondrocyte"]
    rest = [x for x in ct.index if x not in top3]
    rest = sorted(rest, key=lambda x: ct.loc[x, "Up"] + ct.loc[x, "Down"])
    ord_lin = rest + list(reversed(top3))
    ct = ct.loc[ord_lin]
    yb = np.arange(len(ct))
    h = 0.36
    ax_b.barh(yb + h/2, ct["Up"].values, height=h, color=PALETTE["red_strong"], edgecolor="black",
              linewidth=1.3, label="OVXE Upregulated (n = 20)")
    ax_b.barh(yb - h/2, ct["Down"].values, height=h, color=PALETTE["blue_main"], edgecolor="black",
              linewidth=1.3, label="OVXE Downregulated (n = 13)")
    ax_b.axhline(len(rest) - 0.5, color=PALETTE["red_strong"], linestyle=":", linewidth=1.4)
    for i, (u, d) in enumerate(zip(ct["Up"].values, ct["Down"].values)):
        if u > 0:
            ax_b.text(u + 0.18, i + h/2, str(int(u)), va="center", ha="left", fontsize=8.3,
                      fontweight="bold", color=PALETTE["red_strong"])
        if d > 0:
            ax_b.text(d + 0.18, i - h/2, str(int(d)), va="center", ha="left", fontsize=8.3,
                      fontweight="bold", color=PALETTE["blue_main"])

    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([s.replace(" / ", "/") for s in ct.index], fontsize=8.2, fontweight="bold")
    ax_b.set_xlim(0, 14.2)
    ax_b.set_xlabel("Number of Canonical-33 Secretome Genes (Top-Assigned Lineage)", fontsize=9.2)
    ax_b.set_title("5-Atlas Rodent Bone scRNA/snRNA Origin (57,994 Cells/Nuclei)\n(Top 3 Surface/Osteo Lineages: 17/20 Up vs 0/13 Down; Fisher p = 9.8e-7)",
                   fontsize=9.8, pad=22, loc="left")
    despine(ax_b)
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.48, 1.075), ncol=2, frameon=False, fontsize=8.2)
    ax_b.text(13.9, len(rest) + 0.8, "17/20 Up\nvs 0/13 Down", ha="right", va="center",
              fontsize=8.3, fontweight="bold", color=PALETTE["red_strong"])
    ax_b.text(0.0, -0.15, "Integrated across GSE280407, GSE343407, GSE341138, GSE128423 & GSE325591.\n"
                          "4-atlas sensitivity check: 14/20 Up vs 4/13 Down (two-sided Fisher p = 0.0377).",
              transform=ax_b.transAxes, fontsize=7.4, color=PALETTE["subink"], va="top")
    add_panel_label(ax_b, "b", x=-0.34, y=1.09, fontsize=15)

    # Panel c: 2x2 Factorial Progression of Top Polarized Whole-Bone Ligands
    ax_c = fig.add_subplot(gs[1, 0])
    key_c = ["Postn", "Wnt16", "Dlk1", "Gdf10", "Cthrc1", "Tgfb1", "Igf1", "Cxcl12", "Pappa2", "Igfbp2"]
    wb_e = eff[eff["Tissue"] == "WholeBone_n12"]
    kc_plot = list(reversed(key_c))
    yc = np.arange(len(kc_plot))
    bw = 0.25

    def get_v(g, con):
        s = wb_e[(wb_e["Gene"] == g) & (wb_e["Contrast"] == con)]
        if len(s) == 0:
            return 0.0, 1.0
        return float(s["DESeq2_log2FC"].iloc[0]), float(s["DESeq2_q"].iloc[0])

    oc_v, se_v, oe_v, oe_q = [], [], [], []
    for g in kc_plot:
        v1, _ = get_v(g, "OVXC_vs_SC")
        v2, _ = get_v(g, "SE_vs_SC")
        v3, q3 = get_v(g, "OVXE_vs_SC")
        oc_v.append(max(v1, -4.2)); se_v.append(max(v2, -4.2))
        oe_v.append(max(v3, -4.2)); oe_q.append(q3)

    ax_c.barh(yc + bw, oc_v, height=bw, color=PALETTE["red_2"], edgecolor="black", linewidth=1.2, label="OVXC vs SC")
    ax_c.barh(yc,      se_v, height=bw, color=PALETTE["blue_secondary"], edgecolor="black", linewidth=1.2, label="SE vs SC")
    ax_c.barh(yc - bw, oe_v, height=bw, color=PALETTE["red_strong"], edgecolor="black", linewidth=1.2, label="OVXE vs SC")
    ax_c.axvline(0, color="black", linestyle="--", linewidth=1.3, zorder=0)
    for i, g in enumerate(kc_plot):
        if oe_q[i] < 0.05:
            x_t = oe_v[i] + (0.08 if oe_v[i] >= 0 else -0.08)
            ax_c.text(x_t, yc[i] - bw, "*", va="center", ha="left" if oe_v[i] >= 0 else "right",
                      fontsize=10.5, fontweight="bold", color=PALETTE["red_strong"])
    ax_c.text(-4.15, 0 - bw, "-11.84*", va="center", ha="left", fontsize=7.4, fontweight="bold", color="white")
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels(kc_plot, fontsize=8.8, fontweight="bold", style="italic")
    ax_c.set_xlim(-4.5, 3.3)
    ax_c.set_xlabel("DESeq2 log2 Fold Change (Whole Bone, n = 3/grp)", fontsize=9.2)
    ax_c.set_title("2x2 Factorial Progression: Periosteal Inhibitory Surge vs Anabolic Loss",
                   fontsize=10.0, pad=22, loc="left")
    despine(ax_c)
    ax_c.legend(loc="upper center", bbox_to_anchor=(0.48, 1.075), ncol=3, frameon=False, fontsize=8.2)
    add_panel_label(ax_c, "c", x=-0.16, y=1.09, fontsize=15)

    # Panel d: Individual-Animal Normalized Counts for 6 Anchor Bone Ligands (2x3 sub-grid)
    sub_d = gridspec.GridSpecFromSubplotSpec(2, 3, subplot_spec=gs[1, 1], wspace=0.40, hspace=0.52)
    wb_a = anim[anim["Tissue"] == "WholeBone_n12"]
    strip_g = [
        ("Postn",  "Postn (x10³)",  1000.0),
        ("Wnt16",  "Wnt16 (cts)",   1.0),
        ("Dlk1",   "Dlk1 (x10³)",   1000.0),
        ("Gdf10",  "Gdf10 (cts)",   1.0),
        ("Pappa2", "Pappa2 (cts)",  1.0),
        ("Igfbp2", "Igfbp2 (cts)",  1.0),
    ]
    grps = ["SC", "SE", "OVXC", "OVXE"]
    for idx, (g, ttl, div) in enumerate(strip_g):
        ax_s = fig.add_subplot(sub_d[idx // 3, idx % 3])
        gdf = wb_a[wb_a["Gene"] == g]
        _, qv = get_v(g, "OVXE_vs_SC")
        for gi, grp in enumerate(grps):
            vals = gdf[gdf["Group"] == grp]["NormalizedCount"].values / div
            jit = np.linspace(-0.16, 0.16, len(vals))
            ax_s.scatter(gi + jit, vals, zorder=4, **group_marker_kwargs(grp, size=52))
            ax_s.plot([gi - 0.28, gi + 0.28], [np.mean(vals), np.mean(vals)], color="black", lw=2.0, zorder=3)
        ymax = max(gdf["NormalizedCount"].max() / div, 1.0)
        ax_s.set_ylim(0, ymax * 1.28)
        ax_s.set_xlim(-0.55, 3.55)
        ax_s.set_xticks(range(4))
        ax_s.set_xticklabels(["SC", "SE", "OC", "OE"], fontsize=8.0, fontweight="bold")
        ax_s.tick_params(axis="y", labelsize=7.8)
        ax_s.set_title(ttl, fontsize=9.0, fontweight="bold", style="italic", loc="left", pad=4)
        despine(ax_s)
        badge = f"q={qv:.1e}" if qv < 0.001 else f"q={qv:.3f}"
        ax_s.text(0.98, 0.96, badge, transform=ax_s.transAxes, ha="right", va="top",
                  fontsize=7.3, fontweight="bold", color=PALETTE["red_strong"])
        if idx == 0:
            add_panel_label(ax_s, "d", x=-0.38, y=1.22, fontsize=15)
            ax_s.text(0.0, 1.24, "Individual-animal whole-bone counts (n = 3/grp)",
                      transform=ax_s.transAxes, fontsize=9.8, fontweight="bold", color=PALETTE["ink"], ha="left")

    finalize_figure(fig, FIG / "Fig2_WholeBone_Secretome_Alteration", formats=("png", "pdf"), dpi=300)


# ==============================================================================
# FIGURE 3: HSC/MYELOID-PRIMED OSTEOCLAST RESORPTION-SKEWED PHENOTYPE
# ==============================================================================
def make_fig3():
    csum = pd.read_csv(ROOT / "Rat_BM_Osteo_OVXE_Reproducibility_2026-11-20/tables/02_Contrast_Candidate_Summary.csv")
    mod7 = pd.read_csv(ROOT / "Rat_Osteoclast_Public_Pseudobulk_vs_Real_2026-11-20/tables/06_Osteoclast_7Modules_Public_vs_Real_Bootstrap.csv")
    key29 = pd.read_csv(ROOT / "Rat_Osteoclast_Public_Pseudobulk_vs_Real_2026-11-20/tables/07_Key29_Mechanistic_Genes_Public_vs_Real.csv")

    fig = plt.figure(figsize=(18.8, 11.4), facecolor="white")
    gs = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.0, 1.10], height_ratios=[1.0, 1.05],
                           wspace=0.32, hspace=0.40)

    # Panel a: >=2-fold Candidate Counts Across 21-Day Ex Vivo Myeloid Osteoclast Contrasts
    ax_a = fig.add_subplot(gs[0, 0])
    keep_c = ["OVXC_vs_SC", "SE_vs_SC", "OVXE_vs_SC", "OVXE_vs_OVXC", "OVXE_vs_SE"]
    sub_c = csum[csum["Contrast"].isin(keep_c)].set_index("Contrast").loc[keep_c]
    xa = np.arange(len(sub_c))
    w = 0.36
    b1 = ax_a.bar(xa - w/2, sub_c["Up_2Fold_BothGe10"], width=w, color=PALETTE["red_strong"],
                  edgecolor="black", linewidth=1.4, label="Upregulated (>=2-fold)")
    b2 = ax_a.bar(xa + w/2, sub_c["Down_2Fold_BothGe10"], width=w, color=PALETTE["blue_main"],
                  edgecolor="black", linewidth=1.4, label="Downregulated (<=0.5-fold)")
    for i, (_, r) in enumerate(sub_c.iterrows()):
        tot = int(r["Total_2Fold_BothGe10"])
        ymax_i = max(r["Up_2Fold_BothGe10"], r["Down_2Fold_BothGe10"])
        ax_a.text(i, ymax_i + 18, f"Total\n{tot}", ha="center", va="bottom",
                  fontsize=8.3, fontweight="bold", color=PALETTE["ink"])
    ax_a.set_xticks(xa)
    ax_a.set_xticklabels(["OVXC\nvs SC", "SE\nvs SC", "OVXE\nvs SC", "OVXE\nvs OVXC", "OVXE\nvs SE"],
                         fontsize=8.8, fontweight="bold")
    ax_a.set_ylim(0, sub_c[["Up_2Fold_BothGe10", "Down_2Fold_BothGe10"]].values.max() * 1.30)
    ax_a.set_ylabel("Genes with >=2-Fold Shift (Both Counts >= 10)", fontsize=9.2)
    ax_a.set_title("21-Day Ex Vivo HSC/Myeloid Osteoclast Remodeling\n(Cell-Autonomous OVXE Imprinting; n = 1 animal/group descriptive)",
                   fontsize=10.0, pad=22, loc="left")
    despine(ax_a)
    ax_a.legend(loc="upper center", bbox_to_anchor=(0.48, 1.075), ncol=2, frameon=False, fontsize=8.3)
    add_panel_label(ax_a, "a", x=-0.16, y=1.09, fontsize=15)

    # Panel b: Hyper-Resorption vs MHC-II Antigen-Presentation Polarization (Key 18 Genes)
    ax_b = fig.add_subplot(gs[0, 1])
    k_show = key29.sort_values("Real_lfc_OVXE_vs_SC", ascending=True).copy()
    k_pick = pd.concat([k_show.head(7), k_show.tail(10)])
    yb = np.arange(len(k_pick))
    h = 0.36
    ax_b.barh(yb + h/2, k_pick["Real_lfc_OVXC_vs_SC"], height=h, color=PALETTE["neutral"],
              edgecolor="black", linewidth=1.2, label="OVXC vs SC (OVX only)")
    ax_b.barh(yb - h/2, k_pick["Real_lfc_OVXE_vs_SC"], height=h,
              color=[PALETTE["red_strong"] if v > 0 else PALETTE["blue_main"] for v in k_pick["Real_lfc_OVXE_vs_SC"]],
              edgecolor="black", linewidth=1.2, label="OVXE vs SC (Two-hit)")
    ax_b.axvline(0, color="black", linestyle="--", linewidth=1.3, zorder=0)
    ax_b.axhline(6.5, color=PALETTE["neutral_dark"], linestyle=":", linewidth=1.1)
    for i, (_, r) in enumerate(k_pick.iterrows()):
        v = r["Real_lfc_OVXE_vs_SC"]
        if abs(v) >= 2.1:
            ax_b.text(v + (0.12 if v >= 0 else -0.12), i - h/2, f"{v:+.2f}", va="center",
                      ha="left" if v >= 0 else "right", fontsize=7.4, fontweight="bold",
                      color=PALETTE["red_strong"] if v > 0 else PALETTE["blue_main"])
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels(k_pick["Gene_Symbol"], fontsize=8.3, fontweight="bold", style="italic")
    ax_b.set_xlim(-5.7, 5.6)
    ax_b.set_xlabel("Ex Vivo Cultured Osteoclast log2 Fold Change (n = 1/grp descriptive)", fontsize=9.2)
    ax_b.set_title("Resorption-Skewed Phenotype: Hyper-Resorption Up vs MHC-II Collapse",
                   fontsize=10.0, pad=22, loc="left")
    despine(ax_b)
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.48, 1.075), ncol=2, frameon=False, fontsize=8.2)
    ax_b.text(-5.55, 12.2, "Hyper-Resorption\n& Fusion Axis\n(OVXE Surge)", ha="left", va="center",
              fontsize=8.2, fontweight="bold", color=PALETTE["red_strong"])
    ax_b.text(5.45, 2.5, "MHC-II Antigen\nPresentation Loss\n(Ex Vivo Collapse)", ha="right", va="center",
              fontsize=8.2, fontweight="bold", color=PALETTE["blue_main"])
    add_panel_label(ax_b, "b", x=-0.16, y=1.09, fontsize=15)

    # Panel c: All 7 Osteoclast Modules (M1-M5 Concordant Surge vs M7 MHC-II Divergence!)
    ax_c = fig.add_subplot(gs[1, 0])
    m7_p = mod7.iloc[::-1].copy().reset_index(drop=True)
    ym = np.arange(len(m7_p))
    bw = 0.25
    ax_c.barh(ym + bw, m7_p["Pub_T1_MatureOC_H1vH0_lfc"], height=bw, color=PALETTE["teal"],
              edgecolor="black", linewidth=1.2, label="GSE343407 H1/H0 Ref.")
    ax_c.barh(ym,      m7_p["Real_OVXC_vs_SC_lfc"], height=bw, color=PALETTE["neutral"],
              edgecolor="black", linewidth=1.2, label="Rat OC: OVXC vs SC")
    ax_c.barh(ym - bw, m7_p["Real_OVXE_vs_SC_lfc"], height=bw, color=PALETTE["red_strong"],
              edgecolor="black", linewidth=1.2, label="Rat OC: OVXE vs SC")
    ax_c.axvline(0, color="black", linestyle="--", linewidth=1.3, zorder=0)
    ax_c.axhline(1.5, color=PALETTE["blue_main"], linestyle=":", linewidth=1.2)
    short_names = {
        "M1_Resorption_Proteases":      "M1: Resorption Proteases (11)",
        "M2_Acidification_ProtonPump":  "M2: Acidification / V-ATPase (14)",
        "M3_Fusion_Podia_Cytoskeleton": "M3: Fusion & Sealing Ring (8)",
        "M4_Iron_OXPHOS_Mevalonate":    "M4: Iron / OXPHOS / Meval. (12)",
        "M5_CellCycle_Proliferation":   "M5: Precursor Cell Cycle (8)",
        "M6_RANK_CSF1R_ITAM_TFs":       "M6: RANK / CSF1R / TFs (11)",
        "M7_MHCII_Osteoimmune_Niche":   "M7: MHC-II Osteoimmune (11)",
    }
    ax_c.set_yticks(ym)
    ax_c.set_yticklabels([short_names.get(c, c) for c in m7_p["Module_Code"]], fontsize=8.3, fontweight="bold")
    ax_c.set_xlim(-3.2, 2.65)
    ax_c.set_xlabel("Module Mean log2 Fold Change", fontsize=9.2)
    ax_c.set_title("M1–M5 Concordant Resorption Surge vs M7 MHC-II Divergence",
                   fontsize=9.9, pad=22, loc="left")
    despine(ax_c)
    ax_c.legend(loc="upper center", bbox_to_anchor=(0.48, 1.075), ncol=3, frameon=False, fontsize=7.8)
    ax_c.text(0.0, -0.17, "52-gene concordance across M1-M5: OVXE/SC Spearman rho = +0.548 (gene-level p = 2.6e-5)\n"
                          "vs OVXC/SC rho = -0.012. M7 MHC-II diverges sharply ex vivo (-2.57 vs +1.61 in vivo ref.).",
              transform=ax_c.transAxes, fontsize=7.4, color=PALETTE["subink"], va="top")
    add_panel_label(ax_c, "c", x=-0.34, y=1.09, fontsize=15)

    # Panel d: Gene-Level Concordance Scatter (Resorption/Metabolic M1-M5 vs Divergent M7 MHC-II!)
    ax_d = fig.add_subplot(gs[1, 1])
    is_mhc = key29["Mechanistic_Class"].str.contains("MHCII", case=False, na=False)
    k_core = key29[~is_mhc]
    k_mhc  = key29[is_mhc]

    ax_d.axhline(0, color=PALETTE["neutral_dark"], linestyle=":", lw=1.1)
    ax_d.axvline(0, color=PALETTE["neutral_dark"], linestyle=":", lw=1.1)
    ax_d.scatter(k_core["Pub_T1_lfc_H1vH0"], k_core["Real_lfc_OVXC_vs_SC"], s=42, marker="o",
                 facecolors="white", edgecolors=PALETTE["neutral_dark"], linewidths=1.3, zorder=2,
                 label="OVXC vs SC (M1–M5 rho = -0.012)")
    ax_d.scatter(k_core["Pub_T1_lfc_H1vH0"], k_core["Real_lfc_OVXE_vs_SC"], s=62, marker="s",
                 facecolors=PALETTE["red_strong"], edgecolors="black", linewidths=1.3, zorder=4,
                 label="OVXE vs SC: Core/Resorp. (rho = +0.548)")
    ax_d.scatter(k_mhc["Pub_T1_lfc_H1vH0"], k_mhc["Real_lfc_OVXE_vs_SC"], s=68, marker="D",
                 facecolors=PALETTE["blue_main"], edgecolors="black", linewidths=1.3, zorder=5,
                 label="OVXE vs SC: M7 MHC-II Collapse")

    # Fit positive trendline strictly on the concordant non-MHCII core genes
    xc_v = k_core["Pub_T1_lfc_H1vH0"].values
    yc_v = k_core["Real_lfc_OVXE_vs_SC"].values
    m_fin = np.isfinite(xc_v) & np.isfinite(yc_v)
    if m_fin.sum() > 2:
        pfit = np.polyfit(xc_v[m_fin], yc_v[m_fin], 1)
        xs = np.linspace(np.nanmin(xc_v), np.nanmax(xc_v), 50)
        ax_d.plot(xs, np.polyval(pfit, xs), color=PALETTE["red_strong"], linestyle="--", lw=1.8, zorder=3)

    lbl_pos = {
        "Car2": (0.15, 0.22), "Acp5": (0.15, 0.20), "Ctsk": (-0.15, 0.24), "Mmp9": (-0.15, -0.35),
        "RT1-Db1": (0.18, -0.25), "Cd74": (-0.18, 0.28), "Ciita": (0.18, 0.18), "Id3": (0.18, 0.12),
    }
    for _, r in key29.iterrows():
        g = r["Gene_Symbol"]
        if g in lbl_pos and np.isfinite(r["Pub_T1_lfc_H1vH0"]) and np.isfinite(r["Real_lfc_OVXE_vs_SC"]):
            dx, dy = lbl_pos[g]
            ax_d.text(r["Pub_T1_lfc_H1vH0"] + dx, r["Real_lfc_OVXE_vs_SC"] + dy,
                      g, fontsize=7.8, fontweight="bold", style="italic",
                      ha="left" if dx > 0 else "right", color=PALETTE["ink"])

    ax_d.set_xlim(-4.3, 10.6)
    ax_d.set_ylim(-5.0, 5.4)
    ax_d.set_xlabel("GSE343407 Mature Hyper-Resorptive Osteoclast Reference (H1/H0 log2FC)", fontsize=9.1)
    ax_d.set_ylabel("Rat 21-Day Ex Vivo Osteoclast log2FC (n = 1/grp)", fontsize=9.1)
    ax_d.set_title("Concordant Hyper-Resorption Axis vs Selective Ex Vivo MHC-II Loss",
                   fontsize=9.9, pad=26, loc="left")
    despine(ax_d)
    ax_d.legend(loc="upper center", bbox_to_anchor=(0.48, 1.115), ncol=2, frameon=False, fontsize=7.6)
    add_panel_label(ax_d, "d", x=-0.16, y=1.12, fontsize=15)

    finalize_figure(fig, FIG / "Fig3_HSC_Primed_Osteoclast_Resorption_Phenotype", formats=("png", "pdf"), dpi=300)


# ==============================================================================
# FIGURE 4: BONE SECRETOME & TA MUSCLE INTERACTION + TA FAP REPROGRAMMING
# ==============================================================================
def make_fig4():
    tpm_ta = pd.read_csv(ROOT / "TA_Muscle_Bone_Secretome_Reaudit_2026-11-20/tables/01a_Canonical33_Bone_vs_TA_TPM_Origin.csv")
    nn_ta  = pd.read_csv(ROOT / "TA_Muscle_Bone_Secretome_Reaudit_2026-11-20/tables/01b_Why_Global_NicheNet_Missed_TA_Diagnosis.csv")
    go_ta  = pd.read_csv(ROOT / "Nature_Metabolism_Manuscript_2026-12-03/Statistical_Revision_2026-12-09/supplementary/TA_GO_7305_terms.csv")
    pairs  = pd.read_csv(ROOT / "TA_Muscle_Bone_Secretome_Reaudit_2026-11-20/tables/02_TA_OVXE_DEGs_BoneSecretome_Candidates_Ranked.csv")
    ta_fap = pd.read_csv(ROOT / "TA_FAP_TierA_StateAudit_2026-12-10/tables/02_TA_FAP_Niche_DESeq2_edgeR_2x2.csv")
    ta_rat = pd.read_csv(ROOT / "TA_FAP_TierA_StateAudit_2026-12-10/tables/03_TA_PerFAP_DenominatorFree_StateRatios_2x2.csv")

    fig = plt.figure(figsize=(19.5, 12.6), facecolor="white")
    gs = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.05, 1.08], height_ratios=[1.0, 1.05],
                           wspace=0.32, hspace=0.42)

    # Panel a: Bone vs TA TPM Enrichment (22/33) & Signed NicheNet Target Screen
    ax_a = fig.add_subplot(gs[0, 0])
    nn24 = nn_ta[nn_ta["Signed_2Sided_Min_BH_q"].notna()].copy()
    nn24["NegLog10Q"] = -np.log10(np.clip(nn24["Signed_2Sided_Min_BH_q"], 1e-10, 1.0))
    nn24 = nn24.sort_values("NegLog10Q", ascending=True).tail(14)
    ya = np.arange(len(nn24))
    cols_a = [PALETTE["red_strong"] if q < 0.05 else PALETTE["blue_secondary"] for q in nn24["Signed_2Sided_Min_BH_q"]]
    ax_a.barh(ya, nn24["NegLog10Q"], height=0.68, color=cols_a, edgecolor="black", linewidth=1.3, zorder=3)
    ax_a.axvline(-np.log10(0.05), color=PALETTE["red_strong"], linestyle="--", linewidth=1.5, zorder=1)
    ax_a.text(-np.log10(0.05) + 0.06, 0.4, "BH q = 0.05", fontsize=7.8, fontweight="bold",
              color=PALETTE["red_strong"], rotation=90, va="bottom")
    for i, (_, r) in enumerate(nn24.iterrows()):
        rat_tpm = r["BM_over_TA_TPM_Ratio"]
        tag = f"q={r['Signed_2Sided_Min_BH_q']:.4f}*" if r["Signed_2Sided_Min_BH_q"] < 0.05 else f"Bone/TA {rat_tpm:.0f}x" if rat_tpm >= 2 else f"Bone/TA {rat_tpm:.1f}x"
        ax_a.text(r["NegLog10Q"] + 0.06, i, tag, va="center", ha="left",
                  fontsize=7.6, fontweight="bold" if r["Signed_2Sided_Min_BH_q"] < 0.05 else "normal",
                  color=PALETTE["red_strong"] if r["Signed_2Sided_Min_BH_q"] < 0.05 else PALETTE["subink"])
    ax_a.set_yticks(ya)
    ax_a.set_yticklabels(nn24["Ligand_or_Axis"], fontsize=8.4, fontweight="bold", style="italic")
    ax_a.set_xlim(0, 4.1)
    ax_a.set_xlabel("-log10(Signed NicheNet Target-Set BH q across 24 Ligands)", fontsize=9.1)
    ax_a.set_title("Bone-to-TA Signed NicheNet Screen (22/33 Ligands Bone-Enriched >=1.5x)\n(Postn q = 0.00133; Macrogen TA DESeq2 = 931 OVXE/SC DEGs)",
                   fontsize=9.9, pad=10, loc="left")
    despine(ax_a)
    add_panel_label(ax_a, "a", x=-0.18, y=1.07, fontsize=15)

    # Panel b: TA 84 Ligand-Linked Genes Canonical Biological GO Pathways (Full 7,305-Term BH)
    ax_b = fig.add_subplot(gs[0, 1])
    bio_pat = "transforming growth factor beta receptor superfamily|SMAD binding|muscle organ development|extracellular matrix organization|myoblast differentiation|autophagosome|Notch signaling|response to insulin|BMP signaling|striated muscle"
    go_bio = go_ta[(go_ta["q_LR84"] < 0.05) & (go_ta["Description"].str.contains(bio_pat, case=False, na=False))].sort_values("q_LR84", ascending=True)
    # Deduplicate overlapping muscle terms cleanly to show 9 diverse mechanistic pathways
    go_s = go_bio.drop_duplicates("Description").head(10).iloc[::-1].copy()
    yb = np.arange(len(go_s))
    nlq = -np.log10(np.clip(go_s["q_LR84"].values, 1e-12, 1.0))
    cols_b = [PALETTE["blue_main"] if q < 0.05 else PALETTE["neutral"] for q in go_s["q_LR84"]]
    ax_b.barh(yb, nlq, height=0.66, color=cols_b, edgecolor="black", linewidth=1.3, zorder=3)
    ax_b.axvline(-np.log10(0.05), color=PALETTE["red_strong"], linestyle="--", linewidth=1.4, zorder=1)
    for i, (_, r) in enumerate(go_s.iterrows()):
        ax_b.text(nlq[i] + 0.08, i, f"{r['Fold_LR84']:.1f}x (n={int(r['Overlap_LR84'])})",
                  va="center", ha="left", fontsize=7.8, fontweight="bold", color=PALETTE["ink"])
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([d[:38] + ("..." if len(d) > 38 else "") for d in go_s["Description"]], fontsize=8.2, fontweight="bold")
    ax_b.set_xlim(0, max(nlq) * 1.35)
    ax_b.set_xlabel("-log10(BH q-value across all 7,305 eligible GO terms)", fontsize=9.1)
    ax_b.set_title("Ligand-Linked TA Pathway Enrichment (84 Receptor/Target DEGs)\n(TGF-beta/SMAD, Muscle Development, ECM, Myoblast, Notch & Insulin)",
                   fontsize=9.8, pad=10, loc="left")
    despine(ax_b)
    add_panel_label(ax_b, "b", x=-0.36, y=1.07, fontsize=15)

    # Panel c: Same-Rat (n = 10 SNP-Matched) Bone-to-TA Local-Adjusted Partial Correlations
    ax_c = fig.add_subplot(gs[1, 0])
    p_nc = pairs[pairs["Is_Clock_Gene"] == False].copy() if "Is_Clock_Gene" in pairs.columns else pairs.copy()
    p_top = p_nc[p_nc["CtrlLocal_BH_q"] < 0.05].sort_values("CtrlLocalLig_p", ascending=True).head(12).iloc[::-1].copy()
    yc = np.arange(len(p_top))
    r_loc = p_top["CtrlLocalLig_r"].values
    r_grp = p_top["WithinGrp_r"].values
    cols_c = [PALETTE["red_strong"] if v > 0 else PALETTE["blue_main"] for v in r_loc]
    ax_c.barh(yc, r_loc, height=0.62, color=cols_c, edgecolor="black", linewidth=1.3, zorder=3,
              label="Local-TA-adjusted partial r (BH q<0.05; 55/225 pairs)")
    ax_c.scatter(r_grp, yc, marker="D", s=44, facecolors=PALETTE["highlight"], edgecolors="black",
                 linewidths=1.2, zorder=5, label="Within-group sensitivity r (0 BH; df=6)")
    ax_c.axvline(0, color="black", linestyle="--", linewidth=1.3, zorder=0)
    for i, (_, r) in enumerate(p_top.iterrows()):
        v = r["CtrlLocalLig_r"]
        ax_c.text(v + (0.04 if v >= 0 else -0.04), i, f"{v:+.2f}", va="center",
                  ha="left" if v >= 0 else "right", fontsize=7.6, fontweight="bold", color=PALETTE["ink"])
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([f"{r['Bone_Ligand']} -> {r['TA_DEG']}" for _, r in p_top.iterrows()],
                         fontsize=8.3, fontweight="bold", style="italic")
    ax_c.set_xlim(-1.18, 1.18)
    ax_c.set_xlabel("Same-Rat Partial Pearson r (n = 10 SNP-Matched Bone–TA Rats)", fontsize=9.1)
    ax_c.set_title("Same-Rat Bone-to-TA Coupling (55 Non-Clock Pairs at Local-Adj BH q < 0.05)",
                   fontsize=9.9, pad=22, loc="left")
    despine(ax_c)
    ax_c.legend(loc="upper center", bbox_to_anchor=(0.48, 1.075), ncol=2, frameon=False, fontsize=7.6)
    add_panel_label(ax_c, "c", x=-0.24, y=1.09, fontsize=15)

    # Panel d: TA Niche & Denominator-Free Per-FAP Reprogramming (DESeq2 Tier A)
    ax_d = fig.add_subplot(gs[1, 1])
    fap_show = ["Sfrp2", "Col6a6", "Sfrp4", "Fap", "Col14a1", "Pdgfra", "Acta2", "Pparg", "Dgat2", "Sdc4", "Myod1"]
    f_es = ta_fap[(ta_fap["Contrast"] == "OVXE_vs_SC") & (ta_fap["Gene"].isin(fap_show))].set_index("Gene").loc[fap_show].iloc[::-1]
    r_p3 = ta_rat[(ta_rat["Denominator"] == "PanFAP3_Pdgfra_Cd34_Dcn") & (ta_rat["Contrast"] == "OVXE_vs_SC")].set_index("Gene")
    yd = np.arange(len(f_es))

    cols_d = []
    for g, r in f_es.iterrows():
        if r["DESeq2_q"] < 0.05:
            cols_d.append(PALETTE["red_strong"] if r["DESeq2_log2FC"] > 0 else PALETTE["blue_main"])
        elif r["DESeq2_p"] < 0.05:
            cols_d.append(PALETTE["red_1"] if r["DESeq2_log2FC"] > 0 else PALETTE["blue_light"])
        else:
            cols_d.append(PALETTE["neutral"])

    ax_d.barh(yd, f_es["DESeq2_log2FC"], height=0.64, color=cols_d, edgecolor="black", linewidth=1.3, zorder=3,
              label="TA DESeq2 log2FC (OVXE vs SC)")
    ax_d.axvline(0, color="black", linestyle="--", linewidth=1.3, zorder=0)

    # Overlay diamond for Per-FAP PanFAP3-normalized shift where available
    plotted_leg = False
    for i, (g, r) in enumerate(f_es.iterrows()):
        if g in r_p3.index:
            rv = r_p3.loc[g, "Delta_Log2Ratio"]
            rq = r_p3.loc[g, "BH_q_WithinContrast_m20"]
            ax_d.scatter([rv], [i], marker="D", s=46,
                         facecolors=PALETTE["highlight"] if rq < 0.05 else "white",
                         edgecolors="black", linewidths=1.3, zorder=5,
                         label="Per-FAP ratio Δlog2(Gene/PanFAP3)" if not plotted_leg else None)
            plotted_leg = True
        qv = r["DESeq2_q"]
        v = r["DESeq2_log2FC"]
        if qv < 0.05:
            extra = " (ratio q=0.029*)" if g == "Sfrp2" else ""
            lbl = (f"q={qv:.1e}*{extra}" if qv < 0.001 else f"q={qv:.3f}*")
            ax_d.text(v + (0.10 if v >= 0 else -0.10), i, lbl, va="center",
                      ha="left" if v >= 0 else "right", fontsize=7.6, fontweight="bold",
                      color=PALETTE["red_strong"] if v > 0 else PALETTE["blue_main"])
        elif g in ("Pdgfra", "Acta2", "Pparg"):
            ax_d.text(max(v, 0) + 0.10, i, "NS (flat)", va="center", ha="left",
                      fontsize=7.5, color=PALETTE["neutral_dark"])

    ax_d.set_yticks(yd)
    ax_d.set_yticklabels(f_es.index, fontsize=8.6, fontweight="bold", style="italic")
    ax_d.set_xlim(-2.25, 4.35)
    ax_d.set_xlabel("DESeq2 log2FC & Per-FAP Ratio Shift (Macrogen TA, OVXE vs SC)", fontsize=9.1)
    ax_d.set_title("TA FAP Reprogramming vs MuSC Suppression (No Pan-FAP/IMAT Expansion)",
                   fontsize=9.9, pad=22, loc="left")
    despine(ax_d)
    ax_d.legend(loc="upper center", bbox_to_anchor=(0.48, 1.075), ncol=2, frameon=False, fontsize=7.8)
    ax_d.text(0.0, -0.17, "Sfrp2/Col6a6/Fap rise additively without Pdgfra/Pparg/Acta2 increase; Sfrp2/PanFAP3 (+2.30, BH q=0.029)\n"
                          "survives myofiber-atrophy denominator control (Sfrp2 vs Myod1 rho=-0.85; cell-of-origin FACS pending).",
              transform=ax_d.transAxes, fontsize=7.4, color=PALETTE["subink"], va="top")
    add_panel_label(ax_d, "d", x=-0.16, y=1.09, fontsize=15)

    finalize_figure(fig, FIG / "Fig4_Bone_Secretome_TA_Muscle_and_FAP_Interaction", formats=("png", "pdf"), dpi=300)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("Done generating Main Figs 1-4 in:", FIG)
