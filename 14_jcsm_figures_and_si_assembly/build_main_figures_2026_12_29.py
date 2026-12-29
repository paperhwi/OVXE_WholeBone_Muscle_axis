"""
build_main_figures_2026_12_29.py
Builds the fully audited & upgraded 2026-12-29 Main Figures (Figs. 1-8, exact 174.0 mm width,
<=6 panels a-f per figure, 600 dpi RGB LZW TIFF + editable vector PDFs + Review Preview PDF):
  - Fig 1, 3: Clean 12/28 600-dpi LZW TIFFs carried forward directly.
  - Fig 2 (REDESIGNED a-f, 174 x 251 mm): Secretion-first + Isoform-dominance & Cross-organ Postn proof:
      * a (FIRST): All 33 muscle-adjusted whole-bone secretion-related DEGs (20 up, 13 down; Postn & Dlk1 spotlighted)
      * b: Unadjusted DESeq2 individual-rat counts for 6 flagship secreted DEGs (with muscle-adjusted q values)
      * c: Primary bone cell-of-origin (5-atlas consensus, 17/20 vs 0/13, Periosteal / Fibro-OB fixed)
      * d: Cross-species replication across 4 whole-bone cohorts (Cohen's d)
      * e (END): Whole-bone secreted-isoform dominance — Postn PN4 (85.4 ± 4.5%) & Dlk1 cleavable Ex5 (93.7 ± 8.5%)
      * f (END): Cross-organ Postn comparison (Bone vs TA vs clean vWAT vs Liver) — PN4 isoform share & single-molecule phasing (top) + actual SC vs OVXE secretable PN4-TPM expression levels & osteolytic protease niche (bottom)
  - Fig 4 (UPGRADED a-f, 174 x 238 mm): Vector 4a-d + PROMOTED:
      * e: TA composition-adjusted DESeq2 (Primary vs +Mouse FAP % vs +Rat Fast Type II %)
      * f: TA upstream TF regulators (CollecTRI) & replicated FAO/mitophagy DEGs
  - Fig 5 (UPGRADED a-f, 174 x 231 mm): Overlap-fixed 5a-f + integrated bone-proximity Postn sub-panels:
      * c (bottom): NicheNet Postn target Z-score across 5 muscles (TA +3.00/+4.91 vs Femoral -1.53/-0.97)
      * d (bottom): Local muscle Postn expression by bone proximity (shaft TA/Femoral down vs non-shaft up; rho = -0.95)
  - Fig 6 (UPGRADED a-f, 174 x 243 mm): Vector 6a-d + PROMOTED:
      * e: vWAT signalling & TF reversal (PROGENy JAK-STAT/NF-kB & CollecTRI TFs)
      * f: vWAT cell-composition independence (0/6 snRNA shifts & CompPC1-adjusted DESeq2)
  - Fig 7 (Restored audited 12/28 6-panel a-f, 174 x 223 mm): Visium spatial maps (a), 20 periportal/pericentral genes with CAMERA q = 0.056/0.344 (b, c), and original Zone 1/3 graphs (d: Visium 9-layer curves, e: 11-rat Zone Z-score ANOVA, f: cross-contrast Zone 1/3 check). Cross-duration trajectories/WDA priming live cleanly in Fig. S19 and hepatic snRNA periportal expansion in Fig. S18d.
  - Fig 8: Fixed vector PDF (118 hepatokines w/ Hyal1, monotonic labels, Panel g purged).
"""
from __future__ import annotations

from io import BytesIO
from pathlib import Path
import sys
from zipfile import ZipFile, ZIP_DEFLATED

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator
import numpy as np
import pandas as pd
from PIL import Image
import pymupdf as fitz

SCRIPTS_DIR = Path(__file__).resolve().parent
OUT_ROOT = SCRIPTS_DIR.parent
JCSM_ROOT = OUT_ROOT.parent
PROJECT = JCSM_ROOT.parents[1]

SRC_1228_ZIP = JCSM_ROOT / "jcsm_limits_post_validation_scenario/JCSM_Figures_1-8_600dpi_TIFF.zip"
SRC_FIG2_PDF = JCSM_ROOT / "primary_analysis_reconciled_scenario/Figure_2_Primary_Analysis.pdf"
SRC_FIG4_PDF = JCSM_ROOT / "revision_audit_2026-12-27/main_figures/Fig4_KJH_2026-12-27_Audited_NoPig.pdf"
SRC_FIG5_PDF = JCSM_ROOT / "revision_audit_2026-12-27/main_figures/Fig5_KJH_2026-12-27_Audited_NoPig.pdf"
SRC_FIG6_PDF = JCSM_ROOT / "revision_audit_2026-12-27/main_figures/Fig6_KJH_2026-12-27_Audited_NoPig.pdf"
SRC_FIG7_PDF = JCSM_ROOT / "revision_audit_2026-12-27/main_figures/Fig7_KJH_2026-12-27_Audited_NoPig.pdf"
SRC_FIG8_PDF = JCSM_ROOT / "primary_analysis_reconciled_scenario/Figure_8_Primary_Analysis.pdf"
HEP118_CSV = Path(r"C:\Users\scott\.gemini\antigravity\brain\c5e5ba1e-3c14-4c51-8570-5c9ac2c803f7\scratch\liver_n11_primary_118_hepatokines.csv")

ADD_TAB = OUT_ROOT / "additional_analyses_2026-12-29/tables"
OUT_FIGS = OUT_ROOT / "figures_main"
OUT_FIGS.mkdir(parents=True, exist_ok=True)
OUT_ZIP = OUT_ROOT / "JCSM_Figures_1-8_2026-12-29_600dpi_TIFF.zip"
OUT_PREVIEW = OUT_ROOT / "JCSM_Figures_1-8_2026-12-29_Review_Preview.pdf"

sys.path.insert(0, str(PROJECT / ".agents/skills/scientific-figure-making/scripts"))
from figures4papers_style import FigureStyle, PALETTE, apply_publication_style, despine

ARIAL = "C:/Windows/Fonts/arial.ttf"
ARIAL_BOLD = "C:/Windows/Fonts/arialbd.ttf"

INK = "#151B20"
MUTED = "#4A5B65"
NAVY = PALETTE["blue_main"]
BLUE = PALETTE["blue_secondary"]
RED = PALETTE["red_strong"]
PINK = PALETTE["red_2"]
TEAL = PALETTE["teal"]
AMBER = PALETTE["amber"]
VIOLET = PALETTE["violet"]
GRAY = PALETTE["neutral"]

W_PT = 493.23  # exact 174.0 mm


def init_panel_style(font_size: float = 8.0):
    apply_publication_style(FigureStyle(font_size=font_size, axes_linewidth=1.15, tick_length=3.2, lang="en", dpi=300))
    mpl.rcParams.update({
        "axes.unicode_minus": True,
        "mathtext.fontset": "dejavusans",
        "axes.labelweight": "normal",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def fig_to_fitz(fig: plt.Figure) -> fitz.Document:
    buf = BytesIO()
    fig.savefig(buf, format="pdf", facecolor="white")
    plt.close(fig)
    return fitz.open(stream=buf.getvalue(), filetype="pdf")


def render_pdf_to_600dpi_tiff_and_qa_png(pdf_path: Path, tif_path: Path, png_path: Path):
    with fitz.open(pdf_path) as doc:
        pg = doc[0]
        pix = pg.get_pixmap(dpi=600, alpha=False)
        img = Image.frombytes("RGB", (pix.width, pix.height), pix.samples)
        img.save(tif_path, compression="tiff_lzw", dpi=(600, 600))
        pix_qa = pg.get_pixmap(dpi=300, alpha=False)
        pix_qa.save(png_path)
    print(f"  Rendered {tif_path.name}: {img.size[0]}x{img.size[1]} px @ 600 dpi ({img.size[0]/600*25.4:.1f} x {img.size[1]/600*25.4:.1f} mm)")


# ==============================================================================
# REDESIGNED FIG 2 (a-f, 174.0 x 251.5 mm):
#   a: All 33 muscle-adjusted whole-bone secretion-related DEGs (FIRST!)
#   b: Individual-rat unadjusted DESeq2 counts (6 flagship secreted DEGs)
#   c: Primary lineage (5-atlas consensus, Fibro-OB fixed)
#   d: Cross-species replication (4 whole-bone cohorts)
#   e: Whole-bone Postn PN4 & Dlk1 cleavable Ex5 isoform dominance (END!)
#   f: Cross-organ Postn PN4 share, phasing & OVXE-surge/protease specificity (END!)
# ==============================================================================
def build_fig2() -> Path:
    out_pdf = OUT_FIGS / "Fig2_2026-12-29.pdf"
    base_doc = fitz.open(SRC_FIG2_PDF)
    bpg = base_doc[0]

    # 1) Export old Fig 2a (4-cohort 33-factor scRNA heatmap, y=0..372) cleanly for Fig S1e BEFORE redacting!
    s1e_doc = fitz.open()
    s1e_pg = s1e_doc.new_page(width=W_PT, height=372.0)
    s1e_pg.show_pdf_page(fitz.Rect(0, 0, W_PT, 372.0), base_doc, 0, clip=fitz.Rect(0, 0, W_PT, 372.0))
    s1e_pg.add_redact_annot(fitz.Rect(0.5, 0.0, 10.5, 14.0), fill=(1, 1, 1), cross_out=False)
    s1e_pg.apply_redactions(images=0, graphics=0, text=0)
    s1e_pg.insert_font(fontname="F4PArialBold", fontfile=ARIAL_BOLD)
    s1e_pg.insert_text((1.6, 10.2), "e", fontsize=10.5, fontname="F4PArialBold", color=(0, 0, 0))
    s1e_png = OUT_ROOT / "additional_analyses_2026-12-29/figures/FigS1e_4Cohort_33Factor_Heatmap_300dpi.png"
    s1e_png.parent.mkdir(parents=True, exist_ok=True)
    s1e_pg.get_pixmap(dpi=300, alpha=False).save(s1e_png)
    s1e_doc.close()

    # 2) Cleanly redact old Panel a heatmap (purge off-clip XObjects!), Fibro-OP, old b/c/d letters & Panel d title
    bpg.add_redact_annot(fitz.Rect(0.0, 0.0, W_PT, 373.5), fill=(1, 1, 1), cross_out=False)
    bpg.add_redact_annot(fitz.Rect(17.5, 401.8, 81.8, 411.2), fill=(1, 1, 1), cross_out=False)
    bpg.add_redact_annot(fitz.Rect(1.5, 374.5, 11.5, 388.5), fill=(1, 1, 1), cross_out=False)    # old 'b' -> 'c'
    bpg.add_redact_annot(fitz.Rect(218.5, 383.5, 228.5, 398.5), fill=(1, 1, 1), cross_out=False) # old 'c' -> 'd'
    bpg.add_redact_annot(fitz.Rect(2.0, 560.5, 12.0, 574.0), fill=(1, 1, 1), cross_out=False)    # old 'd' -> 'b'
    bpg.add_redact_annot(fitz.Rect(22.5, 562.0, 320.0, 573.5), fill=(1, 1, 1), cross_out=False)
    bpg.apply_redactions(images=0, graphics=0, text=0)
    bpg.insert_font(fontname="F4PArial", fontfile=ARIAL)
    bpg.insert_font(fontname="F4PArialBold", fontfile=ARIAL_BOLD)
    txt_ob = "Periosteal / Fibro-OB"
    tw = fitz.Font(fontfile=ARIAL).text_length(txt_ob, fontsize=6.70)
    bpg.insert_text((80.80 - tw, 408.85), txt_ob, fontsize=6.70, fontname="F4PArial", color=(0, 0, 0))
    bpg.insert_text((2.86, 385.10), "c", fontsize=11.0, fontname="F4PArialBold", color=(0, 0, 0))
    bpg.insert_text((220.37, 394.60), "d", fontsize=11.0, fontname="F4PArialBold", color=(0, 0, 0))
    bpg.insert_text((3.95, 570.50), "b", fontsize=11.0, fontname="F4PArialBold", color=(0, 0, 0))
    bpg.insert_text((23.18, 570.48), "Unadjusted DESeq2 counts by rat; muscle-adjusted OVXE vs SC q values",
                    fontsize=8.10, fontname="F4PArialBold", color=(0, 0, 0))

    # 3) Build Row 1 (Panel a — ALL 33 muscle-adjusted whole-bone secretion-related DEGs): 493.23 x 232 pt
    init_panel_style(font_size=7.6)
    c33 = pd.read_csv(PROJECT / "outputs/WholeBone_scRNAseq_CellOrigin_2026-11-19/tables/Canonical33_Consensus_CellOrigin_Master.csv")
    up20 = c33[c33["Direction"] == "Up"].sort_values("Bulk_WholeBone_log2FC", ascending=True).reset_index(drop=True)
    dn13 = c33[c33["Direction"] == "Down"].sort_values("Bulk_WholeBone_log2FC", ascending=True).reset_index(drop=True)

    def fdr_stars(q: float) -> str:
        if q < 0.001: return "***"
        if q < 0.01:  return "**"
        return "*"

    H_ROW1 = 232.0
    fig1 = plt.figure(figsize=(W_PT / 72.0, H_ROW1 / 72.0), facecolor="white")
    gs1 = fig1.add_gridspec(1, 2, width_ratios=[1.12, 0.96], wspace=0.22, left=0.102, right=0.895, top=0.862, bottom=0.138)

    # Panel a (left): 20 Increased secreted/ECM DEGs
    ax_a1 = fig1.add_subplot(gs1[0, 0])
    y_up = np.arange(len(up20))
    v_up = up20["Bulk_WholeBone_log2FC"].values
    g_up = up20["Gene_Symbol"].values
    q_up = up20["Bulk_WholeBone_FDR_q"].values
    spot_up = {"Postn", "Dlk1"}
    cols_up = ["#8B1A1A" if g in spot_up else RED for g in g_up]
    lws_up = [1.25 if g in spot_up else 0.72 for g in g_up]
    bars_up = ax_a1.barh(y_up, v_up, height=0.72, color=cols_up, edgecolor="black")
    for b, lw in zip(bars_up, lws_up):
        b.set_linewidth(lw)
    ax_a1.axvline(0, color="black", lw=0.95)
    for yi, (g, v, q) in enumerate(zip(g_up, v_up, q_up)):
        st = fdr_stars(q)
        lbl_txt = f"+{v:.2f}{st}"
        if g == "Postn":
            lbl_txt += " (PN4 85%)"
        elif g == "Dlk1":
            lbl_txt += " (Ex5 94%)"
        ax_a1.text(v + 0.07, yi, lbl_txt, va="center", ha="left",
                   fontsize=6.45 if g in spot_up else 6.15,
                   fontweight="bold" if g in spot_up else "normal",
                   color="#7F1D1D" if g in spot_up else INK)
    ax_a1.set_yticks(y_up)
    ax_a1.set_yticklabels([r"$\mathit{" + g + r"}$" for g in g_up], fontsize=6.8)
    for tick_lbl, g in zip(ax_a1.get_yticklabels(), g_up):
        if g in spot_up:
            tick_lbl.set_fontweight("bold")
            tick_lbl.set_color("#7F1D1D")
    ax_a1.set_xlim(0, 5.15)
    ax_a1.set_ylim(-0.7, len(up20) - 0.3)
    ax_a1.xaxis.set_major_locator(FixedLocator([0, 1, 2, 3, 4, 5]))
    ax_a1.set_xlabel(r"Muscle-adjusted OVXE/SC log$_2$FC", fontsize=7.4, fontweight="bold")
    ax_a1.set_title("Increased secreted / ECM DEGs (20/33; q < 0.05)", loc="left", fontsize=7.7, fontweight="bold", pad=5, color="#7F1D1D")
    despine(ax_a1)
    ax_a1.tick_params(axis="x", labelsize=7.0)
    ax_a1.tick_params(axis="y", length=2.4, pad=2.2)

    # Panel a (right): 13 Decreased secreted/ECM DEGs (with clean axis-break for Igfbp2 -11.84***)
    ax_a2 = fig1.add_subplot(gs1[0, 1])
    dn13_ord = dn13.sort_values("Bulk_WholeBone_log2FC", ascending=True).reset_index(drop=True)
    y_dn = np.arange(len(dn13_ord))
    v_dn_raw = dn13_ord["Bulk_WholeBone_log2FC"].values
    v_dn_plot = np.where(v_dn_raw < -3.0, -3.15, v_dn_raw)
    g_dn = dn13_ord["Gene_Symbol"].values
    q_dn = dn13_ord["Bulk_WholeBone_FDR_q"].values
    cols_dn = ["#0A3366" if g == "Igfbp2" else NAVY for g in g_dn]
    ax_a2.barh(y_dn, v_dn_plot, height=0.68, color=cols_dn, edgecolor="black", lw=0.78)
    ax_a2.axvline(0, color="black", lw=0.95)
    bx = -2.45
    ax_a2.plot([bx - 0.09, bx + 0.03], [-0.38, 0.38], color="white", lw=3.2, zorder=5)
    ax_a2.plot([bx - 0.13, bx - 0.01], [-0.38, 0.38], color="black", lw=0.95, zorder=6)
    ax_a2.plot([bx - 0.03, bx + 0.09], [-0.38, 0.38], color="black", lw=0.95, zorder=6)
    for yi, (g, vr, vp, q) in enumerate(zip(g_dn, v_dn_raw, v_dn_plot, q_dn)):
        st = fdr_stars(q)
        ax_a2.text(vp - 0.07, yi, f"{vr:.2f}{st}", va="center", ha="right",
                   fontsize=6.55 if g == "Igfbp2" else 6.3,
                   fontweight="bold" if g == "Igfbp2" else "normal",
                   color="#0A3366" if g == "Igfbp2" else INK)
    ax_a2.set_yticks(y_dn)
    ax_a2.set_yticklabels([r"$\mathit{" + g + r"}$" for g in g_dn], fontsize=7.0)
    ax_a2.yaxis.tick_right()
    ax_a2.spines["left"].set_visible(False)
    ax_a2.spines["right"].set_visible(True)
    ax_a2.spines["right"].set_linewidth(1.15)
    ax_a2.spines["top"].set_visible(False)
    ax_a2.set_xlim(-4.35, 0.0)
    ax_a2.set_ylim(-0.7, len(dn13_ord) - 0.3)
    ax_a2.xaxis.set_major_locator(FixedLocator([-3, -2, -1, 0]))
    ax_a2.set_xticklabels(["//−12", "−2", "−1", "0"], fontsize=7.0)
    ax_a2.set_xlabel(r"Muscle-adjusted OVXE/SC log$_2$FC", fontsize=7.4, fontweight="bold")
    ax_a2.set_title("Decreased secreted / ECM DEGs (13/33)", loc="left", fontsize=7.6, fontweight="bold", pad=5, color=NAVY)
    ax_a2.tick_params(axis="x", labelsize=7.0)
    ax_a2.tick_params(axis="y", length=2.4, pad=2.4)
    fig1.text(0.008, 0.945, "a", fontsize=11.0, fontweight="bold", va="top", ha="left", color="black")
    fig1.text(0.042, 0.942, "Whole-bone muscle-adjusted secretion-related DEGs (n = 33; DESeq2 OVXE vs SC, *q<0.05, **q<0.01, ***q<0.001)",
              fontsize=7.75, fontweight="bold", va="top", ha="left", color=INK)
    row1_doc = fig_to_fitz(fig1)

    # 4) Build Row 4 (Panels e & f — Bone Postn PN4 / Dlk1 Ex5 dominance & Cross-organ Postn specificity): 493.23 x 226 pt
    init_panel_style(font_size=7.6)
    iso_sum = pd.read_csv(ADD_TAB / "10a_MultiOrgan_Postn_Dlk1_Isoform_Summary.csv").set_index("Organ")
    iso_rat = pd.read_csv(ADD_TAB / "10c_MultiOrgan_Postn_PerRat_PN4_TPM.csv")

    H_ROW4 = 228.0
    fig4 = plt.figure(figsize=(W_PT / 72.0, H_ROW4 / 72.0), facecolor="white")
    gs4 = fig4.add_gridspec(1, 2, width_ratios=[0.94, 1.18], wspace=0.28, left=0.095, right=0.978, top=0.895, bottom=0.132)
    gs_e = gs4[0, 0].subgridspec(2, 1, hspace=0.58, height_ratios=[1.0, 1.0])
    gs_f = gs4[0, 1].subgridspec(2, 1, hspace=0.58, height_ratios=[1.04, 1.0])

    grp_ord = ["SC", "SE", "OVXC", "OVXE"]
    grp_cols = {"SC": BLUE, "SE": TEAL, "OVXC": AMBER, "OVXE": RED}
    bone_r = iso_rat[iso_rat["organ"] == "WholeBone"]

    # Panel e-top: Whole-bone Postn PN4 (ΔEx17/ΔEx21) % across SC, SE, OVXC, OVXE
    ax_e1 = fig4.add_subplot(gs_e[0, 0])
    means_p = [bone_r[bone_r["group"] == g]["pn4_ind_pct"].mean() for g in grp_ord]
    xg = np.arange(4)
    ax_e1.bar(xg, means_p, width=0.58, color=[grp_cols[g] for g in grp_ord], edgecolor="black", lw=0.95, alpha=0.85, zorder=2)
    for gi, g in enumerate(grp_ord):
        vals = bone_r[bone_r["group"] == g]["pn4_ind_pct"].values
        jit = np.linspace(-0.13, 0.13, len(vals))
        ax_e1.scatter(gi + jit, vals, s=22, color="white", edgecolor="black", lw=0.9, zorder=4)
        ax_e1.text(gi, max(vals) + 4.5, f"{means_p[gi]:.1f}%", ha="center", va="bottom", fontsize=6.6, fontweight="bold", color=INK)
    ax_e1.axhline(50, color="#6B7280", ls="--", lw=0.85, zorder=1)
    ax_e1.text(0.03, 0.12, "Bone mean 85.4 ± 4.5%\n(0/24 full-length PN1)", transform=ax_e1.transAxes,
               fontsize=6.5, fontweight="bold", color="#7F1D1D", va="bottom", ha="left",
               bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#D1D5DB", alpha=0.90, lw=0.6))
    ax_e1.set_xticks(xg); ax_e1.set_xticklabels(grp_ord, fontsize=7.0, fontweight="bold")
    ax_e1.set_ylim(0, 118); ax_e1.yaxis.set_major_locator(FixedLocator([0, 25, 50, 75, 100]))
    ax_e1.set_ylabel("PN4 share (%)", fontsize=7.2, fontweight="bold")
    ax_e1.set_title(r"Whole-bone $\mathit{Postn}$ secreted PN4 ($\Delta$Ex17/21)", loc="left", fontsize=7.55, fontweight="bold", pad=5)
    despine(ax_e1); ax_e1.tick_params(labelsize=6.9)

    # Panel e-bottom: Whole-bone Dlk1 ADAM17-cleavable Ex5 (DLK1-A) % across SC, SE, OVXC, OVXE
    ax_e2 = fig4.add_subplot(gs_e[1, 0])
    means_d = [bone_r[bone_r["group"] == g]["dlk1_cleavable_pct"].mean() for g in grp_ord]
    ax_e2.bar(xg, means_d, width=0.58, color=[grp_cols[g] for g in grp_ord], edgecolor="black", lw=0.95, alpha=0.85, zorder=2)
    for gi, g in enumerate(grp_ord):
        vals = bone_r[bone_r["group"] == g]["dlk1_cleavable_pct"].values
        jit = np.linspace(-0.13, 0.13, len(vals))
        ax_e2.scatter(gi + jit, vals, s=22, color="white", edgecolor="black", lw=0.9, zorder=4)
        ax_e2.text(gi, max(vals) + 4.5, f"{means_d[gi]:.1f}%", ha="center", va="bottom", fontsize=6.6, fontweight="bold", color=INK)
    ax_e2.axhline(50, color="#6B7280", ls="--", lw=0.85, zorder=1)
    ax_e2.text(0.03, 0.12, "Bone mean 93.7 ± 8.5%\n(med. 100%; Adam17 102 TPM)", transform=ax_e2.transAxes,
               fontsize=6.4, fontweight="bold", color=NAVY, va="bottom", ha="left",
               bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#D1D5DB", alpha=0.90, lw=0.6))
    ax_e2.set_xticks(xg); ax_e2.set_xticklabels(grp_ord, fontsize=7.0, fontweight="bold")
    ax_e2.set_ylim(0, 118); ax_e2.yaxis.set_major_locator(FixedLocator([0, 25, 50, 75, 100]))
    ax_e2.set_ylabel("Cleavable Ex5 (%)", fontsize=7.2, fontweight="bold")
    ax_e2.set_title(r"Whole-bone $\mathit{Dlk1}$ ADAM17-cleavable Ex5", loc="left", fontsize=7.55, fontweight="bold", pad=5)
    despine(ax_e2); ax_e2.tick_params(labelsize=6.9)

    # Panel f-top: Cross-Organ Postn PN4 Isoform Share & Single-Molecule Phasing (Bone vs TA vs vWAT vs Liver)
    ax_f1 = fig4.add_subplot(gs_f[0, 0])
    org_keys = ["WholeBone", "TA", "vWAT", "Liver"]
    org_lbls = ["Whole Bone\n(n = 12)", "TA Muscle\n(n = 12)", "Clean vWAT\n(n = 8)", "Liver\n(n = 11)"]
    org_cols = [RED, BLUE, AMBER, GRAY]
    xo = np.arange(4)
    for oi, (ok, col) in enumerate(zip(org_keys, org_cols)):
        if ok == "Liver":
            ax_f1.bar(oi, 14.0, width=0.58, facecolor="#F3F4F6", edgecolor="#9CA3AF", hatch="///", lw=0.8, zorder=2)
            ax_f1.text(oi, 18.0, "ND\n(0 TPM)", ha="center", va="bottom", fontsize=6.5, fontweight="bold", color=MUTED)
        else:
            vals = iso_rat[iso_rat["organ"] == ok]["pn4_ind_pct"].dropna().values
            mn = float(np.mean(vals))
            ax_f1.bar(oi, mn, width=0.58, color=col, edgecolor="black", lw=0.95, alpha=0.86, zorder=2)
            jit = np.linspace(-0.18, 0.18, len(vals))
            ax_f1.scatter(oi + jit, vals, s=16, color="white", edgecolor="black", lw=0.75, zorder=4)
            ph_txt = {
                "WholeBone": f"{mn:.1f}%\n(0/24 PN1)",
                "TA":        f"{mn:.1f}%\n(6/9 PN1)",
                "vWAT":      f"{mn:.1f}%\n(0/66 PN1)",
            }[ok]
            y_txt = 84.5 if ok == "TA" else (96.5 if ok == "WholeBone" else 99.5)
            ax_f1.text(oi, y_txt, ph_txt, ha="center", va="bottom", fontsize=6.2,
                       fontweight="bold" if ok in ("WholeBone", "TA") else "normal",
                       color="#7F1D1D" if ok == "WholeBone" else (NAVY if ok == "TA" else INK))
    ax_f1.plot([0, 0, 1, 1], [120.5, 125.0, 125.0, 120.5], color="black", lw=0.95)
    ax_f1.text(0.5, 126.0, r"$P = 4.7 \times 10^{-5}$", ha="center", va="bottom", fontsize=6.55, fontweight="bold", color=INK)
    ax_f1.axhline(50, color="#6B7280", ls="--", lw=0.8, zorder=1)
    ax_f1.set_xticks(xo); ax_f1.set_xticklabels(org_lbls, fontsize=6.6, fontweight="bold")
    ax_f1.set_ylim(0, 144); ax_f1.yaxis.set_major_locator(FixedLocator([0, 25, 50, 75, 100]))
    ax_f1.set_ylabel("PN4 share (%)", fontsize=7.2, fontweight="bold")
    ax_f1.set_title(r"Cross-organ $\mathit{Postn}$ PN4 share & phasing", loc="left", fontsize=7.55, fontweight="bold", pad=5)
    despine(ax_f1); ax_f1.tick_params(labelsize=6.8)

    # Panel f-bottom: Actual secretable Postn PN4-TPM (SC vs OVXE) & osteolytic protease niche across all 4 organs!
    ax_f2 = fig4.add_subplot(gs_f[1, 0])
    sc_cols = ["#F4B6B2", "#A9CBE8", "#F7D98C", "#E5E7EB"]
    oe_cols = [RED, NAVY, AMBER, GRAY]
    bw = 0.34
    for oi, ok in enumerate(org_keys):
        row = iso_sum.loc[ok]
        prot_sum = row["Ctsk_TPM"] + row["Mmp13_TPM"] + row["Mmp9_TPM"] + row["Phex_TPM"]
        if ok == "Liver":
            ax_f2.bar(oi, 78.0, width=0.58, facecolor="#F3F4F6", edgecolor="#9CA3AF", hatch="///", lw=0.8, zorder=2)
            ax_f2.text(oi, 96.0, f"ND (0 TPM)\nProt. {prot_sum:.1f}", ha="center", va="bottom",
                       fontsize=5.9, style="italic", color=MUTED)
        else:
            sub_o = iso_rat[iso_rat["organ"] == ok]
            v_sc = sub_o[sub_o["group"] == "SC"]["pn4_tpm"].values
            v_oe = sub_o[sub_o["group"] == "OVXE"]["pn4_tpm"].values
            m_sc, m_oe = float(np.mean(v_sc)), float(np.mean(v_oe))
            ax_f2.bar(oi - bw/2, m_sc, width=bw, color=sc_cols[oi], edgecolor="black", lw=0.85, hatch="///", zorder=2,
                      label="SC" if oi == 0 else None)
            ax_f2.bar(oi + bw/2, m_oe, width=bw, color=oe_cols[oi], edgecolor="black", lw=0.95, zorder=2,
                      label="OVXE" if oi == 0 else None)
            j_sc = np.linspace(-0.07, 0.07, len(v_sc)) if len(v_sc) > 1 else np.array([0.0])
            j_oe = np.linspace(-0.07, 0.07, len(v_oe)) if len(v_oe) > 1 else np.array([0.0])
            ax_f2.scatter(oi - bw/2 + j_sc, v_sc, s=13, color="white", edgecolor="black", lw=0.7, zorder=4)
            ax_f2.scatter(oi + bw/2 + j_oe, v_oe, s=13, color="white", edgecolor="black", lw=0.7, zorder=4)
            if ok == "WholeBone":
                lbl_top = f"33→175 (+5.3×)\n+2.61** | Prot. 1,254"
                ax_f2.text(oi + 0.05, max(v_oe) + 32.0, lbl_top, ha="center", va="bottom",
                           fontsize=5.85, fontweight="bold", color="#7F1D1D")
            elif ok == "TA":
                lbl_top = f"15→9 (NS)\n−0.40 | Prot. {prot_sum:.1f}"
                ax_f2.text(oi, max(max(v_sc), max(v_oe)) + 36.0, lbl_top, ha="center", va="bottom",
                           fontsize=5.8, color=NAVY)
            else:  # vWAT
                lbl_top = f"612→568 (flat)\n−0.06 NS | Prot. {prot_sum:.1f}"
                ax_f2.text(oi, max(max(v_sc), max(v_oe)) + 30.0, lbl_top, ha="center", va="bottom",
                           fontsize=5.8, color=INK)
    ax_f2.set_xticks(xo); ax_f2.set_xticklabels(org_lbls, fontsize=6.4, fontweight="bold")
    ax_f2.set_ylim(0, 935)
    ax_f2.yaxis.set_major_locator(FixedLocator([0, 200, 400, 600, 800]))
    ax_f2.set_ylabel("Secreted PN4-TPM", fontsize=7.0, fontweight="bold")
    ax_f2.set_title(r"Actual PN4-TPM (SC vs OVXE) & osteolytic proteases", loc="left", fontsize=7.35, fontweight="bold", pad=5)
    from matplotlib.patches import Patch
    leg_h = [
        Patch(facecolor="#E5E7EB", edgecolor="black", hatch="///", lw=0.75, label="SC"),
        Patch(facecolor="#4B5563", edgecolor="black", lw=0.75, label="OVXE"),
    ]
    ax_f2.legend(handles=leg_h, loc="upper left", frameon=False, ncol=2, fontsize=6.2, handlelength=1.1, columnspacing=0.7, handletextpad=0.3)
    despine(ax_f2); ax_f2.tick_params(labelsize=6.7)

    fig4.text(0.008, 0.962, "e", fontsize=11.0, fontweight="bold", va="top", ha="left", color="black")
    fig4.text(0.472, 0.962, "f", fontsize=11.0, fontweight="bold", va="top", ha="left", color="black")
    row4_doc = fig_to_fitz(fig4)

    # 5) Assemble single crisp 493.23 x 722 pt (174.0 x 254.7 mm) page with razor-sharp left-column alignment (a, b, c, e)
    H_TOT = 722.0
    out_doc = fitz.open()
    pg = out_doc.new_page(width=W_PT, height=H_TOT)
    pg.show_pdf_page(fitz.Rect(0, 0, W_PT, H_ROW1), row1_doc, 0)

    sc_b = 0.965
    wb = W_PT * sc_b; xob = 1.5
    yb0 = H_ROW1 + 1.0
    hb = 104.0 * sc_b
    pg.show_pdf_page(fitz.Rect(xob, yb0, xob + wb, yb0 + hb), base_doc, 0, clip=fitz.Rect(0, 560.0, W_PT, 664.0))

    sc_cd = 0.875
    wcd = W_PT * sc_cd; xocd = 2.0
    ycd0 = yb0 + hb + 1.5
    hcd = 184.0 * sc_cd
    pg.show_pdf_page(fitz.Rect(xocd, ycd0, xocd + wcd, ycd0 + hcd), base_doc, 0, clip=fitz.Rect(0, 374.0, W_PT, 558.0))

    yef0 = ycd0 + hcd + 0.5
    pg.show_pdf_page(fitz.Rect(0, yef0, W_PT, yef0 + H_ROW4), row4_doc, 0)

    out_doc.save(out_pdf, garbage=4, deflate=True)
    out_doc.close(); base_doc.close(); row1_doc.close(); row4_doc.close()
    render_pdf_to_600dpi_tiff_and_qa_png(out_pdf, OUT_FIGS / "Fig2.tif", OUT_FIGS / "Fig2_QA.png")
    return out_pdf


# ==============================================================================
# UPGRADED FIG 4 (a-f, 174.0 x 238.5 mm): Bone-TA Coupling + Deconv + TFs/FAO
# ==============================================================================
def build_fig4() -> Path:
    out_pdf = OUT_FIGS / "Fig4_2026-12-29.pdf"
    init_panel_style(font_size=7.9)
    fgen = pd.read_csv(ADD_TAB / "08f_4Organ_FlagshipGenes_CompAdjusted_DESeq2.csv")
    fspec = pd.read_csv(ADD_TAB / "08g_Targeted_TA_FAP_and_Liver_HSC_DESeq2.csv")
    tf = pd.read_csv(ADD_TAB / "01_CollecTRI_4Organ_4Contrasts_ULM.csv")
    m7 = pd.read_csv(ADD_TAB / "07d_Mitonuclear_KeyGenes_DESeq2.csv")

    H_ROW = 168.0
    fig = plt.figure(figsize=(W_PT / 72.0, H_ROW / 72.0), facecolor="white")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.12, 1.0], wspace=0.35, left=0.10, right=0.975, top=0.85, bottom=0.20)

    # Panel e: TA Flagship Genes — Primary vs Mouse FAP % adj vs Rat Fast Type II % adj
    ax_e = fig.add_subplot(gs[0, 0])
    ta_ord = ["Sfrp2", "Pla2g2c", "Col6a6", "Fap", "Bnip3", "Dgat2", "Sdc4", "Myod1", "Fndc5", "Wnt16"][::-1]
    ta_b = fgen[(fgen["Run"] == "TA_n12") & (fgen["Gene_Symbol"].isin(ta_ord))].set_index("Gene_Symbol").loc[ta_ord]
    ta_fap = fspec[(fspec["Organ"] == "TA_n12") & (fspec["Gene_Symbol"].isin(ta_ord))].set_index("Gene_Symbol").loc[ta_ord]
    y = np.arange(len(ta_ord))
    h = 0.27
    ax_e.barh(y + h, ta_b["Base_LFC"], height=h, color=NAVY, edgecolor="black", lw=0.65, label="Primary DESeq2")
    ax_e.barh(y,     ta_fap["log2FoldChange"], height=h, color=TEAL, edgecolor="black", lw=0.65, label="+ FAP % adj")
    ax_e.barh(y - h, ta_b["FocalAdj_LFC"], height=h, color=AMBER, edgecolor="black", lw=0.65, label="+ Fast II % adj")
    ax_e.axvline(0, color="black", lw=0.85)
    for yi, g in enumerate(ta_ord):
        if ta_fap.loc[g, "padj"] < 0.05:
            v = ta_fap.loc[g, "log2FoldChange"]
            ax_e.text(v + (0.09 if v >= 0 else -0.09), yi, "*", va="center", ha="left" if v >= 0 else "right", fontsize=7.6, fontweight="bold", color=TEAL)
        if ta_b.loc[g, "FocalAdj_FDR"] < 0.05:
            v = ta_b.loc[g, "FocalAdj_LFC"]
            ax_e.text(v + (0.09 if v >= 0 else -0.09), yi - h, "*", va="center", ha="left" if v >= 0 else "right", fontsize=7.6, fontweight="bold", color=RED)
    ax_e.set_yticks(y)
    ax_e.set_yticklabels([r"$\mathit{" + g + r"}$" for g in ta_ord], fontsize=7.3)
    ax_e.set_xlim(-3.9, 3.25)
    ax_e.xaxis.set_major_locator(FixedLocator([-3, -2, -1, 0, 1, 2, 3]))
    ax_e.set_xlabel(r"TA OVXE/SC log$_2$FC (*FDR < 0.05 adj)", fontsize=7.5, fontweight="bold")
    ax_e.set_title("TA composition-adjusted DESeq2", loc="left", fontsize=8.2, fontweight="bold", pad=6)
    ax_e.legend(loc="lower right", frameon=False, fontsize=6.7, handlelength=1.2)
    ax_e.text(-0.20, 1.06, "e", transform=ax_e.transAxes, fontsize=10.5, fontweight="bold", va="bottom", ha="left")
    despine(ax_e)
    ax_e.tick_params(labelsize=7.2)

    # Panel f: TA Upstream TF Regulons (CollecTRI) & Replicated FAO/Mitophagy DEGs (two stacked sub-axes!)
    gs_f = gs[0, 1].subgridspec(2, 1, hspace=0.58, height_ratios=[1.0, 1.05])

    ax_f1 = fig.add_subplot(gs_f[0, 0])
    tfs_ta = [
        ("Mef2a", float(tf[(tf["Organ"]=="TA_n12")&(tf["Contrast"]=="OVXE_vs_SC")&(tf["TF"]=="Mef2a")]["ULM_t"].iloc[0])),
        ("Myc",   float(tf[(tf["Organ"]=="TA_n12")&(tf["Contrast"]=="OVXE_vs_SC")&(tf["TF"]=="Myc")]["ULM_t"].iloc[0])),
        ("Foxo3", float(tf[(tf["Organ"]=="TA_n12")&(tf["Contrast"]=="OVXE_vs_SC")&(tf["TF"]=="Foxo3")]["ULM_t"].iloc[0])),
        ("Atf6",  float(tf[(tf["Organ"]=="TA_n12")&(tf["Contrast"]=="OVXE_vs_SC")&(tf["TF"]=="Atf6")]["ULM_t"].iloc[0])),
        ("Nfe2l2†", float(tf[(tf["Organ"]=="TA_n12")&(tf["Contrast"]=="OVXE_vs_OVXC")&(tf["TF"]=="Nfe2l2")]["ULM_t"].iloc[0])),
    ][::-1]
    yf1 = np.arange(len(tfs_ta))
    vf1 = [x[1] for x in tfs_ta]
    cf1 = [AMBER if "†" in x[0] else NAVY for x in tfs_ta]
    ax_f1.barh(yf1, vf1, height=0.66, color=cf1, edgecolor="black", lw=0.75)
    ax_f1.axvline(0, color="black", lw=0.8)
    for yi, v in enumerate(vf1):
        ax_f1.text(v - 0.14, yi, f"{v:+.2f}*", va="center", ha="right", fontsize=6.7, fontweight="bold", color=INK)
    ax_f1.set_yticks(yf1)
    ax_f1.set_yticklabels([x[0] for x in tfs_ta], fontsize=7.0)
    ax_f1.set_xlim(-6.2, 0.5)
    ax_f1.xaxis.set_major_locator(FixedLocator([-6, -4, -2, 0]))
    ax_f1.set_xlabel("CollecTRI ULM t (*FDR < 0.05; †OE/OC)", fontsize=6.9, fontweight="bold")
    ax_f1.set_title("TA upstream TF regulons & FAO genes", loc="left", fontsize=8.2, fontweight="bold", pad=5)
    ax_f1.text(-0.26, 1.12, "f", transform=ax_f1.transAxes, fontsize=10.5, fontweight="bold", va="bottom", ha="left")
    despine(ax_f1)
    ax_f1.tick_params(labelsize=6.9)

    ax_f2 = fig.add_subplot(gs_f[1, 0])
    fao_g = ["Ppara", "Bnip3", "Echs1", "Ehhadh", "Cpt1b", "Acox1"][::-1]
    m7_s = m7[(m7["Organ"] == "TA_n12") & (m7["Contrast"] == "OVXE_vs_SC") & (m7["Gene_Symbol"].isin(fao_g))].set_index("Gene_Symbol").loc[fao_g]
    yf2 = np.arange(len(fao_g))
    vf2 = m7_s["log2FoldChange"].values
    ax_f2.barh(yf2, vf2, height=0.66, color=TEAL, edgecolor="black", lw=0.75)
    ax_f2.axvline(0, color="black", lw=0.8)
    for yi, v in enumerate(vf2):
        ax_f2.text(v - 0.03, yi, f"{v:+.2f}*", va="center", ha="right", fontsize=6.6, color=INK)
    ax_f2.set_yticks(yf2)
    ax_f2.set_yticklabels([r"$\mathit{" + g + r"}$" for g in fao_g], fontsize=7.0)
    ax_f2.set_xlim(-1.32, 0.12)
    ax_f2.xaxis.set_major_locator(FixedLocator([-1.2, -0.8, -0.4, 0.0]))
    ax_f2.set_xlabel(r"Replicated TA FAO/mitophagy log$_2$FC (*FDR < 0.05)", fontsize=6.9, fontweight="bold")
    despine(ax_f2)
    ax_f2.tick_params(labelsize=6.9)

    row3_doc = fig_to_fitz(fig)

    src4 = fitz.open(SRC_FIG4_PDF)
    H_TOP = src4[0].rect.height  # 504.0 pt
    out_doc = fitz.open()
    pg = out_doc.new_page(width=W_PT, height=H_TOP + H_ROW + 4.0)
    pg.show_pdf_page(fitz.Rect(0, 0, W_PT, H_TOP), src4, 0)
    pg.show_pdf_page(fitz.Rect(0, H_TOP + 4.0, W_PT, H_TOP + 4.0 + H_ROW), row3_doc, 0)
    out_doc.save(out_pdf, garbage=4, deflate=True)
    out_doc.close(); src4.close(); row3_doc.close()
    render_pdf_to_600dpi_tiff_and_qa_png(out_pdf, OUT_FIGS / "Fig4.tif", OUT_FIGS / "Fig4_QA.png")
    return out_pdf


# ==============================================================================
# UPGRADED FIG 5 (a-f, 174.0 x 232.4 mm):
#   Overlap-fixed 5a-f PLUS bone-proximity Postn sub-panels integrated under c & d:
#     * c (bottom): NicheNet Postn target Z across 5 muscles (TA vs Femoral divergence)
#     * d (bottom): Local muscle Postn OVXE/OVXC & OVXE/SC by bone proximity (rho = -0.95)
# ==============================================================================
def build_fig5() -> Path:
    out_pdf = OUT_FIGS / "Fig5_2026-12-29.pdf"
    base5 = fitz.open(SRC_FIG5_PDF)
    pg = base5[0]
    # 1) Panel b: erase original stacked marker & colliding labels
    pg.add_redact_annot(fitz.Rect(304.3, 42.1, 312.8, 50.2), fill=(1, 1, 1), cross_out=False)
    pg.apply_redactions(images=0, graphics=2, text=0)
    pg.add_redact_annot(fitz.Rect(281.5, 31.8, 335.5, 41.6), fill=(1, 1, 1), cross_out=False)
    pg.add_redact_annot(fitz.Rect(291.5, 51.4, 325.2, 61.2), fill=(1, 1, 1), cross_out=False)
    # 2) Panel e: erase -1.53 text only (preserve bottom black spine at y=505.0!)
    pg.add_redact_annot(fitz.Rect(57.0, 486.0, 67.4, 504.4), fill=(1, 1, 1), cross_out=False)
    # 3) Panel f: erase +0.46 text only (preserve pink Total Cer bar border at x=459.7, y=418.8!)
    pg.add_redact_annot(fitz.Rect(443.6, 411.0, 465.2, 421.2), fill=(1, 1, 1), cross_out=False)
    pg.apply_redactions(images=0, graphics=0, text=0)

    teal_col = (0.12, 0.43, 0.42)
    gold_fill = (0.85, 0.61, 0.15)
    gold_txt = (0.54, 0.37, 0.0)
    amber_txt = (0.55, 0.38, 0.0)
    purple_txt = (0.60, 0.30, 0.56)

    sh = pg.new_shape()
    sh.draw_circle(fitz.Point(308.96, 46.56), 5.15)
    sh.finish(color=teal_col, fill=None, width=1.35)

    cx, cy = 308.49, 46.09
    r_out, r_in = 3.55, 1.50
    pts = []
    for k in range(10):
        ang = -np.pi / 2 + k * np.pi / 5
        rad = r_out if k % 2 == 0 else r_in
        pts.append(fitz.Point(cx + rad * np.cos(ang), cy + rad * np.sin(ang)))
    sh.draw_polyline(pts + [pts[0]])
    sh.finish(color=(0, 0, 0), fill=gold_fill, width=0.58, closePath=True)

    sh.draw_line(fitz.Point(311.6, 43.2), fitz.Point(320.2, 37.2))
    sh.finish(color=gold_txt, width=0.65)
    sh.draw_line(fitz.Point(314.3, 47.4), fitz.Point(320.2, 48.8))
    sh.finish(color=teal_col, width=0.65)
    sh.commit()

    pg.insert_font(fontname="F4PArialBold", fontfile=ARIAL_BOLD)
    pg.insert_text((322.0, 38.6), "Ref. TA (n = 3)", fontsize=6.8, fontname="F4PArialBold", color=gold_txt)
    pg.insert_text((322.0, 50.6), "Gastroc*", fontsize=6.9, fontname="F4PArialBold", color=teal_col)
    pg.insert_text((78.5, 483.8), "-1.53", fontsize=7.0, fontname="F4PArialBold", color=amber_txt, rotate=90)
    pg.insert_text((442.8, 416.2), "+0.46", fontsize=7.0, fontname="F4PArialBold", color=purple_txt)

    # Build crisp vector sub-row under c & d (122 pt):
    #   Left (under c): NicheNet Postn target Z (OVXE/SC & OVXC/SC) — TA vs Femoral divergence!
    #   Right (under d): Local muscle Postn (OVXE/OVXC & OVXE/SC) ordered by Bone Proximity (rho = -0.95)!
    init_panel_style(font_size=7.6)
    p5m = pd.read_csv(ADD_TAB / "10e_FiveMuscle_BoneProximity_Postn_Audit.csv").set_index("Muscle")

    H_SUB = 122.0
    fig5s = plt.figure(figsize=(W_PT / 72.0, H_SUB / 72.0), facecolor="white")
    gs5 = fig5s.add_gridspec(1, 2, width_ratios=[1.0, 1.0], wspace=0.34, left=0.132, right=0.978, top=0.81, bottom=0.22)

    # Sub-panel under c: NicheNet Postn target Z (OVXE/SC vs OVXC/SC) across 5 muscles
    ax_c2 = fig5s.add_subplot(gs5[0, 0])
    ord_c = ["Femoral", "Gastroc", "EDL", "Soleus", "TA"]
    lbl_c = ["Femoral (shaft)", "Gastroc*", "EDL", "Soleus", "TA (shaft)"]
    yc = np.arange(5)
    hc = 0.34
    z_oe = [float(p5m.loc[m, "Postn_NicheNet_Z_OESC"]) for m in ord_c]
    z_oc = [float(p5m.loc[m, "Postn_NicheNet_Z_OCSC"]) for m in ord_c]
    ax_c2.barh(yc + hc/2, z_oe, height=hc, color=RED, edgecolor="black", lw=0.75, label="OVXE/SC")
    ax_c2.barh(yc - hc/2, z_oc, height=hc, color=AMBER, edgecolor="black", lw=0.75, label="OVXC/SC")
    ax_c2.axvline(0, color="black", lw=0.9)
    for yi, (voe, voc) in enumerate(zip(z_oe, z_oc)):
        ax_c2.text(voe + (0.14 if voe >= 0 else -0.14), yi + hc/2, f"{voe:+.2f}",
                   va="center", ha="left" if voe >= 0 else "right", fontsize=6.15,
                   fontweight="bold" if yi in (0, 4) else "normal",
                   color="#7F1D1D" if yi == 4 else INK)
        if yi == 4:
            ax_c2.text(voc + 0.14, yi - hc/2, f"{voc:+.2f}", va="center", ha="left",
                       fontsize=6.05, fontweight="bold", color="#92400E")
    ax_c2.set_yticks(yc); ax_c2.set_yticklabels(lbl_c, fontsize=6.8, fontweight="bold")
    ax_c2.get_yticklabels()[4].set_color("#7F1D1D")
    ax_c2.get_yticklabels()[0].set_color(VIOLET)
    ax_c2.set_xlim(-2.95, 6.25)
    ax_c2.xaxis.set_major_locator(FixedLocator([-2, 0, 2, 4]))
    ax_c2.set_xlabel(r"NicheNet $\mathit{Postn}$ target Z ($\mathit{Myh4}$ $\rho$=−0.80)", fontsize=6.8, fontweight="bold")
    ax_c2.set_title(r"Divergent $\mathit{Postn}$ targets: TA vs Femoral", loc="left", fontsize=7.6, fontweight="bold", pad=5)
    ax_c2.legend(loc="lower right", frameon=False, fontsize=6.2, handlelength=1.1, labelspacing=0.2)
    despine(ax_c2); ax_c2.tick_params(labelsize=6.7)

    # Sub-panel under d: Local muscle Postn expression by Bone Proximity (OVXE/OVXC zero-batch & OVXE/SC)
    ax_d2 = fig5s.add_subplot(gs5[0, 1])
    ord_d = ["Femoral", "TA", "Soleus", "EDL", "Gastroc"]
    lbl_d = ["Femoral (R3)", "TA (R3)", "Soleus (R2)", "EDL (R2)", "Gastroc* (R1)"]
    yd = np.arange(5)
    lp_2h = [float(p5m.loc[m, "LocalPostn_OEOC_l2FC"]) for m in ord_d]
    lp_oe = [float(p5m.loc[m, "LocalPostn_OESC_l2FC"]) for m in ord_d]
    cols_2h = [RED if m in ("TA", "Femoral") else NAVY for m in ord_d]
    cols_oe = ["#F4B6B2" if m in ("TA", "Femoral") else "#9DC3E6" for m in ord_d]
    ax_d2.barh(yd + hc/2, lp_2h, height=hc, color=cols_2h, edgecolor="black", lw=0.75, label="OVXE/OVXC")
    ax_d2.barh(yd - hc/2, lp_oe, height=hc, color=cols_oe, edgecolor="black", lw=0.75, hatch="///", label="OVXE/SC")
    ax_d2.axvline(0, color="black", lw=0.9)
    ax_d2.axhline(1.5, color="#6B7280", ls="--", lw=0.8)
    for yi, v2 in enumerate(lp_2h):
        ax_d2.text(v2 + (0.09 if v2 >= 0 else -0.09), yi + hc/2, f"{v2:+.2f}",
                   va="center", ha="left" if v2 >= 0 else "right", fontsize=6.2,
                   fontweight="bold", color="#7F1D1D" if yi <= 1 else NAVY)
    ax_d2.set_yticks(yd); ax_d2.set_yticklabels(lbl_d, fontsize=6.8, fontweight="bold")
    ax_d2.get_yticklabels()[0].set_color("#7F1D1D")
    ax_d2.get_yticklabels()[1].set_color("#7F1D1D")
    ax_d2.set_xlim(-2.75, 2.85)
    ax_d2.xaxis.set_major_locator(FixedLocator([-2, -1, 0, 1, 2]))
    ax_d2.set_xlabel(r"Local muscle $\mathit{Postn}$ log$_2$FC (prox. $\rho$=−0.95)", fontsize=6.8, fontweight="bold")
    ax_d2.set_title(r"Local $\mathit{Postn}$ by bone proximity (R3 shaft ↓)", loc="left", fontsize=7.55, fontweight="bold", pad=5)
    from matplotlib.patches import Patch
    leg_d = [
        Patch(facecolor="#4B5563", edgecolor="black", lw=0.7, label="OE/OC"),
        Patch(facecolor="#D1D5DB", edgecolor="black", hatch="///", lw=0.7, label="OE/SC"),
    ]
    ax_d2.legend(handles=leg_d, loc="lower right", frameon=False, fontsize=6.1, handlelength=1.1, labelspacing=0.2)
    despine(ax_d2); ax_d2.tick_params(labelsize=6.7)

    sub5_doc = fig_to_fitz(fig5s)

    # Assemble clean 493.23 x 659 pt (174.0 x 232.5 mm) Fig 5 with 0 hidden duplicate text!
    H5_TOT = 178.0 + 175.5 + H_SUB + 179.3 + 6.0
    out_doc = fitz.open()
    out_pg = out_doc.new_page(width=W_PT, height=H5_TOT)

    def _clean_band(src_d: fitz.Document, y0: float, y1: float) -> fitz.Document:
        tmp = fitz.open()
        tmp.insert_pdf(src_d, from_page=0, to_page=0)
        tp = tmp[0]
        if y0 > 0:
            tp.add_redact_annot(fitz.Rect(0, 0, W_PT, y0), fill=(1, 1, 1), cross_out=False)
        if y1 < tp.rect.height:
            tp.add_redact_annot(fitz.Rect(0, y1, W_PT, tp.rect.height), fill=(1, 1, 1), cross_out=False)
        tp.apply_redactions(images=0, graphics=0, text=0)
        return tmp

    b_top = _clean_band(base5, 0.0, 178.0)
    b_mid = _clean_band(base5, 178.0, 353.5)
    b_bot = _clean_band(base5, 353.5, 532.8)

    out_pg.show_pdf_page(fitz.Rect(0, 0.0, W_PT, 178.0), b_top, 0, clip=fitz.Rect(0, 0.0, W_PT, 178.0))
    out_pg.show_pdf_page(fitz.Rect(0, 178.0, W_PT, 353.5), b_mid, 0, clip=fitz.Rect(0, 178.0, W_PT, 353.5))
    out_pg.show_pdf_page(fitz.Rect(0, 355.5, W_PT, 355.5 + H_SUB), sub5_doc, 0)
    out_pg.show_pdf_page(fitz.Rect(0, 359.5 + H_SUB, W_PT, 359.5 + H_SUB + 179.3), b_bot, 0, clip=fitz.Rect(0, 353.5, W_PT, 532.8))

    out_doc.save(out_pdf, garbage=4, deflate=True)
    for d_ in (out_doc, base5, sub5_doc, b_top, b_mid, b_bot):
        d_.close()
    render_pdf_to_600dpi_tiff_and_qa_png(out_pdf, OUT_FIGS / "Fig5.tif", OUT_FIGS / "Fig5_QA.png")
    return out_pdf


# ==============================================================================
# UPGRADED FIG 6 (a-f, 174.0 x 243.0 mm): Serum/vWAT + Signalling/TF Reversal + Comp Independence
# ==============================================================================
def build_fig6() -> Path:
    out_pdf = OUT_FIGS / "Fig6_2026-12-29.pdf"
    init_panel_style(font_size=7.9)
    p5 = pd.read_csv(ADD_TAB / "02_PROGENy_top500_4Organ_4Contrasts_MLM.csv")
    tf = pd.read_csv(ADD_TAB / "01_CollecTRI_4Organ_4Contrasts_ULM.csv")
    fgen = pd.read_csv(ADD_TAB / "08f_4Organ_FlagshipGenes_CompAdjusted_DESeq2.csv")

    H_ROW = 152.0
    fig = plt.figure(figsize=(W_PT / 72.0, H_ROW / 72.0), facecolor="white")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.04, 1.05], wspace=0.38, left=0.14, right=0.975, top=0.84, bottom=0.22)

    # Panel e: vWAT Signalling & TF Reversal (PROGENy JAK-STAT / NF-kB & CollecTRI TFs)
    ax_e = fig.add_subplot(gs[0, 0])
    items_e = [
        ("JAK-STAT (OC/SC)", float(p5[(p5["Organ"]=="vWAT_n8")&(p5["Contrast"]=="OVXC_vs_SC")&(p5["Pathway"]=="JAK-STAT")]["MLM_t"].iloc[0]), RED),
        ("JAK-STAT (OE/OC)", float(p5[(p5["Organ"]=="vWAT_n8")&(p5["Contrast"]=="OVXE_vs_OVXC")&(p5["Pathway"]=="JAK-STAT")]["MLM_t"].iloc[0]), TEAL),
        ("JAK-STAT (OE/SC)", float(p5[(p5["Organ"]=="vWAT_n8")&(p5["Contrast"]=="OVXE_vs_SC")&(p5["Pathway"]=="JAK-STAT")]["MLM_t"].iloc[0]), TEAL),
        ("NF-κB (OE/SC)",    float(p5[(p5["Organ"]=="vWAT_n8")&(p5["Contrast"]=="OVXE_vs_SC")&(p5["Pathway"]=="NFkB")]["MLM_t"].iloc[0]), TEAL),
        ("Rela (TF)",        float(tf[(tf["Organ"]=="vWAT_n8")&(tf["Contrast"]=="OVXE_vs_SC")&(tf["TF"]=="Rela")]["ULM_t"].iloc[0]), NAVY),
        ("Nfkb1 (TF)",       float(tf[(tf["Organ"]=="vWAT_n8")&(tf["Contrast"]=="OVXE_vs_SC")&(tf["TF"]=="Nfkb1")]["ULM_t"].iloc[0]), NAVY),
        ("Stat5a (TF)",      float(tf[(tf["Organ"]=="vWAT_n8")&(tf["Contrast"]=="OVXE_vs_SC")&(tf["TF"]=="Stat5a")]["ULM_t"].iloc[0]), NAVY),
        ("Irf1 (TF)",        float(tf[(tf["Organ"]=="vWAT_n8")&(tf["Contrast"]=="OVXE_vs_SC")&(tf["TF"]=="Irf1")]["ULM_t"].iloc[0]), NAVY),
        ("Hnf4a (TF)",       float(tf[(tf["Organ"]=="vWAT_n8")&(tf["Contrast"]=="OVXE_vs_SC")&(tf["TF"]=="Hnf4a")]["ULM_t"].iloc[0]), NAVY),
    ][::-1]
    ye = np.arange(len(items_e))
    ve = [x[1] for x in items_e]
    ce = [x[2] for x in items_e]
    ax_e.barh(ye, ve, height=0.66, color=ce, edgecolor="black", lw=0.75)
    ax_e.axvline(0, color="black", lw=0.85)
    ax_e.axhline(4.5, color="#9CA3AF", ls=":", lw=0.85)
    for yi, v in enumerate(ve):
        if v >= 0:
            ax_e.text(v + 0.35, yi, f"{v:+.1f}*", va="center", ha="left", fontsize=6.7, fontweight="bold", color=INK)
        else:
            ax_e.text(v - 0.35, yi, f"{v:+.1f}*", va="center", ha="right", fontsize=6.7, fontweight="bold", color=INK)
    ax_e.set_yticks(ye)
    ax_e.set_yticklabels([x[0] for x in items_e], fontsize=6.9)
    ax_e.set_xlim(-19.5, 11.8)
    ax_e.xaxis.set_major_locator(FixedLocator([-15, -10, -5, 0, 5, 10]))
    ax_e.set_xlabel("PROGENy / CollecTRI t (*FDR < 0.05)", fontsize=7.4, fontweight="bold")
    ax_e.set_title("vWAT signalling & TF reversal", loc="left", fontsize=8.2, fontweight="bold", pad=6)
    ax_e.text(-0.34, 1.07, "e", transform=ax_e.transAxes, fontsize=10.5, fontweight="bold", va="bottom", ha="left")
    despine(ax_e)
    ax_e.tick_params(labelsize=7.1)

    # Panel f: vWAT Composition-Adjusted DESeq2 Survival (CompPC1-adj vs Primary; 0/6 snRNA shifts)
    ax_f = fig.add_subplot(gs[0, 1])
    vw_oe = fgen[(fgen["Run"] == "vWAT_n8_OESC")].set_index("Gene_Symbol")
    vw_oc = fgen[(fgen["Run"] == "vWAT_n8")].set_index("Gene_Symbol")
    rows_f = [
        ("Mfap4",    vw_oe.loc["Mfap4", "Base_LFC"],    vw_oe.loc["Mfap4", "CompPC_LFC"],    vw_oe.loc["Mfap4", "CompPC_FDR"]),
        ("Retn",     vw_oe.loc["Retn", "Base_LFC"],     vw_oe.loc["Retn", "CompPC_LFC"],     vw_oe.loc["Retn", "CompPC_FDR"]),
        ("Serpine2", vw_oe.loc["Serpine2", "Base_LFC"], vw_oe.loc["Serpine2", "CompPC_LFC"], vw_oe.loc["Serpine2", "CompPC_FDR"]),
        ("Zbtb16",   vw_oe.loc["Zbtb16", "Base_LFC"],   vw_oe.loc["Zbtb16", "CompPC_LFC"],   vw_oe.loc["Zbtb16", "CompPC_FDR"]),
        ("Tsc22d3",  vw_oe.loc["Tsc22d3", "Base_LFC"],  vw_oe.loc["Tsc22d3", "CompPC_LFC"],  vw_oe.loc["Tsc22d3", "CompPC_FDR"]),
        ("Ctgf",     vw_oe.loc["Ctgf", "Base_LFC"],     vw_oe.loc["Ctgf", "CompPC_LFC"],     vw_oe.loc["Ctgf", "CompPC_FDR"]),
        ("Agt†",     vw_oc.loc["Agt", "Base_LFC"],      vw_oc.loc["Agt", "CompPC_LFC"],      vw_oc.loc["Agt", "CompPC_FDR"]),
        ("Fkbp5†",   vw_oc.loc["Fkbp5", "Base_LFC"],    vw_oc.loc["Fkbp5", "CompPC_LFC"],    vw_oc.loc["Fkbp5", "CompPC_FDR"]),
        ("Scd2†",    vw_oc.loc["Scd2", "Base_LFC"],     vw_oc.loc["Scd2", "CompPC_LFC"],     vw_oc.loc["Scd2", "CompPC_FDR"]),
    ][::-1]
    yf = np.arange(len(rows_f))
    hf = 0.34
    ax_f.barh(yf + hf/2, [r[1] for r in rows_f], height=hf, color=NAVY, edgecolor="black", lw=0.65, label="Primary DESeq2")
    ax_f.barh(yf - hf/2, [r[2] for r in rows_f], height=hf, color=RED, edgecolor="black", lw=0.65, label="+ CompPC1 adj")
    ax_f.axvline(0, color="black", lw=0.85)
    for yi, r in enumerate(rows_f):
        if r[3] < 0.05:
            v = r[2]
            ax_f.text(v + (0.08 if v >= 0 else -0.08), yi - hf/2, "*", va="center", ha="left" if v >= 0 else "right", fontsize=7.6, fontweight="bold", color=RED)
    ax_f.set_yticks(yf)
    ax_f.set_yticklabels([r"$\mathit{" + r[0].replace("†","") + r"}$" + ("†" if "†" in r[0] else "") for r in rows_f], fontsize=7.1)
    ax_f.set_xlim(-2.4, 2.7)
    ax_f.xaxis.set_major_locator(FixedLocator([-2, -1, 0, 1, 2]))
    ax_f.set_xlabel(r"vWAT log$_2$FC (*CompPC1 q < 0.035; †OE/OC)", fontsize=7.2, fontweight="bold")
    ax_f.set_title("vWAT composition independence (0/6 shifted)", loc="left", fontsize=8.0, fontweight="bold", pad=6)
    ax_f.legend(loc="upper left", frameon=False, fontsize=6.6, handlelength=1.2)
    ax_f.text(-0.22, 1.07, "f", transform=ax_f.transAxes, fontsize=10.5, fontweight="bold", va="bottom", ha="left")
    despine(ax_f)
    ax_f.tick_params(labelsize=7.1)

    row3_doc = fig_to_fitz(fig)
    src6 = fitz.open(SRC_FIG6_PDF)
    H_TOP = src6[0].rect.height  # 532.8 pt
    out_doc = fitz.open()
    pg = out_doc.new_page(width=W_PT, height=H_TOP + H_ROW + 4.0)
    pg.show_pdf_page(fitz.Rect(0, 0, W_PT, H_TOP), src6, 0)
    pg.show_pdf_page(fitz.Rect(0, H_TOP + 4.0, W_PT, H_TOP + 4.0 + H_ROW), row3_doc, 0)
    out_doc.save(out_pdf, garbage=4, deflate=True)
    out_doc.close(); src6.close(); row3_doc.close()
    render_pdf_to_600dpi_tiff_and_qa_png(out_pdf, OUT_FIGS / "Fig6.tif", OUT_FIGS / "Fig6_QA.png")
    return out_pdf


# ==============================================================================
# RESTORED FIG 7 (a-f, 174.0 x 223.0 mm): Audited 12/28 Visium + Zone 1/3 + Original Zone Graphs (d-f)
# ==============================================================================
def build_fig7() -> Path:
    # Carry forward clean audited 12/28 Fig7.tif verbatim (CAMERA q=0.056 / 0.344 + original Zone 1/3 panels d-f!)
    with ZipFile(SRC_1228_ZIP, "r") as zf:
        tif_bytes = zf.read("Fig7.tif")
    tif_out = OUT_FIGS / "Fig7.tif"
    tif_out.write_bytes(tif_bytes)
    with Image.open(tif_out) as im:
        dpi = float(im.info.get("dpi", (600, 600))[0])
        im.resize((im.size[0] // 2, im.size[1] // 2), Image.LANCZOS).save(OUT_FIGS / "Fig7_QA.png", dpi=(300, 300), optimize=True)
        print(f"  Restored Fig7.tif: {im.size[0]}x{im.size[1]} px @ {dpi:.0f} dpi ({im.size[0]/dpi*25.4:.1f} x {im.size[1]/dpi*25.4:.1f} mm)")
    # Remove superseded Fig7_2026-12-29.pdf if present
    old_p = OUT_FIGS / "Fig7_2026-12-29.pdf"
    if old_p.exists():
        old_p.unlink()
    return tif_out


# ==============================================================================
# FIX FIG 8: Redraw Panel a (118 hepatokines, Hyal1, monotonic labels) & purge Panel g
# ==============================================================================
def build_fig8() -> Path:
    out_pdf = OUT_FIGS / "Fig8_2026-12-29.pdf"
    df = pd.read_csv(HEP118_CSV)
    assert len(df) == 118, f"Expected 118 hepatokines, got {len(df)}"
    df["y"] = np.log10(df["Liver_Mean_TPM"] + 1.0)
    df["x"] = df["log2FoldChange_OESC"]
    df["dual"] = (df["padj_OEOC"] < 0.05).fillna(False)
    assert int(df["dual"].sum()) == 6, f"Expected 6 dual genes, got {df['dual'].sum()}"

    init_panel_style(font_size=7.6)
    W_IN, H_IN = 236.0 / 72.0, 200.0 / 72.0
    fig = plt.figure(figsize=(W_IN, H_IN), facecolor="white")
    ax = fig.add_axes([0.165, 0.245, 0.775, 0.565])

    up_ns = df[(df["x"] > 0) & (~df["dual"])]
    dn_ns = df[(df["x"] < 0) & (~df["dual"])]
    up_sq = df[(df["x"] > 0) & (df["dual"])]
    dn_sq = df[(df["x"] < 0) & (df["dual"])]

    ax.axvline(0.0, color="#2D3748", ls="--", lw=0.9, zorder=1)
    ax.scatter(up_ns["x"], up_ns["y"], s=19, c=PINK, edgecolors=INK, linewidths=0.55, zorder=2, label="OE/SC up")
    ax.scatter(dn_ns["x"], dn_ns["y"], s=19, c=BLUE, edgecolors=INK, linewidths=0.55, zorder=2, label="OE/SC down")
    ax.scatter(up_sq["x"], up_sq["y"], s=34, marker="s", c=RED, edgecolors=INK, linewidths=0.85, zorder=4, label="OE/OC up")
    ax.scatter(dn_sq["x"], dn_sq["y"], s=34, marker="s", c=NAVY, edgecolors=INK, linewidths=0.85, zorder=4, label="OE/OC down")

    left_targets = [("A1bg", 2.86, True), ("Manf", 2.54, False), ("Gas6", 2.15, False), ("Nucb2", 1.78, False), ("Prg4", 1.32, True)]
    right_targets = [("Apoe", 4.18, False), ("Ahsg", 3.66, False), ("Hyal1", 2.94, True), ("Enpp2", 2.40, False),
                     ("Cd14", 1.92, True), ("Timp3", 1.44, True), ("Chad", 0.94, True), ("Spp1", 0.44, False)]
    by_sym = df.set_index("Gene_Symbol")
    for sym, y_lbl, is_bold in left_targets:
        r = by_sym.loc[sym]
        ax.annotate(sym, xy=(r["x"], r["y"]), xytext=(-5.65, y_lbl), fontsize=6.65, fontstyle="italic",
                    fontweight="bold" if is_bold else "normal", color=INK, ha="right", va="center",
                    arrowprops=dict(arrowstyle="-", color="#7A8690", lw=0.55, shrinkA=1.2, shrinkB=2.4))
    for sym, y_lbl, is_bold in right_targets:
        r = by_sym.loc[sym]
        ax.annotate(sym, xy=(r["x"], r["y"]), xytext=(3.85, y_lbl), fontsize=6.65, fontstyle="italic",
                    fontweight="bold" if is_bold else "normal", color=INK, ha="left", va="center",
                    arrowprops=dict(arrowstyle="-", color="#7A8690", lw=0.55, shrinkA=1.2, shrinkB=2.4))

    ax.set_xlim(-8.1, 6.2)
    ax.set_ylim(0.05, 4.55)
    ax.set_xticks([-5, 0, 5])
    ax.set_yticks([0, 1, 2, 3, 4])
    ax.set_xlabel(r"Liver OVXE/SC log$_2$FC (n = 11 rats)", fontsize=7.4, fontweight="bold", labelpad=3)
    ax.set_ylabel(r"log$_{10}$(mean TPM + 1)", fontsize=7.4, fontweight="bold", labelpad=3)
    despine(ax)
    ax.tick_params(labelsize=7.0)
    ax.legend(loc="upper center", bbox_to_anchor=(0.48, 1.19), ncol=4, frameon=False,
              fontsize=6.05, handletextpad=0.18, columnspacing=0.65, markerscale=0.78)
    fig.text(0.015, 0.942, "a", fontsize=9.8, fontweight="bold", color=INK)
    fig.text(0.115, 0.942, "118 candidate hepatokine transcripts", fontsize=8.4, fontweight="bold", color=INK)
    fig.text(0.015, 0.068, "OVXE vs SC (3 vs 3 rats, 11 rats in primary RNA model)", fontsize=6.25, color=MUTED)
    fig.text(0.015, 0.018, "Bold italic squares also pass FDR < 0.05 in OVXE vs OVXC (6 genes)", fontsize=6.25, color=MUTED)
    p_a_doc = fig_to_fitz(fig)

    with fitz.open(SRC_FIG8_PDF) as src:
        spg = src[0]
        spg.add_redact_annot(fitz.Rect(0, 0, 240.0, 204.0), fill=(1, 1, 1), cross_out=False)
        spg.add_redact_annot(fitz.Rect(0, 636.0, 500.0, 745.0), fill=(1, 1, 1), cross_out=False)
        spg.apply_redactions(images=2, graphics=2, text=0)

        # Render clean b-f base at 600 dpi so ZERO off-clip/hidden legacy XObject text can leak into Fig8 PDF!
        base_png = spg.get_pixmap(dpi=600, clip=fitz.Rect(0, 0, W_PT, 638.0), alpha=False).tobytes("png")
        dst = fitz.open()
        npg = dst.new_page(width=W_PT, height=638.0)
        npg.insert_image(fitz.Rect(0, 0, W_PT, 638.0), stream=base_png)
        npg.show_pdf_page(fitz.Rect(2.0, 1.0, 238.0, 201.0), p_a_doc, 0)
        dst.save(out_pdf, garbage=4, deflate=True)
        dst.close()
    p_a_doc.close()
    render_pdf_to_600dpi_tiff_and_qa_png(out_pdf, OUT_FIGS / "Fig8.tif", OUT_FIGS / "Fig8_QA.png")
    return out_pdf


def main():
    print("=== 1. Carrying forward clean 12/28 TIFFs for Figs 1, 3 ===")
    with ZipFile(SRC_1228_ZIP, "r") as zf:
        for i in (1, 3):
            fn = f"Fig{i}.tif"
            (OUT_FIGS / fn).write_bytes(zf.read(fn))
            with Image.open(OUT_FIGS / fn) as im:
                dpi = float(im.info.get("dpi", (600, 600))[0])
                print(f"  Copied {fn}: {im.size[0]}x{im.size[1]} px @ {dpi:.0f} dpi ({im.size[0]/dpi*25.4:.1f} x {im.size[1]/dpi*25.4:.1f} mm)")

    print("\n=== 2. Building upgraded vector Main Figures 2, 4, 5, 6, 7, 8 ===")
    build_fig2()
    build_fig4()
    build_fig5()
    build_fig6()
    build_fig7()
    build_fig8()

    print("\n=== 3. Packaging 600-dpi TIFF ZIP, 300-dpi inline PNGs, and Review Preview PDF ===")
    with ZipFile(OUT_ZIP, "w", compression=ZIP_DEFLATED) as zout, fitz.open() as prev:
        for i in range(1, 9):
            tif_p = OUT_FIGS / f"Fig{i}.tif"
            zout.write(tif_p, arcname=f"Fig{i}.tif")
            with Image.open(tif_p) as im:
                w, h = im.size
                im300 = im.resize((w // 2, h // 2), Image.LANCZOS)
                png_p = OUT_FIGS / f"Fig{i}_300dpi.png"
                im300.save(png_p, dpi=(300, 300), optimize=True)
                pg = prev.new_page(width=595.28, height=841.89)
                pg.insert_font(fontname="F4PArialBold", fontfile=ARIAL_BOLD)
                pg.insert_text((36, 30), f"Figure {i} (2026-12-29 Audited — 174 mm, 600 dpi TIFF)", fontsize=10, fontname="F4PArialBold", color=(0.06, 0.30, 0.57))
                box = fitz.Rect(36, 42, 559, 806)
                scale = min(box.width / im300.width, box.height / im300.height)
                dw, dh = im300.width * scale, im300.height * scale
                x0 = box.x0 + (box.width - dw) / 2
                y0 = box.y0 + (box.height - dh) / 2
                pg.insert_image(fitz.Rect(x0, y0, x0 + dw, y0 + dh), filename=str(png_p))
        prev.save(OUT_PREVIEW, garbage=4, deflate=True)
    print(f"\nSaved {OUT_ZIP.name} & {OUT_PREVIEW.name}")


if __name__ == "__main__":
    main()
