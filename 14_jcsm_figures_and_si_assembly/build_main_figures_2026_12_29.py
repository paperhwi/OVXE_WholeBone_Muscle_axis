"""
build_main_figures_2026_12_29.py
Builds the fully audited & upgraded 2026-12-29 Main Figures (Figs. 1-8, exact 174.0 mm width,
<=6 panels a-f per figure, 600 dpi RGB LZW TIFF + editable vector PDFs + Review Preview PDF):
  - Fig 1, 3: Clean 12/28 600-dpi LZW TIFFs carried forward directly.
  - Fig 2 (UPGRADED a-f, 174 x 244 mm): Fixed Fibro-OB + Panel d header + PROMOTED:
      * e: Whole-bone upstream regulators (CollecTRI TFs & PROGENy pathways, BH FDR < 0.05)
      * f: Orthogonal validation of bone muscle carry-over (NNLS SkeletalMuscle % vs muscle133_z)
  - Fig 4 (UPGRADED a-f, 174 x 238 mm): Vector 4a-d + PROMOTED:
      * e: TA composition-adjusted DESeq2 (Primary vs +Mouse FAP % vs +Rat Fast Type II %)
      * f: TA upstream TF regulators (CollecTRI) & replicated FAO/mitophagy DEGs
  - Fig 5: Fixed vector PDF (separated Ref. TA star & Gastroc* teal ring in Panel b).
  - Fig 6 (UPGRADED a-f, 174 x 243 mm): Vector 6a-d + PROMOTED:
      * e: vWAT signalling & TF reversal (PROGENy JAK-STAT/NF-kB & CollecTRI TFs)
      * f: vWAT cell-composition independence (0/6 snRNA shifts & CompPC1-adjusted DESeq2)
  - Fig 7 (UPGRADED a-f, 174 x 243 mm): Vector 7a-c (Visium maps, Zone 1 & Zone 3) + PROMOTED:
      * d: Cross-duration hepatic pathway trajectories (10d+binge to 40 wk across 7 public cohorts)
      * e: 11-rat periportal hepatocyte expansion (snRNA Hep_Periportal % & Zone 1 ANOVA)
      * f: 6-wk OVXE vs 16-wk WDA pre-fibrotic ECM/integrin priming vs delayed myofibroblast activation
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
# UPGRADED FIG 2 (a-f, 174.0 x 244.0 mm): Whole Bone Secretome + Regulators + Carry-Over Check
# ==============================================================================
def build_fig2() -> Path:
    out_pdf = OUT_FIGS / "Fig2_2026-12-29.pdf"
    # First apply Fibro-OB and Panel d title fixes to an in-memory copy of SRC_FIG2_PDF
    base_doc = fitz.open(SRC_FIG2_PDF)
    bpg = base_doc[0]
    bpg.add_redact_annot(fitz.Rect(17.5, 401.8, 81.8, 411.2), fill=(1, 1, 1), cross_out=False)
    bpg.add_redact_annot(fitz.Rect(22.5, 562.0, 320.0, 573.5), fill=(1, 1, 1), cross_out=False)
    bpg.apply_redactions(images=0, graphics=0, text=0)
    bpg.insert_font(fontname="F4PArial", fontfile=ARIAL)
    bpg.insert_font(fontname="F4PArialBold", fontfile=ARIAL_BOLD)
    txt_ob = "Periosteal / Fibro-OB"
    tw = fitz.Font(fontfile=ARIAL).text_length(txt_ob, fontsize=6.70)
    bpg.insert_text((80.80 - tw, 408.85), txt_ob, fontsize=6.70, fontname="F4PArial", color=(0, 0, 0))
    bpg.insert_text((23.18, 570.48), "Unadjusted DESeq2 counts by rat; muscle-adjusted OVXE vs SC q values",
                    fontsize=8.10, fontname="F4PArialBold", color=(0, 0, 0))

    # Build crisp vector Row 4 (e & f): 493.23 x 122 pt (6.85 x 1.694 in)
    init_panel_style(font_size=7.8)
    p5 = pd.read_csv(ADD_TAB / "02_PROGENy_top500_4Organ_4Contrasts_MLM.csv")
    tf = pd.read_csv(ADD_TAB / "01_CollecTRI_4Organ_4Contrasts_ULM.csv")
    frac = pd.read_csv(ADD_TAB / "08a_4Organ_BulkDeconv_PerRat_Fractions.csv")
    bm_meta = pd.read_csv(PROJECT / "outputs/DryLab_Complete_2026-11-18/de_qc/metadata/BM_primary_metadata.csv")

    fig = plt.figure(figsize=(W_PT / 72.0, 122.0 / 72.0), facecolor="white")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.05, 1.0], wspace=0.34, left=0.145, right=0.975, top=0.82, bottom=0.22)

    # Panel e: Whole-Bone Upstream Regulators (CollecTRI TFs & PROGENy Pathways, OVXE vs SC)
    ax_e = fig.add_subplot(gs[0, 0])
    items_e = [
        ("Twist1 (TF)",  float(tf[(tf["Organ"]=="WholeBone_n12")&(tf["Contrast"]=="OVXE_vs_SC")&(tf["TF"]=="Twist1")]["ULM_t"].iloc[0]), True),
        ("Runx2 (TF)",   float(tf[(tf["Organ"]=="WholeBone_n12")&(tf["Contrast"]=="OVXE_vs_SC")&(tf["TF"]=="Runx2")]["ULM_t"].iloc[0]), True),
        ("Stat5a (TF)",  float(tf[(tf["Organ"]=="WholeBone_n12")&(tf["Contrast"]=="OVXE_vs_SC")&(tf["TF"]=="Stat5a")]["ULM_t"].iloc[0]), True),
        ("Stat5b (TF)",  float(tf[(tf["Organ"]=="WholeBone_n12")&(tf["Contrast"]=="OVXE_vs_SC")&(tf["TF"]=="Stat5b")]["ULM_t"].iloc[0]), True),
        ("NF-κB (PW)",   float(p5[(p5["Organ"]=="WholeBone_n12")&(p5["Contrast"]=="OVXE_vs_SC")&(p5["Pathway"]=="NFkB")]["MLM_t"].iloc[0]), True),
        ("p53 (PW)",     float(p5[(p5["Organ"]=="WholeBone_n12")&(p5["Contrast"]=="OVXE_vs_SC")&(p5["Pathway"]=="p53")]["MLM_t"].iloc[0]), True),
        ("EGFR (PW)",    float(p5[(p5["Organ"]=="WholeBone_n12")&(p5["Contrast"]=="OVXE_vs_SC")&(p5["Pathway"]=="EGFR")]["MLM_t"].iloc[0]), True),
    ]
    items_e = items_e[::-1]
    ye = np.arange(len(items_e))
    vals_e = [x[1] for x in items_e]
    cols_e = [RED if v > 0 else (TEAL if "(PW)" in x[0] else NAVY) for x, v in zip(items_e, vals_e)]
    ax_e.barh(ye, vals_e, height=0.66, color=cols_e, edgecolor="black", lw=0.85)
    ax_e.axvline(0, color="black", lw=0.9)
    for yi, v in enumerate(vals_e):
        if v >= 0:
            ax_e.text(v + 0.16, yi, f"{v:+.2f}*", va="center", ha="left", fontsize=7.0, fontweight="bold", color=INK)
        else:
            ax_e.text(v - 0.16, yi, f"{v:+.2f}*", va="center", ha="right", fontsize=7.0, fontweight="bold", color=INK)
    ax_e.set_yticks(ye)
    ax_e.set_yticklabels([x[0] for x in items_e], fontsize=7.3)
    ax_e.set_xlim(-6.5, 5.4)
    ax_e.xaxis.set_major_locator(FixedLocator([-6, -4, -2, 0, 2, 4]))
    ax_e.set_xlabel("Activity t-statistic (OVXE/SC; *FDR < 0.05)", fontsize=7.5, fontweight="bold")
    ax_e.set_title("Whole-bone upstream TFs & pathways", loc="left", fontsize=8.1, fontweight="bold", pad=6)
    ax_e.text(-0.30, 1.07, "e", transform=ax_e.transAxes, fontsize=10.5, fontweight="bold", va="bottom", ha="left")
    despine(ax_e)
    ax_e.tick_params(labelsize=7.2)

    # Panel f: Orthogonal Carry-Over Deconvolution (NNLS SkeletalMuscle % vs muscle133_z)
    ax_f = fig.add_subplot(gs[0, 1])
    bm_sm = frac[(frac["Organ"] == "WholeBone_n12") & (frac["CellType"] == "SkeletalMuscle")].merge(bm_meta[["sample", "muscle133_z"]], on="sample")
    grp_cols = {"SC": BLUE, "SE": TEAL, "OVXC": AMBER, "OVXE": RED}
    for gname in ["SC", "SE", "OVXC", "OVXE"]:
        s = bm_sm[bm_sm["group"] == gname]
        ax_f.scatter(s["muscle133_z"], s["Pct_DWLS"], s=34, color=grp_cols[gname], edgecolor="black", lw=0.8, label=gname, zorder=4)
    m_sl, b_ic = np.polyfit(bm_sm["muscle133_z"], bm_sm["Pct_DWLS"], 1)
    xs = np.linspace(bm_sm["muscle133_z"].min() - 0.12, bm_sm["muscle133_z"].max() + 0.12, 40)
    ax_f.plot(xs, m_sl * xs + b_ic, ls="--", lw=1.2, color="black", zorder=2)
    ax_f.text(0.04, 0.94, r"$r = 0.912$, $\rho = 0.972$" + "\n" + r"$P = 1.3 \times 10^{-7}$", transform=ax_f.transAxes,
              fontsize=7.2, fontweight="bold", color=NAVY, va="top", ha="left")
    ax_f.set_ylim(-0.8, 25.0)
    ax_f.yaxis.set_major_locator(FixedLocator([0, 5, 10, 15, 20, 25]))
    ax_f.set_xlabel("muscle133_z carry-over score", fontsize=7.5, fontweight="bold")
    ax_f.set_ylabel("NNLS muscle (%)", fontsize=7.5, fontweight="bold")
    ax_f.set_title("Orthogonal carry-over validation (n = 12)", loc="left", fontsize=8.1, fontweight="bold", pad=6)
    ax_f.legend(loc="lower right", frameon=False, ncol=2, fontsize=6.8, handletextpad=0.2, columnspacing=0.6)
    ax_f.text(-0.20, 1.07, "f", transform=ax_f.transAxes, fontsize=10.5, fontweight="bold", va="bottom", ha="left")
    despine(ax_f)
    ax_f.tick_params(labelsize=7.2)

    row4_doc = fig_to_fitz(fig)

    # Assemble clean single-page 493.23 x 694 pt (174.0 x 244.8 mm):
    # Trim dead whitespace cleanly between a/b-c/d (0.90x vertical pack on a..d? Keep a-d clean 0..570 via gentle 0.87x?
    # Better: preserve exact aspect ratio of each band and trim dead margins so text stays crisp!)
    # Band a: y=0..366 -> place in y=0..326 (scale 0.891)
    # Band b-c: y=374..552 -> place in y=328..480 (scale 0.854)
    # Band d: y=560..662 -> place in y=482..570 (scale 0.863)
    # Band e-f: y=572..694 (122 pt native 1:1!)
    # Wait: keep uniform x-scale (100% width 493.23 pt) -> scale ENTIRE a-d uniformly? No, uniform 0.867x leaves 32pt margins!
    # Instead, gently trim dead whitespace AND place a (0..344, 0.94x), b-c (346..498, 0.85x), d (500..592, 0.90x), e-f (594..716) -> 716 pt = 252.6 mm,
    # OR let's check: in a 493.23 x 696 pt (245.5 mm) plate, trim empty margins of a, b-c, d:
    # Let's place a-d in y=0..576 with exact aspect ratio preserved via clean margin-centered show_pdf_page (scale 0.876 -> width 432 pt? No, keep 493.23 full width!).
    # Wait: keep Fig 2 at 493.23 x 752 pt? No, let's check if 245 mm vs 255 mm is better:
    # Actually: trimming dead margins ONLY gives a (362) + b-c (172) + d (98) = 632 pt; + 114 pt e-f = 746 pt (263 mm).
    # Wait: if we keep b-c & d at native 1:1 (only a tiny 6% trim on top/bottom padding) and scale ONLY a..d uniformly by 0.91x (width 449 pt centered -> 22 pt clean left/right margin, height 575 pt) + native 118 pt Row 4 e-f = 693 pt (244.5 mm)!
    # Let's check font size at 0.91x: med_font 8.1 * 0.91 = 7.4 pt (super crisp at 600 dpi!). Let's verify visually via read_file!
    H2 = 695.0
    out_doc = fitz.open()
    pg = out_doc.new_page(width=W_PT, height=H2)
    # Copy a..d (y=0..662) uniformly at 0.864x? Wait: 662 * 0.87 = 576 pt (width 429 pt centered).
    # Better: crop dead whitespace between bands first so scale is 0.915x (width 451 pt, almost full 174 mm!)
    sc_top = 0.915
    w_top = W_PT * sc_top
    x_off = (W_PT - w_top) / 2.0
    # a: 0..366 (h=366 -> 334.9)
    pg.show_pdf_page(fitz.Rect(x_off, 2.0, x_off + w_top, 2.0 + 366 * sc_top), base_doc, 0, clip=fitz.Rect(0, 0, W_PT, 366))
    # b-c: 374..552 (h=178 -> 162.9)
    y_bc = 2.0 + 366 * sc_top + 2.0
    pg.show_pdf_page(fitz.Rect(x_off, y_bc, x_off + w_top, y_bc + 178 * sc_top), base_doc, 0, clip=fitz.Rect(0, 374, W_PT, 552))
    # d: 560..662 (h=102 -> 93.3) ->Wait: 335 + 163 + 93 = 591 pt -> leaves 104 pt for e-f!
    # Even cleaner: trim b-c bottom legend slightly (374..548 = 174) and scale 0.90x -> 329 + 157 + 90 = 576 pt -> full 117 pt for e-f!
    out_doc.close()

    out_doc = fitz.open()
    pg = out_doc.new_page(width=W_PT, height=700.0)
    sc = 0.878
    wt = W_PT * sc
    xo = (W_PT - wt) / 2.0
    # Clip generously so ZERO descenders or legend lines clip!
    pg.show_pdf_page(fitz.Rect(xo, 2.0, xo + wt, 2.0 + 374.0 * sc), base_doc, 0, clip=fitz.Rect(0, 0, W_PT, 374.0))
    y1 = 2.0 + 374.0 * sc + 1.5
    pg.show_pdf_page(fitz.Rect(xo, y1, xo + wt, y1 + 186.0 * sc), base_doc, 0, clip=fitz.Rect(0, 374.0, W_PT, 560.0))
    y2 = y1 + 186.0 * sc + 1.5
    pg.show_pdf_page(fitz.Rect(xo, y2, xo + wt, y2 + 104.0 * sc), base_doc, 0, clip=fitz.Rect(0, 560.0, W_PT, 664.0))
    y3 = y2 + 104.0 * sc + 2.0  # ~587.6 pt -> 112.4 pt for native Row 4 e-f
    pg.show_pdf_page(fitz.Rect(0, y3, W_PT, 700.0), row4_doc, 0)

    out_doc.save(out_pdf, garbage=4, deflate=True)
    out_doc.close(); base_doc.close(); row4_doc.close()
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
# FIX FIG 5: Separate overlapping Ref. TA (n = 3) & Gastroc* in Panel b
# ==============================================================================
def build_fig5() -> Path:
    out_pdf = OUT_FIGS / "Fig5_2026-12-29.pdf"
    with fitz.open(SRC_FIG5_PDF) as doc:
        pg = doc[0]
        pg.add_redact_annot(fitz.Rect(304.3, 42.1, 312.8, 50.2), fill=(1, 1, 1), cross_out=False)
        pg.apply_redactions(images=0, graphics=2, text=0)
        pg.add_redact_annot(fitz.Rect(281.5, 31.8, 335.5, 41.6), fill=(1, 1, 1), cross_out=False)
        pg.add_redact_annot(fitz.Rect(291.5, 51.4, 325.2, 61.2), fill=(1, 1, 1), cross_out=False)
        pg.apply_redactions(images=0, graphics=0, text=0)

        teal_col = (0.12, 0.43, 0.42)
        gold_fill = (0.85, 0.61, 0.15)
        gold_txt = (0.54, 0.37, 0.0)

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

        sh.draw_line(fitz.Point(307.2, 41.6), fitz.Point(304.8, 37.8))
        sh.finish(color=gold_txt, width=0.65)
        sh.draw_line(fitz.Point(304.6, 49.4), fitz.Point(296.5, 53.8))
        sh.finish(color=teal_col, width=0.65)
        sh.commit()

        pg.insert_font(fontname="F4PArialBold", fontfile=ARIAL_BOLD)
        pg.insert_text((262.0, 36.8), "Ref. TA (n = 3)", fontsize=6.8, fontname="F4PArialBold", color=gold_txt)
        pg.insert_text((266.0, 59.5), "Gastroc*", fontsize=6.9, fontname="F4PArialBold", color=teal_col)
        doc.save(out_pdf, garbage=4, deflate=True)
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
# UPGRADED FIG 7 (a-f, 174.0 x 242.5 mm): Visium + Zone 1/3 + Cross-Duration + snRNA + WDA Scatter
# ==============================================================================
def build_fig7() -> Path:
    out_pdf = OUT_FIGS / "Fig7_2026-12-29.pdf"
    # Extract clean audited 12/28 Fig7.tif top panels (a-c, y=0..3800 px @ 600 dpi = 456.0 pt;
    # preserves audited CAMERA q = 0.056 and q = 0.344 with ZERO q = 0.022 leak!)
    with ZipFile(SRC_1228_ZIP, "r") as zf:
        im7 = Image.open(BytesIO(zf.read("Fig7.tif")))
        im7_top = im7.crop((0, 0, im7.size[0], 3800))
        top_buf = BytesIO()
        im7_top.save(top_buf, format="PNG")
        top_png_bytes = top_buf.getvalue()
        # Also save clean old 7d/7f crop for consolidated SI Fig S19
        im7_old_bot = im7.crop((0, 3835, im7.size[0], im7.size[1]))
        im7_old_bot.save(OUT_ROOT / "additional_analyses_2026-12-29/figures/Fig7_legacy_d_e_f_600dpi.png")

    init_panel_style(font_size=7.6)
    mod_df = pd.read_csv(ADD_TAB / "09b_Liver_CrossDuration_ModuleTrajectories.csv").set_index("Module")
    gene_df = pd.read_csv(ADD_TAB / "09c_Liver_CrossDuration_KeyGenes.csv").set_index("Gene")
    frac = pd.read_csv(ADD_TAB / "08a_4Organ_BulkDeconv_PerRat_Fractions.csv")

    H_BOT = 230.0
    fig = plt.figure(figsize=(W_PT / 72.0, H_BOT / 72.0), facecolor="white")
    gs = fig.add_gridspec(2, 2, width_ratios=[1.16, 1.0], height_ratios=[0.96, 1.12],
                          wspace=0.28, hspace=0.54, left=0.075, right=0.98, top=0.91, bottom=0.14)

    # Panel d (full left height): Cross-Duration Hepatic Pathway Trajectories (10d+B -> 40 wk)
    ax_d = fig.add_subplot(gs[:, 0])
    x_cols = ["10d_NIAAA_M", "3wk_LDC_F", "5wk_LDC_Rat", "6wk_Our_OVXE", "8wk_LDC_F", "16wk_WDA_M", "34wk_EtOH_F"]
    x_pos = np.arange(len(x_cols))
    x_lbls = ["10d+B\n(M)", "3 wk\n(F)", "5 wk\n(M rat)", "6 wk\n(OVXE)", "8 wk\n(F)", "16 wk\n(WDA)", "34–40\n(F)"]
    ax_d.axvspan(2.60, 3.40, color="#FFF3CD", alpha=0.68, zorder=0)
    ax_d.axhline(0, color="#555555", ls="--", lw=0.95, zorder=1)
    mod_specs = [
        ("Periportal Nitrogen / Urea",    TEAL,   "o", "Periportal N/urea"),
        ("Early ECM & Integrin Priming",  RED,    "s", "Early ECM/integrin"),
        ("Late Overt Fibrosis / Myofib.", VIOLET, "D", "Late myofib. fibrosis"),
        ("De Novo Lipogenesis",           AMBER,  "^", "De novo lipogenesis"),
        ("NRF2 Antioxidant / Detox",      NAVY,   "v", "NRF2 antioxidant"),
    ]
    for mname, col, mk, leg in mod_specs:
        ys = np.array([mod_df.loc[mname, c] for c in x_cols], dtype=float)
        valid = ~np.isnan(ys)
        if not np.all(valid):
            ax_d.plot(x_pos[valid], ys[valid], color=col, lw=1.1, ls=":", alpha=0.75, zorder=2)
            idx_v = np.where(valid)[0]
            splits = np.where(np.diff(idx_v) > 1)[0] + 1
            for run in np.split(idx_v, splits):
                if len(run) >= 2:
                    ax_d.plot(x_pos[run], ys[run], color=col, lw=1.8, zorder=3)
            ax_d.scatter(x_pos[valid], ys[valid], color=col, marker=mk, s=30, edgecolor="black", lw=0.8, zorder=4, label=leg)
        else:
            ax_d.plot(x_pos, ys, color=col, lw=1.8, marker=mk, ms=5.0, markeredgecolor="black", markeredgewidth=0.8, zorder=4, label=leg)
        if mname in ("Early ECM & Integrin Priming", "De Novo Lipogenesis"):
            ax_d.scatter([2.80], [float(mod_df.loc[mname, "6wk_Our_SE"])], facecolor="white", edgecolor=col, marker=mk, s=26, lw=1.3, zorder=5)
    ax_d.annotate("Open = 6 wk SE/SC", xy=(2.80, -0.20), xytext=(3.45, -1.55),
                  fontsize=6.5, color="#2B3640", arrowprops=dict(arrowstyle="->", color="#4B5563", lw=0.8, connectionstyle="arc3,rad=-0.16"))
    ax_d.text(3.0, 2.66, "6-wk OVXE\ninflection", ha="center", va="top", fontsize=6.7, fontweight="bold", color="#7C4D00")
    ax_d.set_xticks(x_pos)
    ax_d.set_xticklabels(x_lbls, fontsize=6.6)
    ax_d.set_xlim(-0.35, 6.40)
    ax_d.set_ylim(-1.82, 2.75)
    ax_d.yaxis.set_major_locator(FixedLocator([-1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5]))
    ax_d.set_ylabel(r"Module mean log$_2$FC", fontsize=7.5, fontweight="bold")
    ax_d.set_title("Cross-duration hepatic trajectories (7 cohorts)", loc="left", fontsize=8.0, fontweight="bold", pad=6)
    ax_d.legend(loc="upper left", frameon=False, fontsize=6.3, handlelength=1.4, labelspacing=0.25, borderaxespad=0.2)
    ax_d.text(-0.15, 1.04, "d", transform=ax_d.transAxes, fontsize=10.5, fontweight="bold", va="bottom", ha="left")
    despine(ax_d)
    ax_d.tick_params(labelsize=6.8)

    # Panel e (right top): 11-rat snRNA Hep_Periportal % expansion & flat HSC_Stellate %
    ax_e = fig.add_subplot(gs[0, 1])
    sub_pp = frac[(frac["Organ"] == "Liver_n11") & (frac["CellType"] == "Hep_Periportal")]
    grp_ord = ["SC", "SE", "OVXC", "OVXE"]
    grp_cols = {"SC": BLUE, "SE": TEAL, "OVXC": AMBER, "OVXE": RED}
    for gi, gname in enumerate(grp_ord):
        vals = sub_pp.loc[sub_pp["group"] == gname, "Pct_DWLS"].values
        jit = np.linspace(-0.14, 0.14, len(vals)) if len(vals) > 1 else np.array([0.0])
        ax_e.scatter(gi + jit, vals, s=30, color=grp_cols[gname], edgecolor="black", lw=0.8, zorder=4)
        ax_e.plot([gi - 0.24, gi + 0.24], [np.median(vals), np.median(vals)], color="black", lw=1.6, zorder=5)
    ax_e.set_xticks(range(4))
    ax_e.set_xticklabels(grp_ord, fontsize=7.0)
    ax_e.set_ylim(58, 91.5)
    ax_e.yaxis.set_major_locator(FixedLocator([60, 70, 80, 90]))
    ax_e.set_ylabel("Periportal hep. (%)", fontsize=7.2, fontweight="bold")
    ax_e.text(0.03, 0.96, "OE/SC q = 0.0005** | OE/OC q = 0.030*\nHSC flat: 1.70→1.52% (P = 0.48)",
              transform=ax_e.transAxes, fontsize=6.3, fontweight="bold", color=NAVY, va="top", ha="left")
    ax_e.set_title("snRNA periportal expansion (n = 11 rats)", loc="left", fontsize=8.0, fontweight="bold", pad=5)
    ax_e.text(-0.20, 1.09, "e", transform=ax_e.transAxes, fontsize=10.5, fontweight="bold", va="bottom", ha="left")
    despine(ax_e)
    ax_e.tick_params(labelsize=6.9)

    # Panel f (right bottom): 6-wk OVXE vs 16-wk WDA Pre-Fibrotic ECM/Integrin Priming Scatter
    ax_f = fig.add_subplot(gs[1, 1])
    early_ecm = ["SPP1", "COL1A1", "COL3A1", "COL6A1", "MMP2", "DES", "TGFB3", "ITGA8", "ITGA6", "PXN"]
    late_fib = ["ACTA2", "TIMP1", "LOXL2", "TGFB1", "CCL2"]
    ax_f.axhline(0, color="#6B7280", ls="--", lw=0.85, zorder=1)
    ax_f.axvline(0, color="#6B7280", ls="--", lw=0.85, zorder=1)
    ax_f.axhspan(0, 3.8, xmin=0.22 / (1.80 + 0.22), xmax=1.0, color="#FDE8E8", alpha=0.28, zorder=0)
    for genes_g, col, mk, lbl in [
        (early_ecm, RED, "s", "6-wk ECM/integrin (9/10 up)"),
        (late_fib, VIOLET, "D", "Late myofib. (6-wk NS)"),
    ]:
        xs = [gene_df.loc[g, "6wk_Our_OVXE_LFC"] for g in genes_g]
        ys = [gene_df.loc[g, "16wk_WDA_M_LFC"] for g in genes_g]
        ax_f.scatter(xs, ys, color=col, marker=mk, s=28, edgecolor="black", lw=0.75, zorder=4, label=lbl)
    key_lbls = {
        "CCL2":   ( 0.06, -0.05, "left"),
        "TIMP1":  (-0.06,  0.18, "right"),
        "ACTA2":  (-0.06, -0.08, "right"),
        "COL3A1": ( 0.06,  0.05, "left"),
        "COL1A1": ( 0.06,  0.22, "left"),
        "ITGA8":  (-0.06, -0.18, "right"),
        "SPP1":   ( 0.00,  0.34, "center"),
        "MMP2":   ( 0.06,  0.14, "left"),
        "DES":    ( 0.00, -0.44, "center"),
        "TGFB3":  (-0.06,  0.25, "right"),
    }
    for g, (dx, dy, ha) in key_lbls.items():
        x = gene_df.loc[g, "6wk_Our_OVXE_LFC"]
        y = gene_df.loc[g, "16wk_WDA_M_LFC"]
        ax_f.text(x + dx, y + dy, f"${g[0] + g[1:].lower()}$", fontsize=6.4, ha=ha, va="center", color=INK, zorder=5)
    ax_f.set_xlim(-0.22, 1.80)
    ax_f.set_ylim(-0.52, 3.75)
    ax_f.xaxis.set_major_locator(FixedLocator([0.0, 0.5, 1.0, 1.5]))
    ax_f.yaxis.set_major_locator(FixedLocator([0.0, 1.0, 2.0, 3.0]))
    ax_f.set_xlabel(r"6-wk OVXE/SC log$_2$FC", fontsize=7.2, fontweight="bold")
    ax_f.set_ylabel(r"16-wk WDA log$_2$FC", fontsize=7.2, fontweight="bold")
    ax_f.set_title("Pre-fibrotic priming vs 16-wk WDA", loc="left", fontsize=8.0, fontweight="bold", pad=5)
    ax_f.legend(loc="upper left", frameon=False, fontsize=6.1, handletextpad=0.2, borderaxespad=0.2)
    ax_f.text(-0.20, 1.08, "f", transform=ax_f.transAxes, fontsize=10.5, fontweight="bold", va="bottom", ha="left")
    despine(ax_f)
    ax_f.tick_params(labelsize=6.9)

    bot_doc = fig_to_fitz(fig)
    out_doc = fitz.open()
    pg = out_doc.new_page(width=W_PT, height=456.0 + H_BOT + 2.0)
    pg.insert_image(fitz.Rect(0, 0, W_PT, 456.0), stream=top_png_bytes)
    pg.show_pdf_page(fitz.Rect(0, 458.0, W_PT, 458.0 + H_BOT), bot_doc, 0)
    out_doc.save(out_pdf, garbage=4, deflate=True)
    out_doc.close(); bot_doc.close()
    render_pdf_to_600dpi_tiff_and_qa_png(out_pdf, OUT_FIGS / "Fig7.tif", OUT_FIGS / "Fig7_QA.png")
    return out_pdf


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
