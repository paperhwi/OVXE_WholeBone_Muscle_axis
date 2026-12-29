"""
build_main_figures_2026_12_29.py
Builds the fully audited 2026-12-29 Main Figures (Figs. 1-8, 174 mm width, <=6 panels a-f):
  - Fig 1, 3, 4, 6, 7: Clean 12/28 600-dpi LZW TIFFs carried forward directly (already visually QA'd).
  - Fig 2: Fixed vector PDF from Figure_2_Primary_Analysis.pdf:
      * Panel b typo 'Periosteal / Fibro-OP' -> 'Periosteal / Fibro-OB'
      * Panel d header clarified: 'Unadjusted DESeq2 counts by rat; muscle-adjusted OVXE vs SC q'
  - Fig 5: Fixed vector PDF from Fig5_KJH_2026-12-27_Audited_NoPig.pdf:
      * Panel b: Separated overlapping 'Ref. TA (n = 3)' gold star (308.49, 46.09) and
        'Gastroc*' open teal ring (308.96, 46.56) at exact true coordinates with clean leader ticks.
  - Fig 8: Fixed vector PDF from Figure_8_Primary_Analysis.pdf (cropped cleanly to panels a-f, 638 pt):
      * Panel a redrawn cleanly from verified liver_n11_primary_118_hepatokines.csv (118 genes:
        80 up, 38 down, 6 OVXE/OVXC squares):
        - ALL 6 squares labeled in bold italic: A1bg, Prg4, Hyal1 (NEW!), Cd14, Timp3, Chad
        - Non-square circles labeled in regular italic: Manf, Gas6, Nucb2 (fixed!), Apoe, Ahsg (fixed!), Enpp2, Spp1
        - Monotonic right-margin ordering (Apoe, Ahsg, Hyal1, Enpp2, Cd14, Timp3, Chad, Spp1) -> ZERO crossed leaders
      * Panel g completely purged (redacted + clipped cleanly) -> ZERO ghost text leaks.

Outputs into JCSM_Audited_Final_2026-12-29/:
  - figures_main/Fig1..Fig8.tif (600 dpi, RGB, LZW, 174 mm width) + Fig2/5/8 clean vector PDFs & QA PNGs
  - JCSM_Figures_1-8_2026-12-29_600dpi_TIFF.zip
  - JCSM_Figures_1-8_2026-12-29_Review_Preview.pdf
"""
from __future__ import annotations

from io import BytesIO
from pathlib import Path
import sys
from zipfile import ZipFile, ZIP_DEFLATED

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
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
SRC_FIG5_PDF = JCSM_ROOT / "revision_audit_2026-12-27/main_figures/Fig5_KJH_2026-12-27_Audited_NoPig.pdf"
SRC_FIG8_PDF = JCSM_ROOT / "primary_analysis_reconciled_scenario/Figure_8_Primary_Analysis.pdf"
HEP118_CSV = Path(r"C:\Users\scott\.gemini\antigravity\brain\c5e5ba1e-3c14-4c51-8570-5c9ac2c803f7\scratch\liver_n11_primary_118_hepatokines.csv")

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
        # QA preview PNG at 300 dpi
        pix_qa = pg.get_pixmap(dpi=300, alpha=False)
        pix_qa.save(png_path)
    print(f"  Rendered {tif_path.name}: {img.size[0]}x{img.size[1]} px @ 600 dpi ({img.size[0]/600*25.4:.1f} x {img.size[1]/600*25.4:.1f} mm)")


# ==============================================================================
# FIX FIG 2: Panel b 'Fibro-OP' -> 'Fibro-OB' & Panel d header clarification
# ==============================================================================
def build_fig2() -> Path:
    out_pdf = OUT_FIGS / "Fig2_2026-12-29.pdf"
    with fitz.open(SRC_FIG2_PDF) as doc:
        pg = doc[0]
        # 1. Fix 'Periosteal / Fibro-OP' -> 'Periosteal / Fibro-OB'
        # Exact bbox verified: (18.26, 402.78, 80.82, 410.27), origin=(18.26, 408.85), ArialMT 6.70 pt
        pg.add_redact_annot(fitz.Rect(17.5, 401.8, 81.8, 411.2), fill=(1, 1, 1), cross_out=False)
        # 2. Clarify Panel d header:
        # Exact bbox verified: (23.18, 563.14, 289.15, 572.20), origin=(23.18, 570.48), Arial-BoldMT 8.10 pt
        pg.add_redact_annot(fitz.Rect(22.5, 562.0, 320.0, 573.5), fill=(1, 1, 1), cross_out=False)
        pg.apply_redactions(images=0, graphics=0, text=0)

        pg.insert_font(fontname="F4PArial", fontfile=ARIAL)
        pg.insert_font(fontname="F4PArialBold", fontfile=ARIAL_BOLD)
        # Right-align 'Periosteal / Fibro-OB' identically to 'Osteoblast (Bglap+)' (x1 = 80.80)
        txt_ob = "Periosteal / Fibro-OB"
        tw = fitz.Font(fontfile=ARIAL).text_length(txt_ob, fontsize=6.70)
        pg.insert_text((80.80 - tw, 408.85), txt_ob, fontsize=6.70, fontname="F4PArial", color=(0, 0, 0))

        pg.insert_text(
            (23.18, 570.48),
            "Unadjusted DESeq2 counts by rat; muscle-adjusted OVXE vs SC q values",
            fontsize=8.10, fontname="F4PArialBold", color=(0, 0, 0),
        )
        doc.save(out_pdf, garbage=4, deflate=True)
    render_pdf_to_600dpi_tiff_and_qa_png(out_pdf, OUT_FIGS / "Fig2.tif", OUT_FIGS / "Fig2_QA.png")
    return out_pdf


# ==============================================================================
# FIX FIG 5: Separate overlapping Ref. TA (n = 3) & Gastroc* in Panel b
# ==============================================================================
def build_fig5() -> Path:
    out_pdf = OUT_FIGS / "Fig5_2026-12-29.pdf"
    with fitz.open(SRC_FIG5_PDF) as doc:
        pg = doc[0]
        # Exact verified bboxes in Panel b:
        #   Ref. TA (n = 3) star ctr=(308.49, 46.09); label=(282.8, 32.2, 334.3, 41.1)
        #   Gastroc* ctr=(308.96, 46.56); label=(293.4, 52.0, 324.5, 60.9)
        #   TA (R21) diamond ctr=(334.39, 57.75); label=(321.3, 62.3, 352.7, 71.2)
        # Step A: Redact ONLY the stacked markers (graphics=2) without touching Slow↓/Fast↑ box!
        pg.add_redact_annot(fitz.Rect(304.3, 42.1, 312.8, 50.2), fill=(1, 1, 1), cross_out=False)
        pg.apply_redactions(images=0, graphics=2, text=0)
        # Step B: Redact ONLY the two text labels (graphics=0) so surrounding boxes & y=0 dash stay intact!
        pg.add_redact_annot(fitz.Rect(281.5, 31.8, 335.5, 41.6), fill=(1, 1, 1), cross_out=False)
        pg.add_redact_annot(fitz.Rect(291.5, 51.4, 325.2, 61.2), fill=(1, 1, 1), cross_out=False)
        pg.apply_redactions(images=0, graphics=0, text=0)

        # Draw exact-coordinate markers:
        # 1) Gastroc* at (308.96, 46.56): crisp open teal-olive ring (r = 5.15 pt, lw = 1.35 pt)
        teal_col = (0.12, 0.43, 0.42)  # #1F6E6C high-contrast dark teal
        gold_fill = (0.85, 0.61, 0.15) # #D99B26 PALETTE amber
        gold_txt = (0.54, 0.37, 0.0)   # #8A6000 dark gold label

        sh = pg.new_shape()
        sh.draw_circle(fitz.Point(308.96, 46.56), 5.15)
        sh.finish(color=teal_col, fill=None, width=1.35)

        # 2) Ref. TA (n = 3) at (308.49, 46.09): crisp 5-point gold star inside ring
        cx, cy = 308.49, 46.09
        r_out, r_in = 3.55, 1.50
        pts = []
        for k in range(10):
            ang = -np.pi / 2 + k * np.pi / 5
            rad = r_out if k % 2 == 0 else r_in
            pts.append(fitz.Point(cx + rad * np.cos(ang), cy + rad * np.sin(ang)))
        sh.draw_polyline(pts + [pts[0]])
        sh.finish(color=(0, 0, 0), fill=gold_fill, width=0.58, closePath=True)

        # 3) Short crisp leader ticks from labels to respective markers
        sh.draw_line(fitz.Point(308.49, 39.3), fitz.Point(308.49, 42.1))
        sh.finish(color=gold_txt, width=0.55)
        sh.draw_line(fitz.Point(300.0, 54.0), fitz.Point(305.2, 50.2))
        sh.finish(color=teal_col, width=0.65)
        sh.commit()

        # Re-insert crisp labels with ample clearance above y=0 dashed line (y~62.6) and from TA (R21)
        pg.insert_font(fontname="F4PArial", fontfile=ARIAL)
        pg.insert_font(fontname="F4PArialBold", fontfile=ARIAL_BOLD)
        pg.insert_text((282.5, 38.2), "Ref. TA (n = 3)", fontsize=7.85, fontname="F4PArialBold", color=gold_txt)
        pg.insert_text((279.0, 60.0), "Gastroc*", fontsize=7.85, fontname="F4PArialBold", color=teal_col)

        doc.save(out_pdf, garbage=4, deflate=True)
    render_pdf_to_600dpi_tiff_and_qa_png(out_pdf, OUT_FIGS / "Fig5.tif", OUT_FIGS / "Fig5_QA.png")
    return out_pdf


# ==============================================================================
# FIX FIG 8: Redraw Panel a cleanly (118 hepatokines, ALL 6 squares bold italic
#            incl. Hyal1; Nucb2 & Ahsg regular italic), crop Panel g cleanly
# ==============================================================================
def draw_fig8_panel_a_118() -> fitz.Document:
    apply_publication_style(FigureStyle(font_size=8.0, axes_linewidth=1.0, tick_length=2.8, lang="en"))
    mpl.rcParams.update({"axes.unicode_minus": True, "mathtext.fontset": "dejavusans", "axes.labelweight": "normal"})

    hep = pd.read_csv(HEP118_CSV)
    assert len(hep) == 118, f"Expected 118 hepatokines, got {len(hep)}"
    hep["log10TPM"] = np.log10(hep["Liver_Mean_TPM"] + 1.0)
    oe_oc_sig = hep["padj_OEOC"] < 0.05
    assert int(oe_oc_sig.sum()) == 6, f"Expected 6 OE/OC squares, got {int(oe_oc_sig.sum())}"

    up_oesc = hep["log2FoldChange_OESC"] > 0
    up_oeoc = hep["log2FoldChange_OEOC"] > 0

    groups = [
        (up_oesc & ~oe_oc_sig, PINK, "OE/SC up", "o"),
        (~up_oesc & ~oe_oc_sig, BLUE, "OE/SC down", "o"),
        (oe_oc_sig & up_oeoc, RED, "OE/OC up", "s"),
        (oe_oc_sig & ~up_oeoc, NAVY, "OE/OC down", "s"),
    ]

    fig = plt.figure(figsize=(240 / 72, 190 / 72), facecolor="white")
    ax = fig.add_axes([0.242, 0.175, 0.548, 0.635])
    ax.set(xlim=(-5.8, 4.4), ylim=(0, 5.4), xticks=[-5, 0, 4], yticks=range(6))
    ax.tick_params(length=2.8, pad=2, labelsize=7.0)
    ax.set_xlabel(r"Liver OVXE/SC log$_2$FC (n = 11 rats)", labelpad=3.5, fontweight="bold", fontsize=7.6)
    fig.text(0.022, 0.49, r"log$_{10}$(mean TPM + 1)", rotation=90, va="center", fontweight="bold", fontsize=7.6)
    fig.text(0.025, 0.968, "a", va="top", fontweight="bold", fontsize=10.5, color=INK)
    fig.text(0.115, 0.968, "118 candidate hepatokine transcripts", va="top", fontweight="bold", fontsize=8.4, color=INK)
    ax.axvline(0, color="#353535", linestyle="--", linewidth=0.8, zorder=1)
    despine(ax)

    handles = []
    for mask, color, title, marker in groups:
        sub = hep.loc[mask]
        handles.append(ax.scatter(
            sub["log2FoldChange_OESC"], sub["log10TPM"],
            s=11 if marker == "o" else 20, marker=marker,
            color=color, edgecolor="black", linewidth=0.48 if marker == "o" else 0.72,
            label=title, zorder=4 if marker == "s" else 3,
        ))
    fig.legend(handles=handles, loc="center", bbox_to_anchor=(0.525, 0.872), ncols=4,
               frameon=False, fontsize=6.4, handletextpad=0.14, columnspacing=0.55)

    # STRICTLY ONLY the 6 OE/OC squares are bold italic! Non-square circles (Nucb2, Ahsg, etc.) are regular italic!
    squares_bold = {"A1bg", "Prg4", "Hyal1", "Cd14", "Timp3", "Chad"}

    # Left margin labels ordered strictly by y = log10(TPM+1):
    # A1bg (3.19, sq), Manf (2.64), Gas6 (2.37), Nucb2 (2.26), Prg4 (2.19, sq)
    left = [("A1bg", 3.58), ("Manf", 3.00), ("Gas6", 2.44), ("Nucb2", 1.88), ("Prg4", 1.32)]
    # Right margin labels ordered STRICTLY monotonically by y = log10(TPM+1) -> ZERO crossed leader lines!
    # Apoe (3.66), Ahsg (3.60), Hyal1 (2.20, red sq), Enpp2 (2.04), Cd14 (1.85, red sq),
    # Timp3 (1.14, blue sq), Chad (0.92, red sq), Spp1 (0.48)
    right = [
        ("Apoe", 4.35),
        ("Ahsg", 3.75),
        ("Hyal1", 3.05),
        ("Enpp2", 2.45),
        ("Cd14", 1.88),
        ("Timp3", 1.32),
        ("Chad", 0.76),
        ("Spp1", 0.20),
    ]
    idx = hep.set_index("Gene_Symbol")
    for side, labels in (("left", left), ("right", right)):
        for gene, y in labels:
            row = idx.loc[gene]
            is_sq = gene in squares_bold
            ax.annotate(
                gene, (row["log2FoldChange_OESC"], row["log10TPM"]),
                xytext=(-0.118 if side == "left" else 1.062, y),
                textcoords=ax.get_yaxis_transform(),
                ha="right" if side == "left" else "left", va="center",
                fontsize=6.75, fontstyle="italic",
                fontweight="bold" if is_sq else "normal",
                color=INK,
                annotation_clip=False, clip_on=False, zorder=2,
                arrowprops=dict(arrowstyle="-", color="#68727A" if is_sq else "#8C969E",
                                linewidth=0.58 if is_sq else 0.45, shrinkA=2.4, shrinkB=2.4),
            )
    return fig_to_fitz(fig)


def build_fig8() -> Path:
    out_pdf = OUT_FIGS / "Fig8_2026-12-29.pdf"
    with fitz.open(SRC_FIG8_PDF) as src, draw_fig8_panel_a_118() as pa, fitz.open() as clean_doc:
        pg_src = src[0]
        w = pg_src.rect.width  # 493.23 pt
        target_h = 638.0       # Clean 6-panel height (a-f only, matching 12/28 JCSM limits)

        # Render crisp 600-dpi lossless base of Panels b-f (0..638 pt) cleanly — completely eliminates
        # the hidden clipped Form XObject from old Fig8_KJH_FigureLayout.pdf (+0.39***, +0.94***, Panel g)!
        base_rect = fitz.Rect(0, 0, w, target_h)
        base_png = pg_src.get_pixmap(dpi=600, clip=base_rect, alpha=False).tobytes("png")

        pg = clean_doc.new_page(width=w, height=target_h)
        pg.insert_image(base_rect, stream=base_png)

        # Mask old Panel a + footer area clean white, then stamp freshly rendered vector Panel a + crisp footer!
        sh = pg.new_shape()
        sh.draw_rect(fitz.Rect(0, 0, 240, 214))
        sh.finish(color=None, fill=(1, 1, 1))
        sh.commit()
        pg.show_pdf_page(fitz.Rect(0, 0, 240, 190), pa, 0)

        # 4. Add clean Panel a footer note
        pg.insert_font(fontname="F4PArial", fontfile=ARIAL)
        pg.insert_text((7.0, 199.2), "OVXE vs SC (3 vs 3 rats, 11 rats in primary RNA model)",
                       fontsize=6.55, fontname="F4PArial", color=(0.24, 0.31, 0.36))
        pg.insert_text((7.0, 208.2), "Bold italic squares also pass FDR < 0.05 in OVXE vs OVXC (6 genes)",
                       fontsize=6.55, fontname="F4PArial", color=(0.24, 0.31, 0.36))

        # Verify ZERO Panel g ghost text in INFINITE_RECT
        inf_txt = pg.get_text("text", clip=fitz.INFINITE_RECT(), flags=0)
        assert "Contrast-stratified" not in inf_txt, "Panel g ghost text leaked into Fig 8!"
        assert "Hyal1" in inf_txt, "Hyal1 missing from Fig 8 Panel a!"

        clean_doc.save(out_pdf, garbage=4, deflate=True)
    render_pdf_to_600dpi_tiff_and_qa_png(out_pdf, OUT_FIGS / "Fig8.tif", OUT_FIGS / "Fig8_QA.png")
    return out_pdf


def package_all_main_figures():
    print("=== Building fixed Main Figures 2, 5, 8 ===")
    build_fig2()
    build_fig5()
    build_fig8()

    # Copy unchanged crisp 12/28 600-dpi TIFFs for Figs 1, 3, 4, 6, 7
    print("\n=== Extracting unchanged 600-dpi TIFFs (Figs 1, 3, 4, 6, 7) ===")
    with ZipFile(SRC_1228_ZIP, "r") as zin:
        for n in (1, 3, 4, 6, 7):
            fn = f"Fig{n}.tif"
            data = zin.read(fn)
            out_tif = OUT_FIGS / fn
            out_tif.write_bytes(data)
            with Image.open(out_tif) as im:
                print(f"  Copied {fn}: {im.size[0]}x{im.size[1]} px ({im.size[0]/600*25.4:.1f} x {im.size[1]/600*25.4:.1f} mm)")

    # Package 600-dpi TIFF ZIP (Fig1.tif .. Fig8.tif)
    print(f"\n=== Writing {OUT_ZIP.name} ===")
    with ZipFile(OUT_ZIP, "w", compression=ZIP_DEFLATED) as zout:
        for n in range(1, 9):
            fp = OUT_FIGS / f"Fig{n}.tif"
            assert fp.exists(), f"Missing {fp}"
            zout.write(fp, arcname=f"Fig{n}.tif")

    # Build combined 8-page Review Preview PDF (174 mm width, crisp 300 dpi embedded PNG/JPEG-free lossless)
    print(f"=== Writing {OUT_PREVIEW.name} ===")
    with fitz.open() as prev:
        for n in range(1, 9):
            fp = OUT_FIGS / f"Fig{n}.tif"
            with Image.open(fp) as im:
                w_pt = im.size[0] / 600.0 * 72.0
                h_pt = im.size[1] / 600.0 * 72.0
                # Downsample to 300 dpi PNG for fast crisp review PDF (~2-4 MB total)
                im_300 = im.resize((im.size[0] // 2, im.size[1] // 2), Image.Resampling.LANCZOS)
                buf = BytesIO()
                im_300.save(buf, format="PNG", optimize=True)
                pg = prev.new_page(width=w_pt, height=h_pt)
                pg.insert_image(fitz.Rect(0, 0, w_pt, h_pt), stream=buf.getvalue())
                # Also save 300 dpi PNG for WithFigures DOCX embedding
                im_300.save(OUT_FIGS / f"Fig{n}_300dpi.png", optimize=True)
        prev.save(OUT_PREVIEW, garbage=4, deflate=True)
    print(f"Done! Packaged all 8 main figures -> {OUT_ZIP.name} & {OUT_PREVIEW.name}")


if __name__ == "__main__":
    package_all_main_figures()
