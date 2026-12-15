"""Revise labels in the original figure vectors and append Figure S11."""

import argparse
from html import escape
from pathlib import Path
import re

import pymupdf as fitz

from apply_postn_to_kjh import ROOT, S11_CAPTION, S11_TITLE


FIGURES = ROOT / "figures"
SUPPORT = ROOT / "supporting_information"
WINDOWS_FONTS = Path("C:/Windows/Fonts")
ORIGINAL_SUPPORT = SUPPORT / "Supporting Information_Figures S1-S10.pdf"
REVISED_SUPPORT = SUPPORT / "Supporting Information_Figures S1-S11_KJH_2026-12-14.pdf"


def label_runs(page):
    return [run for block in page.get_text("dict")["blocks"]
            for line in block.get("lines", []) for run in line["spans"]]


def relabel(page, edits):
    spans = label_runs(page)
    replacements = []
    for prior, new in edits:
        old, = [run for run in spans if run["text"] == prior]
        family = "times" if "Serif" in old["font"] else "arial"
        if "Bold" in old["font"]:
            family += "bd"
        font = WINDOWS_FONTS / f"{family}.ttf"
        rect = fitz.Rect(old["bbox"]) + (-.1, .12, .1, -.12)
        page.add_redact_annot(rect, fill=None, cross_out=False)
        replacements.append((font, old, new))
    page.apply_redactions(images=0, graphics=0, text=0)
    for font, old, new in replacements:
        color = tuple(((old["color"] >> bit) & 255)/255 for bit in (16, 8, 0))
        page.insert_text(old["origin"], new, fontsize=old["size"], fontname=font.stem + "_kjh",
                         fontfile=str(font), color=color)


def html_text(page, top, content):
    content = re.sub(r"\*([^*]+)\*", r"<i>\1</i>", escape(content))
    content = re.sub(r"^(Supporting Information Figure S\d+\.)", r"<b>\1</b>", content)
    css = """
@font-face {font-family: Times; src: url(times.ttf);}
@font-face {font-family: Times; src: url(timesi.ttf); font-style:italic;}
@font-face {font-family: Times; src: url(timesbd.ttf); font-weight:bold;}
* {font-family: Times; font-size:10.5pt; line-height:15pt; margin:0}
"""
    spare, scale = page.insert_htmlbox(
        fitz.Rect(68.36, top, page.rect.width-68.36, page.rect.height-54),
        content.replace("\n", "<br/>"), css=css, archive=fitz.Archive(str(WINDOWS_FONTS)),
        scale_low=1,
    )
    if spare < 0 or scale != 1:
        raise ValueError("Supporting Information caption does not fit")


def build_fig4(work):
    fig_path = FIGURES / "Fig4_KJH_2026-12-14_Postn.pdf"
    with fitz.open(FIGURES / "source_pdf/Fig4.pdf") as fig:
        page = fig[0]
        relabel(page, [
            ("Bone-to-TA NicheNet", "Bone ligand–TA"),
            ("screen", "NicheNet screen"),
            ("Same-rat bone–TA coupling", "Paired bone–TA associations"),
            ("Within-group r", "Group-only r"),
            ("TA FAP state reprogramming", "TA stromal and myogenic markers"),
            ("Per-FAP Δlog2 ratio", "Pan-FAP ratio"),
        ])
        page.get_pixmap(dpi=300, alpha=False).save(work / "Fig4.png")
        fig.save(fig_path, garbage=3, deflate=True)
    print(fig_path)


def build_support():
    s3 = ("Supporting Information Figure S3. Candidate bone ligand–TA pathway alignment and FAP marker analyses. "
          "(a) Candidate patterns for Notch, SMAD and insulin-response pathways. Signed NicheNet ranked periostin "
          "first among bone ligand candidates (BH q = 0.00133). Same-animal correlations involved 10 rats. "
          "The group-only associations marked with a dagger are nominal. (b) Factorial DESeq2 contrasts for 12 TA "
          "stromal and myogenic markers. (c) Log2 expression ratios relative to *Pdgfra* and three pan-FAP markers "
          "(*Pdgfra*, *Cd34* and *Dcn*). The *Sfrp2* pan-FAP-normalised ratio increased by 2.30 log2 units "
          "(BH q = 0.0292). These ratios describe relative transcript abundance.")

    with fitz.open(ORIGINAL_SUPPORT) as support:
        assert len(support) == 21
        relabel(support[0], [
            ("Supporting Information Figures S1–S10", "Supporting Information Figures S1–S11"),
            ("Figure S3. Bone-to-TA Push-Pull sign-of-action mechanism and full TA FAP DESeq2 profiling.",
             "Figure S3. Candidate bone ligand–TA pathway alignment and FAP marker analyses."),
        ])
        html_text(support[0], 580, f"Figure S11. {S11_TITLE}.")

        geometry = support[5].rect
        support.delete_page(5)
        new_s3 = support.new_page(pno=5, width=geometry.width, height=geometry.height)
        html_text(new_s3, 58, s3)
        relabel(support[6], [
            ("Forensically Audited Sign-of-Action Convergence: Bone Inhibitory Surge (Push) + Anabolic Loss (Pull) -> TA Suppression",
             "Candidate alignment of bone ligands with TA pathways"),
            ("Bone 6.0x TA | Periosteal origin", "Bone 6.0× TA. Periosteal expression"),
            ("Receptor-competent TA muscle", "TA receptor transcripts detected"),
            ("Denominator-Free Per-FAP Shift: Delta log2(Gene / FAP Denom.) +/- 95% CI",
             "Log2(gene / FAP marker ratio) with 95% CI"),
            ("Per-FAP Ratio Cancels Myofiber Atrophy Bias", "Relative expression normalised to FAP markers"),
        ])
        s11 = support.new_page(width=geometry.width, height=geometry.height)
        html_text(s11, 58, f"Supporting Information Figure S11. {S11_TITLE}.\n{S11_CAPTION}")
        dotplot = ROOT / "analysis_postn_single_nucleus_2026-12-14/Postn_muscle_cell_type_dotplot.pdf"
        with fitz.open(dotplot) as art:
            assert len(art) == 1
            support.insert_pdf(art)
        support.save(REVISED_SUPPORT, garbage=3, deflate=True)
    print(REVISED_SUPPORT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    build_fig4(args.work)
    build_support()
