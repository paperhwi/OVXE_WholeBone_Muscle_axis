"""Build Fig. 7a–i and integrate its narrative in the current KJH manuscript."""

from copy import deepcopy
from io import BytesIO
from pathlib import Path
import re
import sys
from zipfile import ZipFile

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Pt
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pymupdf as fitz


BUILD = Path(__file__).resolve().parent
ROOT = BUILD.parents[2]
DATA = ROOT / "analysis_public_logic_gap_2026-12-15"
BASE_FIGURE = BUILD.parent / "manuscript-figures/Fig7_KJH_FigureLayout.pdf"
STEM = "Manuscript with figures KJH_revised_2026-12-15_FourOrgan"
SOURCE = ROOT / "manuscript" / f"{STEM}_PublicReference_Figures4Papers.docx"
OUTPUT = ROOT / "manuscript" / f"{STEM}_Fig7_IntegratedPublicReference.docx"
FIGURE = ROOT / "figures/Fig7_KJH_2026-12-15_IntegratedPublicReference"
CORE = ["Gpt", "Gls2", "Ass1", "Asl"]
REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}embed"

sys.path.insert(0, str(ROOT.parents[1] / ".agents/skills/scientific-figure-making/scripts"))
from figures4papers_style import FigureStyle, PALETTE, apply_publication_style, despine


def draw_public_row(width):
    """Render the three former Fig. 9 plots at the existing Fig. 7 print width."""
    apply_publication_style(FigureStyle(font_size=8.5, axes_linewidth=1.10, tick_length=2.7, lang="en"))
    mpl.rcParams.update({"axes.unicode_minus": True, "mathtext.fontset": "dejavusans", "axes.labelweight": "normal"})
    ink, muted = "#18222A", "#4A5B65"
    blue, red, teal, navy = (PALETTE[k] for k in ("blue_secondary", "red_strong", "teal", "blue_main"))
    height = 171
    fig = plt.figure(figsize=(width / 72, height / 72), facecolor="white")
    fig.add_artist(plt.Line2D((5 / width, 487 / width), (1 - 4 / height,) * 2,
                              transform=fig.transFigure, color="#BFCBD2", lw=.65))
    fig.text(5 / width, 1 - 17 / height, "Independent public reference comparisons",
             fontsize=9.1, color=ink, fontweight="bold", va="baseline")

    for index, (letter, title, design, start) in enumerate((
        ("g", "Rat liver zonation", "Healthy Wistar Visium, 2 sections", 5),
        ("h", "Rat liver ethanol response", "GSE33785, 12 rats/group", 169),
        ("i", "Arteriovenous gradients", "Fasted pigs, 5 animals", 334),
    )):
        fig.text(start / width, 1 - 33 / height, letter, fontsize=11.4, fontweight="bold", color=ink)
        fig.text((start + 14) / width, 1 - 32 / height, title, fontsize=9.0, fontweight="bold", color=ink)
        fig.text((start + 14) / width, 1 - 44 / height, design, fontsize=7.55, color=muted)
    fig.text(183 / width, 1 - 54 / height, "Ethanol vs pair-fed carbohydrate", fontsize=7.55, color=muted)
    fig.text(348 / width, 1 - 54 / height, "Median of 10 draws per bed", fontsize=7.55, color=muted)

    def panel(left, panel_width):
        axis = fig.add_axes([left / width, 1 - 130 / height, panel_width / width, 68 / height])
        despine(axis)
        axis.tick_params(axis="both", labelsize=7.75, pad=2)
        return axis

    g = panel(33, 121)
    spatial = pd.read_csv(DATA / "01_rat_spatial_zonation.csv")
    spatial = spatial.loc[spatial.tail_fraction.eq(.25)].pivot(index="gene", columns="section", values="portal_central_log2_ratio")
    y = np.arange(len(CORE))
    for section, shift, col, hatch in (("A1", -.16, blue, ""), ("B1", .16, teal, "//")):
        g.barh(y + shift, spatial.loc[CORE, section], height=.30, color=col, edgecolor="black",
               linewidth=1.0, hatch=hatch, label=f"Section {section}")
    g.set(yticks=y, yticklabels=CORE, ylim=(3.54, -.56), xlim=(0, 1.06), xticks=[0, .25, .5, .75, 1])
    g.set_xlabel(r"log$_2$ periportal / pericentral", labelpad=2, fontsize=7.9)
    g.legend(loc="upper center", bbox_to_anchor=(.52, -.43), ncol=2, frameon=False, fontsize=7.4,
             handlelength=1.15, columnspacing=.9, borderpad=.12, handletextpad=.35)

    h = panel(199, 119)
    etoh = pd.read_csv(DATA / "03_rat_ethanol_baseline_GSE33785.csv")
    subset = etoh.loc[etoh.layer.eq("author_batch_corrected_RMA") & etoh["filter"].eq("all_t0") & etoh.control.eq("Carbohydrate")].set_index("gene")
    assert subset.loc[CORE, "n_ethanol"].eq(12).all() and subset.loc[CORE, "n_control"].eq(12).all()
    effects = subset.loc[CORE, "ethanol_minus_control_log2_RMA"]
    h.barh(y, effects, height=.54, color=red, edgecolor="black", linewidth=1.0)
    for row, value in enumerate(effects):
        h.text(value + .025, row, f"{value:+.2f}", ha="left", va="center", fontsize=7.65, color=ink)
    h.set(yticks=y, yticklabels=CORE, ylim=(3.54, -.56), xlim=(0, 1.37), xticks=[0, .4, .8, 1.2])
    h.set_xlabel(r"Difference in mean log$_2$ RMA", labelpad=2, fontsize=7.9)
    for axis in (g, h):
        for label in axis.get_yticklabels():
            label.set_fontstyle("italic")

    i = panel(375, 112)
    ratios = pd.read_csv(DATA / "02_pig_arteriovenous_gradients.csv")
    values = ratios.pivot(index="vascular_bed", columns="metabolite", values="median_ratio").loc[["leg", "portal", "liver"]]
    i.axvline(1, color=muted, lw=.8, ls=(0, (3, 2)))
    for m, shift, col, marker in (("alanine", -.14, navy, "o"), ("glutamine", .14, red, "D")):
        i.scatter(values[m], np.arange(3) + shift, s=30, marker=marker, color=col, edgecolors="black",
                  linewidths=.65, label=m.capitalize(), zorder=3)
    i.set(yticks=range(3), yticklabels=["Hindlimb", "Portal", "Liver"], ylim=(2.55, -.55),
          xlim=(.74, 1.56), xticks=[.8, 1, 1.2, 1.4])
    i.set_xlabel("Outflow / inflow", labelpad=2, fontsize=7.9)
    i.legend(loc="upper center", bbox_to_anchor=(.53, -.43), ncol=2, frameon=False, fontsize=7.4,
             handlelength=.9, columnspacing=.7, borderpad=.12, handletextpad=.3)

    temporary = BUILD / "figure7_public_row.pdf"
    fig.savefig(temporary, facecolor="white")
    plt.close(fig)
    return temporary


def make_figure():
    with fitz.open(BASE_FIGURE) as first:
        width, height = first[0].rect.width, first[0].rect.height
        gap = 7
        with fitz.open(draw_public_row(width)) as row, fitz.open() as full:
            combined_height = height + gap + row[0].rect.height
            page = full.new_page(width=width, height=combined_height)
            page.show_pdf_page(fitz.Rect(0, 0, width, height), first, 0)
            page.show_pdf_page(fitz.Rect(0, height + gap, width, combined_height), row, 0)
            full.save(FIGURE.with_suffix(".pdf"), garbage=4, deflate=True)
            page.get_pixmap(dpi=450, alpha=False).save(FIGURE.with_suffix(".png"))
            page.get_pixmap(dpi=156, alpha=False).save(BUILD / "figure_review.png")
    return width, combined_height


def find(paragraphs, start):
    matches = [p for p in paragraphs if p.text.startswith(start)]
    assert len(matches) == 1, start
    return matches[0]


def replace(paragraph, old, new):
    assert paragraph.text.count(old) == 1, old
    start = paragraph.text.index(old)
    end = start + len(old)
    marked = []
    offset = 0
    for run in paragraph.runs:
        limit = offset + len(run.text)
        if offset < end and limit > start:
            marked.append((run, offset))
        offset = limit
    first, first_offset = marked[0]
    last, last_offset = marked[-1]
    prefix = first.text[:start - first_offset]
    suffix = last.text[end - last_offset:]
    if first is last:
        first.text = prefix + new + suffix
    else:
        first.text = prefix + new
        for run, _ in marked[1:-1]:
            paragraph._p.remove(run._r)
        last.text = suffix


def main_count(document):
    paragraphs = document.paragraphs
    start = next(i for i,p in enumerate(paragraphs) if p.text == "Introduction")
    end = next(i for i,p in enumerate(paragraphs) if p.text == "Acknowledgements")
    content = " ".join(p.text for p in paragraphs[start+1:end] if not p.style.name.startswith("Heading"))
    content = re.sub(r"\[(?:PLANNED – NOT YET PERFORMED|PRELIMINARY – RAW DATA PENDING; NOT A RESULT)\]\s*", "", content)
    return sum(bool(re.search(r"[A-Za-z0-9]", word)) for word in content.split())


def update_word(width, height):
    doc = Document(SOURCE)
    paragraphs = doc.paragraphs
    assert len(doc.inline_shapes) == 9 and main_count(doc) == 4523
    heading = find(paragraphs, "Periportal liver remodelling at a compensated stage")
    replace(heading, "Periportal liver remodelling at a compensated stage", "Periportal liver remodelling and public reference comparisons")
    local = find(paragraphs, "OVXE versus SC liver showed")
    public = find(paragraphs, "In healthy rat liver, Gpt")
    public_heading = find(paragraphs, "Public references for periportal nitrogen metabolism")
    for old, new in (("Figure 9a", "Figure 7g"), ("Figure 9b", "Figure 7h"), ("Figure 9c", "Figure 7i")):
        replace(public, old, new)
    local._p.addnext(public._p)
    public_heading._p.getparent().remove(public_heading._p)
    discussion = find(paragraphs, "In ovariectomised rats, ethanol exposure was accompanied")
    replace(discussion, "The external rat profiles support periportal localisation and ethanol responsiveness.",
            "The external rat profiles support periportal localisation and ethanol responsiveness (Figure 7g,h). "
            "The porcine arteriovenous gradients provide a reference for amino acid exchange (Figure 7i).")

    caption7 = find(paragraphs, "Fig. 7 Spatially anchored")
    caption8 = find(paragraphs, "Fig. 8 Hepatokines")
    caption9 = find(paragraphs, "Fig. 9 Public reference comparisons")
    replace(caption7, "Spatially anchored periportal liver remodelling.",
            "Spatially anchored periportal liver remodelling and independent reference comparisons.")
    old_text = caption9.text.split(" (a) ", 1)[1]
    addition = " (g) " + old_text.replace(" (b) ", " (h) ").replace(" (c) ", " (i) ")
    new_caption_part = caption7.add_run(addition)
    if caption9.runs[-1]._r.rPr is not None:
        new_caption_part._r.insert(0, deepcopy(caption9.runs[-1]._r.rPr))
    caption7.paragraph_format.keep_together = True

    # Transfer the boundary of the wide figure section back to the final figure legend.
    section = caption9._p.pPr.sectPr
    assert section is not None and caption8._p.pPr.sectPr is None
    caption8._p.pPr.append(section)
    obsolete_drawing = caption9._p.getprevious()
    assert len(obsolete_drawing.xpath(".//w:drawing")) == 1
    obsolete_id = obsolete_drawing.xpath(".//a:blip")[0].get(REL)
    obsolete_part = str(doc.part.related_parts[obsolete_id].partname).lstrip("/")
    assert obsolete_part == "word/media/image9.png"
    obsolete_drawing.getparent().remove(obsolete_drawing)
    caption9._p.getparent().remove(caption9._p)

    drawing7 = doc.inline_shapes[6]
    image_rel = drawing7._inline.xpath(".//a:blip")[0].get(REL)
    image_name = str(doc.part.related_parts[image_rel].partname).lstrip("/")
    assert image_name == "word/media/image7.png"
    # Fit the combined plate on one manuscript page, with the full legend on the next page.
    visible_height = 731
    drawing7.width = Pt(visible_height * width / height)
    drawing7.height = Pt(visible_height)
    drawing_para = paragraphs[paragraphs.index(caption7) - 1]
    drawing_para.alignment = WD_ALIGN_PARAGRAPH.CENTER
    drawing_para.paragraph_format.keep_with_next = False
    drawing_para.paragraph_format.space_before = Pt(0)
    drawing_para.paragraph_format.space_after = Pt(0)

    count = find(paragraphs, "Counts: Title")
    revised_count = count.text.replace("4523 words", f"{main_count(doc)} words").replace("Figures 9.", "Figures 8.")
    assert count.text != revised_count and "Figures 8." in revised_count
    for run in count.runs[1:]:
        count._p.remove(run._r)
    count.runs[0].text = revised_count

    doc.part.drop_rel(obsolete_id)
    assert len(doc.inline_shapes) == 8 and all("Figure 9" not in p.text and "Fig. 9" not in p.text for p in doc.paragraphs)
    buffer = BytesIO()
    doc.save(buffer)
    png = FIGURE.with_suffix(".png").read_bytes()
    edited = {"word/document.xml", "word/_rels/document.xml.rels"}
    with ZipFile(SOURCE) as before, ZipFile(buffer) as authored, ZipFile(OUTPUT, "w") as final:
        assert obsolete_part not in authored.namelist()
        for item in before.infolist():
            name = item.filename
            if name == obsolete_part:
                continue
            content = png if name == image_name else authored.read(name) if name in edited else before.read(name)
            final.writestr(item, content)
    print(f"Saved {OUTPUT.name} with eight main figures")


if __name__ == "__main__":
    update_word(*make_figure())
