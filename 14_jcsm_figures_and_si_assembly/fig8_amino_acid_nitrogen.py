import csv
from pathlib import Path
import sys

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle
import pymupdf as fitz


BUILD = Path(__file__).resolve().parent
ROOT = BUILD.parents[2]
DATA = ROOT.parent / "MultiOrgan_LogicBridge_DeepAnalysis_2026-12-14" / "tables"
FIGURES = ROOT / "figures"
BASE = BUILD.parent / "manuscript-figures" / "Fig8_KJH_FigureLayout.pdf"
NAME = "Fig8_KJH_2026-12-15_AminoAcidNitrogen"
sys.path.insert(0, str(ROOT.parents[1] / ".agents/skills/scientific-figure-making/scripts"))
from figures4papers_style import FigureStyle, PALETTE, apply_publication_style


def read_table(filename):
    with (DATA / filename).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


circuit = "CircuitB_Cahill_BCAA_Urea"
metabolites = {
    (row["Organ"], row["Analyte"]): row
    for row in read_table("04b_ThreeCircuits_10Organ_Audited_MetaboliteMatrix.csv")
    if row["Circuit"].startswith(circuit)
}
rna = {
    row["Gene_Symbol"]: row
    for row in read_table("04a_ThreeCircuits_4Organ_RNA_EnzymeMatrix.csv")
    if row["Circuit"].startswith(circuit)
}

apply_publication_style(FigureStyle(font_size=9, lang="en"))
ink = "#161D24"
muted = "#41525E"
rule = "#CAD4DA"
blue = PALETTE["blue_main"]
red = PALETTE["red_strong"]
tag_bg = "#EDF2F6"


def signed(value):
    return f"{float(value):+.2f}".replace("-", "−")


def draw_exhibit(width):
    height = 209
    fig = plt.figure(figsize=(width / 72, height / 72))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, width), ylim=(height, 0))
    ax.set_axis_off()

    def label(x, y, value, size=8.8, color=ink, ha="left", weight="normal", style="normal"):
        ax.text(x, y, value, fontsize=size, color=color, ha=ha, va="center", fontweight=weight, fontstyle=style)

    def line(x0, x1, y, color=rule, lw=0.55):
        ax.plot((x0, x1), (y, y), color=color, lw=lw, solid_capstyle="butt")

    def panel(x, code, name, design):
        line(x, x + 153, 4, blue, 1.05)
        label(x, 16, code, 10.8, weight="bold")
        label(x + 14, 16, name, 9.1, weight="bold")
        label(x, 29, design, 7.8, color=muted)

    left, middle, right = 7, 170, 333
    panel(left, "e", "Serum amino acids", "OVXE vs OVXC (1 rat/group)")
    label(left, 45, "Serum (µM)", 7.7, weight="bold")
    label(left + 109, 45, "OVXC", 7.7, ha="right", weight="bold")
    label(left + 150, 45, "OVXE", 7.7, ha="right", color=red, weight="bold")
    for i, (code, name) in enumerate((("Asn", "Asparagine"), ("Cit", "Citrulline"),
                                       ("Pro", "Proline"), ("Gln", "Glutamine"))):
        row = metabolites[("Blood", code)]
        assert {row["Flag_OVXC"], row["Flag_OVXE"]} == {"InRange_LLOQ_ULOQ"}
        y = 60 + i * 15
        line(left, left + 153, y - 8)
        label(left, y, name)
        label(left + 109, y, f"{float(row['OVXC_uM']):g}", ha="right")
        label(left + 150, y, f"{float(row['OVXE_uM']):g}", ha="right", color=red, weight="bold")

    panel(middle, "f", "Muscle amino acid pools", "OVXE vs OVXC (1 rat/group)")
    label(middle, 45, r"log$_2$FC", 7.7, weight="bold")
    cols = [("Ala", "Alanine", middle + 104), ("Gln", "Glutamine", middle + 152)]
    for _, title, x in cols:
        label(x, 45, title, 7.7, weight="bold", ha="right")
    for i, (organ, name) in enumerate((("TA", "TA"), ("Soleus", "Soleus"), ("EDL", "EDL"),
                                        ("Gastroc", "Gastrocnemius"), ("Femoral", "Femoral"))):
        y = 58 + i * 14
        line(middle, middle + 153, y - 7)
        label(middle, y, name)
        for code, _, x in cols:
            row = metabolites[(organ, code)]
            if (organ, code) == ("Gastroc", "Gln"):
                assert row["Flag_OVXE"] == ">Serum_ULOQ_Flag"
                label(x, y, "—", ha="right", color=muted)
                continue
            assert {row["Flag_OVXC"], row["Flag_OVXE"]} == {"InSerumRange_MatrixUnverified"}
            value = float(row["Audited_LFC_OVXE_vs_OVXC"])
            label(x, y, signed(value), ha="right", weight="bold", color=blue if value < 0 else red)
    label(middle, 130, "— OVXE value above serum ULOQ", 7.1, color=muted)

    panel(right, "g", "Periportal nitrogen genes", "Rat liver, OVXE vs SC (3 rats/group)")
    label(right, 45, "Gene", 7.7, weight="bold")
    label(right + 151, 45, r"log$_2$ fold change", 7.7, ha="right", weight="bold")
    for i, gene in enumerate(("Gpt", "Gls2", "Ass1", "Asl")):
        y = 60 + i * 15
        line(right, right + 153, y - 8)
        label(right, y, gene, style="italic")
        label(right + 151, y, signed(rna[gene]["Liver_OESC_lfc"]), ha="right", color=red, weight="bold")
    label(right, 119, f"Gpt {signed(rna['Gpt']['Liver_OEOC_lfc'])} in OVXE vs OVXC", 7.6, weight="bold")
    label(right, 130, "OVXE 3 rats, OVXC 2 rats (3 libraries)", 7.1, color=muted)

    ax.add_patch(Rectangle((7, 143), width - 14, 59, facecolor=tag_bg, edgecolor="none"))
    label(13, 154, "h", 10.8, weight="bold")
    label(27, 154, "Hypothesised inter-organ route", 9.2, weight="bold")
    boxes = [(14, 111, "Muscle amino acid pools"), (192, 111, "Circulating substrates"),
             (370, 109, "Periportal N handling")]
    for x, box_width, name in boxes:
        ax.add_patch(Rectangle((x, 164), box_width, 17, facecolor="white", edgecolor="#9CAAB2", linewidth=0.65))
        label(x + box_width / 2, 172.5, name, 8.0, ha="center", weight="bold")
    for x0, x1 in ((130, 187), (308, 365)):
        ax.add_patch(FancyArrowPatch((x0, 172.5), (x1, 172.5), arrowstyle="-|>", mutation_scale=8,
                                    linewidth=1.1, linestyle=(0, (3, 2)), color=muted))
    label(14, 192, "Dashed arrows indicate proposed transfer. Portal delivery and nitrogen flux remain unresolved.",
          7.9, color=muted)

    pdf = BUILD / "panels_e-h.pdf"
    fig.savefig(pdf, facecolor="white")
    plt.close(fig)
    return pdf


def show_sample(page, x, y, lines):
    for offset, text in enumerate(lines):
        page.insert_text((x, y + 9.1 * offset), text, fontname="helv", fontsize=7.5, color=(0.22, 0.29, 0.33))


with fitz.open(BASE) as original:
    width, height = original[0].rect.width, original[0].rect.height
    with fitz.open(draw_exhibit(width)) as exhibit, fitz.open() as full:
        gap = 24
        lower_top = height + 2 * gap
        page = full.new_page(width=width, height=lower_top + exhibit[0].rect.height)
        split = 192
        page.show_pdf_page(fitz.Rect(0, 0, width, split), original, 0, clip=fitz.Rect(0, 0, width, split))
        page.show_pdf_page(fitz.Rect(0, split + gap, width, height + gap), original, 0,
                           clip=fitz.Rect(0, split, width, height))
        show_sample(page, 7, split + 4, ("OVXE vs SC (3 rats/group)",
                     "Squares: OVXE 3 rats vs OVXC 2 rats (3 libraries)"))
        show_sample(page, 246, split + 4, ("Reference expression (no treatment contrast)", "n = 5 rodent bone atlases"))
        show_sample(page, 7, height + gap + 4, ("OVXE vs SC: liver RNA (3 rats/group)",
                     "Liver metabolomics (1 rat/group, independent cohort)"))
        show_sample(page, 246, height + gap + 4, ("OVXE vs OVXC: metabolomics (1 rat/group)",
                     "Rank correlation across analytes"))
        page.show_pdf_page(fitz.Rect(0, lower_top, width, page.rect.height), exhibit, 0)

        full.save(FIGURES / f"{NAME}.pdf", garbage=4, deflate=True)
        page.get_pixmap(dpi=450, alpha=False).save(FIGURES / f"{NAME}.png")
        page.get_pixmap(dpi=160, alpha=False).save(BUILD / "full-review.png")
        exhibit[0].get_pixmap(dpi=230, alpha=False).save(BUILD / "panels_e-h.png")
        print(f"{NAME}: {width:.1f} × {page.rect.height:.1f} pt")
