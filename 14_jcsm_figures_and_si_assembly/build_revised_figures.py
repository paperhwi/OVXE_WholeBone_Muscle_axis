"""Build logic-revised vector Figures 3, 6, 7, and 8 for the 2026-12-15 JCSM package.

Fixes applied:
- Fig. 3: Remove cell-as-replicate 'P = 6.2e-9' in Panel b (keep descriptive library-level 2.17x).
- Fig. 6: Replace causal 'vWAT mass-loss drivers' title in Panel c with 'vWAT remodelling & identity markers'.
- Fig. 7: Keep liver periportal zonation (a-f) + 2-column rat liver benchmarks (g: Wistar rat Visium; h: GSE33785 rat ethanol).
          Move fasted pig arteriovenous gradients out of Fig. 7 into Fig. 8g.
- Fig. 8: Remove descriptive feature-wise P asterisks (***, **, *, ns) from n=1/group Panel d and add common-panel
          sensitivity note. Reorganize bottom exhibit (e-h) into Serum AA (e), Muscle AA pools (f), Fasted pig
          arteriovenous gradients (g), and Hypothesised inter-organ route with liver periportal N gene summary (h).
"""

import csv
from pathlib import Path
import sys

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle
import numpy as np
import pandas as pd
import pymupdf as fitz


WORK = Path(__file__).resolve().parent
ROOT = WORK.parent
FIGURES = ROOT / "figures"
BUILD_FIGS = ROOT / "presentation_2026-12-15/.build/manuscript-figures"
PUBLIC_DATA = ROOT / "analysis_public_logic_gap_2026-12-15"
BRIDGE_DATA = ROOT.parent / "MultiOrgan_LogicBridge_DeepAnalysis_2026-12-14/tables"

sys.path.insert(0, str(ROOT.parents[1] / ".agents/skills/scientific-figure-making/scripts"))
from figures4papers_style import FigureStyle, PALETTE, apply_publication_style, despine

ARIAL = "C:/Windows/Fonts/arial.ttf"
ARIAL_BOLD = "C:/Windows/Fonts/arialbd.ttf"


def signed(val):
    return f"{float(val):+.2f}".replace("-", "−")


def save_dual(doc, stem, dpi=450):
    pdf_path = FIGURES / f"{stem}.pdf"
    png_path = FIGURES / f"{stem}.png"
    doc.save(pdf_path, garbage=4, deflate=True)
    doc[0].get_pixmap(dpi=dpi, alpha=False).save(png_path)
    print(f"Saved {pdf_path.name} ({doc[0].rect.width:.1f} x {doc[0].rect.height:.1f} pt)")
    return pdf_path, png_path


def redact_spans(page, match_fn, replacements=None):
    """Redact matched text spans cleanly using tight glyph-height rects without touching neighbouring lines."""
    hits = []
    for block in page.get_text("dict")["blocks"]:
        for line in block.get("lines", []):
            for span in line["spans"]:
                t = span["text"].strip()
                if match_fn(t, span):
                    x0, y0, x1, y1 = span["bbox"]
                    _, oy = span["origin"]
                    sz = span["size"]
                    # Tight vertical band around actual glyph ascender/baseline to avoid touching adjacent rows
                    rect = fitz.Rect(x0 - 0.25, max(y0 + 0.2, oy - 0.72 * sz), x1 + 0.25, min(y1 - 0.2, oy + 0.14 * sz))
                    page.add_redact_annot(rect, fill=(1, 1, 1), cross_out=False)
                    hits.append((t, span))
    page.apply_redactions(images=0, graphics=0, text=0)
    if replacements:
        page.insert_font(fontname="F4PArial", fontfile=ARIAL)
        page.insert_font(fontname="F4PArialBold", fontfile=ARIAL_BOLD)
        for text_old, span in hits:
            if text_old in replacements:
                new_text, bold, color, dx, dy, sz_override = replacements[text_old]
                ox, oy = span["origin"]
                page.insert_text(
                    (ox + dx, oy + dy),
                    new_text,
                    fontsize=sz_override if sz_override is not None else span["size"],
                    fontname="F4PArialBold" if bold else "F4PArial",
                    color=color,
                )
    return hits


def build_fig3():
    """Remove cell-level 'P = 6.2e-9' in Fig. 3b and place descriptive '(1 lib/timepoint)' above the bracket."""
    src = BUILD_FIGS / "Fig3_KJH_FigureLayout.pdf"
    with fitz.open(src) as doc:
        pg = doc[0]
        red = (0.71, 0.26, 0.26)
        hits = redact_spans(
            pg,
            lambda t, s: t in ("P = 6.2e-9", "2.17×"),
            replacements={
                "2.17×": ("2.17×", True, red, 0.0, 0.0, 8.0),
                "P = 6.2e-9": ("(1 lib/timepoint)", False, (0.28, 0.35, 0.40), -5.5, -0.5, 6.4),
            },
        )
        assert len(hits) == 2, f"Expected 2 spans in Fig 3b, found {len(hits)}"
        return save_dual(doc, "Fig3_KJH_2026-12-15_LogicRevised")


def build_fig6():
    """Replace causal 'vWAT mass-loss drivers' panel c title with 'vWAT remodelling & identity markers'."""
    src = FIGURES / "source_pdf/Fig6.pdf"
    with fitz.open(src) as doc:
        pg = doc[0]
        hits = redact_spans(
            pg,
            lambda t, s: t == "vWAT mass-loss drivers",
            replacements={
                "vWAT mass-loss drivers": (
                    "vWAT remodelling & identity markers",
                    True,
                    (0.0, 0.0, 0.0),
                    0.0,
                    0.0,
                    8.9,
                )
            },
        )
        assert len(hits) == 1, f"Expected 1 title span in Fig 6c, found {len(hits)}"
        return save_dual(doc, "Fig6_KJH_2026-12-15_LogicRevised")


def draw_fig7_rat_benchmarks(width):
    """Render clean 2-panel rat liver benchmark row (g: Wistar rat Visium; h: GSE33785 rat ethanol)."""
    apply_publication_style(FigureStyle(font_size=8.6, axes_linewidth=1.15, tick_length=2.8, lang="en"))
    mpl.rcParams.update({"axes.unicode_minus": True, "mathtext.fontset": "dejavusans", "axes.labelweight": "normal"})
    ink, muted = "#18222A", "#4A5B65"
    blue, red, teal = PALETTE["blue_secondary"], PALETTE["red_strong"], PALETTE["teal"]
    CORE = ["Gpt", "Gls2", "Ass1", "Asl"]
    height = 178
    fig = plt.figure(figsize=(width / 72, height / 72), facecolor="white")
    fig.add_artist(plt.Line2D((5 / width, (width - 6) / width), (1 - 4 / height,) * 2,
                              transform=fig.transFigure, color="#BFCBD2", lw=0.7))
    fig.text(5 / width, 1 - 17 / height, "Independent rat liver reference benchmarks",
             fontsize=9.2, color=ink, fontweight="bold", va="baseline")

    for letter, title, design, start in (
        ("g", "Rat liver periportal zonation", "Healthy Wistar Visium, 2 sections (25% tails)", 5),
        ("h", "Independent rat liver ethanol response", "GSE33785, 12 rats/group (ethanol vs carbohydrate pair-fed)", 254),
    ):
        fig.text(start / width, 1 - 33 / height, letter, fontsize=11.4, fontweight="bold", color=ink)
        fig.text((start + 14) / width, 1 - 32 / height, title, fontsize=9.0, fontweight="bold", color=ink)
        fig.text((start + 14) / width, 1 - 44 / height, design, fontsize=7.55, color=muted)

    def make_ax(left, w):
        ax = fig.add_axes([left / width, 1 - 130 / height, w / width, 75 / height])
        despine(ax)
        ax.tick_params(axis="both", labelsize=8.0, pad=2.5)
        return ax

    # Panel g: Wistar rat Visium
    g = make_ax(38, 192)
    spatial = pd.read_csv(PUBLIC_DATA / "01_rat_spatial_zonation.csv")
    spatial = spatial.loc[spatial.tail_fraction.eq(0.25)].pivot(
        index="gene", columns="section", values="portal_central_log2_ratio"
    )
    y = np.arange(len(CORE))
    for section, shift, col, hatch in (("A1", -0.18, blue, ""), ("B1", 0.18, teal, "//")):
        vals = spatial.loc[CORE, section]
        g.barh(y + shift, vals, height=0.31, color=col, edgecolor="black",
               linewidth=1.0, hatch=hatch, label=f"Section {section}")
        for idx, v in enumerate(vals):
            g.text(v + 0.02, idx + shift, f"+{v:.2f}", ha="left", va="center", fontsize=6.4, color=ink)
    g.set(yticks=y, yticklabels=CORE, ylim=(3.55, -0.55), xlim=(0, 1.08), xticks=[0, 0.25, 0.5, 0.75, 1.0])
    g.set_xlabel(r"log$_2$ periportal / pericentral expression", labelpad=2.5, fontsize=8.0)
    g.legend(loc="upper center", bbox_to_anchor=(0.48, -0.36), ncol=2, frameon=False, fontsize=7.6,
             handlelength=1.2, columnspacing=1.2, borderpad=0.1, handletextpad=0.4)

    # Panel h: GSE33785 rat ethanol
    h = make_ax(290, 186)
    etoh = pd.read_csv(PUBLIC_DATA / "03_rat_ethanol_baseline_GSE33785.csv")
    subset = etoh.loc[
        etoh.layer.eq("author_batch_corrected_RMA")
        & etoh["filter"].eq("all_t0")
        & etoh.control.eq("Carbohydrate")
    ].set_index("gene")
    assert subset.loc[CORE, "n_ethanol"].eq(12).all() and subset.loc[CORE, "n_control"].eq(12).all()
    effects = subset.loc[CORE, "ethanol_minus_control_log2_RMA"]
    h.barh(y, effects, height=0.56, color=red, edgecolor="black", linewidth=1.0)
    for row, value in enumerate(effects):
        h.text(value + 0.028, row, f"{value:+.2f}", ha="left", va="center", fontsize=7.8, color=ink, fontweight="bold")
    h.set(yticks=y, yticklabels=CORE, ylim=(3.55, -0.55), xlim=(0, 1.34), xticks=[0, 0.4, 0.8, 1.2])
    h.set_xlabel(r"Difference in mean log$_2$ RMA", labelpad=2.5, fontsize=8.0)

    for ax in (g, h):
        for lbl in ax.get_yticklabels():
            lbl.set_fontstyle("italic")

    tmp = WORK / "tmp_fig7_rat_benchmarks.pdf"
    fig.savefig(tmp, facecolor="white")
    plt.close(fig)
    return tmp


def build_fig7():
    """Assemble Fig. 7a-h (liver periportal zonation + independent rat liver benchmarks only)."""
    base = BUILD_FIGS / "Fig7_KJH_FigureLayout.pdf"
    with fitz.open(base) as first:
        w, h = first[0].rect.width, first[0].rect.height
        gap = 7
        with fitz.open(draw_fig7_rat_benchmarks(w)) as row, fitz.open() as full:
            comb_h = h + gap + row[0].rect.height
            pg = full.new_page(width=w, height=comb_h)
            pg.show_pdf_page(fitz.Rect(0, 0, w, h), first, 0)
            pg.show_pdf_page(fitz.Rect(0, h + gap, w, comb_h), row, 0)
            return save_dual(full, "Fig7_KJH_2026-12-15_LogicRevised")


def draw_fig8_bottom(width):
    """Render Fig. 8e-h: Serum AA (e), Muscle AA pools (f), Fasted pig AV gradients (g), Hypothesised route (h)."""
    apply_publication_style(FigureStyle(font_size=8.6, axes_linewidth=1.10, tick_length=2.6, lang="en"))
    mpl.rcParams.update({"axes.unicode_minus": True, "mathtext.fontset": "dejavusans", "axes.labelweight": "normal"})

    with (BRIDGE_DATA / "04b_ThreeCircuits_10Organ_Audited_MetaboliteMatrix.csv").open(encoding="utf-8-sig") as fh:
        metabolites = {
            (r["Organ"], r["Analyte"]): r
            for r in csv.DictReader(fh)
            if r["Circuit"].startswith("CircuitB_Cahill_BCAA_Urea")
        }
    with (BRIDGE_DATA / "04a_ThreeCircuits_4Organ_RNA_EnzymeMatrix.csv").open(encoding="utf-8-sig") as fh:
        rna = {
            r["Gene_Symbol"]: r
            for r in csv.DictReader(fh)
            if r["Circuit"].startswith("CircuitB_Cahill_BCAA_Urea")
        }
    ratios = pd.read_csv(PUBLIC_DATA / "02_pig_arteriovenous_gradients.csv")
    av_vals = ratios.pivot(index="vascular_bed", columns="metabolite", values="median_ratio").loc[["leg", "portal", "liver"]]

    ink, muted, rule = "#161D24", "#41525E", "#CAD4DA"
    blue, red, navy, tag_bg = PALETTE["blue_main"], PALETTE["red_strong"], PALETTE["blue_main"], "#EDF2F6"

    height = 236
    fig = plt.figure(figsize=(width / 72, height / 72), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, width), ylim=(height, 0))
    ax.set_axis_off()

    def label(x, y, value, size=8.5, color=ink, ha="left", weight="normal", style="normal"):
        ax.text(x, y, value, fontsize=size, color=color, ha=ha, va="center", fontweight=weight, fontstyle=style)

    def line(x0, x1, y, color=rule, lw=0.55):
        ax.plot((x0, x1), (y, y), color=color, lw=lw, solid_capstyle="butt")

    def hdr(x, w_bar, code, name, design):
        line(x, x + w_bar, 4, blue, 1.05)
        label(x, 16, code, 10.8, weight="bold")
        label(x + 13, 16, name, 8.9, weight="bold")
        label(x, 29, design, 7.45, color=muted)

    # Panel e: Serum amino acids
    left = 7
    hdr(left, 146, "e", "Serum amino acids", "OVXE vs OVXC (1 rat/group)")
    label(left, 44, "Serum (µM)", 7.5, weight="bold")
    label(left + 102, 44, "OVXC", 7.5, ha="right", weight="bold")
    label(left + 143, 44, "OVXE", 7.5, ha="right", color=red, weight="bold")
    for i, (code, name) in enumerate((("Asn", "Asparagine"), ("Cit", "Citrulline"),
                                      ("Pro", "Proline"), ("Gln", "Glutamine"))):
        row = metabolites[("Blood", code)]
        assert {row["Flag_OVXC"], row["Flag_OVXE"]} == {"InRange_LLOQ_ULOQ"}
        y = 59 + i * 15
        line(left, left + 146, y - 8)
        label(left, y, name, 8.2)
        label(left + 102, y, f"{float(row['OVXC_uM']):g}", 8.2, ha="right")
        label(left + 143, y, f"{float(row['OVXE_uM']):g}", 8.2, ha="right", color=red, weight="bold")
    label(left, 126, "All 4 values within LLOQ–ULOQ", 6.9, color=muted)

    # Panel f: Muscle amino acid pools
    mid = 165
    hdr(mid, 152, "f", "Muscle amino acid pools", "OVXE vs OVXC (1 rat/group)")
    label(mid, 44, r"log$_2$FC", 7.5, weight="bold")
    cols = [("Ala", "Alanine", mid + 104), ("Gln", "Glutamine", mid + 150)]
    for _, title, x in cols:
        label(x, 44, title, 7.5, weight="bold", ha="right")
    for i, (organ, name) in enumerate((("TA", "TA"), ("Soleus", "Soleus"), ("EDL", "EDL"),
                                       ("Gastroc", "Gastrocnemius"), ("Femoral", "Femoral"))):
        y = 57 + i * 14
        line(mid, mid + 152, y - 7)
        label(mid, y, name, 8.2)
        for code, _, x in cols:
            row = metabolites[(organ, code)]
            if (organ, code) == ("Gastroc", "Gln"):
                assert row["Flag_OVXE"] == ">Serum_ULOQ_Flag"
                label(x, y, "—", 8.2, ha="right", color=muted)
                continue
            assert {row["Flag_OVXC"], row["Flag_OVXE"]} == {"InSerumRange_MatrixUnverified"}
            val = float(row["Audited_LFC_OVXE_vs_OVXC"])
            label(x, y, signed(val), 8.2, ha="right", weight="bold", color=blue if val < 0 else red)
    label(mid, 130, "— OVXE value above serum ULOQ", 6.9, color=muted)

    # Panel g: Fasted pig arteriovenous gradients (moved from old Fig. 7i!)
    right = 330
    hdr(right, 156, "g", "Arteriovenous gradients", "Fasted pigs, 5 animals (10 draws/bed)")
    ax_g = fig.add_axes([(right + 40) / width, 1 - 109 / height, 113 / width, 66 / height])
    despine(ax_g)
    ax_g.tick_params(axis="both", labelsize=7.5, pad=2)
    ax_g.axvline(1.0, color=muted, lw=0.85, ls=(0, (3, 2)))
    for m, shift, col, marker in (("alanine", -0.15, navy, "o"), ("glutamine", 0.15, red, "D")):
        ax_g.scatter(av_vals[m], np.arange(3) + shift, s=30, marker=marker, color=col,
                     edgecolors="black", linewidths=0.7, label=m.capitalize(), zorder=3)
    ax_g.set(yticks=range(3), yticklabels=["Hindlimb", "Portal", "Liver"],
             ylim=(2.55, -0.55), xlim=(0.74, 1.56), xticks=[0.8, 1.0, 1.2, 1.4])
    ax_g.set_xlabel("Outflow / inflow", labelpad=1.8, fontsize=7.6)
    ax_g.legend(loc="upper center", bbox_to_anchor=(0.48, -0.42), ncol=2, frameon=False, fontsize=7.2,
                handlelength=0.9, columnspacing=0.8, borderpad=0.1, handletextpad=0.3)

    # Panel h: Hypothesised inter-organ route (including rat periportal N gene summary)
    ax.add_patch(Rectangle((7, 158), width - 14, 72, facecolor=tag_bg, edgecolor="none"))
    label(13, 170, "h", 10.8, weight="bold")
    label(27, 170, "Hypothesised inter-organ amino acid–nitrogen route", 9.0, weight="bold")

    gpt_oesc = signed(rna["Gpt"]["Liver_OESC_lfc"])
    gpt_oeoc = signed(rna["Gpt"]["Liver_OEOC_lfc"])
    gls2_oesc = signed(rna["Gls2"]["Liver_OESC_lfc"])
    ass1_oesc = signed(rna["Ass1"]["Liver_OESC_lfc"])
    asl_oesc = signed(rna["Asl"]["Liver_OESC_lfc"])

    boxes = [
        (14, 126, "Muscle AA pools (f)", "TA Ala +0.54; EDL Gln +0.79\nFemoral Ala −0.67, Gln −0.39"),
        (171, 124, "Circulating substrates (e,g)", "Serum Pro/Gln ↑, Asn/Cit ↓\nPig leg release: Ala/Gln > 1"),
        (326, 153, "Periportal N handling (Fig. 7b,g,h)",
         f"$\\it{{Gpt}}$ {gpt_oesc} ({gpt_oeoc} vs OVXC), $\\it{{Gls2}}$ {gls2_oesc}\n$\\it{{Ass1}}$ {ass1_oesc}, $\\it{{Asl}}$ {asl_oesc} (rat liver)"),
    ]
    for x, bw, title, sub in boxes:
        ax.add_patch(Rectangle((x, 180), bw, 32, facecolor="white", edgecolor="#9CAAB2", linewidth=0.7))
        label(x + bw / 2, 188.5, title, 7.7, ha="center", weight="bold", color=ink)
        label(x + bw / 2, 202.5, sub, 6.75, ha="center", color=muted)

    for x0, x1 in ((142, 169), (297, 324)):
        ax.add_patch(FancyArrowPatch((x0, 196), (x1, 196), arrowstyle="-|>", mutation_scale=8.5,
                                     linewidth=1.15, linestyle=(0, (3, 2)), color=muted))

    label(14, 222,
          "Dashed arrows indicate proposed transfer (no experimental contrast). Portal delivery, gut nitrogen and ureagenesis flux remain unresolved.",
          7.3, color=muted)

    tmp = WORK / "tmp_fig8_bottom.pdf"
    fig.savefig(tmp, facecolor="white")
    plt.close(fig)
    return tmp


def build_fig8():
    """Assemble Fig. 8a-h: clean Panel d (no n=1 asterisks, common-panel note) + new bottom e-h."""
    src = BUILD_FIGS / "Fig8_KJH_FigureLayout.pdf"
    with fitz.open(src) as original:
        pg_orig = original[0]
        # Strip feature-wise P asterisks (*, **, ***, ns) from Panel d (right side x > 350, y > 195)
        star_map = {
            "+0.39***": ("+0.39", True, (0.0, 0.0, 0.0), 0.0, 0.0, None),
            "+0.33***": ("+0.33", False, (0.0, 0.0, 0.0), 0.0, 0.0, None),
            "+0.27***": ("+0.27", False, (0.0, 0.0, 0.0), 0.0, 0.0, None),
            "+0.25**": ("+0.25", False, (0.0, 0.0, 0.0), 0.0, 0.0, None),
            "+0.20**": ("+0.20", False, (0.0, 0.0, 0.0), 0.0, 0.0, None),
            "+0.18*": ("+0.18", False, (0.0, 0.0, 0.0), 0.0, 0.0, None),
            "+0.13 ns": ("+0.13", False, (0.0, 0.0, 0.0), 0.0, 0.0, None),
            "+0.12 ns": ("+0.12", False, (0.0, 0.0, 0.0), 0.0, 0.0, None),
            "+0.94***": ("+0.94", False, (0.0, 0.0, 0.0), 0.0, 0.0, None),
            "+0.59***": ("+0.59", False, (0.0, 0.0, 0.0), 0.0, 0.0, None),
            "+0.54*": ("+0.54", False, (0.0, 0.0, 0.0), 0.0, 0.0, None),
            "+0.49**": ("+0.49", False, (0.0, 0.0, 0.0), 0.0, 0.0, None),
        }
        hits = redact_spans(pg_orig, lambda t, s: t in star_map and s["bbox"][0] > 320 and s["bbox"][1] > 195, star_map)
        print(f"Fig 8d stripped descriptive stars from {len(hits)} labels")
        assert len(hits) >= 10, f"Expected >=10 star labels in Fig 8d, got {len(hits)}"

        width, height = pg_orig.rect.width, pg_orig.rect.height
        with fitz.open(draw_fig8_bottom(width)) as exhibit, fitz.open() as full:
            gap_mid = 23
            gap_bot = 32
            lower_top = height + gap_mid + gap_bot
            page = full.new_page(width=width, height=lower_top + exhibit[0].rect.height)
            split = 192
            page.show_pdf_page(fitz.Rect(0, 0, width, split), original, 0, clip=fitz.Rect(0, 0, width, split))
            page.show_pdf_page(fitz.Rect(0, split + gap_mid, width, height + gap_mid), original, 0,
                               clip=fitz.Rect(0, split, width, height))

            def show_sample(x, y, lines):
                for offset, text in enumerate(lines):
                    page.insert_text((x, y + 9.0 * offset), text, fontname="helv", fontsize=7.3,
                                     color=(0.22, 0.29, 0.33))

            show_sample(7, split + 4, (
                "OVXE vs SC (3 rats/group)",
                "Squares: OVXE 3 rats vs OVXC 2 rats (3 libraries)",
            ))
            show_sample(246, split + 4, (
                "Reference expression (no treatment contrast)",
                "n = 5 rodent bone atlases",
            ))
            show_sample(7, height + gap_mid + 4, (
                "OVXE vs SC: liver RNA (3 rats/group)",
                "Liver metabolomics (1 rat/group, independent cohort)",
            ))
            show_sample(246, height + gap_mid + 4, (
                "OVXE vs OVXC: descriptive rank correlation (1 rat/group)",
                "Common 24-analyte sensitivity: Liver +0.23, Soleus +0.52",
            ))
            page.show_pdf_page(fitz.Rect(0, lower_top, width, page.rect.height), exhibit, 0)
            return save_dual(full, "Fig8_KJH_2026-12-15_LogicRevised")


if __name__ == "__main__":
    build_fig3()
    build_fig6()
    build_fig7()
    build_fig8()
