# -*- coding: utf-8 -*-
"""
build_editable_nm_figures_pptx.py
Assembles an editable 6-slide PowerPoint workbench (13.333 x 9.0 in) for
Nature Metabolism Figures 1-6:
- Every plotted panel (26 panels across Figs. 2-6) is an independent, movable,
  aspect-ratio-locked 300-DPI PNG (no baked-in panel letters).
- Every panel letter (a-g) is an independent native bold Arial 20 pt textbox.
- Fig. 1 (a-e) tissue slots, Fig. 2f & Fig. 6e blue ELISA confirmation slots,
  and Fig. 6f Integrated Systems Model are native editable PowerPoint shapes.
"""
from __future__ import annotations

from pathlib import Path
from PIL import Image
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.dml import MSO_LINE_DASH_STYLE

BASE = Path(r"D:\HN00222960\outputs\Nature_Metabolism_Manuscript_2026-12-03")
PANELS = BASE / "ppt_panels"
OUT_PPTX = BASE / "Nature_Metabolism_Figures_1to6_Editable_Workbench.pptx"

# Semantic colors (Nature Metabolism / figures4papers palette)
C_INK      = RGBColor(0x11, 0x18, 0x27)
C_SUBINK   = RGBColor(0x47, 0x55, 0x69)
C_MUTED    = RGBColor(0x64, 0x74, 0x8B)
C_BLUE     = RGBColor(0x0F, 0x4D, 0x92)
C_ELISA    = RGBColor(0x00, 0x52, 0xCC)
C_ELISA_BG = RGBColor(0xF0, 0xF6, 0xFF)
C_RED      = RGBColor(0xB6, 0x43, 0x42)
C_RED_BG   = RGBColor(0xFD, 0xF2, 0xF2)
C_TEAL     = RGBColor(0x2B, 0x7A, 0x84)
C_TEAL_BG  = RGBColor(0xEE, 0xF8, 0xF9)
C_AMBER    = RGBColor(0xB4, 0x69, 0x0E)
C_AMBER_BG = RGBColor(0xFF, 0xF8, 0xEB)
C_CARD_BG  = RGBColor(0xF8, 0xFA, 0xFC)
C_CARD_BD  = RGBColor(0x94, 0xA3, 0xB8)
C_WHITE    = RGBColor(0xFF, 0xFF, 0xFF)
C_LINE     = RGBColor(0xCB, 0xD5, 0xE1)

SLIDE_W = 13.333
SLIDE_H = 9.000


def new_slide(prs: Presentation, fig_num: str, title: str, subtitle: str = ""):
    slide = prs.slides.add_slide(prs.slide_layouts[6])  # Blank layout
    # Crisp pure white background
    bg = slide.background
    fill = bg.fill
    fill.solid()
    fill.fore_color.rgb = C_WHITE

    # Subtle top accent bar (deletable)
    bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0.24), Inches(0.14), Inches(0.08), Inches(0.32))
    bar.fill.solid()
    bar.fill.fore_color.rgb = C_BLUE
    bar.line.fill.background()

    # Slide workbench title (individually deletable before journal submission)
    tb = slide.shapes.add_textbox(Inches(0.38), Inches(0.10), Inches(9.5), Inches(0.38))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    p = tf.paragraphs[0]
    r1 = p.add_run()
    r1.text = f"{fig_num}  "
    r1.font.name = "Arial"
    r1.font.size = Pt(14)
    r1.font.bold = True
    r1.font.color.rgb = C_BLUE
    r2 = p.add_run()
    r2.text = title
    r2.font.name = "Arial"
    r2.font.size = Pt(13)
    r2.font.bold = True
    r2.font.color.rgb = C_INK

    # Right-aligned helper cue (deletable)
    tb_r = slide.shapes.add_textbox(Inches(9.55), Inches(0.14), Inches(3.54), Inches(0.30))
    tf_r = tb_r.text_frame
    tf_r.margin_left = tf_r.margin_right = tf_r.margin_top = tf_r.margin_bottom = 0
    pr = tf_r.paragraphs[0]
    pr.alignment = PP_ALIGN.RIGHT
    rr = pr.add_run()
    rr.text = subtitle or "Editable Workbench (drag / resize each PNG & letter)"
    rr.font.name = "Arial"
    rr.font.size = Pt(8.5)
    rr.font.italic = True
    rr.font.color.rgb = C_MUTED

    # Thin divider rule
    rule = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0.24), Inches(0.50), Inches(SLIDE_W - 0.48), Inches(0.015))
    rule.fill.solid()
    rule.fill.fore_color.rgb = C_LINE
    rule.line.fill.background()
    return slide


def add_panel_letter(slide, letter: str, x: float, y: float, size_pt: float = 20.0):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(0.36), Inches(0.36))
    tf = tb.text_frame
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    p = tf.paragraphs[0]
    r = p.add_run()
    r.text = letter
    r.font.name = "Arial"
    r.font.size = Pt(size_pt)
    r.font.bold = True
    r.font.color.rgb = RGBColor(0x00, 0x00, 0x00)
    return tb


def fit_picture_in_box(slide, img_path: Path, x: float, y: float, max_w: float, max_h: float,
                       align_h: str = "center", align_v: str = "center"):
    """Insert PNG strictly preserving native aspect ratio inside (x, y, max_w, max_h)."""
    assert img_path.exists(), f"Missing PNG: {img_path}"
    with Image.open(img_path) as im:
        pw, ph = im.size
    aspect = pw / ph
    box_aspect = max_w / max_h
    if aspect >= box_aspect:
        w = max_w
        h = w / aspect
    else:
        h = max_h
        w = h * aspect

    if align_h == "center":
        px = x + (max_w - w) / 2.0
    elif align_h == "right":
        px = x + (max_w - w)
    else:
        px = x

    if align_v == "center":
        py = y + (max_h - h) / 2.0
    elif align_v == "bottom":
        py = y + (max_h - h)
    else:
        py = y

    pic = slide.shapes.add_picture(str(img_path), Inches(px), Inches(py), width=Inches(w), height=Inches(h))
    return pic, px, py, w, h


def place_panel_png(slide, letter: str, img_path: Path, x: float, y: float, w: float, h: float,
                    letter_pad_x: float = 0.24, letter_size: float = 20.0, align_v: str = "top",
                    snug_letter: bool = False):
    """Place an independent aspect-ratio-preserved PNG plus an independent bold panel letter."""
    _, px, py, _, _ = fit_picture_in_box(
        slide,
        img_path,
        x + letter_pad_x,
        y + 0.05,
        w - letter_pad_x,
        h - 0.06,
        align_h="center",
        align_v=align_v,
    )
    lx = max(x, px - 0.32) if snug_letter else x
    add_panel_letter(slide, letter, lx, y - 0.02, size_pt=letter_size)


def add_placeholder_card(slide, letter: str, x: float, y: float, w: float, h: float,
                         badge: str, title: str, bullets: list[str], footer: str,
                         border_color=C_CARD_BD, bg_color=C_CARD_BG, accent_color=C_BLUE):
    """Native editable dashed placeholder card (for Fig. 1 tissue panels or ELISA slots)."""
    pad_l = 0.28
    bx = x + pad_l
    bw = w - pad_l
    by = y + 0.04
    bh = h - 0.06

    rect = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(bx), Inches(by), Inches(bw), Inches(bh))
    rect.adjustments[0] = 0.03
    rect.fill.solid()
    rect.fill.fore_color.rgb = bg_color
    rect.line.color.rgb = border_color
    rect.line.width = Pt(1.8)
    rect.line.dash_style = MSO_LINE_DASH_STYLE.DASH

    # Header pill inside card
    pill = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(bx + 0.16), Inches(by + 0.14),
                                  Inches(bw - 0.32), Inches(0.32))
    pill.adjustments[0] = 0.25
    pill.fill.solid()
    pill.fill.fore_color.rgb = accent_color
    pill.line.fill.background()
    ptf = pill.text_frame
    ptf.vertical_anchor = MSO_ANCHOR.MIDDLE
    ptf.margin_left = ptf.margin_right = Pt(6)
    ptf.margin_top = ptf.margin_bottom = Pt(2)
    pp = ptf.paragraphs[0]
    pp.alignment = PP_ALIGN.CENTER
    pr = pp.add_run()
    pr.text = badge
    pr.font.name = "Arial"
    pr.font.size = Pt(9.5)
    pr.font.bold = True
    pr.font.color.rgb = C_WHITE

    # Title + bullets inside card
    tb = slide.shapes.add_textbox(Inches(bx + 0.16), Inches(by + 0.54), Inches(bw - 0.32), Inches(bh - 1.02))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = Pt(4)
    tf.margin_top = tf.margin_bottom = Pt(2)

    p0 = tf.paragraphs[0]
    p0.space_after = Pt(6)
    r0 = p0.add_run()
    r0.text = title
    r0.font.name = "Arial"
    r0.font.size = Pt(12.0)
    r0.font.bold = True
    r0.font.color.rgb = C_INK

    for b in bullets:
        pb = tf.add_paragraph()
        pb.space_after = Pt(4)
        rb = pb.add_run()
        rb.text = f"• {b}"
        rb.font.name = "Arial"
        rb.font.size = Pt(10.0)
        rb.font.color.rgb = C_SUBINK

    # Footer prompt strip
    ftb = slide.shapes.add_textbox(Inches(bx + 0.14), Inches(by + bh - 0.42), Inches(bw - 0.28), Inches(0.32))
    ftf = ftb.text_frame
    ftf.word_wrap = True
    ftf.vertical_anchor = MSO_ANCHOR.MIDDLE
    ftf.margin_left = ftf.margin_right = Pt(4)
    fp = ftf.paragraphs[0]
    fp.alignment = PP_ALIGN.CENTER
    fr = fp.add_run()
    fr.text = footer
    fr.font.name = "Arial"
    fr.font.size = Pt(8.8)
    fr.font.italic = True
    fr.font.bold = True
    fr.font.color.rgb = accent_color

    add_panel_letter(slide, letter, x, y - 0.03, size_pt=20.0)


# ==============================================================================
# SLIDE 1 — FIG. 1 (TISSUE / HISTOLOGY PLACEHOLDERS)
# ==============================================================================
def build_slide_1(prs: Presentation):
    slide = new_slide(
        prs,
        "Fig. 1",
        "Experimental Phenotype, Multi-Tissue Histology & OVXE-Induced Accelerated Aging (Placeholder)",
        "Insert experimental Micro-CT, H&E, body-weight & aging images",
    )
    # Row 1: a, b, c (3 equal panels)
    y1, h1 = 0.64, 3.92
    w3, g3 = 4.08, 0.28
    xs3 = [0.24 + i * (w3 + g3) for i in range(3)]

    add_placeholder_card(
        slide, "a", xs3[0], y1, w3, h1,
        badge="PLACEHOLDER · BONE MICRO-CT",
        title="Cortical & Trabecular Micro-Architecture",
        bullets=[
            "3D reconstructed distal femur / proximal tibia Micro-CT across SC, SE, OVXC, and OVXE.",
            "Quantitative bar/dot plots: BV/TV, Tb.N, Tb.Th, Tb.Sp, and Ct.Th.",
            "Demonstrate synergistic two-hit bone loss in OVXE vs single-hit OVXC or SE.",
        ],
        footer="[Drop Micro-CT 3D renders + Prism quantification here]",
        border_color=C_BLUE, bg_color=C_CARD_BG, accent_color=C_BLUE,
    )
    add_placeholder_card(
        slide, "b", xs3[1], y1, w3, h1,
        badge="PLACEHOLDER · LIVER HISTOLOGY",
        title="Hepatic Steatosis & Fibrosis Phenotype",
        bullets=[
            "Representative liver H&E, Oil Red O, or Sirius Red / Masson's trichrome sections (SC, SE, OVXC, OVXE).",
            "Quantitative hepatic steatosis score / collagen area fraction.",
            "Confirm systemic metabolic liver injury under the OVXE two-hit regimen.",
        ],
        footer="[Drop Liver histology micrographs + quantification here]",
        border_color=C_TEAL, bg_color=C_CARD_BG, accent_color=C_TEAL,
    )
    add_placeholder_card(
        slide, "c", xs3[2], y1, w3, h1,
        badge="PLACEHOLDER · METABOLIC CONTROL",
        title="Body Weight Under Calorie-Matched Pair-Feeding",
        bullets=[
            "Longitudinal body-weight curves (weeks 0–8) & final body mass across SC, SE, OVXC, OVXE.",
            "Daily caloric intake verification confirming isocaloric Lieber-DeCarli pair-feeding.",
            "Establish that systemic injury is not confounded by caloric deficit.",
        ],
        footer="[Drop Body Weight & Pair-Feeding Prism graphs here]",
        border_color=C_AMBER, bg_color=C_CARD_BG, accent_color=C_AMBER,
    )

    # Row 2: d, e (2 wide panels)
    y2, h2 = 4.78, 3.96
    w2, g2 = 6.22, 0.36
    xs2 = [0.24, 0.24 + w2 + g2]

    add_placeholder_card(
        slide, "d", xs2[0], y2, w2, h2,
        badge="PLACEHOLDER · SKELETAL MUSCLE HISTOLOGY",
        title="Skeletal Muscle H&E, Laminin Staining & Fiber Cross-Sectional Area (CSA)",
        bullets=[
            "Cross-sections of fast-glycolytic / mixed muscle (TA, EDL, Gastroc) vs oxidative red Soleus across SC, SE, OVXC, OVXE.",
            "Mean myofiber CSA, Feret diameter distribution, and endomysial fibrosis (Sirius Red / Col1a1).",
            "Highlight selective atrophy in white/mixed muscles versus preservation in oxidative red Soleus.",
        ],
        footer="[Drop Muscle H&E / IF micrographs + Fiber CSA distributions here]",
        border_color=C_RED, bg_color=C_CARD_BG, accent_color=C_RED,
    )
    add_placeholder_card(
        slide, "e", xs2[1], y2, w2, h2,
        badge="PLACEHOLDER · ACCELERATED AGING PHENOTYPE",
        title="OVXE-Induced Accelerated Aging & Tissue Senescence Evidence",
        bullets=[
            "Macroscopic / histological aging phenotypes (SA-β-gal, p16/p21, ECM stiffening, or frailty score).",
            "Multi-organ comparison showing OVX + chronic ethanol recapitulates accelerated biological aging.",
            "Sets up mechanistic molecular dissection in Figs. 2–6.",
        ],
        footer="[Drop Accelerated Aging tissue evidence / markers here]",
        border_color=C_BLUE, bg_color=C_CARD_BG, accent_color=C_BLUE,
    )


# ==============================================================================
# SLIDE 2 — FIG. 2 (BONE SECRETOME + OSTEOCLAST + ELISA SLOT f)
# ==============================================================================
def build_slide_2(prs: Presentation):
    slide = new_slide(
        prs,
        "Fig. 2",
        "Whole-Bone Secretome Reprogramming, Osteoclast Priming & Serum ELISA Validation",
    )
    w3, g3 = 4.08, 0.28
    xs = [0.24 + i * (w3 + g3) for i in range(3)]
    y1, h1 = 0.62, 3.96
    y2, h2 = 4.78, 3.98

    place_panel_png(slide, "a", PANELS / "Fig2/Fig2_a_WholeBone_Canonical33.png",       xs[0], y1, w3, h1)
    place_panel_png(slide, "b", PANELS / "Fig2/Fig2_b_Published_scRNA_Origin.png",      xs[1], y1, w3, h1)
    place_panel_png(slide, "c", PANELS / "Fig2/Fig2_c_ExVivo_Osteoclast_Surge.png",     xs[2], y1, w3, h1)
    place_panel_png(slide, "d", PANELS / "Fig2/Fig2_d_Osteoclast_7Modules_LockIn.png",  xs[0], y2, w3, h2)
    place_panel_png(slide, "e", PANELS / "Fig2/Fig2_e_Osteoclast_KeyGenes_Heatmap.png", xs[1], y2, w3, h2)

    # Panel f: Native editable Blue ELISA Confirmation Card
    add_placeholder_card(
        slide, "f", xs[2], y2, w3, h2,
        badge="SERUM ELISA CONFIRMATION (BLUE SLOT)",
        title="Bone-Derived Secretome Protein Validation",
        bullets=[
            "UP in OVXE Serum (vs SC & OVXC): POSTN (Periostin ↑), DLK1 (Pref-1 ↑), CTHRC1 ↑.",
            "Resorption Lock-In Markers: Serum TRAP5b ↑ & CTX-I ↑ confirming persistent hyper-resorption.",
            "DOWN in OVXE Serum: Bioactive Free IGF-1 ↓ & IGFBP2 ↓ confirming systemic anabolic collapse.",
            "Matches blue-highlighted ELISA Results text in manuscript v2.",
        ],
        footer="[Replace with final ELISA dot/bar Prism plots (SC, SE, OVXC, OVXE)]",
        border_color=C_ELISA, bg_color=C_ELISA_BG, accent_color=C_ELISA,
    )


# ==============================================================================
# SLIDE 3 — FIG. 3 (BONE -> TA MUSCLE INTERACTION, 7 PANELS a-g)
# ==============================================================================
def build_slide_3(prs: Presentation):
    slide = new_slide(
        prs,
        "Fig. 3",
        "Bone-to-TA Muscle Secretome Interaction, NicheNet Regulons & Same-Rat Coupling",
    )
    w3, g3 = 4.08, 0.28
    xs = [0.24 + i * (w3 + g3) for i in range(3)]
    y1, h1 = 0.60, 2.86
    y2, h2 = 3.58, 2.86
    y3, h3 = 6.56, 2.26

    place_panel_png(slide, "a", PANELS / "Fig3/Fig3_a_Bone_vs_TA_TPM_Ratio.png",          xs[0], y1, w3, h1, letter_size=19.0)
    place_panel_png(slide, "b", PANELS / "Fig3/Fig3_b_Signed_NicheNet_TA.png",            xs[1], y1, w3, h1, letter_size=19.0)
    place_panel_png(slide, "c", PANELS / "Fig3/Fig3_c_GO_Enrichment_TA_DEGs.png",         xs[2], y1, w3, h1, letter_size=19.0)
    place_panel_png(slide, "d", PANELS / "Fig3/Fig3_d_TA_Receptor_Cascade.png",           xs[0], y2, w3, h2, letter_size=19.0)
    place_panel_png(slide, "e", PANELS / "Fig3/Fig3_e_SameRat_Coupling_Tiers.png",        xs[1], y2, w3, h2, letter_size=19.0)
    place_panel_png(slide, "f", PANELS / "Fig3/Fig3_f_SameRat_Partial_Correlations.png",  xs[2], y2, w3, h2, letter_size=19.0)

    # Full-width Push-Pull Mechanism banner (g)
    place_panel_png(slide, "g", PANELS / "Fig3/Fig3_g_PushPull_Mechanism.png",            0.24,  y3, SLIDE_W - 0.48, h3, letter_pad_x=0.30, letter_size=19.0, align_v="center", snug_letter=True)


# ==============================================================================
# SLIDE 4 — FIG. 4 (FIVE-MUSCLE COMPARATIVE ANALYSIS, 6 PANELS a-f)
# ==============================================================================
def build_slide_4(prs: Presentation):
    slide = new_slide(
        prs,
        "Fig. 4",
        "Five-Muscle Comparative Susceptibility: Fiber Type, Bone Proximity & Muscle Mass",
    )
    w3, g3 = 4.08, 0.28
    xs = [0.24 + i * (w3 + g3) for i in range(3)]
    y1, h1 = 0.62, 3.96
    y2, h2 = 4.78, 3.98

    place_panel_png(slide, "a", PANELS / "Fig4/Fig4_a_MyHC_Fiber_Composition.png",           xs[0], y1, w3, h1)
    place_panel_png(slide, "b", PANELS / "Fig4/Fig4_b_Red_vs_White_Axis.png",                xs[1], y1, w3, h1)
    place_panel_png(slide, "c", PANELS / "Fig4/Fig4_c_Bone_Proximity_Postn_Feedback.png",    xs[2], y1, w3, h1)
    place_panel_png(slide, "d", PANELS / "Fig4/Fig4_d_Muscle_Mass_SAV_Decay.png",            xs[0], y2, w3, h2)
    place_panel_png(slide, "e", PANELS / "Fig4/Fig4_e_Contractile_Polarity_Red_vs_White.png",xs[1], y2, w3, h2)
    place_panel_png(slide, "f", PANELS / "Fig4/Fig4_f_Trait_Outcome_Spearman_Map.png",       xs[2], y2, w3, h2)


# ==============================================================================
# SLIDE 5 — FIG. 5 (PAIRED METABOLOMICS, 4 EXTRA-LARGE PANELS a-d)
# ==============================================================================
def build_slide_5(prs: Presentation):
    slide = new_slide(
        prs,
        "Fig. 5",
        "Paired Metabolomics: Incomplete β-Oxidation Bottleneck, Bone-Shaft Ceramides & Enzyme Coupling",
    )
    w2, g2 = 6.22, 0.36
    xs = [0.24, 0.24 + w2 + g2]
    y1, h1 = 0.62, 3.96
    y2, h2 = 4.78, 3.98

    place_panel_png(slide, "a", PANELS / "Fig5/Fig5_a_Acylcarnitine_BetaOx_Bottleneck.png",      xs[0], y1, w2, h1, letter_size=22.0)
    place_panel_png(slide, "b", PANELS / "Fig5/Fig5_b_FiveMuscle_Serum_Metabolome_Heatmap.png",  xs[1], y1, w2, h1, letter_size=22.0)
    place_panel_png(slide, "c", PANELS / "Fig5/Fig5_c_BoneShaft_Ceramide_BCAA.png",              xs[0], y2, w2, h2, letter_size=22.0)
    place_panel_png(slide, "d", PANELS / "Fig5/Fig5_d_SameRat_Enzyme_Metabolite_Coupling.png",   xs[1], y2, w2, h2, letter_size=22.0)


# ==============================================================================
# SLIDE 6 — FIG. 6 (ADIPOSE MULTI-ORGAN + ELISA e + NATIVE SYSTEMS MODEL f)
# ==============================================================================
def add_native_systems_model(slide, letter: str, x: float, y: float, w: float, h: float):
    """Build Panel 6f as crisp native editable PowerPoint vector boxes + arrows."""
    pad_l = 0.28
    bx = x + pad_l
    bw = w - pad_l
    by = y + 0.04
    bh = h - 0.06

    # Outer subtle frame
    frame = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(bx), Inches(by), Inches(bw), Inches(bh))
    frame.adjustments[0] = 0.025
    frame.fill.solid()
    frame.fill.fore_color.rgb = C_WHITE
    frame.line.color.rgb = C_LINE
    frame.line.width = Pt(1.2)

    # Panel title inside frame
    ttb = slide.shapes.add_textbox(Inches(bx + 0.10), Inches(by + 0.06), Inches(bw - 0.20), Inches(0.28))
    ttf = ttb.text_frame
    ttf.margin_left = ttf.margin_right = ttf.margin_top = ttf.margin_bottom = 0
    tp = ttf.paragraphs[0]
    tp.alignment = PP_ALIGN.CENTER
    tr = tp.add_run()
    tr.text = "Integrated Bone–Muscle–Adipose Systems Model"
    tr.font.name = "Arial"
    tr.font.size = Pt(10.5)
    tr.font.bold = True
    tr.font.color.rgb = C_INK

    tiers = [
        ("1. Two-Hit Bone & Primed Osteoclasts",
         "OVX + EtOH → Epigenetic OC Lock-In (ρ=+0.55) | POSTN↑, DLK1↑, CTHRC1↑, IGF-1↓",
         C_RED_BG, C_RED),
        ("2. Trait-Gated Skeletal Muscle Injury",
         "White/TA: Notch/BMP/Insr↓ & Incomp. β-Ox↑ | Shaft: Ceramide↑ | Soleus: Protected",
         RGBColor(0xEE, 0xF4, 0xFB), C_BLUE),
        ("3. Systemic Spillover & OCTN2 Collapse",
         "Serum Long-AC/C2 +5.5, PAI-1↑, Resistin↑, Insulin↑ | Slc22a5 (OCTN2)↓ in 7/8 organs",
         C_AMBER_BG, C_AMBER),
        ("4. Adipose-Centric Multi-Organ Cascade",
         "iWAT Fibrosis (Serum Mirror ρ=+0.68)\nBAT Whitening (Scd -8.4) | Liver ERα↓",
         C_TEAL_BG, C_TEAL),
    ]

    top_start = by + 0.40
    box_h = 0.72
    gap_y = 0.18
    inner_x = bx + 0.12
    inner_w = bw - 0.24

    for idx, (hdr, body, fill_c, edge_c) in enumerate(tiers):
        cy = top_start + idx * (box_h + gap_y)
        box = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(inner_x), Inches(cy), Inches(inner_w), Inches(box_h))
        box.adjustments[0] = 0.10
        box.fill.solid()
        box.fill.fore_color.rgb = fill_c
        box.line.color.rgb = edge_c
        box.line.width = Pt(1.5)

        btf = box.text_frame
        btf.word_wrap = True
        btf.vertical_anchor = MSO_ANCHOR.MIDDLE
        btf.margin_left = btf.margin_right = Pt(6)
        btf.margin_top = btf.margin_bottom = Pt(3)

        p1 = btf.paragraphs[0]
        p1.alignment = PP_ALIGN.CENTER
        p1.space_after = Pt(1.5)
        r1 = p1.add_run()
        r1.text = hdr
        r1.font.name = "Arial"
        r1.font.size = Pt(9.2)
        r1.font.bold = True
        r1.font.color.rgb = edge_c

        p2 = btf.add_paragraph()
        p2.alignment = PP_ALIGN.CENTER
        r2 = p2.add_run()
        r2.text = body
        r2.font.name = "Arial"
        r2.font.size = Pt(8.0)
        r2.font.bold = True
        r2.font.color.rgb = C_INK

        if idx < len(tiers) - 1:
            arr = slide.shapes.add_shape(
                MSO_SHAPE.DOWN_ARROW,
                Inches(inner_x + inner_w / 2.0 - 0.11),
                Inches(cy + box_h + 0.02),
                Inches(0.22),
                Inches(gap_y - 0.04),
            )
            arr.fill.solid()
            arr.fill.fore_color.rgb = edge_c
            arr.line.fill.background()

    add_panel_letter(slide, letter, x, y - 0.03, size_pt=20.0)


def build_slide_6(prs: Presentation):
    slide = new_slide(
        prs,
        "Fig. 6",
        "Adipose-Centric Multi-Organ Reprogramming, Serum ELISA Validation & Systems Model",
    )
    w3, g3 = 4.08, 0.28
    xs = [0.24 + i * (w3 + g3) for i in range(3)]
    y1, h1 = 0.62, 3.96
    y2, h2 = 4.78, 3.98

    place_panel_png(slide, "a", PANELS / "Fig6/Fig6_a_Adipose_Depot_Divergence.png",      xs[0], y1, w3, h1)
    place_panel_png(slide, "b", PANELS / "Fig6/Fig6_b_Adipose_MultiOrgan_Metabolome.png", xs[1], y1, w3, h1)
    place_panel_png(slide, "c", PANELS / "Fig6/Fig6_c_Organ_to_Serum_Bridge.png",         xs[2], y1, w3, h1)
    place_panel_png(slide, "d", PANELS / "Fig6/Fig6_d_PanOrgan_MetaGenes_OCTN2.png",      xs[0], y2, w3, h2)

    # Panel e: Native editable Blue ELISA Confirmation Card (Systemic Adipose/Metabolic Axis)
    add_placeholder_card(
        slide, "e", xs[1], y2, w3, h2,
        badge="SERUM ELISA CONFIRMATION (BLUE SLOT)",
        title="Systemic Fibrotic & Adipose-IR Validation",
        bullets=[
            "PAI-1 (SERPINE1): Systemic serum elevation ↑ (concordant with 7/8 organ induction).",
            "Resistin: Elevated ↑ in OVXE serum linking adipose remodeling to muscle insulin resistance.",
            "Fasting Insulin & HOMA-IR: Significant elevation ↑ confirming systemic insulin resistance.",
            "Optional Tier-2: Adiponectin ↓, IL-6 / GDF15.",
        ],
        footer="[Replace with final ELISA dot/bar Prism plots (SC, SE, OVXC, OVXE)]",
        border_color=C_ELISA, bg_color=C_ELISA_BG, accent_color=C_ELISA,
    )

    # Panel f: Native editable PowerPoint Systems Model
    add_native_systems_model(slide, "f", xs[2], y2, w3, h2)


def main():
    prs = Presentation()
    prs.slide_width = Inches(SLIDE_W)
    prs.slide_height = Inches(SLIDE_H)

    build_slide_1(prs)
    build_slide_2(prs)
    build_slide_3(prs)
    build_slide_4(prs)
    build_slide_5(prs)
    build_slide_6(prs)

    prs.save(str(OUT_PPTX))
    print(f"SAVED EDITABLE 6-SLIDE PPTX: {OUT_PPTX} ({OUT_PPTX.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
