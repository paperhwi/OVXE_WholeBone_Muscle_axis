# -*- coding: utf-8 -*-
r"""
04_add_sign_of_action_panel.py
1. Generates a dedicated mechanistic figure explaining why GDF10-, DLK1-, and IGF-related
   GO terms are all downregulated in TA muscle OVXE despite BM upregulation of Gdf10 and Dlk1:
   - figures/Fig3_SignOfAction_PushPull_Mechanism.{png,pdf}
2. Integrates this panel as Panel g directly into the master figure:
   - figures/Fig1_TA_Bone_Secretome_Master_6Panel.{png,pdf}
Follows ChenLiu-1996/figures4papers publication house style.
"""
from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Patch

STYLE_DIR = Path(r"D:\HN00222960\.agents\skills\scientific-figure-making\scripts")
sys.path.insert(0, str(STYLE_DIR))
from figures4papers_style import (
    FigureStyle,
    PALETTE,
    add_panel_label,
    apply_publication_style,
    despine,
    finalize_figure,
    group_marker_kwargs,
)


def resid_within_group(y: np.ndarray, m: np.ndarray, grps: np.ndarray) -> np.ndarray:
    X = np.column_stack([pd.get_dummies(grps, drop_first=False, dtype=float).to_numpy(), m])
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    return y - b[-1] * m


BASE = Path(r"D:\HN00222960")
OUT_DIR = BASE / "outputs" / "TA_Muscle_Bone_Secretome_Reaudit_2026-11-20"
TAB_DIR = OUT_DIR / "tables"
FIG_DIR = OUT_DIR / "figures"

RANKS_DIR = BASE / "outputs" / "OVX_Aging_Senescence_2026-10-21" / "ranks"
EXPR_PATH = BASE / "Macrogen n=3" / "result_RNAseq" / "Expression_profile" / "StringTie" / "Expression_Profile.rn6.gene.txt"
FAT_RERUN_DIR = BASE / "outputs" / "Fat_Rerun_and_Marrow_PC1_Model_2026-10-28"
CROSSWALK_PATH = BASE / "outputs" / "BM_First_Cumulative_Hypothesis_2026-11-13" / "tables" / "Genetic_Animal_Crosswalk_48libs.csv"

# Load tables
lig_origin = pd.read_csv(TAB_DIR / "01a_Canonical33_Bone_vs_TA_TPM_Origin.csv")
diag_df = pd.read_csv(TAB_DIR / "01b_Why_Global_NicheNet_Missed_TA_Diagnosis.csv")
go_df = pd.read_csv(TAB_DIR / "04_GO_Enrichment_LR_Responsive_TA_DEGs.csv")
go_idx = go_df.set_index("GO_Term")

ta_de = pd.read_csv(RANKS_DIR / "TA_muscle__OVXE_vs_SC__all_genes.csv")
ta_de = ta_de[np.isfinite(ta_de["stat"]) & np.isfinite(ta_de["BH_q_all_finite_tests"])].copy()
ta_ovxe = ta_de.set_index("Gene_Symbol")
ta_ovxc = pd.read_csv(RANKS_DIR / "TA_muscle__OVXC_vs_SC__all_genes.csv").set_index("Gene_Symbol")

FLAGSHIP_GO = [
    ("GO:0141091", "TGF-β / BMP receptor superfamily signaling", "Signaling", "Bmpr1a, Rgmb, Smad3/4, Itgb5"),
    ("GO:0007167", "Enzyme-linked receptor signaling pathway", "Signaling", "Insr, Pik3ca, Grb10, Smad3/4"),
    ("GO:0014706", "Striated muscle tissue development", "Myogenesis", "Myod1, Rbpj, Hey2, Maml1, Pln"),
    ("GO:2001233", "Regulation of apoptotic signaling pathway", "Catabolism", "Bcl2l11, Hspa1a, Tnfrsf12a, Yap1"),
    ("GO:1903053", "Regulation of ECM organization", "ECM", "Axin2, Smad3/4, Stat3 (+Col6a6)"),
    ("GO:0030509", "BMP signaling pathway", "Signaling", "Bmpr1a, Rgmb, Smad4, Pdcd4"),
    ("GO:0045445", "Myoblast differentiation", "Myogenesis", "Myod1, Rbpj, Maml1, Rb1"),
    ("GO:0032868", "Response to insulin", "Signaling", "Insr, Pik3ca, Grb10, Pln, Sgk1"),
    ("GO:0044389", "Ubiquitin-like protein ligase binding", "Catabolism", "Gabarapl1, Hspa1a, Myod1 (+Ube2h)"),
    ("GO:0030111", "Regulation of Wnt signaling pathway", "Signaling", "Axin2, Sfrp2, Grb10, Yap1 (+Lrp5)"),
    ("GO:0000045", "Autophagosome assembly", "Catabolism", "Bnip3, Gabarapl1, Ulk1, Traf6"),
    ("GO:0007219", "Notch signaling pathway", "Signaling", "Rbpj, Hey2, Maml1, Pln"),
]


# =========================================================================
# NEW PANEL: Sign-of-Action / Push-Pull Convergence Schematic (Panel g)
# =========================================================================
def _draw_box(
    ax: plt.Axes,
    x: float,
    y: float,
    w: float,
    h: float,
    facecolor: str,
    edgecolor: str,
    lw: float = 1.8,
    pad: float = 0.35,
    zorder: int = 2,
) -> None:
    box = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle=f"round,pad={pad},rounding_size=0.8",
        facecolor=facecolor,
        edgecolor=edgecolor,
        linewidth=lw,
        zorder=zorder,
    )
    ax.add_patch(box)


def _draw_blunt_inhibition(
    ax: plt.Axes,
    x1: float,
    x2: float,
    y: float,
    color: str,
    lw: float = 2.6,
    bar_half_h: float = 1.25,
) -> None:
    ax.plot([x1, x2], [y, y], color=color, linewidth=lw, solid_capstyle="butt", zorder=4)
    ax.plot([x2, x2], [y - bar_half_h, y + bar_half_h], color=color, linewidth=lw + 0.3, solid_capstyle="round", zorder=5)


def _draw_arrow(
    ax: plt.Axes,
    x1: float,
    x2: float,
    y: float,
    color: str,
    lw: float = 2.3,
    ls: str = "-",
) -> None:
    arr = FancyArrowPatch(
        (x1, y),
        (x2, y),
        arrowstyle="-|>,head_length=7.0,head_width=4.2",
        color=color,
        linewidth=lw,
        linestyle=ls,
        zorder=4,
    )
    ax.add_patch(arr)


def draw_sign_of_action_panel(ax: plt.Axes, panel_lbl: str | None = "g", standalone: bool = False) -> None:
    ax.set_xlim(0, 100)
    ax.set_ylim(-3.6, 41.5)
    ax.axis("off")

    # Title
    ax.text(
        50.0,
        40.2,
        "Sign-of-Action Convergence: Why BM Ligand↑ (Inhibitors) & Ligand↓ (Activator) Both Suppress TA Pathway GO Terms",
        ha="center",
        va="center",
        fontsize=12.4 if not standalone else 12.8,
        fontweight="bold",
        color=PALETTE["ink"],
    )

    # Column geometry (generous gap between Col 1 & Col 2 for sign-of-action labels)
    cols = [
        (0.6, 22.0, "1. Whole-Bone Secretome (BM)"),
        (33.4, 20.6, "2. TA Muscle Receptor Gate"),
        (57.6, 20.6, "3. TA Intracellular DEGs"),
        (81.8, 17.6, "4. TA GO & Regulon"),
    ]
    for cx, cw, ctitle in cols:
        ax.text(
            cx + cw / 2.0,
            36.8,
            ctitle,
            ha="center",
            va="center",
            fontsize=9.6,
            fontweight="bold",
            color=PALETTE["ink"],
        )
        ax.plot([cx + 0.4, cx + cw - 0.4], [35.3, 35.3], color=PALETTE["ink"], lw=1.6)

    # 3 Horizontal Lanes
    lanes = [
        {
            "y0": 24.4,
            "h": 9.1,
            "mode": "push",
            "badge": "PUSH · NOTCH INHIBITOR",
            "badge_col": PALETTE["red_strong"],
            "c1_bg": "#FDF2F1",
            "c1_ec": PALETTE["red_strong"],
            "c1_title": "Dlk1 ↑  (+1.20**, q = 0.0056)",
            "c1_sub1": "BM 6.0x TA  |  Export share w = 0.90",
            "c1_sub2": "Non-canonical Notch antagonist",
            "conn_type": "inhibit",
            "conn_top": "Blocks Notch",
            "conn_bot": "(no DSL domain)",
            "c2_bg": "#F7F8FA",
            "c2_ec": PALETTE["ink"],
            "c2_title": "Notch1–4 & Itgb1 Intact",
            "c2_l1": "Notch1 (+0.06), Notch2 (+0.09) ns",
            "c2_l2": "Notch3 (-0.04), Itgb1 (-0.01) ns",
            "c2_foot": "Receptor-competent TA muscle",
            "c3_title": "Notch / Myogenic Collapse",
            "c3_l1": "Rbpj -0.38**  |  Hey2 -1.38**",
            "c3_l2": "Myod1 -1.15***  |  Myf5 -0.84 (p=.025)",
            "c3_l3": "Same-rat BM Dlk1–TA Rbpj: r = -0.86**",
            "c4_l1": "Notch signaling (GO:0007219)",
            "c4_l2": "Myoblast diff. (GO:0045445)",
            "c4_l3": "NicheNet Z = -2.69 (q = 0.035)",
        },
        {
            "y0": 13.0,
            "h": 9.1,
            "mode": "push",
            "badge": "PUSH · BMP ANTAGONIST",
            "badge_col": PALETTE["red_strong"],
            "c1_bg": "#FDF2F1",
            "c1_ec": PALETTE["red_strong"],
            "c1_title": "Gdf10 ↑  (+1.17***, q = 0.00035)",
            "c1_sub1": "BM 5.7x TA  |  Export share w = 0.89",
            "c1_sub2": "BMP3b: suppresses BMP-Smad1/5/8",
            "conn_type": "inhibit",
            "conn_top": "Antagonizes BMP",
            "conn_bot": "(Type II competition)",
            "c2_bg": "#EAF2FB",
            "c2_ec": PALETTE["blue_main"],
            "c2_title": "BMP Receptors Decreased ↓",
            "c2_l1": "Bmpr1a -0.40*  |  Rgmb -0.60***",
            "c2_l2": "Bmpr2 -0.30 (p=.003), Acvr2a -0.37",
            "c2_foot": "Tgfbr1/2 intact; BMP arm desensitized",
            "c3_title": "SMAD Cascade Suppressed",
            "c3_l1": "Smad3 -0.88***  |  Smad4 -0.40**",
            "c3_l2": "Smad5 -0.28 (p=.025)",
            "c3_l3": "12/14 GDF10 target DEGs DOWN",
            "c4_l1": "BMP signaling (GO:0030509)",
            "c4_l2": "TGF-β / BMP (GO:0141091)",
            "c4_l3": "NicheNet Z = -2.62 (q = 0.037)",
        },
        {
            "y0": 1.6,
            "h": 9.1,
            "mode": "pull",
            "badge": "PULL · ANABOLIC LOSS",
            "badge_col": PALETTE["blue_main"],
            "c1_bg": "#EAF2FB",
            "c1_ec": PALETTE["blue_main"],
            "c1_title": "Igf1 ↓ (-0.65, p=.04) & Pappa2 ↓ (-1.98***)",
            "c1_sub1": "Pappa2 BM 9.5x TA  |  Igfbp2 ↓ (22.3x)",
            "c1_sub2": "Loss of anabolic ligand & IGFBP cleavage",
            "conn_type": "attenuate",
            "conn_top": "Free IGF-1 ↓",
            "conn_bot": "(less anabolic tone)",
            "c2_bg": "#EAF2FB",
            "c2_ec": PALETTE["blue_main"],
            "c2_title": "Insr ↓ & Local Pappa2 ↓",
            "c2_l1": "Insr -0.44*  |  TA Pappa2 -2.09*",
            "c2_l2": "Igf1r +0.26 (p=.047, compensatory ↑)",
            "c2_foot": "Hybrid Insr↓ + Igfbp3↑ sequestration",
            "c3_title": "PI3K–AKT & Autophagy ↓",
            "c3_l1": "Pik3ca -0.50***  |  Irs2 -0.61 (p=.021)",
            "c3_l2": "Akt1 -0.30 (p=.029) | Ulk1/Bnip3 ↓",
            "c3_l3": "Same-rat BM Pappa2–TA Insr: r = +0.93***",
            "c4_l1": "Response to insulin (GO:0032868)",
            "c4_l2": "Enzyme-linked rec. (GO:0007167)",
            "c4_l3": "NicheNet Z = -4.93 (q = 8.1e-6)",
        },
    ]

    for ln in lanes:
        y0, h = ln["y0"], ln["h"]
        ym = y0 + h / 2.0

        # Col 1: Whole-Bone Secretome
        x1, w1 = cols[0][0], cols[0][1]
        _draw_box(ax, x1, y0, w1, h, ln["c1_bg"], ln["c1_ec"], lw=2.0)
        # Mode pill badge at top of box
        ax.text(
            x1 + w1 / 2.0,
            y0 + h - 1.35,
            ln["badge"],
            ha="center",
            va="center",
            fontsize=7.7,
            fontweight="bold",
            color="white",
            bbox=dict(boxstyle="round,pad=0.22", facecolor=ln["badge_col"], edgecolor="none"),
            zorder=4,
        )
        ax.text(x1 + w1 / 2.0, y0 + h - 3.9, ln["c1_title"], ha="center", va="center", fontsize=8.8, fontweight="bold", color=PALETTE["ink"], zorder=4)
        ax.text(x1 + w1 / 2.0, y0 + h - 6.0, ln["c1_sub1"], ha="center", va="center", fontsize=7.9, color=PALETTE["ink"], zorder=4)
        ax.text(x1 + w1 / 2.0, y0 + h - 7.85, ln["c1_sub2"], ha="center", va="center", fontsize=7.6, style="italic", color=PALETTE["subink"], zorder=4)

        # Connector 1 -> 2
        cx1, cx2 = x1 + w1 + 0.55, cols[1][0] - 0.55
        cmid = (cx1 + cx2) / 2.0
        if ln["conn_type"] == "inhibit":
            _draw_blunt_inhibition(ax, cx1, cx2 - 0.25, ym, PALETTE["red_strong"], lw=2.6)
            lbl_col = PALETTE["red_strong"]
        else:
            _draw_arrow(ax, cx1, cx2, ym, PALETTE["blue_main"], lw=2.4, ls="--")
            lbl_col = PALETTE["blue_main"]
        ax.text(cmid, ym + 1.55, ln["conn_top"], ha="center", va="bottom", fontsize=8.1, fontweight="bold", color=lbl_col, zorder=5)
        ax.text(cmid, ym - 1.55, ln["conn_bot"], ha="center", va="top", fontsize=7.3, style="italic", color=PALETTE["subink"], zorder=5)

        # Col 2: TA Receptor Gate
        x2, w2 = cols[1][0], cols[1][1]
        _draw_box(ax, x2, y0, w2, h, ln["c2_bg"], ln["c2_ec"], lw=1.8)
        ax.text(x2 + w2 / 2.0, y0 + h - 1.65, ln["c2_title"], ha="center", va="center", fontsize=8.9, fontweight="bold", color=PALETTE["ink"], zorder=4)
        ax.text(x2 + w2 / 2.0, y0 + h - 3.95, ln["c2_l1"], ha="center", va="center", fontsize=8.0, fontweight="bold", color=PALETTE["ink"], zorder=4)
        ax.text(x2 + w2 / 2.0, y0 + h - 5.9, ln["c2_l2"], ha="center", va="center", fontsize=7.8, color=PALETTE["ink"], zorder=4)
        ax.text(x2 + w2 / 2.0, y0 + h - 7.8, ln["c2_foot"], ha="center", va="center", fontsize=7.5, style="italic", color=PALETTE["subink"], zorder=4)

        # Connector 2 -> 3
        _draw_arrow(ax, x2 + w2 + 0.5, cols[2][0] - 0.5, ym, PALETTE["blue_main"], lw=2.2)

        # Col 3: TA Intracellular DEGs
        x3, w3 = cols[2][0], cols[2][1]
        _draw_box(ax, x3, y0, w3, h, "#F2F7FC", PALETTE["blue_main"], lw=1.8)
        ax.text(x3 + w3 / 2.0, y0 + h - 1.65, ln["c3_title"], ha="center", va="center", fontsize=8.9, fontweight="bold", color=PALETTE["blue_main"], zorder=4)
        ax.text(x3 + w3 / 2.0, y0 + h - 3.95, ln["c3_l1"], ha="center", va="center", fontsize=8.0, fontweight="bold", color=PALETTE["ink"], zorder=4)
        ax.text(x3 + w3 / 2.0, y0 + h - 5.9, ln["c3_l2"], ha="center", va="center", fontsize=7.8, color=PALETTE["ink"], zorder=4)
        ax.text(x3 + w3 / 2.0, y0 + h - 7.8, ln["c3_l3"], ha="center", va="center", fontsize=7.6, fontweight="bold", color=PALETTE["subink"], zorder=4)

        # Connector 3 -> 4
        _draw_arrow(ax, x3 + w3 + 0.5, cols[3][0] - 0.5, ym, PALETTE["blue_main"], lw=2.2)

        # Col 4: Convergent GO & NicheNet Readout (ALL DOWN)
        x4, w4 = cols[3][0], cols[3][1]
        _draw_box(ax, x4, y0, w4, h, PALETTE["blue_main"], "black", lw=1.8)
        ax.text(x4 + w4 / 2.0, y0 + h - 1.75, "Pathway GO DOWN ↓", ha="center", va="center", fontsize=8.8, fontweight="bold", color="#FFD700", zorder=4)
        ax.text(x4 + w4 / 2.0, y0 + h - 4.05, ln["c4_l1"], ha="center", va="center", fontsize=7.8, fontweight="bold", color="white", zorder=4)
        ax.text(x4 + w4 / 2.0, y0 + h - 5.95, ln["c4_l2"], ha="center", va="center", fontsize=7.8, color="white", zorder=4)
        ax.text(x4 + w4 / 2.0, y0 + h - 7.85, ln["c4_l3"], ha="center", va="center", fontsize=7.6, fontweight="bold", color="#DDF3DE", zorder=4)

    # Bottom explanatory key strip (strictly within 0..100 width)
    ax.text(
        50.0,
        -1.55,
        "Key:  Red T-bar (—|) = inhibitory ligand surge (BM ↑ actively suppresses target pathway)   |   "
        "Dashed blue arrow (- - >) = loss of activating ligand (BM ↓ reduces anabolic tone)\n"
        "GO terms reflect downstream target activity rather than ligand sign, so upregulated inhibitors (Dlk1, Gdf10) & downregulated activators (Igf1/Pappa2) both drive TA GO terms DOWN.",
        ha="center",
        va="center",
        fontsize=7.8,
        fontweight="bold",
        color=PALETTE["subink"],
        linespacing=1.35,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8F9FA", edgecolor=PALETTE["neutral_dark"], lw=1.1),
    )

    if panel_lbl is not None:
        add_panel_label(ax, panel_lbl, x=-0.068, y=1.015)


# =========================================================================
# Existing Panels a, b, c, d, e, f (from 03_add_origin_and_go_figures.py)
# =========================================================================
def draw_origin_dumbbell_panel(ax: plt.Axes, panel_lbl: str, compact: bool = True) -> None:
    despine(ax)
    df_o = lig_origin.sort_values("BM_over_TA_TPM_Ratio", ascending=True).reset_index(drop=True)
    y = np.arange(len(df_o))

    x_bm = np.log10(df_o["BM_Mean_TPM"].to_numpy(float) + 0.05)
    x_ta = np.log10(df_o["TA_Mean_TPM"].to_numpy(float) + 0.05)
    ratios = df_o["BM_over_TA_TPM_Ratio"].to_numpy(float)

    n_auto = int((ratios < 1.5).sum())
    sep_y = n_auto - 0.5

    ax.axhspan(-0.7, sep_y, color="#F3F5F8", zorder=0)
    ax.axhline(sep_y, color=PALETTE["ink"], linestyle="--", linewidth=1.6, zorder=2)

    for i in range(len(df_o)):
        b_dom = ratios[i] >= 1.5
        seg_col = PALETTE["red_strong"] if b_dom else PALETTE["blue_secondary"]
        ax.plot([x_ta[i], x_bm[i]], [y[i], y[i]], color=seg_col, linewidth=1.6, zorder=2)

    ax.scatter(x_bm, y, marker="s", s=36, facecolors=PALETTE["red_strong"], edgecolors="black", linewidths=1.2, zorder=4, label="Whole-Bone Secretome (BM)")
    ax.scatter(x_ta, y, marker="o", s=36, facecolors=PALETTE["blue_main"], edgecolors="black", linewidths=1.2, zorder=4, label="TA Muscle Autocrine (TA)")

    ylbls = [f"{r.Ligand} ({'↑' if str(r.BM_Direction).startswith('Inc') else '↓'})" for r in df_o.itertuples()]
    ax.set_yticks(y)
    ax.set_yticklabels(ylbls, fontweight="bold", fontsize=7.7)

    tick_tpms = [0, 0.1, 1, 10, 100, 500]
    ax.set_xticks([np.log10(v + 0.05) for v in tick_tpms])
    ax.set_xticklabels(["0", "0.1", "1", "10", "100", "500"])
    ax.set_xlim(-1.45, 4.25)
    ax.set_ylim(-0.75, len(df_o) - 0.15)

    for i, r in enumerate(df_o.itertuples()):
        rat = float(r.BM_over_TA_TPM_Ratio)
        xmax_i = max(x_bm[i], x_ta[i])
        if rat >= 100:
            r_txt, col_t = f"BM {rat:,.0f}x", PALETTE["red_strong"]
        elif rat >= 1.5:
            r_txt, col_t = f"BM {rat:.1f}x", PALETTE["ink"]
        else:
            inv_r = 1.0 / max(rat, 0.01)
            r_txt = f"TA {inv_r:.1f}x (TA↓***)" if r.Ligand == "Wnt16" else (f"TA {inv_r:.1f}x" if inv_r >= 1.2 else "BM≈TA (1.1x)")
            col_t = PALETTE["blue_main"]
        ax.text(xmax_i + 0.09, y[i], r_txt, va="center", ha="left", fontsize=7.0, fontweight="bold", color=col_t)

    ax.text(4.16, 15.8, "Bone-Dominant Tier\n(22/33: BM ≥ 1.5x TA)", ha="right", va="center", fontsize=7.8, fontweight="bold", color=PALETTE["red_strong"], bbox=dict(boxstyle="round,pad=0.26", facecolor="#FFF8F7", edgecolor=PALETTE["red_strong"], lw=1.1))
    ax.text(4.16, 8.4, "TA Autocrine-High Tier\n(11/33: Local dilution)", ha="right", va="center", fontsize=7.8, fontweight="bold", color=PALETTE["blue_main"], bbox=dict(boxstyle="round,pad=0.26", facecolor="white", edgecolor=PALETTE["blue_main"], lw=1.1))

    ax.set_xlabel("Mean Expression Level [TPM, log10(TPM + 0.05) scale]")
    ax.set_title("Whole-Bone Secretome vs. TA Autocrine Expression")
    ax.legend(loc="upper right", bbox_to_anchor=(0.99, 0.80), frameon=False, fontsize=7.7, handletextpad=0.35)
    add_panel_label(ax, panel_lbl, x=-0.20, y=1.025)


def draw_go_enrichment_panel(ax: plt.Axes, panel_lbl: str, compact: bool = True) -> None:
    despine(ax)
    items = FLAGSHIP_GO[::-1]
    y = np.arange(len(items))

    nlq, cols, ylbls, callouts = [], [], [], []
    cat_cols = {
        "Signaling": PALETTE["blue_main"],
        "Myogenesis": PALETTE["teal"],
        "Catabolism": PALETTE["blue_secondary"],
        "ECM": PALETTE["red_strong"],
    }
    for go_id, short_desc, cat, key_genes in items:
        r = go_idx.loc[go_id]
        nlq.append(-np.log10(float(r["BH_q_LR84"])))
        f_val = float(r["Fold_Enrichment_LR84"])
        k_ov, m_sz = int(r["Overlap_Full_LR84"]), int(r["Term_Size_TA_Expressed"])
        star_nn = "†" if float(r["BH_q_Unbiased_NN70"]) < 0.05 else ""
        cols.append(cat_cols[cat])
        ylbls.append(f"{short_desc}\n({go_id})")
        callouts.append(f"{f_val:.1f}x ({k_ov}/{m_sz}){star_nn} | {key_genes}")

    nlq_arr = np.asarray(nlq)
    ax.barh(y, nlq_arr, height=0.64, color=cols, edgecolor="black", linewidth=1.6, zorder=3)
    q05_x = -np.log10(0.05)
    ax.axvline(q05_x, color=PALETTE["ink"], linestyle="--", linewidth=1.5, zorder=1)
    ax.set_ylim(-0.65, len(items) + 0.45)
    ax.text(q05_x + 0.08, len(items) - 0.45, "BH q = 0.05", fontsize=8.5, fontweight="bold", color=PALETTE["subink"], va="bottom", ha="left")
    ax.set_yticks(y)
    ax.set_yticklabels(ylbls, fontweight="bold", fontsize=7.8)
    ax.set_xlabel("GO Enrichment [-log10(BH-FDR q), TA baseMean ≥ 20]")
    ax.set_title("GO Terms of LR-Responsive TA OVXE DEGs (n = 84)")
    ax.set_xlim(0, 12.3)

    for i, (val, c_txt) in enumerate(zip(nlq_arr, callouts)):
        ax.text(val + 0.12, y[i], c_txt, va="center", ha="left", fontsize=7.2, fontweight="bold", color=PALETTE["ink"])

    leg_go = [
        Patch(facecolor=PALETTE["blue_main"], edgecolor="black", lw=1.3, label="Receptor Signaling (BMP/Ins/Wnt/Notch)"),
        Patch(facecolor=PALETTE["teal"], edgecolor="black", lw=1.3, label="Myogenesis & Striated Muscle"),
        Patch(facecolor=PALETTE["blue_secondary"], edgecolor="black", lw=1.3, label="Autophagy, Ubiquitin & Apoptosis"),
        Patch(facecolor=PALETTE["red_strong"], edgecolor="black", lw=1.3, label="ECM Organization († = NN-only q<0.05)"),
    ]
    ax.legend(handles=leg_go, loc="lower right", frameon=False, fontsize=7.3, handlelength=1.3)
    add_panel_label(ax, panel_lbl, x=-0.38, y=1.025)


# =========================================================================
# 1. Standalone Figure 3: Sign-of-Action Push-Pull Convergence Mechanism
# =========================================================================
apply_publication_style(FigureStyle(font_size=11.0, axes_linewidth=2.1, tick_length=5.8, lang="en", dpi=300))

fig3, ax3 = plt.subplots(figsize=(16.5, 6.2))
draw_sign_of_action_panel(ax3, panel_lbl=None, standalone=True)
out_fig3 = finalize_figure(fig3, FIG_DIR / "Fig3_SignOfAction_PushPull_Mechanism", formats=("png", "pdf"), dpi=300)
print("Saved Standalone Fig3:", [str(p) for p in out_fig3])

# =========================================================================
# 2. Updated Master Figure (Panels a–g) -> Fig1_TA_Bone_Secretome_Master_6Panel
# =========================================================================
expr = pd.read_csv(EXPR_PATH, sep="\t")
cw = pd.read_csv(CROSSWALK_PATH)
meta_bm = pd.read_csv(FAT_RERUN_DIR / "meta_bm.csv").rename(columns={"Unnamed: 0": "Sample_ID"}).set_index("Sample_ID")
all_sids = cw["Sample_ID"].tolist()
rc_sym = expr[["Gene_Symbol"] + [f"{s}_Read_Count" for s in all_sids]].groupby("Gene_Symbol").sum()
rc_sym.columns = all_sids
lc_sym = np.log2(rc_sym.div(rc_sym.sum(axis=0), axis=1) * 1e6 + 1.0)

bm_cw = cw[cw["Tissue"] == "Bone"].set_index("Genetic_Rat_ID")
ta_cw = cw[cw["Tissue"] == "TA"].set_index("Genetic_Rat_ID")
rats10 = [r for r in ta_cw.index if r in bm_cw.index]
bs10 = bm_cw.loc[rats10, "Sample_ID"].tolist()
ts10 = ta_cw.loc[rats10, "Sample_ID"].tolist()
grps10 = ta_cw.loc[rats10, "Group"].tolist()
bm_all_sids = bm_cw["Sample_ID"].tolist()
bm_mus = meta_bm.loc[bm_all_sids, "muscle133_z"].to_numpy(float)
bm_grps = meta_bm.loc[bm_all_sids, "group"].to_numpy()

fig_m = plt.figure(figsize=(17.6, 23.8))
gs = fig_m.add_gridspec(
    4,
    2,
    width_ratios=[1.02, 1.20],
    height_ratios=[1.32, 1.08, 0.86, 1.18],
    wspace=0.50,
    hspace=0.33,
)

# Panel a
ax_a = fig_m.add_subplot(gs[0, 0])
draw_origin_dumbbell_panel(ax_a, panel_lbl="a", compact=True)

# Panel b
ax_b = fig_m.add_subplot(gs[0, 1])
draw_go_enrichment_panel(ax_b, panel_lbl="b", compact=True)

# Panel c
ax_c = fig_m.add_subplot(gs[1, 0])
despine(ax_c)
sel_ligs = ["Postn", "Igf1_Proxy", "Serpine1", "Mmp2", "Vwf", "Dkk3", "Ccl5", "Dlk1"]
sub_c = diag_df.set_index("Ligand_or_Axis").loc[sel_ligs].iloc[::-1]
y_pos = np.arange(len(sub_c))
bar_h = 0.36
unsigned_nlp = -np.log10(sub_c["Unsigned_MW_AbsStat_p"].to_numpy(float))
signed_p = np.minimum(sub_c["Signed_MW_Up_p"].to_numpy(float), sub_c["Signed_MW_Down_p"].to_numpy(float))
signed_nlp = -np.log10(signed_p)
is_up_shift = sub_c["Signed_MW_Up_p"].to_numpy(float) < sub_c["Signed_MW_Down_p"].to_numpy(float)

ax_c.barh(y_pos - bar_h / 2, unsigned_nlp, height=bar_h, color=PALETTE["neutral"], edgecolor="black", linewidth=1.5)
ax_c.barh(y_pos + bar_h / 2, signed_nlp, height=bar_h, color=[PALETTE["red_strong"] if u else PALETTE["blue_main"] for u in is_up_shift], edgecolor="black", linewidth=1.5)
thresh_x = -np.log10(0.05)
ax_c.axvline(thresh_x, color=PALETTE["ink"], linestyle="--", linewidth=1.5, zorder=1)
ax_c.set_ylim(-0.62, len(sub_c) - 0.12)
ax_c.text(thresh_x + 0.06, len(sub_c) - 0.22, "Nominal p = 0.05", fontsize=8.5, fontweight="bold", color=PALETTE["subink"], va="top")

pretty_names = {
    "Postn": "POSTN (BM 5.9x TA)",
    "Igf1_Proxy": "IGFBP2/PAPPA2 (IGF1 axis)",
    "Serpine1": "SERPINE1 (PAI-1)",
    "Mmp2": "MMP2 (BM 1.7x TA)",
    "Vwf": "VWF (BM 2.0x TA)",
    "Dkk3": "DKK3 (BM 4.1x TA)",
    "Ccl5": "CCL5 (BM 10.4x TA)",
    "Dlk1": "DLK1 (BM 6.0x TA)",
}
ax_c.set_yticks(y_pos)
ax_c.set_yticklabels([pretty_names[k] for k in sub_c.index], fontweight="bold", fontsize=8.9)
ax_c.set_xlabel("Enrichment Strength [-log10(Mann-Whitney p)]")
ax_c.set_title("Directional vs. Unsigned NicheNet Test in TA")
ax_c.set_xlim(0, 6.45)

for idx_i, (lig_k, row_r) in enumerate(sub_c.iterrows()):
    val = signed_nlp[idx_i]
    u_cnt, d_cnt = int(row_r["Up_TA_DEGs"]), int(row_r["Down_TA_DEGs"])
    txt = (
        f"Up q=0.0007 ({u_cnt}↑:{d_cnt}↓)" if lig_k == "Postn"
        else (f"Down q=0.059 ({u_cnt}↑:{d_cnt}↓)" if lig_k == "Igf1_Proxy" else f"p={signed_p[idx_i]:.3f} ({u_cnt}↑:{d_cnt}↓)")
    )
    x_txt = max(val + 0.10, thresh_x + 0.10) if val >= 0.85 else val + 0.10
    ax_c.text(x_txt, y_pos[idx_i] + bar_h / 2, txt, va="center", ha="left", fontsize=8.2, fontweight="bold", bbox=dict(boxstyle="square,pad=0.04", facecolor="white", edgecolor="none"), zorder=4)

ax_c.legend(
    handles=[
        Patch(facecolor=PALETTE["neutral"], edgecolor="black", lw=1.3, label="Unsigned |stat| (0/19)"),
        Patch(facecolor=PALETTE["red_strong"], edgecolor="black", lw=1.3, label="Signed Up-shift (ECM)"),
        Patch(facecolor=PALETTE["blue_main"], edgecolor="black", lw=1.3, label="Signed Down-shift"),
    ],
    loc="lower right", frameon=False, fontsize=8.2, handlelength=1.3,
)
add_panel_label(ax_c, "c", x=-0.28, y=1.04)

# Panel d
ax_d = fig_m.add_subplot(gs[1, 1])
despine(ax_d)
cascade_genes = [
    ("Col6a6", "POSTN→ECM"), ("Pdcd4", "IGF→Transl. brake"), ("Insr", "IGF/PI3K"), ("Pik3ca", "IGF/PI3K"),
    ("Gabarapl1", "IGF/Autophagy"), ("Ube2h", "IGF/Ubiquitin"), ("Ulk1", "IGF/Autophagy"), ("Bnip3", "IGF/Mitophagy"),
    ("Rbpj", "DLK1→Notch"), ("Myod1", "DLK1→MyoD"), ("Rgmb", "GDF10→BMP"), ("Smad4", "GDF10→SMAD"),
    ("Smad3", "GDF10→SMAD"), ("Lrp5", "DKK3/SOST→WNT"),
][::-1]
yb = np.arange(len(cascade_genes))
bh_b = 0.36
ovxc_vals = [float(ta_ovxc.loc[g, "log2FoldChange"]) for g, _ in cascade_genes]
ovxc_qs = [float(ta_ovxc.loc[g, "BH_q_all_finite_tests"]) for g, _ in cascade_genes]
ovxe_vals = [float(ta_ovxe.loc[g, "log2FoldChange"]) for g, _ in cascade_genes]
ovxe_qs = [float(ta_ovxe.loc[g, "BH_q_all_finite_tests"]) for g, _ in cascade_genes]

ax_d.axvline(0.0, color=PALETTE["ink"], linestyle="--", linewidth=1.5, zorder=1)
ax_d.barh(yb - bh_b / 2, ovxc_vals, height=bh_b, color=PALETTE["neutral_light"], edgecolor=PALETTE["neutral_dark"], linewidth=1.3, hatch="//")
ax_d.barh(yb + bh_b / 2, ovxe_vals, height=bh_b, color=[PALETTE["red_strong"] if v > 0 else PALETTE["blue_main"] for v in ovxe_vals], edgecolor="black", linewidth=1.5)
ax_d.set_yticks(yb)
ax_d.set_yticklabels([f"{g}  [{ax_lbl}]" for g, ax_lbl in cascade_genes], fontweight="bold", fontsize=8.4)
ax_d.set_xlabel("TA Muscle Log2 Fold Change vs. SC")
ax_d.set_title("Two-Hit Emergence of TA Receptor-Signaling DEGs")
ax_d.set_xlim(-2.08, 1.98)

for i, (v_e, q_e, q_c) in enumerate(zip(ovxe_vals, ovxe_qs, ovxc_qs)):
    stars = "***" if q_e < 0.001 else ("**" if q_e < 0.01 else "*")
    c_tag = "OVXC ns" if (np.isnan(q_c) or q_c >= 0.05) else "OVXC q<.05"
    lbl = f"{v_e:+.2f}{stars} ({c_tag})"
    ax_d.text(v_e + (0.05 if v_e >= 0 else -0.05), yb[i] + bh_b / 2, lbl, va="center", ha="left" if v_e >= 0 else "right", fontsize=7.8, fontweight="bold")

ax_d.legend(
    handles=[
        Patch(facecolor=PALETTE["neutral_light"], edgecolor=PALETTE["neutral_dark"], hatch="//", lw=1.3, label="OVXC vs. SC (1-hit OVX)"),
        Patch(facecolor=PALETTE["blue_main"], edgecolor="black", lw=1.3, label="OVXE Down-DEG (q<0.05)"),
        Patch(facecolor=PALETTE["red_strong"], edgecolor="black", lw=1.3, label="OVXE Up-DEG (q<0.05)"),
    ],
    loc="lower right", frameon=False, fontsize=8.0, handlelength=1.3,
)
add_panel_label(ax_d, "d", x=-0.30, y=1.04)


def plot_same_rat_scatter(ax: plt.Axes, bm_lig: str, ta_deg: str, title_str: str, stat_box: str, panel_lbl: str, box_loc: str) -> None:
    despine(ax)
    raw_bm = lc_sym.loc[bm_lig, bm_all_sids].to_numpy(float)
    x = pd.Series(resid_within_group(raw_bm, bm_mus, bm_grps), index=bm_all_sids).loc[bs10].to_numpy(float)
    y = lc_sym.loc[ta_deg, ts10].to_numpy(float)

    slope, intercept = np.polyfit(x, y, 1)
    x_grid = np.linspace(x.min() - 0.12 * np.ptp(x), x.max() + 0.12 * np.ptp(x), 100)
    ax.plot(x_grid, slope * x_grid + intercept, color=PALETTE["ink"], linestyle="--", linewidth=1.8, zorder=2)

    for grp_name in ["SC", "SE", "OVXC", "OVXE"]:
        mask = [g == grp_name for g in grps10]
        if any(mask):
            ax.scatter(x[mask], y[mask], label=grp_name, zorder=4, **group_marker_kwargs(grp_name, size=74.0))

    x_pad = 0.18 * np.ptp(x)
    y_pad_low = 0.22 * np.ptp(y) if box_loc == "lower_left" else 0.16 * np.ptp(y)
    y_pad_high = 0.26 * np.ptp(y) if box_loc == "lower_left" else 0.34 * np.ptp(y)
    ax.set_xlim(x.min() - x_pad, x.max() + x_pad)
    ax.set_ylim(y.min() - y_pad_low, y.max() + y_pad_high)
    ax.set_xlabel(f"Whole-Bone {bm_lig} [Deconvolved log2(CPM+1)]")
    ax.set_ylabel(f"TA Muscle {ta_deg} [log2(CPM+1)]")
    ax.set_title(title_str)

    bx, by, bva = (0.03, 0.05, "bottom") if box_loc == "lower_left" else (0.03, 0.96, "top")
    ax.text(bx, by, stat_box, transform=ax.transAxes, va=bva, ha="left", fontsize=8.5, fontweight="bold", bbox=dict(boxstyle="round,pad=0.28", facecolor="#F8F9FA", edgecolor=PALETTE["neutral_dark"], linewidth=1.15))
    ax.legend(loc="upper right", ncol=2, frameon=False, fontsize=8.4, columnspacing=0.8, handletextpad=0.35)
    add_panel_label(ax, panel_lbl, x=-0.16, y=1.05)


# Panel e & f
ax_e = fig_m.add_subplot(gs[2, 0])
plot_same_rat_scatter(
    ax_e, "Pappa2", "Insr", "Same-Rat Coupling: Bone Pappa2 → TA Insr (n = 10)",
    "Raw r = +0.927 (p = 0.00011)\nCtrl TA-Pappa2 r = +0.933 (q = 0.0097)\nClock-adj r = +0.856 (p = 0.0032)\nWithin-group r = +0.880 (p = 0.0090) | LOO flips = 0",
    "e", "upper_left",
)

ax_f = fig_m.add_subplot(gs[2, 1])
plot_same_rat_scatter(
    ax_f, "Dlk1", "Rbpj", "Same-Rat Coupling: Bone Dlk1 → TA Rbpj (n = 10)",
    "Raw r = -0.859 (p = 0.00146)\nCtrl TA-Dlk1 r = -0.808 (q = 0.0373)\nWithin-group r = -0.812 (p = 0.0266)\nBM/TA TPM = 6.0x | LOO flips = 0",
    "f", "lower_left",
)

# Panel g (Full-width bottom row!)
ax_g = fig_m.add_subplot(gs[3, :])
draw_sign_of_action_panel(ax_g, panel_lbl="g", standalone=False)

out_master = finalize_figure(fig_m, FIG_DIR / "Fig1_TA_Bone_Secretome_Master_6Panel", formats=("png", "pdf"), dpi=300)
print("Saved Updated Master Figure (a-g):", [str(p) for p in out_master])
