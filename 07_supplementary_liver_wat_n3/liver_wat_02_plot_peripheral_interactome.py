"""
02_plot_interactome_figures_f4p.py
Publication-ready 4-panel interactome figure strictly adhering to ChenLiu-1996/figures4papers house style.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

os.environ.setdefault(
    "MPLCONFIGDIR",
    r"D:\HN00222960\outputs\BM_Peripheral_Interactome_Analysis_2026-11-16\.mplcache",
)
Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "06_figure_generation"))
from figures4papers_style import (
    PALETTE,
    F4P_DIV_CMAP,
    FigureStyle,
    apply_publication_style,
    despine,
    style_heatmap_axes,
    annotate_bars,
    add_panel_label,
    finalize_figure,
)

BASE = Path(r"D:\HN00222960")
OUT_DIR = BASE / "outputs" / "BM_Peripheral_Interactome_Analysis_2026-11-16"
TAB_DIR = OUT_DIR / "tables"
FIG_DIR = OUT_DIR / "figures"


def fmt_p(pv: float) -> str:
    if pv < 0.001:
        return f"p={pv:.1e}"
    return f"p={pv:.3f}"


def main() -> None:
    apply_publication_style(FigureStyle(font_size=11.0, axes_linewidth=2.2, tick_length=6.0, lang="en", dpi=300))

    lr = pd.read_csv(TAB_DIR / "BM_TargetOrgan_LR_Interactome_AllEdges.csv")
    conv = pd.read_csv(TAB_DIR / "Combinatorial_PushPull_DEG_Convergence.csv")
    mc = pd.read_csv(TAB_DIR / "Matched_Rat_LR_Flux_Downstream_Coupling.csv")

    fig = plt.figure(figsize=(18.8, 13.6))
    gs = gridspec.GridSpec(
        2, 2,
        figure=fig,
        width_ratios=[1.05, 1.08],
        height_ratios=[1.10, 1.02],
        wspace=0.56,
        hspace=0.40,
    )

    # =========================================================================
    # PANEL a: Mass-Action Signaling Flux Heatmap (OVXE vs SC) across 3 Organs
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    axis_specs = [
        ("IGFBP2 -> INSR [BM-]",      "Igfbp2",  {"Liver": "Insr",   "Muscle_TA": "Insr",   "Adipose_Fat_n9": "Insr"}),
        ("PAPPA2 -> INSR [BM-]",      "Pappa2",  {"Liver": "Insr",   "Muscle_TA": "Insr",   "Adipose_Fat_n9": "Insr"}),
        ("IHH -> PTCH1/GPC3 [BM-]",   "Ihh",     {"Liver": "Ptch1",  "Muscle_TA": "Ptch1",  "Adipose_Fat_n9": "Gpc3"}),
        ("SOST -> LRP5/6 [BM-]",      "Sost",    {"Liver": "Lrp6",   "Muscle_TA": "Lrp5",   "Adipose_Fat_n9": "Lrp6"}),
        ("BMP2 -> BMPR1A/ENG [BM-]",  "Bmp2",    {"Liver": "Eng",    "Muscle_TA": "Bmpr1a", "Adipose_Fat_n9": "Eng"}),
        ("CXCL14 -> CXCR4 [BM-]",     "Cxcl14",  {"Liver": "Cxcr4",  "Muscle_TA": "Cxcr4",  "Adipose_Fat_n9": "Cxcr4"}),
        ("TGFB1 -> TGFBR1/2 [BM-]",   "Tgfb1",   {"Liver": "Tgfbr1", "Muscle_TA": "Tgfbr2", "Adipose_Fat_n9": "Tgfbr2"}),
        ("GDF10 -> ACVR1B [BM+]",     "Gdf10",   {"Liver": "Acvr1b", "Muscle_TA": "Acvr1b", "Adipose_Fat_n9": "Acvr1b"}),
        ("DLK1 -> NOTCH1 [BM+]",      "Dlk1",    {"Liver": "Notch1", "Muscle_TA": "Notch1", "Adipose_Fat_n9": "Notch1"}),
        ("MSTN -> ACVR1B [BM+]",      "Mstn",    {"Liver": "Acvr1b", "Muscle_TA": "Acvr1b", "Adipose_Fat_n9": "Acvr1b"}),
        ("OSTN -> NPR3 [BM+]",        "Ostn",    {"Liver": "Npr3",   "Muscle_TA": "Npr3",   "Adipose_Fat_n9": "Npr3"}),
        ("POSTN -> ITGB1 [BM+]",      "Postn",   {"Liver": "Itgb1",  "Muscle_TA": "Itgb1",  "Adipose_Fat_n9": "Itgb1"}),
        ("CTRP5 -> ADIPOR2 [BM+]",    "C1qtnf5", {"Liver": "Adipor2","Muscle_TA": "Adipor2","Adipose_Fat_n9": "Adipor2"}),
        ("DKK3 -> KREMEN1 [BM+]",     "Dkk3",    {"Liver": "Kremen1","Muscle_TA": "Kremen1","Adipose_Fat_n9": "Kremen1"}),
        ("MMP2 -> PECAM1/FGFR1 [BM+]","Mmp2",    {"Liver": "Fgfr1",  "Muscle_TA": "Pecam1", "Adipose_Fat_n9": "Pecam1"}),
    ]
    org_cols = ["Liver", "Muscle_TA", "Adipose_Fat_n9"]
    org_titles = ["Liver\n(n = 12)", "Skeletal Muscle\n(TA, n = 12)", "Clean Adipose\n(Fat_n9)"]

    mat_flux = np.zeros((len(axis_specs), 3))
    annot_txt = [["" for _ in range(3)] for _ in range(len(axis_specs))]

    for i, (rlab, lig, rmap) in enumerate(axis_specs):
        for j, ok in enumerate(org_cols):
            rec_nm = rmap[ok]
            sub = lr[(lr["Target_Organ"] == ok) & (lr["Ligand"] == lig) & (lr["Receptor"] == rec_nm)]
            if len(sub):
                val = float(sub["MassAction_Flux_OVXE_lfc"].iloc[0])
                rq = sub["Receptor_OVXE_q"].iloc[0]
                reg = str(sub["Receptor_Coupling_Regime"].iloc[0])
                mat_flux[i, j] = np.clip(val, -3.0, 3.0)
                star = "*" if (pd.notna(rq) and rq < 0.05) else ""
                gate = " [G]" if "Inhibitor_Loss_Gated" in reg else ""
                annot_txt[i][j] = f"{val:+.2f}{star}{gate}"
            else:
                mat_flux[i, j] = np.nan
                annot_txt[i][j] = "n.e."

    im = ax_a.imshow(mat_flux, cmap=F4P_DIV_CMAP, vmin=-3.0, vmax=3.0, aspect="auto")
    style_heatmap_axes(ax_a, border_lw=2.0)
    ax_a.axhline(6.5, color=PALETTE["ink"], lw=2.3, ls="-")

    for i in range(len(axis_specs)):
        for j in range(3):
            v_disp = mat_flux[i, j]
            txt_col = "white" if abs(v_disp) >= 1.60 else PALETTE["ink"]
            ax_a.text(j, i, annot_txt[i][j], ha="center", va="center", fontsize=9.1, fontweight="bold", color=txt_col)

    ax_a.set_xticks(range(3))
    ax_a.set_xticklabels(org_titles, fontweight="bold", fontsize=10.0)
    ax_a.set_yticks(range(len(axis_specs)))
    ax_a.set_yticklabels([x[0] for x in axis_specs], fontsize=9.2, fontweight="bold")
    ax_a.set_title(
        "Mass-Action L-R Flux Shift in OVXE vs SC\n"
        "(dlog2 J = dlog2 L_BM + dlog2 R_prot; *R q<0.05, [G] Receptor-Gated)",
        fontsize=10.5,
        pad=11,
    )
    cbar = fig.colorbar(im, ax=ax_a, fraction=0.042, pad=0.03)
    cbar.set_label("Clipped dlog2(L_BM x R_Target)", fontsize=9.6, fontweight="bold")
    cbar.outline.set_linewidth(1.8)
    add_panel_label(ax_a, "a", x=-0.38, y=1.05, fontsize=15)

    # =========================================================================
    # PANEL b: Receptor Protein (mRNA) Shift vs BM Ligand Shift (Gating & Sensitization)
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    despine(ax_b)
    ax_b.axhline(0, color=PALETTE["neutral_dark"], lw=1.5, ls="--", zorder=1)
    ax_b.axvline(0, color=PALETTE["neutral_dark"], lw=1.5, ls="--", zorder=1)

    sub_b = lr[
        lr["Target_Organ"].isin(["Liver", "Muscle_TA", "Adipose_Fat_n9"])
        & (lr["BM_Export_Share_w"] >= 0.25)
        & (lr["Receptor_Mean_TPM"] >= 3.0)
        & (lr["Ligand"] != "Igfbp2")
    ].copy()

    org_style = {
        "Liver":          dict(marker="o", facecolor=PALETTE["blue_main"],  label="Liver"),
        "Muscle_TA":      dict(marker="s", facecolor=PALETTE["red_strong"], label="Skeletal Muscle (TA)"),
        "Adipose_Fat_n9": dict(marker="^", facecolor=PALETTE["teal"],       label="Clean Adipose (Fat_n9)"),
    }

    for ok, st in org_style.items():
        d_o = sub_b[sub_b["Target_Organ"] == ok]
        sig_r = (d_o["Receptor_OVXE_q"] < 0.05) | (d_o["Receptor_OVXE_p"] < 0.01)
        ax_b.scatter(
            d_o.loc[~sig_r, "BM_Ligand_OVXE_lfc"],
            d_o.loc[~sig_r, "Receptor_Prot_OVXE_lfc"],
            s=34, marker=st["marker"], facecolors=PALETTE["neutral"],
            edgecolors=PALETTE["neutral_dark"], linewidths=0.9, alpha=0.50, zorder=2
        )
        ax_b.scatter(
            d_o.loc[sig_r, "BM_Ligand_OVXE_lfc"],
            d_o.loc[sig_r, "Receptor_Prot_OVXE_lfc"],
            s=76, marker=st["marker"], facecolors=st["facecolor"],
            edgecolors=PALETTE["ink"], linewidths=1.5, alpha=0.95, zorder=4, label=st["label"]
        )

    callouts = [
        ("OSTN->NPR3\n(Liver, +2.75)",    1.599,  1.151, (2.68,  1.52)),
        ("MMP2->FGFR1\n(Liver, +2.17)",   1.298,  0.869, (2.78,  0.96)),
        ("GDF10->ACVR1B\n(Liver, +1.61)", 1.172,  0.442, (2.78,  0.38)),
        ("CTRP5->ADIPOR2\n(Fat, +1.37)",  0.966,  0.402, (0.35,  1.42)),
        ("BMP2->BMPR1A\n(TA, -1.84)",    -1.434, -0.404, (-2.55,  0.82)),
        ("PAPPA2->INSR\n(TA, -2.41)",    -1.977, -0.437, (-2.62, -1.16)),
        ("IHH->PTCH1\n(Liver, -2.31)",   -1.661, -0.645, (-2.55, -1.72)),
        ("SOST->LRP6 [Gated]\n(Liver)",  -1.434, -0.800, (-0.52, -1.72)),
    ]
    for txt, x0, y0, (xt, yt) in callouts:
        ax_b.annotate(
            txt, xy=(x0, y0), xytext=(xt, yt),
            fontsize=8.2, fontweight="bold", color=PALETTE["ink"],
            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.84),
            arrowprops=dict(arrowstyle="-", color=PALETTE["subink"], lw=1.15, shrinkA=2, shrinkB=4),
            ha="center", va="center", zorder=5,
        )

    ax_b.set_xlim(-3.35, 4.35)
    ax_b.set_ylim(-2.05, 1.88)
    ax_b.set_xlabel("Validated BM Secreted Ligand Shift (dlog2 L_BM, OVXE vs SC)")
    ax_b.set_ylabel("Target Receptor Shift (dlog2 R_prot = dlog2 R_mRNA)")
    ax_b.set_title(
        "Receptor Sensitization vs Gating Across 669 Competent Edges\n"
        "(Colored: Receptor p<0.01 / q<0.05; Note: IGFBP2 dlog2 L = -11.8)",
        fontsize=10.5,
        pad=11,
    )
    ax_b.legend(loc="lower right", frameon=False, fontsize=9.0, handletextpad=0.4)
    add_panel_label(ax_b, "b", x=-0.15, y=1.05, fontsize=15)

    # =========================================================================
    # PANEL c: Combinatorial Push-Pull (BM Down & BM Up Co-Targeted) DEG Convergence
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 0])
    despine(ax_c)
    c_orgs = ["Liver", "Muscle_TA", "Adipose_Fat_n9"]
    c_labels = ["Liver\n(1,754 DEGs)", "Skeletal Muscle\n(TA, 931 DEGs)", "Clean Adipose\n(Fat_n9, 141 DEGs)"]
    sub_c = conv.set_index("Target_Organ").loc[c_orgs]

    x = np.arange(len(c_orgs))
    w = 0.34
    bg_rates = sub_c["Untargeted_Bg_DEG_Rate_Pct"].values
    pp_rates = sub_c["Dual_PushPull_DEG_Rate_Pct"].values

    b1 = ax_c.bar(
        x - w / 2, bg_rates, width=w,
        color=PALETTE["neutral"], edgecolor=PALETTE["ink"], linewidth=1.8,
        label="Untargeted Background Genes"
    )
    b2 = ax_c.bar(
        x + w / 2, pp_rates, width=w,
        color=PALETTE["red_strong"], edgecolor=PALETTE["ink"], linewidth=1.8, hatch="//",
        label="Dual Push-Pull Co-Targets (BM- & BM+)"
    )

    ax_c.set_ylim(0, 18.2)
    annotate_bars(ax_c, b1, fmt="{:.1f}%", orientation="v", offset_frac=0.022, fontsize=9.2)
    annotate_bars(ax_c, b2, fmt="{:.1f}%", orientation="v", offset_frac=0.022, fontsize=9.2, color=PALETTE["red_strong"])

    for idx, ok in enumerate(c_orgs):
        or_v = sub_c.loc[ok, "Dual_PushPull_vs_Untargeted_OR"]
        p_v = sub_c.loc[ok, "Dual_PushPull_vs_Untargeted_Fisher_p"]
        p_str = fmt_p(p_v)
        y_top = max(bg_rates[idx], pp_rates[idx]) + 2.15
        ax_c.plot([idx - w / 2, idx + w / 2], [y_top - 0.35, y_top - 0.35], color=PALETTE["ink"], lw=1.6)
        ax_c.text(idx, y_top, f"OR = {or_v:.2f}x\n({p_str})", ha="center", va="bottom", fontsize=8.8, fontweight="bold")

    ax_c.set_xticks(x)
    ax_c.set_xticklabels(c_labels, fontweight="bold", fontsize=9.8)
    ax_c.set_ylabel("OVXE vs SC Significant DEG Rate (%)")
    ax_c.set_title(
        "Combinatorial Push-Pull NicheNet Target Convergence\n"
        "(Genes Co-Targeted by Decreased & Increased BM Factors)",
        fontsize=10.5,
        pad=11,
    )
    ax_c.legend(loc="upper right", frameon=False, fontsize=8.9)
    add_panel_label(ax_c, "c", x=-0.16, y=1.05, fontsize=15)

    # =========================================================================
    # PANEL d: Individual Matched-Rat Coupling Gain from Receptor Proportionality (L x R)
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 1])
    despine(ax_d)

    showcase = [
        ("Liver",           "Postn -> Itgav",    "Liver_AminoAcid_Catabolism_ALT", "Liver: POSTN x ITGAV -> AA Catab/ALT"),
        ("Liver",           "Dcn -> Egfr",       "Liver_AminoAcid_Catabolism_ALT", "Liver: DCN x EGFR -> AA Catab/ALT"),
        ("Liver",           "Igfbp2 -> Itgb1",   "Liver_GH_STAT5_Feminization",    "Liver: IGFBP2 x ITGB1 -> GH/STAT5"),
        ("Liver",           "Ostn -> Npr3",      "Liver_SMAD_Signaling",           "Liver: OSTN x NPR3 -> SMAD Supp."),
        ("Muscle_TA",       "Dkk3 -> Kremen1",   "TA_Proteasome_26S",              "Muscle: DKK3 x KREMEN1 -> Proteasome"),
        ("Muscle_TA",       "Dlk1 -> Notch1",    "Muscle_TA_IGF1R_Signaling",      "Muscle: DLK1 x NOTCH1 -> IGF1R Supp."),
        ("Muscle_TA",       "Gdf10 -> Acvr2a",   "TA_Mitochondrial_OXPHOS",        "Muscle: GDF10 x ACVR2A -> OXPHOS"),
        ("Adipose_Fat_n11", "Dlk1 -> Notch1",    "Fat_Glucocorticoid_Stress",      "Adipose: DLK1 x NOTCH1 -> GC Stress"),
        ("Adipose_Fat_n9",  "Cxcl14 -> Cxcr4",   "Fat9_Glucocorticoid_Stress",     "Adipose: CXCL14 x CXCR4 -> GC Stress"),
    ]

    lig_abs_r = []
    flux_clk_abs_r = []
    p_labels = []
    row_names = []

    for ok, pair_s, mod_s, disp_nm in showcase[::-1]:
        row = mc[(mc["Target_Organ"] == ok) & (mc["LR_Pair"] == pair_s) & (mc["Downstream_Module"] == mod_s)].iloc[0]
        lig_abs_r.append(abs(float(row["Ligand_Only_Pearson_r"])))
        flux_clk_abs_r.append(abs(float(row["ClockAdj_Partial_r"])))
        p_labels.append(float(row["ClockAdj_p"]))
        row_names.append(disp_nm)

    y_pos = np.arange(len(row_names))
    bh = 0.36
    bars_lig = ax_d.barh(
        y_pos - bh / 2, lig_abs_r, height=bh,
        color=PALETTE["neutral"], edgecolor=PALETTE["ink"], linewidth=1.6,
        label="|r| BM Ligand Alone"
    )
    bars_flx = ax_d.barh(
        y_pos + bh / 2, flux_clk_abs_r, height=bh,
        color=PALETTE["blue_main"], edgecolor=PALETTE["ink"], linewidth=1.6,
        label="|Clock-Adj Partial r| (L_BM x R_prot Flux)"
    )

    ax_d.set_xlim(0, 1.30)
    ax_d.set_ylim(-0.65, len(row_names) - 0.15)
    for b_l, b_f, pv in zip(bars_lig, bars_flx, p_labels):
        vl = b_l.get_width()
        vf = b_f.get_width()
        ax_d.text(vl + 0.018, b_l.get_y() + b_l.get_height() / 2, f"{vl:.2f}", va="center", ha="left", fontsize=8.3, color=PALETTE["subink"], fontweight="bold")
        st_p = "**" if pv < 0.01 else "*"
        ax_d.text(vf + 0.018, b_f.get_y() + b_f.get_height() / 2, f"{vf:.2f}{st_p} ({fmt_p(pv)})", va="center", ha="left", fontsize=8.3, color=PALETTE["blue_main"], fontweight="bold")

    ax_d.set_yticks(y_pos)
    ax_d.set_yticklabels(row_names, fontsize=8.9, fontweight="bold")
    ax_d.set_xlabel("Coupling Magnitude Across Genetically Matched Rats (|r|)")
    ax_d.set_title(
        "Same-Rat Signal Sharpening via Receptor Proportionality\n"
        "(Germline-SNP Matched Pure Rats: n=9 Liver, n=10 TA, n=7-9 Fat)",
        fontsize=10.5,
        pad=26,
    )
    ax_d.legend(
        loc="lower left",
        bbox_to_anchor=(0.0, 1.005),
        ncol=2,
        frameon=False,
        fontsize=8.7,
        columnspacing=1.2,
        handletextpad=0.5,
    )
    add_panel_label(ax_d, "d", x=-0.46, y=1.10, fontsize=15)

    out_paths = finalize_figure(
        fig,
        FIG_DIR / "Fig_BM_Peripheral_Interactome_Analysis",
        formats=("png", "pdf"),
        dpi=300,
    )
    print("Saved figures:", [str(p) for p in out_paths])


if __name__ == "__main__":
    main()
