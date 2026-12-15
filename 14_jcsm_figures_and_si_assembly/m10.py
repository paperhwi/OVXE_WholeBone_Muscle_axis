# -*- coding: utf-8 -*-
r"""
10_spatial_visium_zonation_validation_and_fig7.py
Empirically validates the 20 Zone 1 (Periportal) and 20 Zone 3 (Pericentral) hepatic
zonation landmark gene panels using REAL healthy mouse liver 10x Visium spatial
transcriptomics (Guilliams et al., Cell 2022, GSE192741; 4 steady-state slides,
GSM5764414-GSM5764417, n = 7,187 spots), exports auditable spatial summary tables,
and renders the upgraded publication-grade Figure 7 strictly in ChenLiu-1996/figures4papers
house style (PNG 300 DPI + editable TrueType PDF).
"""
from __future__ import annotations

import gzip
import json
import shutil
import sys
import warnings
warnings.filterwarnings("ignore")

from pathlib import Path
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats
from scipy.spatial import cKDTree
from PIL import Image

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.gridspec as gridspec
from matplotlib.patches import Rectangle

sys.path.insert(0, r"/home/user/redraw/work")
from figures4papers_style import (
    PALETTE,
    F4P_DIV_CMAP,
    F4P_SEQ_CMAP,
    FigureStyle,
    apply_publication_style,
    despine,
    style_heatmap_axes,
    add_panel_label,
    finalize_figure,
)

# Paths
BASE = Path(r"/mnt/user-data/uploads/HN00222960")
P2_DIR = BASE / "outputs" / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04"
VIS_DIR = P2_DIR / "public_spatial_GSE192741"
TAB_DIR = P2_DIR / "tables"
FIG_MS = Path("/home/user/redraw/out/_orig_render")
LIV_PKG = BASE / "outputs" / "Liver_Complete_Data_and_Analysis_Package_2026-11-26"
REP_DIR = BASE / "outputs" / "OVXE_MultiOrgan_Comprehensive_Report_2026-12-09"
REP_FIG = Path("/home/user/redraw/out/_orig_render")
ART_FIG = Path("/home/user/redraw/out/_orig_render")

# Harmonized sequential crimson colormap for Zone 1 spatial tissue map
F4P_RED_SEQ = mcolors.LinearSegmentedColormap.from_list(
    "f4p_red_seq",
    ["#F7F9FC", "#F9E2DF", "#E9A6A1", "#D1635E", "#B64342", "#7A1C1C"],
)

# Exact RGD 1:1 Rat -> Mouse ortholog mapping for all 40 zonation landmarks
Z1_MAP = [
    ("Ass1", "Ass1"), ("Asl", "Asl"), ("Cps1", "Cps1"), ("Arg1", "Arg1"), ("Sds", "Sds"),
    ("Gls2", "Gls2"), ("Hal", "Hal"), ("Pck1", "Pck1"), ("G6pc", "G6pc"), ("Cyp2f4", "Cyp2f2"),
    ("Alb", "Alb"), ("Hsd17b13", "Hsd17b13"), ("Scd", "Scd1"), ("Fbp1", "Fbp1"), ("Got1", "Got1"),
    ("Gpt", "Gpt"), ("Tat", "Tat"), ("Hmgcs2", "Hmgcs2"), ("Cyp8b1", "Cyp8b1"), ("Slc38a3", "Slc38a3"),
]
Z3_MAP = [
    ("Glul", "Glul"), ("Cyp2e1", "Cyp2e1"), ("Cyp1a2", "Cyp1a2"), ("Oat", "Oat"), ("Axin2", "Axin2"),
    ("Lgr5", "Lgr5"), ("Tbx3", "Tbx3"), ("Rgn", "Rgn"), ("Gstm1", "Gstm1"), ("Slc1a2", "Slc1a2"),
    ("Cyp2a1", "Cyp2a22"), ("Cyp3a9", "Cyp3a13"), ("Lect2", "Lect2"), ("Rhbg", "Rhbg"), ("Rnase4", "Rnase4"),
    ("Ahr", "Ahr"), ("Ces1d", "Ces1d"), ("Ugt1a1", "Ugt1a1"), ("Por", "Por"), ("Cyp7a1", "Cyp7a1"),
]

RAT2MOUSE = dict(Z1_MAP + Z3_MAP)
SLIDES = [
    ("GSM5764414", "JBO001"),
    ("GSM5764415", "JBO002"),
    ("GSM5764416", "JBO003"),
    ("GSM5764417", "JBO004"),
]


def load_visium_slide(gsm: str, tag: str):
    h5_path = VIS_DIR / f"{gsm}_filtered_feature_bc_matrix_{tag}.h5"
    pos_path = VIS_DIR / f"{gsm}_tissue_positions_list_{tag}.csv.gz"
    sf_path = VIS_DIR / f"{gsm}_scalefactors_json_{tag}.json.gz"
    img_path = VIS_DIR / f"{gsm}_tissue_hires_image_{tag}.png.gz"

    with h5py.File(h5_path, "r") as f:
        grp = f["matrix"]
        X = sp.csc_matrix(
            (grp["data"][:], grp["indices"][:], grp["indptr"][:]),
            shape=grp["shape"][:],
        ).T.tocsr()
        barcodes = [b.decode() for b in grp["barcodes"][:]]
        genes = [g.decode() for g in grp["features"]["name"][:]]

    pos = pd.read_csv(
        pos_path,
        header=None,
        names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"],
    ).set_index("barcode").loc[barcodes]

    with gzip.open(sf_path, "rt") as f:
        sf = json.load(f)

    with gzip.open(img_path, "rb") as f:
        img = np.array(Image.open(f))

    tot = np.asarray(X.sum(axis=1)).ravel()
    Xnorm = sp.diags(1e4 / np.maximum(tot, 1.0)) @ X
    Xlog = Xnorm.copy()
    Xlog.data = np.log1p(Xlog.data)
    return Xlog, genes, pos, sf, img, tot


def compute_spatial_validation():
    z1_ms = [m for _, m in Z1_MAP]
    z3_ms = [m for _, m in Z3_MAP]
    all_ms = z1_ms + z3_ms

    Z_blocks, L_blocks, slide_qc = [], [], []
    hero_data = None

    for gsm, tag in SLIDES:
        Xlog, genes, pos, sf, img, tot = load_visium_slide(gsm, tag)
        gi = {}
        for idx, g in enumerate(genes):
            if g not in gi:
                gi[g] = idx
        M = np.column_stack([Xlog[:, gi[g]].toarray().ravel() for g in all_ms])
        Z = (M - M.mean(axis=0, keepdims=True)) / (M.std(axis=0, keepdims=True) + 1e-8)

        s1 = Z[:, :20].mean(axis=1)
        s3 = Z[:, 20:].mean(axis=1)
        pol = s1 - s3

        r_p, _ = stats.pearsonr(s1, s3)
        rho_s, _ = stats.spearmanr(s1, s3)

        coords = pos[["pxl_col", "pxl_row"]].to_numpy(dtype=float)
        tree = cKDTree(coords)
        dists, nn = tree.query(coords, k=7)
        nn_r, _ = stats.pearsonr(pol, pol[nn[:, 1:]].mean(axis=1))
        med_pitch_px = float(np.median(dists[:, 1]))

        slide_qc.append({
            "GSM": gsm,
            "Slide": tag,
            "Spots": int(len(pos)),
            "Median_UMI": round(float(np.median(tot)), 1),
            "Z1_vs_Z3_Pearson_r": round(float(r_p), 4),
            "Z1_vs_Z3_Spearman_rho": round(float(rho_s), 4),
            "Spatial_NN_Coherence_r": round(float(nn_r), 4),
            "Median_Spot_Pitch_Fullres_px": round(med_pitch_px, 2),
        })

        Z_blocks.append(Z)
        L_blocks.append(M)

        if tag == "JBO003":
            x_hr = pos["pxl_col"].to_numpy(dtype=float) * sf["tissue_hires_scalef"]
            y_hr = pos["pxl_row"].to_numpy(dtype=float) * sf["tissue_hires_scalef"]
            # Calibrate exact 1 mm bar from 10x Visium 100 um center-to-center pitch
            px_per_100um = med_pitch_px * sf["tissue_hires_scalef"]
            hero_data = {
                "gsm": gsm,
                "tag": tag,
                "img": img,
                "x_hr": x_hr,
                "y_hr": y_hr,
                "s1": s1,
                "s3": s3,
                "pol": pol,
                "r_p": r_p,
                "rho_s": rho_s,
                "nn_r": nn_r,
                "px_per_mm": px_per_100um * 10.0,
                "spot_diam_hr": sf["spot_diameter_fullres"] * sf["tissue_hires_scalef"],
            }

    dfZ = pd.DataFrame(np.vstack(Z_blocks), columns=all_ms)
    dfL = pd.DataFrame(np.vstack(L_blocks), columns=all_ms)
    n_spots = len(dfZ)

    # Pooled Zone 1 vs Zone 3 spot-level scores
    s1_all = dfZ[z1_ms].mean(axis=1).to_numpy()
    s3_all = dfZ[z3_ms].mean(axis=1).to_numpy()
    pol_all = s1_all - s3_all
    r_pool, _ = stats.pearsonr(s1_all, s3_all)
    rho_pool, _ = stats.spearmanr(s1_all, s3_all)

    # 9 spatial lobular quantile layers (L1 Pericentral -> L9 Periportal)
    edges = np.quantile(pol_all, np.linspace(0, 1, 10))
    edges[0] -= 1e-6
    edges[-1] += 1e-6
    layer_idx = np.digitize(pol_all, edges[1:-1])  # 0..8 -> L1..L9

    layer_scores = pd.DataFrame({
        "Layer": [f"L{k+1}" for k in range(9)],
        "Z1_Mean": [float(s1_all[layer_idx == k].mean()) for k in range(9)],
        "Z1_SD": [float(s1_all[layer_idx == k].std()) for k in range(9)],
        "Z3_Mean": [float(s3_all[layer_idx == k].mean()) for k in range(9)],
        "Z3_SD": [float(s3_all[layer_idx == k].std()) for k in range(9)],
        "N_Spots": [int((layer_idx == k).sum()) for k in range(9)],
    })

    # Per-gene strict Leave-One-Gene-Out (LOGO) 9-layer spatial profiles (zero circularity!)
    gene_rows = []
    for zone_label, gmap in [("Zone1_Periportal", Z1_MAP), ("Zone3_Pericentral", Z3_MAP)]:
        for rat_g, ms_g in gmap:
            z1_loo = [g for g in z1_ms if g != ms_g]
            z3_loo = [g for g in z3_ms if g != ms_g]
            axis_loo = dfZ[z1_loo].mean(axis=1).to_numpy() - dfZ[z3_loo].mean(axis=1).to_numpy()
            vals = dfL[ms_g].to_numpy()
            logo_rho, logo_p = stats.spearmanr(vals, axis_loo)
            e_loo = np.quantile(axis_loo, np.linspace(0, 1, 10))
            e_loo[0] -= 1e-6
            e_loo[-1] += 1e-6
            bins_loo = np.digitize(axis_loo, e_loo[1:-1])
            l_means = np.array([float(vals[bins_loo == k].mean()) for k in range(9)])
            l_z = (l_means - l_means.mean()) / (l_means.std() + 1e-8)
            row = {
                "Zone_Panel": zone_label,
                "Rat_Gene": rat_g,
                "Mouse_Ortholog": ms_g,
                "Detection_Pct": round(float(100.0 * (vals > 0).mean()), 1),
                "Mean_log1p_CP10K": round(float(vals.mean()), 3),
                "LOGO_Spearman_rho": round(float(logo_rho), 4),
                "LOGO_p": float(logo_p),
            }
            for k in range(9):
                row[f"L{k+1}_Mean"] = round(float(l_means[k]), 4)
                row[f"L{k+1}_RowZ"] = round(float(l_z[k]), 4)
            gene_rows.append(row)

    df_genes = pd.DataFrame(gene_rows)
    df_qc = pd.DataFrame(slide_qc)
    df_qc.to_csv(TAB_DIR / "02d_GSE192741_Visium_4Slides_QC_Summary.csv", index=False)
    df_genes.to_csv(TAB_DIR / "02e_GSE192741_Spatial_40Genes_LOGO_9Layer_Profiles.csv", index=False)
    layer_scores.to_csv(TAB_DIR / "02f_GSE192741_Spatial_9Layer_GeneScores.csv", index=False)

    print(f"Exported spatial tables (n = {n_spots} spots; pooled Z1 vs Z3 r = {r_pool:.4f}, rho = {rho_pool:.4f})")
    return hero_data, df_genes, layer_scores, df_qc, n_spots, r_pool, rho_pool


def format_gene_label(rat_g: str) -> str:
    ms_g = RAT2MOUSE[rat_g]
    if rat_g == ms_g:
        return rat_g
    # Compact ortholog tag so labels never crowd
    short_m = ms_g.replace("Cyp", "") if ms_g.startswith("Cyp") and rat_g.startswith("Cyp") else ms_g
    return f"{rat_g} ({short_m})"


def draw_spatial_panel(ax, hero, values, cmap, vmin, vmax, title, cbar_label, badge_text=None, panel_letter="a"):
    img = hero["img"]
    x_hr, y_hr = hero["x_hr"], hero["y_hr"]

    pad_x = 55.0
    pad_y = 55.0
    xmin, xmax = x_hr.min() - pad_x, x_hr.max() + pad_x
    ymin, ymax = y_hr.min() - pad_y, y_hr.max() + pad_y

    ax.imshow(img, alpha=0.22, interpolation="bilinear")
    sc = ax.scatter(
        x_hr,
        y_hr,
        c=values,
        cmap=cmap,
        vmin=vmin,
        vmax=vmax,
        s=22.5,
        marker="o",
        edgecolors="#333333",
        linewidths=0.14,
        zorder=3,
    )
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymax, ymin)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    style_heatmap_axes(ax, border_lw=1.6)
    ax.set_title(title, fontsize=10.3, fontweight="bold", loc="left", pad=6)

    # Exact 1 mm physical scale bar (bottom-left inside frame)
    sb_len = hero["px_per_mm"]
    sb_x0 = xmin + 38.0
    sb_y0 = ymax - 42.0
    ax.plot([sb_x0, sb_x0 + sb_len], [sb_y0, sb_y0], color="black", lw=2.8, solid_capstyle="butt", zorder=6)
    ax.text(
        sb_x0 + sb_len / 2.0,
        sb_y0 - 16.0,
        "1 mm",
        ha="center",
        va="bottom",
        fontsize=7.8,
        fontweight="bold",
        color="black",
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=0.6),
        zorder=6,
    )

    if badge_text:
        ax.text(
            0.98,
            0.03,
            badge_text,
            transform=ax.transAxes,
            ha="right",
            va="bottom",
            fontsize=7.4,
            fontweight="bold",
            color=PALETTE["ink"],
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=PALETTE["ink"], lw=0.9, alpha=0.92),
            zorder=7,
        )

    # Crisp horizontal colorbar directly beneath map
    cbar = plt.colorbar(sc, ax=ax, orientation="horizontal", fraction=0.055, pad=0.035, aspect=28, shrink=0.90)
    cbar.outline.set_linewidth(1.2)
    cbar.outline.set_edgecolor("black")
    cbar.ax.tick_params(labelsize=7.8, width=1.2, length=3.5)
    cbar.set_label(cbar_label, fontsize=8.0, fontweight="bold", labelpad=2.5)

    add_panel_label(ax, panel_letter, x=-0.04, y=1.04, fontsize=14.5)
    return sc


def build_upgraded_fig7():
    hero, df_sp, df_layers, df_qc, n_spots, r_pool, rho_pool = compute_spatial_validation()
    sp_idx = df_sp.set_index("Rat_Gene")

    # Load Rat Macrogen Liver DE & expression data
    df02a = pd.read_csv(TAB_DIR / "02a_Liver_CellType_Zonation_GenePanel_DE.csv")
    df02b = pd.read_csv(TAB_DIR / "02b_Liver_CellType_Zonation_Enrichment_Summary.csv").set_index("Panel")
    liv_lcpm = pd.read_csv(LIV_PKG / "01_Expression_Matrices" / "Liver_12samples_edgeR_TMM_logCPM.csv")
    annot = pd.read_csv(LIV_PKG / "02_Gene_Annotation_and_Reference" / "Liver_Gene_Annotation_rn6_NCBI106_all37991.csv")
    liv_lcpm = (
        liv_lcpm.merge(annot[["Gene_ID", "Gene_Symbol"]], on="Gene_ID", how="left")
        .dropna(subset=["Gene_Symbol"])
        .drop_duplicates("Gene_Symbol")
        .set_index("Gene_Symbol")
    )

    # Sort ascending so highest OVXE log2FC appears at TOP of horizontal plot (y=19..0)
    z1_df = df02a[df02a["Panel"] == "Hepatocyte_Zone1_Periportal"].sort_values("OVXE_vs_SC_lfc", ascending=True).reset_index(drop=True)
    z3_df = df02a[df02a["Panel"] == "Hepatocyte_Zone3_Pericentral"].sort_values("OVXE_vs_SC_lfc", ascending=True).reset_index(drop=True)

    apply_publication_style(FigureStyle(font_size=10.0, axes_linewidth=2.0, tick_length=5.0, lang="en", dpi=300))

    fig = plt.figure(figsize=(17.8, 15.6))

    # =========================================================================
    # TOP TIER (Panels a, b, c): Real 2D Liver Visium Spatial Gene-Score Maps
    # =========================================================================
    gs_top = gridspec.GridSpec(1, 3, figure=fig, left=0.032, right=0.985, top=0.962, bottom=0.715, wspace=0.11)

    ax_a = fig.add_subplot(gs_top[0, 0])
    draw_spatial_panel(
        ax_a, hero, hero["s1"], F4P_RED_SEQ, -0.75, 1.05,
        "Spatial Zone 1 Score (20 Periportal Genes)",
        "Zone 1 Score (Mean Z, GSE192741 JBO003)",
        badge_text="Portal Triads (High Z1)",
        panel_letter="a",
    )

    ax_b = fig.add_subplot(gs_top[0, 1])
    draw_spatial_panel(
        ax_b, hero, hero["s3"], F4P_SEQ_CMAP, -0.60, 1.15,
        "Spatial Zone 3 Score (20 Pericentral Genes)",
        "Zone 3 Score (Mean Z, GSE192741 JBO003)",
        badge_text="Central Veins (High Z3)",
        panel_letter="b",
    )

    ax_c = fig.add_subplot(gs_top[0, 2])
    draw_spatial_panel(
        ax_c, hero, hero["pol"], F4P_DIV_CMAP, -1.45, 1.45,
        "Spatial Zonation Polarity (Zone 1 \u2212 Zone 3)",
        "Zone 3 (CV)   \u2190   Polarity Score   \u2192   Zone 1 (PV)",
        badge_text=f"1,604 spots | \u03c1 = {hero['rho_s']:.3f} | NN r = +{hero['nn_r']:.3f}",
        panel_letter="c",
    )

    # =========================================================================
    # LOWER TIER: Left (Panel d: Z1 Spatial + Rat), Mid (Panel e: Z3 Spatial + Rat),
    #             Right (Panels f, g, h: Spatial Score Proof + Rat Trajectories + Contrasts)
    # =========================================================================
    gs_bot = gridspec.GridSpec(
        1, 3, figure=fig, left=0.088, right=0.985, top=0.638, bottom=0.068,
        width_ratios=[1.32, 1.32, 0.96], wspace=0.31
    )

    layer_cols = [f"L{k+1}_RowZ" for k in range(9)]

    def draw_paired_panel(subspec, df_panel, is_z1: bool, panel_letter: str):
        gs_pair = gridspec.GridSpecFromSubplotSpec(
            1, 3, subplot_spec=subspec, width_ratios=[0.74, 0.25, 1.16], wspace=0.04
        )
        ax_hm = fig.add_subplot(gs_pair[0, 0])
        ax_rh = fig.add_subplot(gs_pair[0, 1])
        ax_br = fig.add_subplot(gs_pair[0, 2])

        genes = df_panel["Gene"].tolist()
        y_pos = np.arange(len(genes))
        # Build 20 x 9 spatial row-Z matrix matching y_pos order (origin='lower' -> y=0 at bottom, y=19 at top!)
        mat = sp_idx.loc[genes, layer_cols].to_numpy(dtype=float)
        rhos = sp_idx.loc[genes, "LOGO_Spearman_rho"].to_numpy(dtype=float)

        im = ax_hm.imshow(
            mat,
            aspect="auto",
            origin="lower",
            cmap=F4P_DIV_CMAP,
            vmin=-1.8,
            vmax=1.8,
            interpolation="nearest",
        )
        style_heatmap_axes(ax_hm, border_lw=1.6)
        ax_hm.set_yticks(y_pos)
        ax_hm.set_yticklabels([format_gene_label(g) for g in genes], fontsize=7.9, fontweight="bold", style="italic")
        ax_hm.set_xticks([0, 4, 8])
        ax_hm.set_xticklabels(["L1\nCV", "L5\nMid", "L9\nPV"], fontsize=7.5, fontweight="bold")
        # Color L1 CV tick blue and L9 PV tick red for instant visual encoding
        xt = ax_hm.get_xticklabels()
        xt[0].set_color(PALETTE["blue_main"])
        xt[1].set_color(PALETTE["neutral_dark"])
        xt[2].set_color(PALETTE["red_strong"])
        ax_hm.set_xlabel("Visium Spatial Bins\n(n=7,187, LOGO)", fontsize=7.8, fontweight="bold", labelpad=3)
        ax_hm.set_title(
            "Real Visium Expr.\n(Row Z: CV\u2192PV)",
            fontsize=8.6, fontweight="bold", loc="center", pad=6
        )

        # Shared colorbar underneath left heatmap
        cax = ax_hm.inset_axes([0.0, -0.118, 1.0, 0.022])
        cb = plt.colorbar(im, cax=cax, orientation="horizontal")
        cb.outline.set_linewidth(1.0)
        cb.outline.set_edgecolor("black")
        cb.set_ticks([-1.5, 0.0, 1.5])
        cb.set_ticklabels(["-1.5 (Low)", "0", "+1.5 (High)"])
        cb.ax.tick_params(labelsize=6.6, length=2.5, width=1.0)

        # Middle strip: strict LOGO spatial correlation rho
        ax_rh.set_xlim(0, 1)
        ax_rh.set_ylim(-0.5, len(genes) - 0.5)
        ax_rh.axis("off")
        ax_rh.set_title("LOGO\n\u03c1", fontsize=8.3, fontweight="bold", loc="center", pad=6)
        for i, rv in enumerate(rhos):
            if is_z1:
                col_t = PALETTE["red_strong"] if rv > 0.2 else (PALETTE["ink"] if rv > 0 else PALETTE["blue_main"])
            else:
                col_t = PALETTE["blue_main"] if rv < -0.2 else PALETTE["neutral_dark"]
            ax_rh.text(
                0.50, i, f"{rv:+.2f}",
                ha="center", va="center", fontsize=7.3,
                fontweight="bold" if abs(rv) >= 0.30 else "normal",
                color=col_t,
            )

        # Right bar chart: Rat Bulk Liver OVXE vs SC log2FC
        CAP_X = 3.70
        lfc = df_panel["OVXE_vs_SC_lfc"].to_numpy(dtype=float)
        qv = df_panel["OVXE_vs_SC_q"].to_numpy(dtype=float)
        pv = np.clip(lfc, -2.1, CAP_X) if is_z1 else lfc

        if is_z1:
            cols = [
                PALETTE["red_strong"] if (v > 0 and q < 0.05) else (
                    PALETTE["red_1"] if v > 0 else (PALETTE["blue_main"] if q < 0.05 else PALETTE["neutral"])
                )
                for v, q in zip(lfc, qv)
            ]
        else:
            cols = [
                PALETTE["red_strong"] if (v > 0 and q < 0.05) else (
                    PALETTE["blue_main"] if (v < 0 and q < 0.05) else (
                        PALETTE["red_1"] if v > 0 else PALETTE["blue_light"]
                    )
                )
                for v, q in zip(lfc, qv)
            ]

        ax_br.barh(y_pos, pv, height=0.72, color=cols, edgecolor="black", linewidth=1.15, zorder=3)
        ax_br.axvline(0, color="black", lw=1.6, zorder=4)
        ax_br.axvline(
            float(np.mean(lfc)),
            color=PALETTE["red_strong"] if is_z1 else PALETTE["neutral_dark"],
            ls="--", lw=1.3, alpha=0.65, zorder=1
        )

        key_z3_ns = {"Glul", "Axin2", "Cyp2e1", "Cyp1a2", "Oat"}
        for i, (g, v, q, pvi) in enumerate(zip(genes, lfc, qv, pv)):
            fc = 2.0 ** abs(v)
            st = "***" if q < 0.001 else ("**" if q < 0.01 else ("*" if q < 0.05 else ""))
            ns_tag = " (ns)" if ((not is_z1) and (g in key_z3_ns) and (not st)) else ""
            if is_z1 and v > CAP_X:
                ax_br.plot([3.24, 3.34], [i - 0.36, i + 0.36], color="white", lw=2.3, zorder=4)
                ax_br.plot([3.35, 3.45], [i - 0.36, i + 0.36], color="white", lw=2.3, zorder=4)
                ax_br.text(
                    1.55, i, f"+6.21{st} ({fc:.0f}x)", va="center", ha="center",
                    fontsize=7.3, fontweight="bold", color="white", zorder=5
                )
            elif v >= 0:
                ax_br.text(
                    pvi + 0.09, i, f"{fc:.1f}x{st}{ns_tag}", va="center", ha="left",
                    fontsize=7.0, fontweight="bold" if st else "normal",
                    color=PALETTE["ink"] if (st or is_z1) else PALETTE["neutral_dark"],
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.2, alpha=0.78),
                    zorder=5,
                )
            else:
                ax_br.text(
                    pvi - 0.09, i, f"-{fc:.1f}x{st}{ns_tag}", va="center", ha="right",
                    fontsize=7.0, fontweight="bold" if st else "normal",
                    color=PALETTE["ink"] if (st or is_z1) else PALETTE["neutral_dark"],
                    zorder=5,
                )

        ax_br.set_ylim(-0.5, len(genes) - 0.5)
        ax_br.set_yticks([])
        ax_br.set_xlim(-2.75, 4.65)
        ax_br.set_xticks([-2, 0, 2, 4])
        ax_br.set_xlabel("Rat Liver OVXE vs SC\nlog2 Fold Change (n=3/grp)", fontsize=7.9, fontweight="bold", labelpad=3)
        ax_br.set_title(
            "Zone 1 Periportal (20 Markers)\nRat Bulk Liver Response" if is_z1 else "Zone 3 Pericentral (20 Markers)\nRat Bulk Liver Response",
            fontsize=8.8, fontweight="bold", loc="left", pad=6
        )

        if is_z1:
            box_txt = (
                "Visium: 17/20 LOGO \u03c1 > 0\n"
                "Rat DEGs: 9 Up / 0 Down\n"
                "Mean: +1.06 (2.1x Up)\n"
                "Camera q = 0.022\n"
                "Visium-17 sens.: P = 0.0024"
            )
            ax_br.text(
                0.985, 0.02, box_txt, transform=ax_br.transAxes,
                ha="right", va="bottom", fontsize=6.75, fontweight="bold",
                color=PALETTE["red_strong"],
                bbox=dict(boxstyle="round,pad=0.25", facecolor="#FDF2F2", edgecolor=PALETTE["red_strong"], lw=1.1),
                zorder=6,
            )
        else:
            box_txt = (
                "Visium: 20/20 LOGO \u03c1 < 0\n"
                "Rat DEGs: 3 Up / 2 Down\n"
                "Mean: +0.16 (1.1x; Flat)\n"
                "MWU q = 0.104 (ns)\n"
                "Camera P = 0.328 (ns)"
            )
            ax_br.text(
                0.985, 0.02, box_txt, transform=ax_br.transAxes,
                ha="right", va="bottom", fontsize=6.75, fontweight="bold",
                color=PALETTE["neutral_dark"],
                bbox=dict(boxstyle="round,pad=0.25", facecolor="#F8FAFC", edgecolor=PALETTE["neutral_dark"], lw=1.1),
                zorder=6,
            )

        despine(ax_br)
        add_panel_label(ax_hm, panel_letter, x=-0.60, y=1.03, fontsize=14.5)

    draw_paired_panel(gs_bot[0, 0], z1_df, is_z1=True, panel_letter="d")
    draw_paired_panel(gs_bot[0, 1], z3_df, is_z1=False, panel_letter="e")

    # =========================================================================
    # RIGHT COLUMN (Panels f, g, h)
    # =========================================================================
    gs_r = gridspec.GridSpecFromSubplotSpec(3, 1, subplot_spec=gs_bot[0, 2], height_ratios=[1.08, 1.05, 0.96], hspace=0.48)

    # Panel f: Real Spatial Gene Scores across 9 Lobular Layers (4 slides, n=7,187 spots)
    ax_f = fig.add_subplot(gs_r[0, 0])
    xl = np.arange(9)
    z1_m = df_layers["Z1_Mean"].to_numpy()
    z1_s = df_layers["Z1_SD"].to_numpy()
    z3_m = df_layers["Z3_Mean"].to_numpy()
    z3_s = df_layers["Z3_SD"].to_numpy()

    ax_f.axhline(0, ls="--", lw=1.2, color=PALETTE["neutral_dark"], zorder=1)
    ax_f.fill_between(xl, z1_m - z1_s, z1_m + z1_s, color=PALETTE["red_1"], alpha=0.45, zorder=2)
    ax_f.fill_between(xl, z3_m - z3_s, z3_m + z3_s, color=PALETTE["blue_light"], alpha=0.50, zorder=2)
    ax_f.plot(
        xl, z1_m, color=PALETTE["red_strong"], marker="o", markersize=5.8, lw=2.3,
        markeredgecolor="black", markeredgewidth=1.0, label="Zone 1 Score (20 genes)", zorder=4
    )
    ax_f.plot(
        xl, z3_m, color=PALETTE["blue_main"], marker="s", markersize=5.4, lw=2.3, ls="--",
        markeredgecolor="black", markeredgewidth=1.0, label="Zone 3 Score (20 genes)", zorder=4
    )
    ax_f.set_xticks([0, 2, 4, 6, 8])
    ax_f.set_xticklabels(["L1\nCV", "L3", "L5\nMid", "L7", "L9\nPV"], fontsize=7.9, fontweight="bold")
    xtf = ax_f.get_xticklabels()
    xtf[0].set_color(PALETTE["blue_main"])
    xtf[-1].set_color(PALETTE["red_strong"])
    ax_f.set_ylim(-1.26, 1.52)
    ax_f.set_ylabel("Visium Gene Score (Z)", fontsize=8.5)
    ax_f.set_title("Spatial Gene-Score Proof (4 Slides, n=7,187)", fontsize=9.2, pad=5)
    ax_f.legend(loc="upper right", frameon=False, fontsize=7.3, ncol=1)
    ax_f.text(
        0.50, 0.03,
        f"Spot-level Z1 vs Z3: \u03c1 = {rho_pool:.3f} (r = {r_pool:.3f})\nMean \u00b1 SD across 9 lobular layers",
        transform=ax_f.transAxes, ha="center", va="bottom", fontsize=6.9, fontweight="bold",
        color=PALETTE["ink"],
        bbox=dict(boxstyle="round,pad=0.24", facecolor="#F8FAFC", edgecolor=PALETTE["ink"], lw=0.9),
    )
    despine(ax_f)
    add_panel_label(ax_f, "f", x=-0.22, y=1.08, fontsize=14.5)

    # Panel g: Individual-Rat 4-Group Composite Z-Score Trajectory (Macrogen n=3/grp)
    ax_g = fig.add_subplot(gs_r[1, 0])
    liv_sids = [f"Liver-{i}" for i in range(1, 13)]
    grp_idx = {"SC": [0, 1, 2], "SE": [3, 4, 5], "OVXC": [6, 7, 8], "OVXE": [9, 10, 11]}

    def panel_rat_scores(gene_list):
        use = [g for g in gene_list if g in liv_lcpm.index]
        X = liv_lcpm.loc[use, liv_sids].to_numpy(dtype=float)
        Z = (X - X.mean(axis=1, keepdims=True)) / (X.std(axis=1, keepdims=True) + 1e-8)
        return Z.mean(axis=0)

    sc_z1 = panel_rat_scores(z1_df["Gene"].tolist())
    sc_z3 = panel_rat_scores(z3_df["Gene"].tolist())
    xg = np.arange(4)

    m1 = [sc_z1[grp_idx[g]].mean() for g in ["SC", "SE", "OVXC", "OVXE"]]
    e1 = [sc_z1[grp_idx[g]].std(ddof=1) / np.sqrt(3) for g in ["SC", "SE", "OVXC", "OVXE"]]
    m3 = [sc_z3[grp_idx[g]].mean() for g in ["SC", "SE", "OVXC", "OVXE"]]
    e3 = [sc_z3[grp_idx[g]].std(ddof=1) / np.sqrt(3) for g in ["SC", "SE", "OVXC", "OVXE"]]

    ax_g.axhline(0, ls="--", lw=1.2, color=PALETTE["neutral_dark"])
    for gi, gname in enumerate(["SC", "SE", "OVXC", "OVXE"]):
        idx3 = grp_idx[gname]
        ax_g.scatter(
            np.full(3, gi - 0.10) + np.array([-0.045, 0.0, 0.045]), sc_z1[idx3],
            s=30, c=PALETTE["red_1"], edgecolors=PALETTE["red_strong"], linewidths=1.0, zorder=3
        )
        ax_g.scatter(
            np.full(3, gi + 0.10) + np.array([-0.045, 0.0, 0.045]), sc_z3[idx3],
            s=30, c=PALETTE["blue_light"], edgecolors=PALETTE["blue_main"], linewidths=1.0, zorder=3
        )

    ax_g.errorbar(
        xg - 0.10, m1, yerr=e1, color=PALETTE["red_strong"], marker="o", markersize=6.4, lw=2.2,
        capsize=3.0, markeredgecolor="black", markeredgewidth=1.0, label="Zone 1 (20 markers)", zorder=4
    )
    ax_g.errorbar(
        xg + 0.10, m3, yerr=e3, color=PALETTE["blue_main"], marker="s", markersize=6.0, lw=2.2, ls="--",
        capsize=3.0, markeredgecolor="black", markeredgewidth=1.0, label="Zone 3 (20 markers)", zorder=4
    )
    ax_g.set_xticks(xg)
    ax_g.set_xticklabels(["SC\n(n=3)", "SE\n(n=3)", "OVXC\n(n=3)", "OVXE\n(n=3)"], fontsize=8.0, fontweight="bold")
    ax_g.set_ylim(-1.60, 1.65)
    ax_g.set_ylabel("Rat Liver Z-Score", fontsize=8.5)
    ax_g.set_title("Individual-Rat Trajectory (Macrogen)", fontsize=9.2, pad=5)
    ax_g.legend(loc="upper left", frameon=False, fontsize=7.3)
    ax_g.text(
        0.98, 0.04,
        "2-Way ANOVA (Zone 1):\nOVX p=0.0062, EtOH p=0.0059\nInt p=0.752 (Additive)",
        transform=ax_g.transAxes, ha="right", va="bottom", fontsize=6.9, fontweight="bold",
        color=PALETTE["red_strong"],
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#FDF2F2", edgecolor=PALETTE["red_strong"], lw=0.9),
    )
    despine(ax_g)
    add_panel_label(ax_g, "g", x=-0.22, y=1.08, fontsize=14.5)

    # Panel h: Cross-Contrast & Forensically Audited R21 (n=2) Consistency
    ax_h = fig.add_subplot(gs_r[2, 0])
    contrasts = ["OVXC/SC\n(Mac)", "OVXE/SC\n(Mac)", "2nd-Hit\n(OE/OC)", "R21 Clean\n(n=2 OC/SC)"]
    z1_vals = [
        float(df02b.loc["Hepatocyte_Zone1_Periportal", "Mean_LFC_OVXC_SC"]),
        float(df02b.loc["Hepatocyte_Zone1_Periportal", "Mean_LFC_OVXE_SC"]),
        float(df02b.loc["Hepatocyte_Zone1_Periportal", "Mean_LFC_OVXE_OVXC"]),
        float(df02b.loc["Hepatocyte_Zone1_Periportal", "R21_Mean_LFC_OVXC_SC"]),
    ]
    z3_vals = [
        float(df02b.loc["Hepatocyte_Zone3_Pericentral", "Mean_LFC_OVXC_SC"]),
        float(df02b.loc["Hepatocyte_Zone3_Pericentral", "Mean_LFC_OVXE_SC"]),
        float(df02b.loc["Hepatocyte_Zone3_Pericentral", "Mean_LFC_OVXE_OVXC"]),
        float(df02b.loc["Hepatocyte_Zone3_Pericentral", "R21_Mean_LFC_OVXC_SC"]),
    ]
    xc = np.arange(len(contrasts))
    w = 0.36
    b_z1 = ax_h.bar(xc - w / 2, z1_vals, width=w, color=PALETTE["red_strong"], edgecolor="black", lw=1.3, label="Zone 1")
    b_z3 = ax_h.bar(xc + w / 2, z3_vals, width=w, color=PALETTE["blue_main"], edgecolor="black", lw=1.3, label="Zone 3")
    ax_h.axhline(0, color="black", lw=1.4)

    z1_stars = ["", "**", "*", ""]
    for b, v, st in zip(b_z1, z1_vals, z1_stars):
        ax_h.text(
            b.get_x() + b.get_width() / 2, v + 0.04, f"+{v:.2f}{st}",
            ha="center", va="bottom", fontsize=7.0, fontweight="bold", color=PALETTE["red_strong"]
        )
    for b, v in zip(b_z3, z3_vals):
        ax_h.text(
            b.get_x() + b.get_width() / 2, v + 0.04, f"+{v:.2f}",
            ha="center", va="bottom", fontsize=6.8, color=PALETTE["blue_main"]
        )

    ax_h.set_xticks(xc)
    ax_h.set_xticklabels(contrasts, fontsize=7.4, fontweight="bold")
    ax_h.set_ylim(-0.06, 1.46)
    ax_h.set_ylabel("Mean Panel log2FC", fontsize=8.5)
    ax_h.set_title("Cross-Contrast & Audited R21 Check", fontsize=9.2, pad=5)
    ax_h.legend(loc="upper left", frameon=False, fontsize=7.2, ncol=2, handlelength=1.1, columnspacing=0.8)
    ax_h.text(
        0.98, 0.94, "Camera: **q=0.022, *p=0.036",
        transform=ax_h.transAxes, ha="right", va="top",
        fontsize=6.9, style="italic", color=PALETTE["neutral_dark"]
    )
    despine(ax_h)
    add_panel_label(ax_h, "h", x=-0.22, y=1.08, fontsize=14.5)

    # Save PNG + editable Type-42 PDF to Paper 2 figures_manuscript AND sync to Report & Artifact figures
    out_p2 = FIG_MS / "Fig3_Spatial_Reference_Hepatic_Lobular_Zonation"
    written = finalize_figure(fig, out_p2, formats=("png", "pdf"), dpi=300)
    print("Saved:", [str(p) for p in written])

    # Sync PNG + PDF into report workspace figures/ and PNG into artifact figures/
    REP_FIG.mkdir(parents=True, exist_ok=True)
    ART_FIG.mkdir(parents=True, exist_ok=True)
    shutil.copy2(out_p2.with_suffix(".png"), REP_FIG / "Fig07_Hepatic_Lobular_Zonation.png")
    shutil.copy2(out_p2.with_suffix(".pdf"), REP_FIG / "Fig07_Hepatic_Lobular_Zonation.pdf")
    shutil.copy2(out_p2.with_suffix(".png"), ART_FIG / "Fig07_Hepatic_Lobular_Zonation.png")
    print("Synced Fig07_Hepatic_Lobular_Zonation (.png/.pdf) to report and artifact folders.")


if __name__ == "__main__":
    build_upgraded_fig7()
