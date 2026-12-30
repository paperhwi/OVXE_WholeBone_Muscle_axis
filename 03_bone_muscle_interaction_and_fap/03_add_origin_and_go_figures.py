# -*- coding: utf-8 -*-
r"""
03_add_origin_and_go_figures.py
1. Computes GO term enrichment (Rat GO GMT, expressed TA background baseMean >= 20) for
   Bone-Secretome Ligand-Receptor-responsive TA OVXE DEGs (both full K=84 set and 100% unbiased
   NicheNet-only K=70 set) -> saves tables/04_GO_Enrichment_LR_Responsive_TA_DEGs.csv.
2. Generates publication-grade figures (ChenLiu-1996/figures4papers house style):
   - figures/Fig2_Bone_vs_Autocrine_and_LR_GO.{png,pdf} (2-panel dedicated figure:
       Panel a = Whole-Bone Secretome vs. TA Muscle Autocrine Expression across all 33 ligands;
       Panel b = GO Term Enrichment of Ligand-Receptor-Responsive TA OVXE DEGs)
   - figures/Fig1_TA_Bone_Secretome_Master_6Panel.{png,pdf} (6-panel unified master figure a-f)
"""
from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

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


def bh_fdr(pvals) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    mask = np.isfinite(p)
    if not mask.any():
        return out
    pv = p[mask]
    n = len(pv)
    order = np.argsort(pv)
    ranked = np.minimum.accumulate((pv[order] * n / (np.arange(n) + 1.0))[::-1])[::-1]
    inv = np.empty_like(order)
    inv[order] = np.arange(n)
    out[mask] = np.clip(ranked[inv], 0.0, 1.0)
    return out


def resid_within_group(y: np.ndarray, m: np.ndarray, grps: np.ndarray) -> np.ndarray:
    X = np.column_stack([pd.get_dummies(grps, drop_first=False, dtype=float).to_numpy(), m])
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    return y - b[-1] * m


BASE = Path(r"D:\HN00222960")
OUT_DIR = BASE / "outputs" / "TA_Muscle_Bone_Secretome_Reaudit_2026-11-20"
TAB_DIR = OUT_DIR / "tables"
FIG_DIR = OUT_DIR / "figures"

GMT_PATH = BASE / "outputs" / "OVX_GO_GSEA_2026-10-19" / "rat_GO_gene_sets_10_1000.gmt"
RANKS_DIR = BASE / "outputs" / "OVX_Aging_Senescence_2026-10-21" / "ranks"
EXPR_PATH = BASE / "Macrogen n=3" / "result_RNAseq" / "Expression_profile" / "StringTie" / "Expression_Profile.rn6.gene.txt"
FAT_RERUN_DIR = BASE / "outputs" / "Fat_Rerun_and_Marrow_PC1_Model_2026-10-28"
CROSSWALK_PATH = BASE / "outputs" / "BM_First_Cumulative_Hypothesis_2026-11-13" / "tables" / "Genetic_Animal_Crosswalk_48libs.csv"

# =========================================================================
# 1. Compute & Save Exact GO Term Enrichment Table (04_GO_Enrichment_LR_Responsive_TA_DEGs.csv)
# =========================================================================
lig_origin = pd.read_csv(TAB_DIR / "01a_Canonical33_Bone_vs_TA_TPM_Origin.csv")
diag_df = pd.read_csv(TAB_DIR / "01b_Why_Global_NicheNet_Missed_TA_Diagnosis.csv")
cand_df = pd.read_csv(TAB_DIR / "02_TA_OVXE_DEGs_BoneSecretome_Candidates_Ranked.csv")

ta_de = pd.read_csv(RANKS_DIR / "TA_muscle__OVXE_vs_SC__all_genes.csv")
ta_de = ta_de[np.isfinite(ta_de["stat"]) & np.isfinite(ta_de["BH_q_all_finite_tests"])].copy()
ta_ovxe = ta_de.set_index("Gene_Symbol")
ta_ovxc = pd.read_csv(RANKS_DIR / "TA_muscle__OVXC_vs_SC__all_genes.csv").set_index("Gene_Symbol")

gmt_sets: dict[str, set[str]] = {}
gmt_desc: dict[str, str] = {}
with open(GMT_PATH, "r", encoding="utf-8") as fh:
    for line in fh:
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 3:
            gmt_sets[parts[0]] = set(parts[2:])
            gmt_desc[parts[0]] = parts[1]

bg_all = set(ta_de[ta_de["baseMean"] >= 20.0]["Gene_ID"].astype(int).astype(str))
id_to_sym = dict(zip(ta_de["Gene_ID"].astype(int).astype(str), ta_de["Gene_Symbol"].astype(str)))
sym_to_id = dict(zip(ta_de["Gene_Symbol"].astype(str), ta_de["Gene_ID"].astype(int).astype(str)))

non_clk = cand_df[~cand_df["Is_Clock_Gene"]].copy()
full_lr_syms = set(non_clk["TA_DEG"].unique())
nn_only_syms = set(non_clk[non_clk["Evidence_Source"].str.contains("NicheNet_Top250")]["TA_DEG"].unique())
fdr_coup_syms = set(non_clk[non_clk["CtrlLocal_BH_q"] < 0.05]["TA_DEG"].unique())

q_full = {sym_to_id[s] for s in full_lr_syms if s in sym_to_id} & bg_all
q_nn = {sym_to_id[s] for s in nn_only_syms if s in sym_to_id} & bg_all
q_coup = {sym_to_id[s] for s in fdr_coup_syms if s in sym_to_id} & bg_all
G = len(bg_all)

# Map each TA DEG to its upstream Bone ligand(s)
deg_to_ligs: dict[str, list[str]] = {}
for gsym, grp in non_clk.groupby("TA_DEG"):
    deg_to_ligs[str(gsym)] = sorted(grp["Bone_Ligand"].unique())

go_csv_path = TAB_DIR / "04_GO_Enrichment_LR_Responsive_TA_DEGs.csv"
if go_csv_path.exists():
    go_df = pd.read_csv(go_csv_path)
    print(f"Loaded existing GO table: {len(go_df)} terms")
else:
    go_rows = []
    for tid, gset in gmt_sets.items():
        g_expr = gset & bg_all
        m = len(g_expr)
        if m < 10 or m > 500:
            continue
        ov_full = q_full & g_expr
        a = len(ov_full)
        if a < 3:
            continue
        orr_f, pf_f = stats.fisher_exact([[a, m - a], [len(q_full) - a, G - m - (len(q_full) - a)]], alternative="greater")
        fold_f = (a / len(q_full)) / (m / G)

        ov_nn = q_nn & g_expr
        a_nn = len(ov_nn)
        _, pf_nn = stats.fisher_exact([[a_nn, m - a_nn], [len(q_nn) - a_nn, G - m - (len(q_nn) - a_nn)]], alternative="greater") if a_nn >= 1 else (1.0, 1.0)

        ov_cp = q_coup & g_expr
        a_cp = len(ov_cp)
        _, pf_cp = stats.fisher_exact([[a_cp, m - a_cp], [len(q_coup) - a_cp, G - m - (len(q_coup) - a_cp)]], alternative="greater") if a_cp >= 1 else (1.0, 1.0)

        syms_hit = sorted(id_to_sym[x] for x in ov_full)
        ligs_hit = sorted({l for s in syms_hit for l in deg_to_ligs.get(s, [])})

        go_rows.append({
            "GO_Term": tid,
            "Description": gmt_desc[tid],
            "Overlap_Full_LR84": a,
            "Term_Size_TA_Expressed": m,
            "Fold_Enrichment_LR84": round(fold_f, 2),
            "Odds_Ratio_LR84": round(orr_f, 2),
            "Fisher_p_LR84": pf_f,
            "Overlap_Unbiased_NN70": a_nn,
            "Fisher_p_Unbiased_NN70": pf_nn,
            "Overlap_SameRatFDR_31": a_cp,
            "Fisher_p_SameRatFDR_31": pf_cp,
            "LR_Responsive_TA_DEGs": ";".join(syms_hit),
            "Upstream_Bone_Ligands": ";".join(ligs_hit),
        })

    go_df = pd.DataFrame(go_rows)
    go_df["BH_q_LR84"] = bh_fdr(go_df["Fisher_p_LR84"])
    go_df["BH_q_Unbiased_NN70"] = bh_fdr(go_df["Fisher_p_Unbiased_NN70"])
    go_df["BH_q_SameRatFDR_31"] = bh_fdr(go_df["Fisher_p_SameRatFDR_31"])
    go_df = go_df.sort_values("Fisher_p_LR84")
    go_df.to_csv(go_csv_path, index=False)
    print(f"Saved GO table: {len(go_df)} tested terms")

# Curate 11 non-redundant flagship GO terms spanning all LR functional modules in TA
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
go_idx = go_df.set_index("GO_Term")


# =========================================================================
# Reusable Panel Drawing Functions (ensuring identical crisp styling)
# =========================================================================
def draw_origin_dumbbell_panel(ax: plt.Axes, panel_lbl: str, compact: bool = False) -> None:
    despine(ax)
    df_o = lig_origin.sort_values("BM_over_TA_TPM_Ratio", ascending=True).reset_index(drop=True)
    y = np.arange(len(df_o))

    x_bm = np.log10(df_o["BM_Mean_TPM"].to_numpy(float) + 0.05)
    x_ta = np.log10(df_o["TA_Mean_TPM"].to_numpy(float) + 0.05)
    ratios = df_o["BM_over_TA_TPM_Ratio"].to_numpy(float)

    # Boundary between TA_Autocrine (<1.5x, first 11 rows: idx 0..10) and Bone_Dominant (>=1.5x, idx 11..32)
    n_auto = int((ratios < 1.5).sum())
    sep_y = n_auto - 0.5

    # Subtle background tint for the TA-autocrine diluted zone
    ax.axhspan(-0.7, sep_y, color="#F3F5F8", zorder=0)
    ax.axhline(sep_y, color=PALETTE["ink"], linestyle="--", linewidth=1.6, zorder=2)

    for i in range(len(df_o)):
        b_dom = ratios[i] >= 1.5
        seg_col = PALETTE["red_strong"] if b_dom else PALETTE["blue_secondary"]
        ax.plot([x_ta[i], x_bm[i]], [y[i], y[i]], color=seg_col, linewidth=1.9 if not compact else 1.6, zorder=2)

    ax.scatter(
        x_bm,
        y,
        marker="s",
        s=48 if not compact else 36,
        facecolors=PALETTE["red_strong"],
        edgecolors="black",
        linewidths=1.2,
        zorder=4,
        label="Whole-Bone Secretome (BM)",
    )
    ax.scatter(
        x_ta,
        y,
        marker="o",
        s=48 if not compact else 36,
        facecolors=PALETTE["blue_main"],
        edgecolors="black",
        linewidths=1.2,
        zorder=4,
        label="TA Muscle Autocrine (TA)",
    )

    # Y-axis labels with BM OVXE direction arrow
    ylbls = []
    for r in df_o.itertuples():
        arr = "↑" if str(r.BM_Direction).startswith("Inc") else "↓"
        ylbls.append(f"{r.Ligand} ({arr})")
    ax.set_yticks(y)
    ax.set_yticklabels(ylbls, fontweight="bold", fontsize=8.5 if not compact else 7.7)

    # Clean log10(TPM + 0.05) ticks mapped to intuitive TPM values
    tick_tpms = [0, 0.1, 1, 10, 100, 500]
    ax.set_xticks([np.log10(v + 0.05) for v in tick_tpms])
    ax.set_xticklabels(["0", "0.1", "1", "10", "100", "500"])
    ax.set_xlim(-1.45, 4.25)
    ax.set_ylim(-0.75, len(df_o) - 0.15)

    # Annotate fold ratios cleanly at right margin
    for i, r in enumerate(df_o.itertuples()):
        rat = float(r.BM_over_TA_TPM_Ratio)
        xmax_i = max(x_bm[i], x_ta[i])
        if rat >= 100:
            r_txt = f"BM {rat:,.0f}x"
            col_t = PALETTE["red_strong"]
        elif rat >= 1.5:
            r_txt = f"BM {rat:.1f}x"
            col_t = PALETTE["ink"]
        else:
            inv_r = 1.0 / max(rat, 0.01)
            if r.Ligand == "Wnt16":
                r_txt = f"TA {inv_r:.1f}x (TA↓***)"
            else:
                r_txt = f"TA {inv_r:.1f}x" if inv_r >= 1.2 else "BM≈TA (1.1x)"
            col_t = PALETTE["blue_main"]
        ax.text(
            xmax_i + 0.09,
            y[i],
            r_txt,
            va="center",
            ha="left",
            fontsize=7.6 if not compact else 7.0,
            fontweight="bold",
            color=col_t,
        )

    # Zone callouts placed in wide-open right-hand white space (zero overlap with bars/labels)
    ax.text(
        4.16,
        15.8,
        "Bone-Dominant Tier\n(22/33: BM ≥ 1.5x TA)",
        ha="right",
        va="center",
        fontsize=8.4 if not compact else 7.8,
        fontweight="bold",
        color=PALETTE["red_strong"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#FFF8F7", edgecolor=PALETTE["red_strong"], lw=1.1),
    )
    ax.text(
        4.16,
        8.4,
        "TA Autocrine-High Tier\n(11/33: Local dilution)",
        ha="right",
        va="center",
        fontsize=8.4 if not compact else 7.8,
        fontweight="bold",
        color=PALETTE["blue_main"],
        bbox=dict(boxstyle="round,pad=0.26", facecolor="white", edgecolor=PALETTE["blue_main"], lw=1.1),
    )

    ax.set_xlabel("Mean Expression Level [TPM, log10(TPM + 0.05) scale]")
    ax.set_title("Whole-Bone Secretome vs. TA Autocrine Expression")
    ax.legend(
        loc="upper right",
        bbox_to_anchor=(0.99, 0.80),
        frameon=False,
        fontsize=8.3 if not compact else 7.7,
        handletextpad=0.35,
    )
    add_panel_label(ax, panel_lbl, x=-0.18 if not compact else -0.20, y=1.025)


def draw_go_enrichment_panel(ax: plt.Axes, panel_lbl: str, compact: bool = False) -> None:
    despine(ax)
    items = FLAGSHIP_GO[::-1]
    y = np.arange(len(items))

    nlq = []
    folds = []
    ov_str = []
    nn_sig = []
    cat_cols = {
        "Signaling": PALETTE["blue_main"],
        "Myogenesis": PALETTE["teal"],
        "Catabolism": PALETTE["blue_secondary"],
        "ECM": PALETTE["red_strong"],
    }
    cols = []
    ylbls = []
    callouts = []

    for go_id, short_desc, cat, key_genes in items:
        r = go_idx.loc[go_id]
        q_val = float(r["BH_q_LR84"])
        nlq.append(-np.log10(q_val))
        f_val = float(r["Fold_Enrichment_LR84"])
        folds.append(f_val)
        k_ov = int(r["Overlap_Full_LR84"])
        m_sz = int(r["Term_Size_TA_Expressed"])
        ov_str.append(f"{k_ov}/{m_sz}")
        nn_ok = float(r["BH_q_Unbiased_NN70"]) < 0.05
        nn_sig.append(nn_ok)
        cols.append(cat_cols[cat])
        ylbls.append(f"{short_desc}\n({go_id})")
        star_nn = "†" if nn_ok else ""
        callouts.append(f"{f_val:.1f}x ({k_ov}/{m_sz}){star_nn} | {key_genes}")

    nlq_arr = np.asarray(nlq)
    ax.barh(y, nlq_arr, height=0.64, color=cols, edgecolor="black", linewidth=1.6, zorder=3)

    q05_x = -np.log10(0.05)
    ax.axvline(q05_x, color=PALETTE["ink"], linestyle="--", linewidth=1.5, zorder=1)
    ax.set_ylim(-0.65, len(items) + 0.45)
    ax.text(
        q05_x + 0.08,
        len(items) - 0.45,
        "BH q = 0.05",
        fontsize=8.5,
        fontweight="bold",
        color=PALETTE["subink"],
        va="bottom",
        ha="left",
    )

    ax.set_yticks(y)
    ax.set_yticklabels(ylbls, fontweight="bold", fontsize=8.4 if not compact else 7.8)
    ax.set_xlabel("GO Enrichment [-log10(BH-FDR q), TA baseMean ≥ 20]")
    ax.set_title("GO Terms of LR-Responsive TA OVXE DEGs (n = 84)")
    ax.set_xlim(0, 11.8 if not compact else 12.3)

    for i, (val, c_txt) in enumerate(zip(nlq_arr, callouts)):
        ax.text(
            val + 0.12,
            y[i],
            c_txt,
            va="center",
            ha="left",
            fontsize=7.8 if not compact else 7.2,
            fontweight="bold",
            color=PALETTE["ink"],
        )

    leg_go = [
        Patch(facecolor=PALETTE["blue_main"], edgecolor="black", lw=1.3, label="Receptor Signaling (BMP/Ins/Wnt/Notch)"),
        Patch(facecolor=PALETTE["teal"], edgecolor="black", lw=1.3, label="Myogenesis & Striated Muscle"),
        Patch(facecolor=PALETTE["blue_secondary"], edgecolor="black", lw=1.3, label="Autophagy, Ubiquitin & Apoptosis"),
        Patch(facecolor=PALETTE["red_strong"], edgecolor="black", lw=1.3, label="ECM Organization († = NN-only q<0.05)"),
    ]
    ax.legend(handles=leg_go, loc="lower right", frameon=False, fontsize=7.9 if not compact else 7.3, handlelength=1.3)
    add_panel_label(ax, panel_lbl, x=-0.36 if not compact else -0.38, y=1.025)


# =========================================================================
# FIGURE 2: Dedicated 2-Panel Figure (Bone vs Autocrine + GO Enrichment)
# =========================================================================
apply_publication_style(FigureStyle(font_size=11.0, axes_linewidth=2.1, tick_length=5.8, lang="en", dpi=300))

fig2 = plt.figure(figsize=(17.2, 9.6))
gs2 = fig2.add_gridspec(1, 2, width_ratios=[1.00, 1.22], wspace=0.52)

ax2_a = fig2.add_subplot(gs2[0, 0])
draw_origin_dumbbell_panel(ax2_a, panel_lbl="a", compact=False)

ax2_b = fig2.add_subplot(gs2[0, 1])
draw_go_enrichment_panel(ax2_b, panel_lbl="b", compact=False)

out_fig2 = finalize_figure(fig2, FIG_DIR / "Fig2_Bone_vs_Autocrine_and_LR_GO", formats=("png", "pdf"), dpi=300)
print("Saved Fig2:", [str(p) for p in out_fig2])


# =========================================================================
# FIGURE 1 MASTER (6-Panel Unified Story: a-f)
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

fig6 = plt.figure(figsize=(17.6, 17.8))
gs6 = fig6.add_gridspec(3, 2, width_ratios=[1.02, 1.20], height_ratios=[1.32, 1.08, 0.85], wspace=0.50, hspace=0.34)

# Panel a: Bone vs TA Autocrine Expression
ax6_a = fig6.add_subplot(gs6[0, 0])
draw_origin_dumbbell_panel(ax6_a, panel_lbl="a", compact=True)

# Panel b: GO Enrichment of LR-Responsive TA DEGs
ax6_b = fig6.add_subplot(gs6[0, 1])
draw_go_enrichment_panel(ax6_b, panel_lbl="b", compact=True)

# Panel c: Directional vs Unsigned NicheNet in TA
ax6_c = fig6.add_subplot(gs6[1, 0])
despine(ax6_c)
sel_ligs = ["Postn", "Igf1_Proxy", "Serpine1", "Mmp2", "Vwf", "Dkk3", "Ccl5", "Dlk1"]
sub_c = diag_df.set_index("Ligand_or_Axis").loc[sel_ligs].iloc[::-1]
y_pos = np.arange(len(sub_c))
bar_h = 0.36
unsigned_nlp = -np.log10(sub_c["Unsigned_MW_AbsStat_p"].to_numpy(float))
signed_p = np.minimum(sub_c["Signed_MW_Up_p"].to_numpy(float), sub_c["Signed_MW_Down_p"].to_numpy(float))
signed_nlp = -np.log10(signed_p)
is_up_shift = sub_c["Signed_MW_Up_p"].to_numpy(float) < sub_c["Signed_MW_Down_p"].to_numpy(float)

ax6_c.barh(y_pos - bar_h / 2, unsigned_nlp, height=bar_h, color=PALETTE["neutral"], edgecolor="black", linewidth=1.5)
ax6_c.barh(
    y_pos + bar_h / 2,
    signed_nlp,
    height=bar_h,
    color=[PALETTE["red_strong"] if u else PALETTE["blue_main"] for u in is_up_shift],
    edgecolor="black",
    linewidth=1.5,
)
thresh_x = -np.log10(0.05)
ax6_c.axvline(thresh_x, color=PALETTE["ink"], linestyle="--", linewidth=1.5, zorder=1)
ax6_c.set_ylim(-0.62, len(sub_c) - 0.12)
ax6_c.text(thresh_x + 0.06, len(sub_c) - 0.22, "Nominal p = 0.05", fontsize=8.5, fontweight="bold", color=PALETTE["subink"], va="top")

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
ax6_c.set_yticks(y_pos)
ax6_c.set_yticklabels([pretty_names[k] for k in sub_c.index], fontweight="bold", fontsize=8.9)
ax6_c.set_xlabel("Enrichment Strength [-log10(Mann-Whitney p)]")
ax6_c.set_title("Directional vs. Unsigned NicheNet Test in TA")
ax6_c.set_xlim(0, 6.45)

for idx_i, (lig_k, row_r) in enumerate(sub_c.iterrows()):
    val = signed_nlp[idx_i]
    u_cnt, d_cnt = int(row_r["Up_TA_DEGs"]), int(row_r["Down_TA_DEGs"])
    txt = (
        f"Up q=0.0007 ({u_cnt}↑:{d_cnt}↓)" if lig_k == "Postn"
        else (f"Down q=0.059 ({u_cnt}↑:{d_cnt}↓)" if lig_k == "Igf1_Proxy" else f"p={signed_p[idx_i]:.3f} ({u_cnt}↑:{d_cnt}↓)")
    )
    x_txt = max(val + 0.10, thresh_x + 0.10) if val >= 0.85 else val + 0.10
    ax6_c.text(
        x_txt, y_pos[idx_i] + bar_h / 2, txt, va="center", ha="left", fontsize=8.2, fontweight="bold",
        bbox=dict(boxstyle="square,pad=0.04", facecolor="white", edgecolor="none"), zorder=4,
    )
ax6_c.legend(
    handles=[
        Patch(facecolor=PALETTE["neutral"], edgecolor="black", lw=1.3, label="Unsigned |stat| (0/19)"),
        Patch(facecolor=PALETTE["red_strong"], edgecolor="black", lw=1.3, label="Signed Up-shift (ECM)"),
        Patch(facecolor=PALETTE["blue_main"], edgecolor="black", lw=1.3, label="Signed Down-shift"),
    ],
    loc="lower right", frameon=False, fontsize=8.2, handlelength=1.3,
)
add_panel_label(ax6_c, "c", x=-0.28, y=1.04)

# Panel d: Two-Hit Emergence of TA Receptor-Signaling DEGs
ax6_d = fig6.add_subplot(gs6[1, 1])
despine(ax6_d)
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

ax6_d.axvline(0.0, color=PALETTE["ink"], linestyle="--", linewidth=1.5, zorder=1)
ax6_d.barh(yb - bh_b / 2, ovxc_vals, height=bh_b, color=PALETTE["neutral_light"], edgecolor=PALETTE["neutral_dark"], linewidth=1.3, hatch="//")
ax6_d.barh(yb + bh_b / 2, ovxe_vals, height=bh_b, color=[PALETTE["red_strong"] if v > 0 else PALETTE["blue_main"] for v in ovxe_vals], edgecolor="black", linewidth=1.5)
ax6_d.set_yticks(yb)
ax6_d.set_yticklabels([f"{g}  [{ax_lbl}]" for g, ax_lbl in cascade_genes], fontweight="bold", fontsize=8.4)
ax6_d.set_xlabel("TA Muscle Log2 Fold Change vs. SC")
ax6_d.set_title("Two-Hit Emergence of TA Receptor-Signaling DEGs")
ax6_d.set_xlim(-2.08, 1.98)

for i, (v_e, q_e, q_c) in enumerate(zip(ovxe_vals, ovxe_qs, ovxc_qs)):
    stars = "***" if q_e < 0.001 else ("**" if q_e < 0.01 else "*")
    c_tag = "OVXC ns" if (np.isnan(q_c) or q_c >= 0.05) else "OVXC q<.05"
    lbl = f"{v_e:+.2f}{stars} ({c_tag})"
    ax6_d.text(v_e + (0.05 if v_e >= 0 else -0.05), yb[i] + bh_b / 2, lbl, va="center", ha="left" if v_e >= 0 else "right", fontsize=7.8, fontweight="bold")

ax6_d.legend(
    handles=[
        Patch(facecolor=PALETTE["neutral_light"], edgecolor=PALETTE["neutral_dark"], hatch="//", lw=1.3, label="OVXC vs. SC (1-hit OVX)"),
        Patch(facecolor=PALETTE["blue_main"], edgecolor="black", lw=1.3, label="OVXE Down-DEG (q<0.05)"),
        Patch(facecolor=PALETTE["red_strong"], edgecolor="black", lw=1.3, label="OVXE Up-DEG (q<0.05)"),
    ],
    loc="lower right", frameon=False, fontsize=8.0, handlelength=1.3,
)
add_panel_label(ax6_d, "d", x=-0.30, y=1.04)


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
    ax.text(
        bx, by, stat_box, transform=ax.transAxes, va=bva, ha="left", fontsize=8.5, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#F8F9FA", edgecolor=PALETTE["neutral_dark"], linewidth=1.15),
    )
    ax.legend(loc="upper right", ncol=2, frameon=False, fontsize=8.4, columnspacing=0.8, handletextpad=0.35)
    add_panel_label(ax, panel_lbl, x=-0.16, y=1.05)


ax6_e = fig6.add_subplot(gs6[2, 0])
plot_same_rat_scatter(
    ax6_e, "Pappa2", "Insr", "Same-Rat Coupling: Bone Pappa2 → TA Insr (n = 10)",
    "Raw r = +0.927 (p = 0.00011)\nCtrl TA-Pappa2 r = +0.933 (q = 0.0097)\nClock-adj r = +0.856 (p = 0.0032)\nWithin-group r = +0.880 (p = 0.0090) | LOO flips = 0",
    "e", "upper_left",
)

ax6_f = fig6.add_subplot(gs6[2, 1])
plot_same_rat_scatter(
    ax6_f, "Dlk1", "Rbpj", "Same-Rat Coupling: Bone Dlk1 → TA Rbpj (n = 10)",
    "Raw r = -0.859 (p = 0.00146)\nCtrl TA-Dlk1 r = -0.808 (q = 0.0373)\nWithin-group r = -0.812 (p = 0.0266)\nBM/TA TPM = 6.0x | LOO flips = 0",
    "f", "lower_left",
)

out_fig6 = finalize_figure(fig6, FIG_DIR / "Fig1_TA_Bone_Secretome_Master_6Panel", formats=("png", "pdf"), dpi=300)
print("Saved Fig1 Master 6-Panel:", [str(p) for p in out_fig6])
