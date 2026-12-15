# -*- coding: utf-8 -*-
r"""
03_pillar3_visium_spatial_receptors_hepatokines_sulfur.py
Spatializing the Entire Multi-Organ Cascade on Real 10x Visium Mouse Liver (GSE192741,
4 slides, n = 7,187 spots):
  1. Unbiased Transcriptome-Wide Spatial-Zonation vs OVXE Coupling Test:
     Correlates empirical Visium CV->PV gradient (rho across 7,187 spots) with
     Macrogen Liver (unique n=11) log2FC across ALL 1:1 orthologs detected in >=5% spots
     (OVXE/SC, OVXC/SC, SE/SC, OVXE/OVXC, Interaction) — removing any cherry-picking concern!
  2. Spatial Zonation of ALL OVXE-Perturbed Hepatokines (KW-0964):
     Tests whether OVXE-upregulated vs OVXE-downregulated hepatokines segregate spatially
     along the CV->PV axis.
  3. Spatial Zonation of Upstream Inter-Organ Cognate Receptors (vWAT, Bone, TA, Systemic),
     Serine/Transsulfuration/Cysteine-GSH Enzymes, Lipid Redistribution, and GR/GH-STAT5 modules
     across 9 lobular layers (L1 CV -> L9 PV).
"""
from __future__ import annotations

import warnings
warnings.filterwarnings("ignore")

from pathlib import Path
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

BASE    = Path(r"D:\HN00222960")
P2_DIR  = BASE / "outputs" / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04"
VIS_DIR = P2_DIR / "public_spatial_GSE192741"
OUT_DIR = BASE / "outputs" / "MultiOrgan_LogicBridge_DeepAnalysis_2026-12-14"
TAB_DIR = OUT_DIR / "tables"
TAB_DIR.mkdir(parents=True, exist_ok=True)

ORTHO_PATH = BASE / "outputs" / "BM_Secretory_Factors_Link_2026-10-28" / "resources" / "RGD_rat_mouse_orthologs_1to1.csv"
HEP_PATH   = P2_DIR / "tables" / "03a_Unbiased_OVXE_Liver_Hepatokines_KW0964.csv"
LIV11_PATH = TAB_DIR / "01_Full4Organ_DESeq2_edgeR_Liver.csv.gz"
LIV12_FALLBACK = BASE / "outputs" / "Liver_Complete_Data_and_Analysis_Package_2026-11-26" / "04_Differential_Expression_AllGenes" / "Liver_primary_n12" / "full_all37991" / "Liver_primary__OVXE_vs_SC_all37991.csv"

Z1_MOUSE = [
    "Ass1", "Asl", "Cps1", "Arg1", "Sds", "Gls2", "Hal", "Pck1", "G6pc", "Cyp2f2",
    "Alb", "Hsd17b13", "Scd1", "Fbp1", "Got1", "Gpt", "Tat", "Hmgcs2", "Cyp8b1", "Slc38a3"
]
Z3_MOUSE = [
    "Glul", "Cyp2e1", "Cyp1a2", "Oat", "Axin2", "Lgr5", "Tbx3", "Rgn", "Gstm1", "Slc1a2",
    "Cyp2a22", "Cyp3a13", "Lect2", "Rhbg", "Rnase4", "Ahr", "Ces1d", "Ugt1a1", "Por", "Cyp7a1"
]
Z1_SET = set(Z1_MOUSE)
Z3_SET = set(Z3_MOUSE)

SLIDES = [
    ("GSM5764414", "JBO001"),
    ("GSM5764415", "JBO002"),
    ("GSM5764416", "JBO003"),
    ("GSM5764417", "JBO004"),
]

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
    ranked = np.clip(ranked, 0.0, 1.0)
    inv = np.empty_like(order)
    inv[order] = np.arange(n)
    out[mask] = ranked[inv]
    return out

def load_visium_h5(gsm: str, tag: str):
    h5_path = VIS_DIR / f"{gsm}_filtered_feature_bc_matrix_{tag}.h5"
    with h5py.File(h5_path, "r") as f:
        grp = f["matrix"]
        X = sp.csc_matrix(
            (grp["data"][:], grp["indices"][:], grp["indptr"][:]),
            shape=grp["shape"][:],
        ).T.tocsr()
        genes = [g.decode() for g in grp["features"]["name"][:]]
    tot = np.asarray(X.sum(axis=1)).ravel()
    Xnorm = sp.diags(1e4 / np.maximum(tot, 1.0)) @ X
    Xlog = Xnorm.copy()
    Xlog.data = np.log1p(Xlog.data)
    return Xlog, genes

print("Loading all 4 GSE192741 Visium slides...")
slide_mats = []
slide_pols = []
slide_layers = []
common_genes = None

for gsm, tag in SLIDES:
    Xlog, genes = load_visium_h5(gsm, tag)
    # Deduplicate feature names keeping first occurrence
    seen = {}
    keep_idx = []
    uniq_genes = []
    for i, g in enumerate(genes):
        if g not in seen:
            seen[g] = len(uniq_genes)
            keep_idx.append(i)
            uniq_genes.append(g)
    Xlog = Xlog[:, keep_idx].tocsc()
    if common_genes is None:
        common_genes = uniq_genes
        gene_to_idx = {g: i for i, g in enumerate(common_genes)}
    else:
        assert uniq_genes == common_genes, f"Gene list mismatch in {tag}"

    # Compute Z1/Z3 polarity per slide
    z1_idx = [gene_to_idx[g] for g in Z1_MOUSE]
    z3_idx = [gene_to_idx[g] for g in Z3_MOUSE]
    M1 = Xlog[:, z1_idx].toarray()
    M3 = Xlog[:, z3_idx].toarray()
    Z1 = (M1 - M1.mean(axis=0)) / (M1.std(axis=0) + 1e-8)
    Z3 = (M3 - M3.mean(axis=0)) / (M3.std(axis=0) + 1e-8)
    pol = Z1.mean(axis=1) - Z3.mean(axis=1)
    # 9-layer quantile bins per slide (L1=CV .. L9=PV)
    ranks = stats.rankdata(pol) / len(pol)
    layers = np.clip((ranks * 9).astype(int), 0, 8)  # 0..8 -> L1..L9

    slide_mats.append(Xlog)
    slide_pols.append(pol)
    slide_layers.append(layers)

X_all = sp.vstack(slide_mats, format="csc")
pol_all = np.concatenate(slide_pols)
lay_all = np.concatenate(slide_layers)
n_spots = X_all.shape[0]
print(f"Combined Visium matrix: {n_spots} spots x {len(common_genes)} mouse genes")

# Precompute Z1 & Z3 sums per spot for fast Leave-One-Gene-Out (LOGO) polarity
Z1_mat_list, Z3_mat_list = [], []
for sm in slide_mats:
    m1 = sm[:, [gene_to_idx[g] for g in Z1_MOUSE]].toarray()
    m3 = sm[:, [gene_to_idx[g] for g in Z3_MOUSE]].toarray()
    Z1_mat_list.append((m1 - m1.mean(0)) / (m1.std(0) + 1e-8))
    Z3_mat_list.append((m3 - m3.mean(0)) / (m3.std(0) + 1e-8))
Z1_all = np.vstack(Z1_mat_list)
Z3_all = np.vstack(Z3_mat_list)
Z1_sum = Z1_all.sum(axis=1)
Z3_sum = Z3_all.sum(axis=1)

def get_logo_pol(mouse_gene: str) -> np.ndarray:
    if mouse_gene in Z1_SET:
        j = Z1_MOUSE.index(mouse_gene)
        return (Z1_sum - Z1_all[:, j]) / 19.0 - Z3_sum / 20.0
    elif mouse_gene in Z3_SET:
        j = Z3_MOUSE.index(mouse_gene)
        return Z1_sum / 20.0 - (Z3_sum - Z3_all[:, j]) / 19.0
    return pol_all

# Vectorized spot detection fraction and fast Spearman rho against pol_all for ALL genes
print("Computing transcriptome-wide Visium CV->PV spatial gradients...")
nnz_per_gene = np.diff(X_all.indptr)
pct_spots = 100.0 * nnz_per_gene / n_spots
elig_idx = np.where(pct_spots >= 3.0)[0]
print(f"Genes detected in >=3% of spots: {len(elig_idx)}")

# Pre-rank pol_all for fast Pearson-on-ranks (=Spearman)
pol_rank = stats.rankdata(pol_all)
pol_rank_c = pol_rank - pol_rank.mean()
pol_rank_norm = np.linalg.norm(pol_rank_c)

vis_rows = []
for gi in elig_idx:
    mg = common_genes[gi]
    vec = X_all[:, gi].toarray().ravel()
    # Use LOGO polarity if mg is one of the 40 landmark genes
    if mg in Z1_SET or mg in Z3_SET:
        pr = stats.rankdata(get_logo_pol(mg))
        prc = pr - pr.mean()
        prn = np.linalg.norm(prc)
    else:
        prc = pol_rank_c
        prn = pol_rank_norm
    vr = stats.rankdata(vec)
    vrc = vr - vr.mean()
    vrn = np.linalg.norm(vrc)
    rho = float(np.dot(vrc, prc) / (vrn * prn)) if vrn > 1e-12 else np.nan
    # 9-layer mean log1pCP10K
    lmeans = np.array([vec[lay_all == k].mean() for k in range(9)])
    # CV = L1-L2 mean, PV = L8-L9 mean
    cv_m = float(lmeans[:2].mean())
    pv_m = float(lmeans[7:].mean())
    l9_rho, _ = stats.spearmanr(np.arange(1, 10), lmeans)
    pv_cv_diff = pv_m - cv_m
    pv_cv_log2 = float(np.log2((pv_m + 0.01) / (cv_m + 0.01)))
    # Two-sided t-approx p for spot-level Spearman
    t_val = rho * np.sqrt((n_spots - 2) / max(1.0 - rho * rho, 1e-15)) if np.isfinite(rho) else np.nan
    pval = float(2.0 * stats.t.sf(abs(t_val), df=n_spots - 2)) if np.isfinite(t_val) else np.nan
    vis_rows.append({
        "Mouse_Symbol": mg, "Pct_Spots": round(float(pct_spots[gi]), 2),
        "Mean_Log1pCP10K": round(float(vec.mean()), 4),
        "Spot_Spearman_rho_CVtoPV": round(rho, 4),
        "Spot_PValue": pval,
        "Layer9_Spearman_rho": round(float(l9_rho), 4),
        "CV_L1L2_Mean": round(cv_m, 4), "PV_L8L9_Mean": round(pv_m, 4),
        "PV_minus_CV": round(pv_cv_diff, 4), "PV_over_CV_log2": round(pv_cv_log2, 4),
        **{f"L{k+1}": round(float(lmeans[k]), 4) for k in range(9)}
    })

vis_df = pd.DataFrame(vis_rows)
vis_df["Spot_BH_q"] = bh_fdr(vis_df["Spot_PValue"])
vis_df["Zonation_Class"] = np.where(
    (vis_df["Spot_BH_q"] < 0.01) & (vis_df["Spot_Spearman_rho_CVtoPV"] >= 0.08), "Periportal_Zone1",
    np.where((vis_df["Spot_BH_q"] < 0.01) & (vis_df["Spot_Spearman_rho_CVtoPV"] <= -0.08), "Pericentral_Zone3", "Azonal_or_Weak")
)

# Map 1:1 Rat <-> Mouse orthologs via exact NCBI Gene_ID and join with Macrogen Liver unique n=11 DE table
ortho = pd.read_csv(ORTHO_PATH)
gid2mouse = dict(zip(ortho["RAT_GENE_NCBI_GENE_ID"].astype(int), ortho["MOUSE_ORTHOLOG_SYMBOL"].astype(str)))

# Load Macrogen Liver unique n=11 DE table
assert LIV11_PATH.exists(), f"Run Pillar 1 R script first! Missing {LIV11_PATH}"
liv11 = pd.read_csv(LIV11_PATH)
liv11 = liv11.dropna(subset=["Gene_Symbol"]).drop_duplicates("Gene_Symbol").copy()
# Build exact rat_sym -> mouse_sym map via Gene_ID plus manual 1:1 overrides
r2m = {}
for _, r in liv11.iterrows():
    gid = int(r["Gene_ID"])
    rsym = str(r["Gene_Symbol"])
    r2m[rsym] = gid2mouse.get(gid, rsym)
r2m.update({"Scd": "Scd1", "Cyp2f4": "Cyp2f2", "Cyp2a1": "Cyp2a22", "Cyp3a9": "Cyp3a13", "Ero1a": "Ero1l"})
liv11["Mouse_Symbol"] = liv11["Gene_Symbol"].map(lambda s: r2m.get(s, s))

merged = liv11.merge(vis_df, on="Mouse_Symbol", how="inner")
print(f"Matched 1:1 Liver-expressed genes in Visium (>=3% spots): {len(merged)}")

# ------------------------------------------------------------------------------
# 1. UNBIASED TRANSCRIPTOME-WIDE SPATIAL ZONATION vs LIVER 2x2 LOG2FC TEST
# ------------------------------------------------------------------------------
tw_rows = []
for cname in ["OVXE_vs_SC", "OVXC_vs_SC", "SE_vs_SC", "OVXE_vs_OVXC", "Interaction"]:
    lcol = f"{cname}_lfc"
    qcol = f"{cname}_q"
    sub = merged.dropna(subset=[lcol, "Spot_Spearman_rho_CVtoPV"])
    r_all, p_all = stats.spearmanr(sub["Spot_Spearman_rho_CVtoPV"], sub[lcol])
    # Restrict to clearly zonated genes (|rho| >= 0.08, q < 0.01)
    sub_z = sub[sub["Zonation_Class"] != "Azonal_or_Weak"]
    r_zon, p_zon = stats.spearmanr(sub_z["Spot_Spearman_rho_CVtoPV"], sub_z[lcol])
    z1_sub = sub[sub["Zonation_Class"] == "Periportal_Zone1"]
    z3_sub = sub[sub["Zonation_Class"] == "Pericentral_Zone3"]
    u_stat, p_mwu = stats.mannwhitneyu(z1_sub[lcol], z3_sub[lcol], alternative="two-sided")
    # Also restrict to DEGs (q < 0.05)
    sub_deg = sub[sub[qcol] < 0.05]
    if len(sub_deg) >= 10:
        r_deg, p_deg = stats.spearmanr(sub_deg["Spot_Spearman_rho_CVtoPV"], sub_deg[lcol])
        n_up_z1 = int(((sub_deg[lcol] > 0) & (sub_deg["Zonation_Class"] == "Periportal_Zone1")).sum())
        n_dn_z1 = int(((sub_deg[lcol] < 0) & (sub_deg["Zonation_Class"] == "Periportal_Zone1")).sum())
        n_up_z3 = int(((sub_deg[lcol] > 0) & (sub_deg["Zonation_Class"] == "Pericentral_Zone3")).sum())
        n_dn_z3 = int(((sub_deg[lcol] < 0) & (sub_deg["Zonation_Class"] == "Pericentral_Zone3")).sum())
        _, p_fish = stats.fisher_exact([[n_up_z1, n_dn_z1], [n_up_z3, n_dn_z3]]) if (n_up_z1+n_dn_z1 > 0 and n_up_z3+n_dn_z3 > 0) else (np.nan, np.nan)
    else:
        r_deg, p_deg, n_up_z1, n_dn_z1, n_up_z3, n_dn_z3, p_fish = np.nan, np.nan, 0, 0, 0, 0, np.nan

    tw_rows.append({
        "Contrast": cname, "N_AllMatched": len(sub),
        "AllGenes_Rho_VisiumPV_vs_LFC": round(float(r_all), 4), "AllGenes_P": p_all,
        "N_Zonated": len(sub_z), "Zonated_Rho_VisiumPV_vs_LFC": round(float(r_zon), 4), "Zonated_P": p_zon,
        "N_Visium_Zone1": len(z1_sub), "Mean_LFC_Zone1": round(float(z1_sub[lcol].mean()), 4),
        "N_Visium_Zone3": len(z3_sub), "Mean_LFC_Zone3": round(float(z3_sub[lcol].mean()), 4),
        "MWU_Zone1_vs_Zone3_P": p_mwu,
        "N_DEGs_Matched": len(sub_deg), "DEGs_Rho_VisiumPV_vs_LFC": round(float(r_deg), 4) if np.isfinite(r_deg) else np.nan,
        "DEGs_P": p_deg, "DEG_Z1_Up": n_up_z1, "DEG_Z1_Down": n_dn_z1, "DEG_Z3_Up": n_up_z3, "DEG_Z3_Down": n_dn_z3,
        "DEG_Z1_vs_Z3_UpDown_Fisher_P": p_fish,
    })

tw_df = pd.DataFrame(tw_rows)
tw_df.to_csv(TAB_DIR / "03a_Visium_TranscriptomeWide_SpatialZonation_vs_Liver2x2.csv", index=False)
print("\n=== 03a: UNBIASED TRANSCRIPTOME-WIDE VISIUM CV->PV vs LIVER 2x2 LFC ===")
print(tw_df[["Contrast","N_Zonated","Zonated_Rho_VisiumPV_vs_LFC","Zonated_P","Mean_LFC_Zone1","Mean_LFC_Zone3","MWU_Zone1_vs_Zone3_P","DEG_Z1_Up","DEG_Z1_Down","DEG_Z3_Up","DEG_Z3_Down","DEG_Z1_vs_Z3_UpDown_Fisher_P"]].to_string(index=False))

# ------------------------------------------------------------------------------
# 2. SPATIAL ZONATION OF ALL OVXE-PERTURBED HEPATOKINES (KW-0964)
# ------------------------------------------------------------------------------
hep = pd.read_csv(HEP_PATH)
hep["Mouse_Symbol"] = hep["Gene_Symbol"].map(lambda s: r2m.get(s, s))
# Also grab any hepatokine in Visium even if <3% spots (recompute on fly if missing from vis_df)
def query_visium_gene(mg: str) -> dict:
    if mg not in gene_to_idx:
        return {"Visium_Detected": False, "Pct_Spots": 0.0, "Spot_Spearman_rho_CVtoPV": np.nan,
                "Spot_PValue": np.nan, "Layer9_Spearman_rho": np.nan, "PV_over_CV_log2": np.nan,
                **{f"L{k+1}": np.nan for k in range(9)}}
    gi = gene_to_idx[mg]
    vec = X_all[:, gi].toarray().ravel()
    pct = 100.0 * (vec > 0).mean()
    if (vec > 0).sum() < 10:
        return {"Visium_Detected": False, "Pct_Spots": round(float(pct), 2), "Spot_Spearman_rho_CVtoPV": np.nan,
                "Spot_PValue": np.nan, "Layer9_Spearman_rho": np.nan, "PV_over_CV_log2": np.nan,
                **{f"L{k+1}": np.nan for k in range(9)}}
    pol_use = get_logo_pol(mg) if (mg in Z1_SET or mg in Z3_SET) else pol_all
    rho, pval = stats.spearmanr(vec, pol_use)
    lmeans = np.array([vec[lay_all == k].mean() for k in range(9)])
    l9_rho, _ = stats.spearmanr(np.arange(1, 10), lmeans)
    pv_cv_l2 = float(np.log2((lmeans[7:].mean() + 0.01) / (lmeans[:2].mean() + 0.01)))
    return {
        "Visium_Detected": True, "Pct_Spots": round(float(pct), 2),
        "Spot_Spearman_rho_CVtoPV": round(float(rho), 4), "Spot_PValue": float(pval),
        "Layer9_Spearman_rho": round(float(l9_rho), 4), "PV_over_CV_log2": round(pv_cv_l2, 4),
        **{f"L{k+1}": round(float(lmeans[k]), 4) for k in range(9)}
    }

hep_vis_rows = []
for _, r in hep.iterrows():
    mg = r["Mouse_Symbol"]
    vq = query_visium_gene(mg)
    # Match liver unique n=11 LFC
    l11_row = liv11[liv11["Gene_Symbol"] == r["Gene_Symbol"]]
    l11_lfc = float(l11_row["OVXE_vs_SC_lfc"].iloc[0]) if len(l11_row) else r["log2FoldChange"]
    l11_q   = float(l11_row["OVXE_vs_SC_q"].iloc[0]) if len(l11_row) else r["padj"]
    hep_vis_rows.append({
        "Gene_Symbol": r["Gene_Symbol"], "Mouse_Symbol": mg,
        "Liver_Mean_TPM": round(float(r["Liver_Mean_TPM"]), 2),
        "Liver11_OVXE_vs_SC_lfc": round(l11_lfc, 4), "Liver11_OVXE_vs_SC_q": l11_q,
        "Liver_OVXE_vs_OVXC_lfc": round(float(r["OVXE_vs_OVXC_lfc"]), 4) if pd.notna(r["OVXE_vs_OVXC_lfc"]) else np.nan,
        "OVXE_Direction": "Up" if l11_lfc > 0 else "Down",
        **vq
    })
hep_vis_df = pd.DataFrame(hep_vis_rows)
hep_vis_df["Spot_BH_q"] = bh_fdr(hep_vis_df["Spot_PValue"])
hep_vis_df.to_csv(TAB_DIR / "03b_Visium_SpatialZonation_of_OVXE_Hepatokines.csv", index=False)

det_h = hep_vis_df[hep_vis_df["Visium_Detected"] & (hep_vis_df["Pct_Spots"] >= 3.0)]
up_h  = det_h[det_h["OVXE_Direction"] == "Up"]
dn_h  = det_h[det_h["OVXE_Direction"] == "Down"]
r_hl, p_hl = stats.spearmanr(det_h["Spot_Spearman_rho_CVtoPV"], det_h["Liver11_OVXE_vs_SC_lfc"])
_, p_h_mwu = stats.mannwhitneyu(up_h["Spot_Spearman_rho_CVtoPV"], dn_h["Spot_Spearman_rho_CVtoPV"])
print(f"\n=== 03b: HEPATOKINES SPATIAL ZONATION (n={len(det_h)} detected >=3% spots: {len(up_h)} Up vs {len(dn_h)} Down) ===")
print(f"Spearman(Visium CV->PV rho, Liver OVXE/SC LFC) = {r_hl:+.4f}, P = {p_hl:.4g}")
print(f"Up Hepatokines median CV->PV rho = {up_h['Spot_Spearman_rho_CVtoPV'].median():+.4f} vs Down = {dn_h['Spot_Spearman_rho_CVtoPV'].median():+.4f} (MWU P = {p_h_mwu:.4g})")
print(hep_vis_df[hep_vis_df["Gene_Symbol"].isin(["Ahsg","Apoe","Enpp2","Spp1","Gdf2","Agt","Ctgf","Fstl1","Nucb2","Gas6","Manf","Prg4","Fgf21","Angptl4","Inhba","Igfbp2","Serpinc1","Alb"])][["Gene_Symbol","Liver11_OVXE_vs_SC_lfc","Pct_Spots","Spot_Spearman_rho_CVtoPV","Spot_BH_q","Layer9_Spearman_rho","PV_over_CV_log2"]].to_string(index=False))

# ------------------------------------------------------------------------------
# 3. SPATIAL ZONATION OF CURATED MECHANISTIC FAMILIES (Receptors, Sulfur, Lipid, GR, GH-STAT5)
# ------------------------------------------------------------------------------
SPATIAL_FAMILIES = {
    "01_vWAT_Adipokine_Lipid_Receptors": [
        "Adipor1", "Adipor2", "Agtr1a", "Tlr4", "Cap1", "Lrp1", "Vldlr", "Ldlr", "Cd36", "Itgb1", "Itgav"
    ],
    "02_Bone_TA_Secretome_Receptors": [
        "Itgav", "Itgb3", "Itgb5", "Notch1", "Notch2", "Notch3", "Bmpr1a", "Bmpr2", "Acvr1",
        "Insr", "Igf1r", "Lrp5", "Lrp6", "Fzd1", "Ddr2", "Nrp1", "Plxnd1", "Npr2", "Npr3"
    ],
    "03_Systemic_Hormone_Receptors": [
        "Ghr", "Lifr", "Prlr", "Klb", "Fgfr4", "Nr3c1", "Esr1", "Lepr", "Ppara", "Rxra", "Hnf4a"
    ],
    "04_Serine_Transsulfuration_GSH": [
        "Sds", "Phgdh", "Psat1", "Psph", "Shmt1", "Shmt2", "Mat1a", "Ahcy", "Bhmt",
        "Cbs", "Cth", "Cdo1", "Csad", "Gclc", "Gclm", "Gss", "Gsr", "Slc7a11"
    ],
    "05_Lipid_Redistribution_Liver": [
        "Vldlr", "Srebf1", "Fasn", "Acaca", "Acly", "Elovl6", "Scd", "Pdk4",
        "Angptl4", "Cd36", "Fgf21", "Mttp", "Apob", "Cpt1a", "Hmgcs2", "Slc22a5"
    ],
    "06_GR_and_GH_STAT5_Targets": [
        "Fkbp5", "Tsc22d3", "Zbtb16", "Hsd11b1", "Klf15", "Sgk1", "Pck1", "G6pc",
        "Socs2", "Cish", "Stat5a", "Stat5b", "Igf1", "Igfals"
    ],
    "07_Key_Hepatokines_Focus": [
        "Ahsg", "Apoe", "Enpp2", "Spp1", "Gdf2", "Agt", "Ctgf", "Nucb2", "Gas6", "Manf", "Prg4", "Fgf21", "Angptl4", "Inhba"
    ]
}

fam_rows = []
for fname, rgenes in SPATIAL_FAMILIES.items():
    for rg in rgenes:
        mg = r2m.get(rg, rg)
        vq = query_visium_gene(mg)
        l11_row = liv11[liv11["Gene_Symbol"] == rg]
        lfc_oe  = float(l11_row["OVXE_vs_SC_lfc"].iloc[0])   if len(l11_row) else np.nan
        q_oe    = float(l11_row["OVXE_vs_SC_q"].iloc[0])     if len(l11_row) else np.nan
        lfc_ooc = float(l11_row["OVXE_vs_OVXC_lfc"].iloc[0]) if len(l11_row) else np.nan
        fam_rows.append({
            "Family": fname, "Rat_Symbol": rg, "Mouse_Symbol": mg,
            "Liver11_OVXE_vs_SC_lfc": round(lfc_oe, 4) if np.isfinite(lfc_oe) else np.nan,
            "Liver11_OVXE_vs_SC_q": q_oe,
            "Liver11_OVXE_vs_OVXC_lfc": round(lfc_ooc, 4) if np.isfinite(lfc_ooc) else np.nan,
            **vq
        })

fam_df = pd.DataFrame(fam_rows)
fam_df["Spot_BH_q"] = bh_fdr(fam_df["Spot_PValue"])
fam_df.to_csv(TAB_DIR / "03c_Visium_SpatialZonation_Receptors_Sulfur_Lipid_Modules.csv", index=False)

# Summarize each family's net spatial bias (median CV->PV rho & Wilcoxon signed-rank P vs 0)
fsum = []
for fname, grp in fam_df.groupby("Family"):
    det = grp[grp["Visium_Detected"] & (grp["Pct_Spots"] >= 1.0)]
    rhos = det["Spot_Spearman_rho_CVtoPV"].dropna().to_numpy()
    if len(rhos) >= 5:
        _, wp = stats.wilcoxon(rhos)
    else:
        wp = np.nan
    fsum.append({
        "Family": fname, "N_Total": len(grp), "N_Detected_ge1pct": len(det),
        "N_PV_Biased_rho_gt_0.05": int((rhos > 0.05).sum()),
        "N_CV_Biased_rho_lt_m0.05": int((rhos < -0.05).sum()),
        "Median_CVtoPV_rho": round(float(np.median(rhos)), 4) if len(rhos) else np.nan,
        "Mean_CVtoPV_rho": round(float(np.mean(rhos)), 4) if len(rhos) else np.nan,
        "Wilcoxon_vs_0_P": wp,
        "Top_PV_Genes": ", ".join(det.sort_values("Spot_Spearman_rho_CVtoPV", ascending=False)["Rat_Symbol"].head(4).tolist()),
        "Top_CV_Genes": ", ".join(det.sort_values("Spot_Spearman_rho_CVtoPV", ascending=True)["Rat_Symbol"].head(4).tolist()),
    })
fsum_df = pd.DataFrame(fsum)
fsum_df.to_csv(TAB_DIR / "03d_Visium_FamilyLevel_SpatialZonation_Summary.csv", index=False)
print("\n=== 03d: FAMILY-LEVEL VISIUM SPATIAL ZONATION SUMMARY ===")
print(fsum_df[["Family","N_Detected_ge1pct","N_PV_Biased_rho_gt_0.05","N_CV_Biased_rho_lt_m0.05","Median_CVtoPV_rho","Wilcoxon_vs_0_P","Top_PV_Genes"]].to_string(index=False))
