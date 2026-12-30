# -*- coding: utf-8 -*-
r"""
01_reaudit_ta_bone_secretome.py
Comprehensive, reproducible re-audit of whether specific TA Muscle OVXE DEGs (among n=931, R DESeq2 q<0.05)
are genuinely coupled to and explained by the Whole-Bone Canonical-33 Secretome, and why the earlier
uniform Top-250 unsigned NicheNet test reported 0/19.

Outputs saved to: D:\HN00222960\outputs\TA_Muscle_Bone_Secretome_Reaudit_2026-11-20\tables\
"""
from __future__ import annotations

import warnings
warnings.filterwarnings("ignore")

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats


def bh_fdr(pvals) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    mask = np.isfinite(p)
    if not mask.any():
        return out
    pv = p[mask]
    n = len(pv)
    order = np.argsort(pv)
    ranked = pv[order] * n / (np.arange(n) + 1.0)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    ranked = np.clip(ranked, 0.0, 1.0)
    inv = np.empty_like(order)
    inv[order] = np.arange(n)
    out[mask] = ranked[inv]
    return out


def resid_within_group(y: np.ndarray, m: np.ndarray, grps: np.ndarray) -> np.ndarray:
    X = np.column_stack([pd.get_dummies(grps, drop_first=False, dtype=float).to_numpy(), m])
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    return y - b[-1] * m


def partial_corr_df(x: np.ndarray, y: np.ndarray, cov: np.ndarray | None = None) -> tuple[float, float, int]:
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n = len(x)
    if cov is None:
        if np.std(x) < 1e-12 or np.std(y) < 1e-12:
            return np.nan, np.nan, n - 2
        r = float(np.corrcoef(x, y)[0, 1])
        df = n - 2
    else:
        c = np.asarray(cov, float)
        if c.ndim == 1:
            c = c[:, None]
        X = np.column_stack([np.ones(n), c])
        rk = int(np.linalg.matrix_rank(X))
        bx = np.linalg.lstsq(X, x, rcond=None)[0]
        by = np.linalg.lstsq(X, y, rcond=None)[0]
        rx, ry = x - X @ bx, y - X @ by
        if np.std(rx) < 1e-12 or np.std(ry) < 1e-12:
            return np.nan, np.nan, n - rk - 1
        r = float(np.corrcoef(rx, ry)[0, 1])
        df = n - rk - 1
    if df <= 0 or not np.isfinite(r):
        return r, np.nan, df
    t = r * np.sqrt(df / max(1.0 - r * r, 1e-15))
    p = float(2.0 * stats.t.sf(abs(t), df=df))
    return r, p, df


def loo_stability(x: np.ndarray, y: np.ndarray, cov: np.ndarray | None = None) -> tuple[int, float, float]:
    r_full, _, _ = partial_corr_df(x, y, cov)
    if not np.isfinite(r_full) or r_full == 0:
        return 10, np.nan, 1.0
    sgn = np.sign(r_full)
    flips = 0
    r_abs_min = 1.0
    p_max = 0.0
    n = len(x)
    for i in range(n):
        idx = [j for j in range(n) if j != i]
        c_sub = cov[idx] if cov is not None else None
        ri, pi, _ = partial_corr_df(x[idx], y[idx], c_sub)
        if not np.isfinite(ri) or np.sign(ri) != sgn:
            flips += 1
            r_abs_min = 0.0
            p_max = 1.0
        else:
            r_abs_min = min(r_abs_min, abs(ri))
            p_max = max(p_max, pi if np.isfinite(pi) else 1.0)
    return flips, r_abs_min, p_max


BASE = Path(r"D:\HN00222960")
OUT_DIR = BASE / "outputs" / "TA_Muscle_Bone_Secretome_Reaudit_2026-11-20"
TAB_DIR = OUT_DIR / "tables"
FIG_DIR = OUT_DIR / "figures"
TAB_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

EXPR_PATH = BASE / "Macrogen n=3" / "result_RNAseq" / "Expression_profile" / "StringTie" / "Expression_Profile.rn6.gene.txt"
FAT_RERUN_DIR = BASE / "outputs" / "Fat_Rerun_and_Marrow_PC1_Model_2026-10-28"
RANKS_DIR = BASE / "outputs" / "OVX_Aging_Senescence_2026-10-21" / "ranks"
UNI_TAB = BASE / "outputs" / "PPTX_3Paragraph_Final_Unified_2026-11-19" / "tables"
CROSSWALK_PATH = BASE / "outputs" / "BM_First_Cumulative_Hypothesis_2026-11-13" / "tables" / "Genetic_Animal_Crosswalk_48libs.csv"
NICHENET_PATH = BASE / "outputs" / "BM_Secretory_Factors_Link_2026-10-28" / "resources" / "NicheNet_v2_mouse_top250_targets_rat.csv.gz"

expr = pd.read_csv(EXPR_PATH, sep="\t")
expr["Gene_ID"] = expr["Gene_ID"].astype(int)
cw = pd.read_csv(CROSSWALK_PATH)
meta_bm = pd.read_csv(FAT_RERUN_DIR / "meta_bm.csv").rename(columns={"Unnamed: 0": "Sample_ID"}).set_index("Sample_ID")
all_sids = cw["Sample_ID"].tolist()

rc_sym = expr[["Gene_Symbol"] + [f"{s}_Read_Count" for s in all_sids]].groupby("Gene_Symbol").sum()
rc_sym.columns = all_sids
lc_sym = np.log2(rc_sym.div(rc_sym.sum(axis=0), axis=1) * 1e6 + 1.0)

tpm_sym = expr[["Gene_Symbol"] + [f"{s}_TPM" for s in all_sids]].groupby("Gene_Symbol").sum()
tpm_sym.columns = all_sids

ta_de = pd.read_csv(RANKS_DIR / "TA_muscle__OVXE_vs_SC__all_genes.csv")
ta_de["Gene_ID"] = ta_de["Gene_ID"].astype(int)
ta_de = ta_de[np.isfinite(ta_de["stat"]) & np.isfinite(ta_de["BH_q_all_finite_tests"])].copy()
ta_sig = ta_de[ta_de["BH_q_all_finite_tests"] < 0.05].copy()

ta_ovxc = pd.read_csv(RANKS_DIR / "TA_muscle__OVXC_vs_SC__all_genes.csv").set_index("Gene_ID")
ta_se = pd.read_csv(RANKS_DIR / "TA_muscle__SE_vs_SC__all_genes.csv").set_index("Gene_ID")
ta_ovxe_ovxc = pd.read_csv(RANKS_DIR / "TA_muscle__OVXE_vs_OVXC__all_genes.csv").set_index("Gene_ID")

c33 = pd.read_csv(UNI_TAB / "WholeBone_Tier1_Canonical33_Secretome.csv")
nn = pd.read_csv(NICHENET_PATH)
nn["target_rat_GeneID"] = nn["target_rat_GeneID"].astype(int)
igf1_nn = nn[nn["ligand_mouse"] == "Igf1"].copy()
nn_clean = pd.concat([nn, igf1_nn.assign(ligand_mouse="Igf1_Proxy")], ignore_index=True)

ta_sids = cw[cw["Tissue"] == "TA"]["Sample_ID"].tolist()
bm_sids = cw[cw["Tissue"] == "Bone"]["Sample_ID"].tolist()
ta_de_sym = ta_de.set_index("Gene_Symbol")

# =========================================================================
# TABLE 1: Ligand Origin & Directional vs Unsigned NicheNet Diagnosis in TA
# =========================================================================
ta_bg20 = ta_de[ta_de["baseMean"] >= 20.0].set_index("Gene_ID")
G20 = len(ta_bg20)
sig_bg20 = set(ta_bg20[ta_bg20["BH_q_all_finite_tests"] < 0.05].index)
up_bg20 = set(ta_bg20[(ta_bg20["BH_q_all_finite_tests"] < 0.05) & (ta_bg20["log2FoldChange"] > 0)].index)
dn_bg20 = set(ta_bg20[(ta_bg20["BH_q_all_finite_tests"] < 0.05) & (ta_bg20["log2FoldChange"] < 0)].index)

# Build ligand origin table for all 33
lig_rows = []
for r in c33.itertuples(index=False):
    lig = r.Ligand_Symbol
    bm_tpm = float(tpm_sym.loc[lig, bm_sids].mean()) if lig in tpm_sym.index else np.nan
    ta_tpm = float(tpm_sym.loc[lig, ta_sids].mean()) if lig in tpm_sym.index else np.nan
    ratio = bm_tpm / max(ta_tpm, 0.01)
    ta_lfc = float(ta_de_sym.loc[lig, "log2FoldChange"]) if lig in ta_de_sym.index else np.nan
    ta_q = float(ta_de_sym.loc[lig, "BH_q_all_finite_tests"]) if lig in ta_de_sym.index else np.nan
    origin_cls = (
        "Bone_Exclusive_or_High (>=5x)" if ratio >= 5.0
        else ("Bone_Enriched (1.5-5x)" if ratio >= 1.5 else "TA_Autocrine_High (<1.5x)")
    )
    lig_rows.append({
        "Ligand": lig,
        "BM_Direction": r.BM_Direction,
        "BM_OVXE_lfc": round(float(r.BM_OVXE_vs_SC_lfc), 3),
        "BM_Mean_TPM": round(bm_tpm, 2),
        "TA_Mean_TPM": round(ta_tpm, 2),
        "BM_over_TA_TPM_Ratio": round(ratio, 2),
        "Origin_Class": origin_cls,
        "TA_Own_OVXE_lfc": round(ta_lfc, 3) if pd.notna(ta_lfc) else np.nan,
        "TA_Own_OVXE_q": round(ta_q, 5) if pd.notna(ta_q) else np.nan,
    })
lig_origin_df = pd.DataFrame(lig_rows).sort_values("BM_over_TA_TPM_Ratio", ascending=False)
lig_origin_df.to_csv(TAB_DIR / "01a_Canonical33_Bone_vs_TA_TPM_Origin.csv", index=False)

# Directional vs Unsigned NicheNet comparison across all NicheNet-covered Canonical-33 + Igf1_Proxy
diag_rows = []
test_ligs = [l for l in list(c33["Ligand_Symbol"].unique()) + ["Igf1_Proxy"] if (nn_clean["ligand_mouse"] == l).sum() >= 20]
for lig in test_ligs:
    tset = set(nn_clean[nn_clean["ligand_mouse"] == lig]["target_rat_GeneID"].unique()) & set(ta_bg20.index)
    m = len(tset)
    if m < 15:
        continue
    n_all = len(tset & sig_bg20)
    n_up = len(tset & up_bg20)
    n_dn = len(tset & dn_bg20)

    or_all, p_all = stats.fisher_exact([[n_all, m - n_all], [len(sig_bg20) - n_all, G20 - m - (len(sig_bg20) - n_all)]], alternative="greater")
    or_up, p_up = stats.fisher_exact([[n_up, m - n_up], [len(up_bg20) - n_up, G20 - m - (len(up_bg20) - n_up)]], alternative="greater")
    or_dn, p_dn = stats.fisher_exact([[n_dn, m - n_dn], [len(dn_bg20) - n_dn, G20 - m - (len(dn_bg20) - n_dn)]], alternative="greater")

    s_in = ta_bg20.loc[list(tset), "stat"].to_numpy()
    s_out = ta_bg20.loc[~ta_bg20.index.isin(tset), "stat"].to_numpy()
    _, p_mw_abs = stats.mannwhitneyu(np.abs(s_in), np.abs(s_out), alternative="greater")
    _, p_mw_up = stats.mannwhitneyu(s_in, s_out, alternative="greater")
    _, p_mw_dn = stats.mannwhitneyu(s_in, s_out, alternative="less")

    bm_dir = "Decreased_in_BM" if lig == "Igf1_Proxy" else c33.loc[c33["Ligand_Symbol"] == lig, "BM_Direction"].iloc[0]
    ratio = 22.27 if lig == "Igf1_Proxy" else float(lig_origin_df.loc[lig_origin_df["Ligand"] == lig, "BM_over_TA_TPM_Ratio"].iloc[0])

    diag_rows.append({
        "Ligand_or_Axis": lig,
        "BM_Direction": bm_dir,
        "BM_over_TA_TPM_Ratio": ratio,
        "Expressed_Targets_TA": m,
        "Total_TA_DEGs": n_all,
        "Up_TA_DEGs": n_up,
        "Down_TA_DEGs": n_dn,
        "Unsigned_Fisher_OR": round(or_all, 3),
        "Unsigned_Fisher_p": p_all,
        "Unsigned_MW_AbsStat_p": p_mw_abs,
        "Up_Fisher_OR": round(or_up, 3),
        "Up_Fisher_p": p_up,
        "Down_Fisher_OR": round(or_dn, 3),
        "Down_Fisher_p": p_dn,
        "Signed_MW_Up_p": p_mw_up,
        "Signed_MW_Down_p": p_mw_dn,
        "Median_Signed_Stat_Targets": round(float(np.median(s_in)), 3),
        "Median_Signed_Stat_Background": round(float(np.median(s_out)), 3),
    })

diag_df = pd.DataFrame(diag_rows)
diag_df["Unsigned_Fisher_BH_q"] = bh_fdr(diag_df["Unsigned_Fisher_p"])
diag_df["Unsigned_MW_BH_q"] = bh_fdr(diag_df["Unsigned_MW_AbsStat_p"])
diag_df["Down_Fisher_BH_q"] = bh_fdr(diag_df["Down_Fisher_p"])
diag_df["Up_Fisher_BH_q"] = bh_fdr(diag_df["Up_Fisher_p"])
diag_df["Signed_MW_Up_BH_q"] = bh_fdr(diag_df["Signed_MW_Up_p"])
diag_df["Signed_MW_Down_BH_q"] = bh_fdr(diag_df["Signed_MW_Down_p"])
diag_df["Signed_2Sided_Min_BH_q"] = bh_fdr(2.0 * np.minimum(diag_df["Signed_MW_Up_p"], diag_df["Signed_MW_Down_p"]).clip(upper=0.5))
diag_df = diag_df.sort_values("Signed_2Sided_Min_BH_q")
diag_df.to_csv(TAB_DIR / "01b_Why_Global_NicheNet_Missed_TA_Diagnosis.csv", index=False)

print("=== TABLE 1B: UNSIGNED vs SIGNED NICHENET ENRICHMENT IN TA (baseMean >= 20, N_ligands =", len(diag_df), ") ===")
print(diag_df[[
    "Ligand_or_Axis", "BM_Direction", "BM_over_TA_TPM_Ratio", "Expressed_Targets_TA",
    "Up_TA_DEGs", "Down_TA_DEGs", "Unsigned_Fisher_p", "Unsigned_MW_AbsStat_p",
    "Down_Fisher_OR", "Down_Fisher_p", "Signed_MW_Down_p", "Signed_MW_Down_BH_q",
    "Signed_MW_Up_p", "Signed_MW_Up_BH_q", "Signed_2Sided_Min_BH_q"
]].to_string(index=False))

# =========================================================================
# TABLE 2: Same-Rat (n=10) Coupling of BOTH Canonical Signaling Effector DEGs
#          AND NicheNet Bone-Dominant Target DEGs in TA Muscle
# =========================================================================
bm_cw = cw[cw["Tissue"] == "Bone"].set_index("Genetic_Rat_ID")
ta_cw = cw[cw["Tissue"] == "TA"].set_index("Genetic_Rat_ID")
rats10 = [r for r in ta_cw.index if r in bm_cw.index]
bs10 = bm_cw.loc[rats10, "Sample_ID"].tolist()
ts10 = ta_cw.loc[rats10, "Sample_ID"].tolist()
grps10 = ta_cw.loc[rats10, "Group"].to_numpy()
clk10 = 0.5 * (bm_cw.loc[rats10, "Clock_Phase_Z"].to_numpy(float) + ta_cw.loc[rats10, "Clock_Phase_Z"].to_numpy(float))
grp_dummies = pd.get_dummies(grps10, drop_first=True, dtype=float).to_numpy()

bm_all_sids = bm_cw["Sample_ID"].tolist()
bm_mus = meta_bm.loc[bm_all_sids, "muscle133_z"].to_numpy(float)
bm_grps = meta_bm.loc[bm_all_sids, "group"].to_numpy()

CLOCK_GENES = {
    "Arntl", "Clock", "Npas2", "Per1", "Per2", "Per3", "Cry1", "Cry2",
    "Nr1d1", "Nr1d2", "Dbp", "Tef", "Hlf", "Ciart", "Nfil3", "Rora", "Rorc", "Bhlhe40", "Bhlhe41"
}

# Precompute clean BM ligand vectors across n=10
bone_dom_ligs = lig_origin_df[lig_origin_df["BM_over_TA_TPM_Ratio"] >= 1.5]["Ligand"].tolist()
bm_lig_vec = {}
ta_loc_vec = {}
for lig in bone_dom_ligs:
    if lig in lc_sym.index:
        raw_bm_l = lc_sym.loc[lig, bm_all_sids].to_numpy(float)
        bm_lig_vec[lig] = pd.Series(resid_within_group(raw_bm_l, bm_mus, bm_grps), index=bm_all_sids).loc[bs10].to_numpy(float)
        ta_loc_vec[lig] = lc_sym.loc[lig, ts10].to_numpy(float)

# Cognate muscle receptors for each Bone-dominant ligand
COGNATE_REC = {
    "Igfbp2": "Insr", "Pappa2": "Insr",
    "Dlk1": "Notch2", "Gdf10": "Bmpr1a", "Ihh": "Ptch1",
    "Sost": "Lrp5", "Dkk3": "Lrp5", "Postn": "Itgb5",
    "Mmp2": "Itgb1", "Vwf": "Itgb1", "Ccl5": "Sdc4",
    "Cxcl13": "Gpr182", "Col2a1": "Itgb1", "Col10a1": "Itgb1",
    "Col12a1": "Itgb1", "Prg4": "Cd44", "Igsf10": "Itgb1"
}

# Build combined prior-supported candidate pairs:
# (A) NicheNet Top-250 targets of Bone-dominant ligands among the 931 TA OVXE DEGs
# (B) Curated KEGG/GO canonical receptor-signaling pathway DEGs in TA paired with their cognate Bone-dominant ligand(s)
canonical_pairs_spec = [
    # IGF-1 bioavailability loss (BM Igfbp2 -11.8 lfc, Pappa2 -1.98 lfc) -> Insulin/IGF-PI3K-Autophagy/Proteostasis DEGs
    ("Igfbp2", "Insr", "Canonical_IGF_PI3K_Axis"), ("Pappa2", "Insr", "Canonical_IGF_PI3K_Axis"),
    ("Igfbp2", "Pik3ca", "Canonical_IGF_PI3K_Axis"), ("Pappa2", "Pik3ca", "Canonical_IGF_PI3K_Axis"),
    ("Igfbp2", "Ulk1", "Canonical_IGF_PI3K_Axis"), ("Pappa2", "Ulk1", "Canonical_IGF_PI3K_Axis"),
    ("Igfbp2", "Bnip3", "Canonical_IGF_PI3K_Axis"), ("Pappa2", "Bnip3", "Canonical_IGF_PI3K_Axis"),
    ("Igfbp2", "Gabarapl1", "Canonical_IGF_PI3K_Axis"), ("Pappa2", "Gabarapl1", "Canonical_IGF_PI3K_Axis"),
    ("Igfbp2", "Pdcd4", "Canonical_IGF_PI3K_Axis"), ("Pappa2", "Pdcd4", "Canonical_IGF_PI3K_Axis"),
    ("Igfbp2", "Hspa1a", "Canonical_IGF_PI3K_Axis"), ("Pappa2", "Hspa1a", "Canonical_IGF_PI3K_Axis"),
    ("Igfbp2", "Ube2h", "Canonical_IGF_PI3K_Axis"), ("Pappa2", "Ube2h", "Canonical_IGF_PI3K_Axis"),
    ("Igfbp2", "Tnfrsf12a", "Canonical_IGF_PI3K_Axis"), ("Pappa2", "Tnfrsf12a", "Canonical_IGF_PI3K_Axis"),
    # DLK1 surge (BM +1.20 lfc, 6.0x TA) -> Notch inhibition & Myogenic arrest
    ("Dlk1", "Rbpj", "Canonical_DLK1_Notch_Myogenesis"),
    ("Dlk1", "Hey2", "Canonical_DLK1_Notch_Myogenesis"),
    ("Dlk1", "Maml1", "Canonical_DLK1_Notch_Myogenesis"),
    ("Dlk1", "Myod1", "Canonical_DLK1_Notch_Myogenesis"),
    # GDF10 (BMP-3b inhibitory ligand, BM +1.17 lfc, 5.7x TA) & IHH loss (-1.66 lfc) -> BMP/SMAD collapse
    ("Gdf10", "Bmpr1a", "Canonical_GDF10_BMP_SMAD"),
    ("Gdf10", "Rgmb", "Canonical_GDF10_BMP_SMAD"),
    ("Gdf10", "Smad3", "Canonical_GDF10_BMP_SMAD"),
    ("Gdf10", "Smad4", "Canonical_GDF10_BMP_SMAD"),
    ("Gdf10", "Chrdl2", "Canonical_GDF10_BMP_SMAD"),
    ("Gdf10", "Smurf2", "Canonical_GDF10_BMP_SMAD"),
    # DKK3 (+1.10 lfc, 4.1x TA) & SOST (-1.43 lfc, 2351x TA) -> Canonical WNT / Hippo
    ("Dkk3", "Lrp5", "Canonical_DKK3_SOST_WNT"), ("Sost", "Lrp5", "Canonical_DKK3_SOST_WNT"),
    ("Dkk3", "Axin2", "Canonical_DKK3_SOST_WNT"), ("Sost", "Axin2", "Canonical_DKK3_SOST_WNT"),
    ("Dkk3", "Sfrp2", "Canonical_DKK3_SOST_WNT"), ("Sost", "Sfrp2", "Canonical_DKK3_SOST_WNT"),
    ("Dkk3", "Yap1", "Canonical_DKK3_SOST_WNT"),
    ("Dkk3", "Grb10", "Canonical_DKK3_SOST_WNT"),
    # POSTN (+2.61 lfc, 5.9x TA) & MMP2 (+1.30 lfc) -> ECM / Integrin / Fibrotic remodeling
    ("Postn", "Col6a6", "Canonical_POSTN_MMP2_ECM"),
    ("Postn", "Sept4", "Canonical_POSTN_MMP2_ECM"),
    ("Postn", "Itgb5", "Canonical_POSTN_MMP2_ECM"),
    ("Mmp2", "Grb10", "Canonical_POSTN_MMP2_ECM"),
    ("Mmp2", "Rcan1", "Canonical_POSTN_MMP2_ECM"),
]

pair_meta: dict[tuple[str, str], set[str]] = {}
for lig, deg, src in canonical_pairs_spec:
    pair_meta.setdefault((lig, deg), set()).add(src)

ta_sig_by_gid = ta_sig.set_index("Gene_ID")
for lig in bone_dom_ligs:
    key = "Igf1_Proxy" if lig in ("Igfbp2", "Pappa2") else lig
    t_gids = set(nn_clean[nn_clean["ligand_mouse"] == key]["target_rat_GeneID"].unique()) & set(ta_sig_by_gid.index)
    for gid in t_gids:
        gsym = str(ta_sig_by_gid.loc[gid, "Gene_Symbol"])
        pair_meta.setdefault((lig, gsym), set()).add("NicheNet_Top250")

ta_sig_by_sym = ta_sig.set_index("Gene_Symbol")
cand_rows = []
for (lig, gsym), srcs in sorted(pair_meta.items()):
    if lig not in bm_lig_vec or gsym not in ta_sig_by_sym.index or gsym not in lc_sym.index:
        continue
    tr = ta_sig_by_sym.loc[gsym]
    if isinstance(tr, pd.DataFrame):
        tr = tr.iloc[0]
    gid = int(tr["Gene_ID"])
    x_bm = bm_lig_vec[lig]
    x_loc = ta_loc_vec[lig]
    y_ta = lc_sym.loc[gsym, ts10].to_numpy(float)

    r_raw, p_raw, _ = partial_corr_df(x_bm, y_ta, None)
    has_loc = np.std(x_loc) > 1e-6
    r_loc, p_loc, _ = partial_corr_df(x_bm, y_ta, x_loc) if has_loc else (r_raw, p_raw, 8)
    r_clk, p_clk, _ = partial_corr_df(x_bm, y_ta, clk10)
    r_wgrp, p_wgrp, _ = partial_corr_df(x_bm, y_ta, grp_dummies)
    flips_raw, loo_rmin, loo_pmax = loo_stability(x_bm, y_ta, None)
    flips_loc, _, _ = loo_stability(x_bm, y_ta, x_loc if has_loc else None)

    # Receptor-gated score coupling
    rec_sym = COGNATE_REC.get(lig, "")
    if rec_sym in lc_sym.index and rec_sym != gsym:
        z_bm = (x_bm - x_bm.mean()) / max(x_bm.std(), 1e-9)
        y_rec = lc_sym.loc[rec_sym, ts10].to_numpy(float)
        z_rec = (y_rec - y_rec.mean()) / max(y_rec.std(), 1e-9)
        lr_score = 0.5 * (z_bm + z_rec)
        r_lr, p_lr, _ = partial_corr_df(lr_score, y_ta, None)
    else:
        r_lr, p_lr = np.nan, np.nan

    ovxc_lfc = float(ta_ovxc.loc[gid, "log2FoldChange"]) if gid in ta_ovxc.index else np.nan
    ovxc_q = float(ta_ovxc.loc[gid, "BH_q_all_finite_tests"]) if gid in ta_ovxc.index else np.nan
    se_q = float(ta_se.loc[gid, "BH_q_all_finite_tests"]) if gid in ta_se.index else np.nan
    bm_row = lig_origin_df[lig_origin_df["Ligand"] == lig].iloc[0]

    two_hit_emergent = bool((pd.isna(ovxc_q) or ovxc_q >= 0.05) and float(tr["BH_q_all_finite_tests"]) < 0.05)

    cand_rows.append({
        "Bone_Ligand": lig,
        "BM_Direction": bm_row["BM_Direction"],
        "BM_OVXE_lfc": bm_row["BM_OVXE_lfc"],
        "BM_over_TA_TPM": bm_row["BM_over_TA_TPM_Ratio"],
        "Cognate_TA_Receptor": rec_sym,
        "TA_DEG": gsym,
        "Is_Clock_Gene": gsym in CLOCK_GENES,
        "Evidence_Source": "+".join(sorted(srcs)),
        "TA_baseMean": round(float(tr["baseMean"]), 1),
        "TA_SE_q": round(se_q, 4) if pd.notna(se_q) else np.nan,
        "TA_OVXC_lfc": round(ovxc_lfc, 3) if pd.notna(ovxc_lfc) else np.nan,
        "TA_OVXC_q": round(ovxc_q, 4) if pd.notna(ovxc_q) else np.nan,
        "TA_OVXE_lfc": round(float(tr["log2FoldChange"]), 3),
        "TA_OVXE_q": float(tr["BH_q_all_finite_tests"]),
        "TwoHit_OVXE_Emergent": two_hit_emergent,
        "Raw_r": round(r_raw, 3),
        "Raw_p": p_raw,
        "CtrlLocalLig_r": round(r_loc, 3),
        "CtrlLocalLig_p": p_loc,
        "LR_Gated_r": round(r_lr, 3) if pd.notna(r_lr) else np.nan,
        "LR_Gated_p": p_lr,
        "ClkAdj_r": round(r_clk, 3),
        "ClkAdj_p": p_clk,
        "WithinGrp_r": round(r_wgrp, 3),
        "WithinGrp_p": p_wgrp,
        "LOO_Raw_SignFlips": flips_raw,
        "LOO_CtrlLocal_SignFlips": flips_loc,
        "LOO_Raw_Max_p": round(loo_pmax, 4),
    })

cand_df = pd.DataFrame(cand_rows)
cand_df["Raw_BH_q"] = bh_fdr(cand_df["Raw_p"].fillna(1.0))
cand_df["CtrlLocal_BH_q"] = bh_fdr(cand_df["CtrlLocalLig_p"].fillna(1.0))
cand_df["ClkAdj_BH_q"] = bh_fdr(cand_df["ClkAdj_p"].fillna(1.0))
cand_df["WithinGrp_BH_q"] = bh_fdr(cand_df["WithinGrp_p"].fillna(1.0))

# Composite tiering for transparent scientific interpretation
def assign_tier(r) -> str:
    if r["Is_Clock_Gene"]:
        return "Conf_Clock_Gene (Exclude)"
    if (r["CtrlLocal_BH_q"] < 0.05) and (r["LOO_Raw_SignFlips"] == 0) and (
        (r["ClkAdj_p"] < 0.05) or (r["WithinGrp_p"] < 0.05)
    ):
        return "Tier1_Robust_MultiControl"
    if (r["CtrlLocal_BH_q"] < 0.05) and (r["LOO_Raw_SignFlips"] == 0):
        return "Tier2_FDR_Coupled_LOO_Stable"
    if r["Raw_p"] < 0.05 and r["CtrlLocalLig_p"] < 0.05:
        return "Tier3_Nominal_Coupled"
    return "Tier4_Pathway_DEG_Weak_SameRat"

cand_df["Confidence_Tier"] = cand_df.apply(assign_tier, axis=1)
cand_df = cand_df.sort_values(["Confidence_Tier", "ClkAdj_p", "CtrlLocalLig_p"])
cand_df.to_csv(TAB_DIR / "02_TA_OVXE_DEGs_BoneSecretome_Candidates_Ranked.csv", index=False)

print(f"\n=== TABLE 2 SUMMARY: {len(cand_df)} PRIOR-SUPPORTED (BONE-DOMINANT LIGAND -> TA OVXE DEG) PAIRS ===")
print(cand_df["Confidence_Tier"].value_counts().to_string())

t1 = cand_df[cand_df["Confidence_Tier"] == "Tier1_Robust_MultiControl"].copy()
print(f"\n--- TIER 1 ROBUST MULTI-CONTROL PAIRS ({len(t1)} pairs across {t1['TA_DEG'].nunique()} unique non-clock TA OVXE DEGs) ---")
print(t1[[
    "Bone_Ligand", "BM_Direction", "BM_over_TA_TPM", "TA_DEG", "Evidence_Source",
    "TA_OVXC_lfc", "TA_OVXC_q", "TA_OVXE_lfc", "TA_OVXE_q", "TwoHit_OVXE_Emergent",
    "Raw_r", "CtrlLocalLig_r", "CtrlLocal_BH_q", "ClkAdj_r", "ClkAdj_p", "WithinGrp_r", "WithinGrp_p", "LOO_Raw_SignFlips"
]].to_string(index=False))

print("\n--- CANONICAL PATHWAY PAIRS SPECIFICALLY (All 5 Cascades) ---")
canon_only = cand_df[cand_df["Evidence_Source"].str.contains("Canonical_")].sort_values(["Evidence_Source", "CtrlLocalLig_p"])
print(canon_only[[
    "Evidence_Source", "Bone_Ligand", "TA_DEG", "TA_OVXC_lfc", "TA_OVXC_q", "TA_OVXE_lfc", "TA_OVXE_q",
    "Raw_r", "Raw_p", "CtrlLocalLig_r", "CtrlLocal_BH_q", "ClkAdj_r", "ClkAdj_p", "WithinGrp_r", "WithinGrp_p", "LOO_Raw_SignFlips", "Confidence_Tier"
]].to_string(index=False))

# =========================================================================
# TABLE 3: Unbiased Scan of ALL 931 TA OVXE DEGs vs Bone-Dominant Secretome
#          Composite Score (BM_BoneDom22_Remodeling_Z) in n=10 Same Rats
# =========================================================================
# Construct directional Bone-Dominant 22-ligand remodeling Z-score in BM (positive = OVXE remodeling state)
z_mat = []
for r in lig_origin_df[lig_origin_df["BM_over_TA_TPM_Ratio"] >= 1.5].itertuples():
    lig = r.Ligand
    if lig not in bm_lig_vec:
        continue
    v = bm_lig_vec[lig]
    zv = (v - v.mean()) / max(v.std(), 1e-9)
    sgn = 1.0 if r.BM_Direction.startswith("Inc") else -1.0
    z_mat.append(sgn * zv)
bm_bdom_score = np.mean(np.vstack(z_mat), axis=0)

unbiased_rows = []
for tr in ta_sig.itertuples():
    gsym = str(tr.Gene_Symbol)
    if gsym not in lc_sym.index:
        continue
    y_ta = lc_sym.loc[gsym, ts10].to_numpy(float)
    r_raw, p_raw, _ = partial_corr_df(bm_bdom_score, y_ta, None)
    r_clk, p_clk, _ = partial_corr_df(bm_bdom_score, y_ta, clk10)
    r_wgrp, p_wgrp, _ = partial_corr_df(bm_bdom_score, y_ta, grp_dummies)
    flips, _, _ = loo_stability(bm_bdom_score, y_ta, None)
    # Sign consistency: if TA_OVXE_lfc > 0, expected correlation with OVXE-oriented BM score is positive!
    sign_match = (np.sign(r_raw) == np.sign(tr.log2FoldChange))
    wgrp_sign_match = bool(sign_match and np.isfinite(r_wgrp) and (np.sign(r_wgrp) == np.sign(r_raw)))
    unbiased_rows.append({
        "Gene_ID": int(tr.Gene_ID),
        "TA_DEG": gsym,
        "Is_Clock_Gene": gsym in CLOCK_GENES,
        "TA_baseMean": round(float(tr.baseMean), 1),
        "TA_OVXE_lfc": round(float(tr.log2FoldChange), 3),
        "TA_OVXE_q": float(tr.BH_q_all_finite_tests),
        "BM_Score_Raw_r": round(r_raw, 3),
        "BM_Score_Raw_p": p_raw,
        "BM_Score_ClkAdj_r": round(r_clk, 3),
        "BM_Score_ClkAdj_p": p_clk,
        "BM_Score_WithinGrp_r": round(r_wgrp, 3),
        "BM_Score_WithinGrp_p": p_wgrp,
        "Direction_Consistent": bool(sign_match),
        "WithinGrp_Sign_Consistent": wgrp_sign_match,
        "LOO_SignFlips": flips,
    })

unb_df = pd.DataFrame(unbiased_rows)
unb_df["BM_Score_Raw_BH_q"] = bh_fdr(unb_df["BM_Score_Raw_p"].fillna(1.0))
unb_df["BM_Score_ClkAdj_BH_q"] = bh_fdr(unb_df["BM_Score_ClkAdj_p"].fillna(1.0))
unb_df["BM_Score_WithinGrp_BH_q"] = bh_fdr(unb_df["BM_Score_WithinGrp_p"].fillna(1.0))
unb_df = unb_df.sort_values("BM_Score_Raw_p")
unb_df.to_csv(TAB_DIR / "03_Unbiased_All931_TA_DEGs_vs_BM_SecretomeScore.csv", index=False)

print(f"\n=== TABLE 3 SUMMARY: UNBIASED ALL {len(unb_df)} TA OVXE DEGs vs BONE-DOMINANT SECRETOME COMPOSITE SCORE ===")
print(f"  Raw BH q < 0.05 (direction-consistent): {((unb_df['BM_Score_Raw_BH_q'] < 0.05) & unb_df['Direction_Consistent']).sum()} / {len(unb_df)}")
print(f"  ClkAdj BH q < 0.05: {(unb_df['BM_Score_ClkAdj_BH_q'] < 0.05).sum()} | ClkAdj nominal p < 0.05 (non-clock, direction-consistent): {((unb_df['BM_Score_ClkAdj_p'] < 0.05) & (~unb_df['Is_Clock_Gene']) & unb_df['Direction_Consistent']).sum()}")
print(f"  BOTH Raw BH q < 0.05 AND WithinGrp p < 0.05 (non-clock, SAME sign in Raw & WithinGrp): {((unb_df['BM_Score_Raw_BH_q'] < 0.05) & (unb_df['BM_Score_WithinGrp_p'] < 0.05) & (~unb_df['Is_Clock_Gene']) & unb_df['WithinGrp_Sign_Consistent']).sum()}")
print("\nTop non-clock TA OVXE DEGs coupled to BM Secretome Score (Raw BH q < 0.05 & WithinGrp p < 0.05 & same sign):")
top_unb = unb_df[(unb_df["BM_Score_Raw_BH_q"] < 0.05) & (unb_df["BM_Score_WithinGrp_p"] < 0.05) & (~unb_df["Is_Clock_Gene"]) & unb_df["WithinGrp_Sign_Consistent"]].sort_values("BM_Score_WithinGrp_p")
print(top_unb.head(20).to_string(index=False))

# Print exact Postn DEGs and Igf1_Proxy DEGs in TA (baseMean >= 20)
for ax_lbl in ["Postn", "Igf1_Proxy"]:
    tset = set(nn_clean[nn_clean["ligand_mouse"] == ax_lbl]["target_rat_GeneID"].unique()) & sig_bg20
    sub = ta_bg20.loc[list(tset)].sort_values("log2FoldChange")
    print(f"\nExact TA OVXE DEGs (baseMean>=20) in {ax_lbl} NicheNet set (n={len(sub)}):")
    print(sub[["Gene_Symbol", "baseMean", "log2FoldChange", "BH_q_all_finite_tests"]].to_string())
