# -*- coding: utf-8 -*-
r"""
01_pillar1_liver_bone_secretome_reaudit.py
Pillar 1: Liver-dedicated Whole-Bone Secretome Re-Audit (matching & extending TA_Muscle_Bone_Secretome_Reaudit):
  - Table 01a: Canonical-33 Whole-Bone vs Liver TPM Origin Audit (28 bone-enriched vs 5 liver-expressed + Liver DE status)
  - Table 01b: Signed vs Unsigned NicheNet + Camera VIF-adjusted Enrichment across 4 Liver contrasts:
               Liver_primary OVXE_vs_SC, Liver_clean10 OVXE_vs_SC, Liver_primary OVXE_vs_OVXC (2nd hit), Liver_primary OVXC_vs_SC
               + Cross-platform check in R21_Liver_OVXC vs SC
  - Table 01c: Same-Rat (n=9 SNP-matched Bone <-> Liver) Muscle-Carryover-Adjusted BM Residual Partial Correlations
               (Raw, CtrlLocal, ClkAdj, LocClk, WithinGrp, LOO sign-flips) on 6 Leave-LR-Out Liver Functional Modules
  - Table 01d: Gene-Level Same-Rat (n=9) Bone-Secretome <-> Liver OVXE DEGs (NicheNet + Canonical Receptor Cascade,
               controlling for Local Liver Ligand + Clock + WithinGrp + LOO stability)
  - Table 01e: GO/KEGG/Reactome ORA on Bone-Secretome-Coupled Liver OVXE DEGs (using local frozen Rat GMTs)

Output dir: D:\HN00222960\outputs\WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04\tables\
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
    """Remove muscle carryover slope estimated within treatment groups, preserving treatment effect."""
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


def loo_stability(x: np.ndarray, y: np.ndarray, cov: np.ndarray | None = None) -> tuple[int, float]:
    r_full, _, _ = partial_corr_df(x, y, cov)
    if not np.isfinite(r_full) or r_full == 0:
        return len(x), np.nan
    sgn = np.sign(r_full)
    flips = 0
    r_abs_min = 1.0
    n = len(x)
    for i in range(n):
        idx = [j for j in range(n) if j != i]
        c_sub = cov[idx] if cov is not None else None
        ri, _, _ = partial_corr_df(x[idx], y[idx], c_sub)
        if not np.isfinite(ri) or np.sign(ri) != sgn:
            flips += 1
            r_abs_min = 0.0
        else:
            r_abs_min = min(r_abs_min, abs(ri))
    return flips, r_abs_min


def camera_vif_test(expr_mat: pd.DataFrame, group_labels: np.ndarray, target_ids: list[int], stat_series: pd.Series) -> tuple[float, float, float, float]:
    """
    Wu & Smyth (2012) Camera-style inter-gene correlation VIF adjustment on Liver expression matrix.
    Computes mean pairwise residual correlation rho_bar within target_ids across treatment-residualized expression,
    VIF = 1 + (m - 1) * max(rho_bar, 0), and VIF-adjusted two-sample t-statistic comparing target_ids vs background stat.
    """
    common = [g for g in target_ids if g in expr_mat.index and g in stat_series.index]
    m = len(common)
    if m < 10:
        return np.nan, np.nan, np.nan, np.nan
    # Residualize gene expression on group dummies
    Y = expr_mat.loc[common].to_numpy(dtype=float)  # (m, n_samples)
    X = pd.get_dummies(group_labels, drop_first=False, dtype=float).to_numpy()  # (n_samples, k)
    df_res = Y.shape[1] - X.shape[1]
    # residuals = Y - Y @ X @ (X^T X)^-1 X^T
    P = X @ np.linalg.pinv(X)
    R = Y - Y @ P.T
    # Normalize each gene row to unit norm
    norms = np.linalg.norm(R, axis=1, keepdims=True)
    valid = (norms[:, 0] > 1e-10)
    R = R[valid] / norms[valid]
    mv = R.shape[0]
    if mv < 5:
        return np.nan, np.nan, np.nan, np.nan
    # Mean off-diagonal correlation using fast identity: sum(R @ R^T) = ||sum(R, axis=0)||^2
    sum_corr = float(np.sum(np.sum(R, axis=0) ** 2) - mv)
    rho_bar = sum_corr / (mv * (mv - 1))
    vif = 1.0 + (mv - 1.0) * max(rho_bar, 0.0)

    # Compare Wald stat in set vs background
    s_in = stat_series.loc[common].to_numpy(dtype=float)
    bg_mask = ~stat_series.index.isin(common)
    s_out = stat_series.loc[bg_mask].to_numpy(dtype=float)
    m1, m2 = len(s_in), len(s_out)
    delta = float(np.mean(s_in) - np.mean(s_out))
    s_pool2 = ((m1 - 1) * np.var(s_in, ddof=1) + (m2 - 1) * np.var(s_out, ddof=1)) / (m1 + m2 - 2)
    se_cam = np.sqrt(s_pool2 * (vif / m1 + 1.0 / m2))
    t_cam = delta / max(se_cam, 1e-12)
    # Camera df = n_samples - n_groups (Wu & Smyth 2012)
    p_cam = float(2.0 * stats.t.sf(abs(t_cam), df=max(df_res, 1)))
    return rho_bar, vif, t_cam, p_cam


# Paths
BASE = Path(r"D:\HN00222960")
OUT_DIR = BASE / "outputs" / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04"
TAB_DIR = OUT_DIR / "tables"
TAB_DIR.mkdir(parents=True, exist_ok=True)

EXPR_PATH = BASE / "Macrogen n=3" / "result_RNAseq" / "Expression_profile" / "StringTie" / "Expression_Profile.rn6.gene.txt"
FAT_RERUN_DIR = BASE / "outputs" / "Fat_Rerun_and_Marrow_PC1_Model_2026-10-28"
UNI_TAB = BASE / "outputs" / "PPTX_3Paragraph_Final_Unified_2026-11-19" / "tables"
CROSSWALK_PATH = BASE / "outputs" / "BM_First_Cumulative_Hypothesis_2026-11-13" / "tables" / "Genetic_Animal_Crosswalk_48libs.csv"
NICHENET_PATH = BASE / "outputs" / "BM_Secretory_Factors_Link_2026-10-28" / "resources" / "NicheNet_v2_mouse_top250_targets_rat.csv.gz"
LIV_PKG = BASE / "outputs" / "Liver_Complete_Data_and_Analysis_Package_2026-11-26"
R21_NORM_PATH = BASE / "outputs" / "R21FNQ0722_40Tissue_Alignment_Quant_SNP_2026-12-01" / "quantification" / "R21FNQ0722_40samples_PerTissue_DESeq2_NormCounts.tsv"

print("Loading expression matrices and Liver DE package...")
expr = pd.read_csv(EXPR_PATH, sep="\t")
expr["Gene_ID"] = expr["Gene_ID"].astype(int)
cw = pd.read_csv(CROSSWALK_PATH)
meta_bm = pd.read_csv(FAT_RERUN_DIR / "meta_bm.csv").rename(columns={"Unnamed: 0": "Sample_ID"}).set_index("Sample_ID")
meta_liv = pd.read_csv(LIV_PKG / "01_Expression_Matrices" / "Liver_12samples_sample_metadata.csv")
all_sids = cw["Sample_ID"].tolist()

rc_sym = expr[["Gene_Symbol"] + [f"{s}_Read_Count" for s in all_sids]].groupby("Gene_Symbol").sum()
rc_sym.columns = all_sids
lc_sym = np.log2(rc_sym.div(rc_sym.sum(axis=0), axis=1) * 1e6 + 1.0)

tpm_sym = expr[["Gene_Symbol"] + [f"{s}_TPM" for s in all_sids]].groupby("Gene_Symbol").sum()
tpm_sym.columns = all_sids

liv_lcpm_id = pd.read_csv(LIV_PKG / "01_Expression_Matrices" / "Liver_12samples_edgeR_TMM_logCPM.csv").set_index("Gene_ID")
liv_sids = [f"Liver-{i}" for i in range(1, 13)]
liv_sids_c10 = [s for s in liv_sids if s not in ("Liver-7", "Liver-8")]
bm_sids = cw[cw["Tissue"] == "Bone"]["Sample_ID"].tolist()

liv_de_files = {
    "Primary_OVXE_vs_SC": LIV_PKG / "04_Differential_Expression_AllGenes" / "Liver_primary_n12" / "full_all37991" / "Liver_primary__OVXE_vs_SC_all37991.csv",
    "Clean10_OVXE_vs_SC": LIV_PKG / "04_Differential_Expression_AllGenes" / "Liver_clean10_noLiver78" / "Liver_clean10_primary__OVXE_vs_SC.csv.gz",
    "Primary_OVXE_vs_OVXC": LIV_PKG / "04_Differential_Expression_AllGenes" / "Liver_primary_n12" / "full_all37991" / "Liver_primary__OVXE_vs_OVXC_all37991.csv",
    "Primary_OVXC_vs_SC": LIV_PKG / "04_Differential_Expression_AllGenes" / "Liver_primary_n12" / "full_all37991" / "Liver_primary__OVXC_vs_SC_all37991.csv",
    "Primary_SE_vs_SC": LIV_PKG / "04_Differential_Expression_AllGenes" / "Liver_primary_n12" / "full_all37991" / "Liver_primary__SE_vs_SC_all37991.csv",
}
liv_des = {}
for k, p in liv_de_files.items():
    df = pd.read_csv(p)
    df["Gene_ID"] = df["Gene_ID"].astype(int)
    liv_des[k] = df

lo_id = liv_des["Primary_OVXE_vs_SC"].set_index("Gene_ID")
lo_sym = liv_des["Primary_OVXE_vs_SC"].drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")
lc10_sym = liv_des["Clean10_OVXE_vs_SC"].drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")
loe_sym = liv_des["Primary_OVXE_vs_OVXC"].drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")
loc_sym = liv_des["Primary_OVXC_vs_SC"].drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")
lse_sym = liv_des["Primary_SE_vs_SC"].drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")

c33 = pd.read_csv(UNI_TAB / "WholeBone_Tier1_Canonical33_Secretome.csv")
nn = pd.read_csv(NICHENET_PATH)
nn["target_rat_GeneID"] = nn["target_rat_GeneID"].astype(int)
igf1_nn = nn[nn["ligand_mouse"] == "Igf1"].copy()
nn_clean = pd.concat([nn, igf1_nn.assign(ligand_mouse="Igf1_Proxy")], ignore_index=True)

# Also load R21 Clean Liver (SC_390_Liver vs OVXC_401_Liver)
r21 = pd.read_csv(R21_NORM_PATH, sep="\t")
r21["Gene_ID"] = r21["Gene_ID"].astype(int)
r21_liv = r21[["Gene_ID", "Gene_Symbol", "SC_390_Liver", "OVXC_401_Liver"]].copy()
r21_liv["R21_Liv_Mean"] = 0.5 * (r21_liv["SC_390_Liver"] + r21_liv["OVXC_401_Liver"])
r21_liv["R21_Liv_OVXC_lfc"] = np.log2((r21_liv["OVXC_401_Liver"] + 1.0) / (r21_liv["SC_390_Liver"] + 1.0))
r21_liv_id = r21_liv.set_index("Gene_ID")

# =========================================================================
# TABLE 01a: Canonical-33 Whole-Bone vs Liver TPM Origin Audit
# =========================================================================
print("\n=== TABLE 01a: Canonical-33 Whole-Bone vs Liver TPM Origin ===")
orig_rows = []
for r in c33.itertuples(index=False):
    lig = r.Ligand_Symbol
    bm_tpm = float(tpm_sym.loc[lig, bm_sids].mean()) if lig in tpm_sym.index else np.nan
    lv_tpm = float(tpm_sym.loc[lig, liv_sids].mean()) if lig in tpm_sym.index else np.nan
    lv_sc_tpm = float(tpm_sym.loc[lig, ["Liver-1", "Liver-2", "Liver-3"]].mean()) if lig in tpm_sym.index else np.nan
    lv_oe_tpm = float(tpm_sym.loc[lig, ["Liver-10", "Liver-11", "Liver-12"]].mean()) if lig in tpm_sym.index else np.nan
    ratio = bm_tpm / max(lv_tpm, 0.01)
    w_bm = bm_tpm / max(bm_tpm + lv_tpm, 1e-6)
    lv_lfc = float(lo_sym.loc[lig, "log2FoldChange"]) if lig in lo_sym.index and pd.notna(lo_sym.loc[lig, "log2FoldChange"]) else np.nan
    lv_q = float(lo_sym.loc[lig, "padj"]) if lig in lo_sym.index and pd.notna(lo_sym.loc[lig, "padj"]) else np.nan
    lv_c10_q = float(lc10_sym.loc[lig, "padj"]) if lig in lc10_sym.index and pd.notna(lc10_sym.loc[lig, "padj"]) else np.nan
    origin_cls = (
        "Bone_Exclusive_or_High (>=5x)" if ratio >= 5.0
        else ("Bone_Enriched (1.5-5x)" if ratio >= 1.5 else "Liver_Constitutive_or_Higher (<1.5x)")
    )
    orig_rows.append({
        "Ligand": lig,
        "BM_Direction": r.BM_Direction,
        "BM_OVXE_lfc": round(float(r.BM_OVXE_vs_SC_lfc), 3),
        "BM_Mean_TPM": round(bm_tpm, 2),
        "Liver_Mean_TPM": round(lv_tpm, 2),
        "Liver_SC_TPM": round(lv_sc_tpm, 2),
        "Liver_OVXE_TPM": round(lv_oe_tpm, 2),
        "BM_over_Liver_TPM_Ratio": round(ratio, 2),
        "BM_Share_w": round(w_bm, 3),
        "Origin_Class": origin_cls,
        "Liver_Own_OVXE_lfc": round(lv_lfc, 3) if pd.notna(lv_lfc) else np.nan,
        "Liver_Own_OVXE_q": lv_q,
        "Liver_Own_Clean10_q": lv_c10_q,
        "Liver_Locally_Changed_q05": bool(pd.notna(lv_q) and lv_q < 0.05),
    })
df_01a = pd.DataFrame(orig_rows).sort_values("BM_over_Liver_TPM_Ratio", ascending=False)
df_01a.to_csv(TAB_DIR / "01a_Canonical33_Bone_vs_Liver_TPM_Origin.csv", index=False)
print(df_01a["Origin_Class"].value_counts().to_dict())
print(df_01a[["Ligand","BM_Direction","BM_OVXE_lfc","BM_Mean_TPM","Liver_Mean_TPM","BM_over_Liver_TPM_Ratio","Liver_Own_OVXE_lfc","Liver_Locally_Changed_q05"]].to_string(index=False))

# =========================================================================
# TABLE 01b: Signed & Unsigned NicheNet + Camera VIF across 4 Liver Contrasts + R21 OVXC
# =========================================================================
print("\n=== TABLE 01b: Signed NicheNet + Camera VIF across 4 Liver Contrasts ===")
test_ligs = [l for l in list(c33["Ligand_Symbol"].unique()) + ["Igf1_Proxy"] if (nn_clean["ligand_mouse"] == l).sum() >= 20]

grp_12 = meta_liv.set_index("sample").loc[liv_sids, "group"].to_numpy()
grp_10 = meta_liv.set_index("sample").loc[liv_sids_c10, "group"].to_numpy()

nn_rows = []
for cname in ["Primary_OVXE_vs_SC", "Clean10_OVXE_vs_SC", "Primary_OVXE_vs_OVXC", "Primary_OVXC_vs_SC"]:
    df_c = liv_des[cname]
    bg = df_c[(df_c["baseMean"] >= 20.0) & np.isfinite(df_c["stat"]) & np.isfinite(df_c["padj"])].set_index("Gene_ID")
    G = len(bg)
    sig_set = set(bg[bg["padj"] < 0.05].index)
    up_set = set(bg[(bg["padj"] < 0.05) & (bg["log2FoldChange"] > 0)].index)
    dn_set = set(bg[(bg["padj"] < 0.05) & (bg["log2FoldChange"] < 0)].index)

    emat = liv_lcpm_id[liv_sids_c10] if "Clean10" in cname else liv_lcpm_id[liv_sids]
    gvec = grp_10 if "Clean10" in cname else grp_12

    sub_rows = []
    for lig in test_ligs:
        tset = set(nn_clean[nn_clean["ligand_mouse"] == lig]["target_rat_GeneID"].unique()) & set(bg.index)
        m = len(tset)
        if m < 15:
            continue
        n_all = len(tset & sig_set)
        n_up = len(tset & up_set)
        n_dn = len(tset & dn_set)
        or_all, p_all = stats.fisher_exact([[n_all, m - n_all], [len(sig_set) - n_all, G - m - (len(sig_set) - n_all)]], alternative="greater")
        or_up, p_up = stats.fisher_exact([[n_up, m - n_up], [len(up_set) - n_up, G - m - (len(up_set) - n_up)]], alternative="greater")
        or_dn, p_dn = stats.fisher_exact([[n_dn, m - n_dn], [len(dn_set) - n_dn, G - m - (len(dn_set) - n_dn)]], alternative="greater")

        s_in = bg.loc[list(tset), "stat"].to_numpy()
        s_out = bg.loc[~bg.index.isin(tset), "stat"].to_numpy()
        u_stat, p_mw_2s = stats.mannwhitneyu(s_in, s_out, alternative="two-sided")
        mu = len(s_in) * len(s_out) / 2.0
        sd = np.sqrt(len(s_in) * len(s_out) * (len(s_in) + len(s_out) + 1.0) / 12.0)
        z_mw = (u_stat - mu) / sd
        _, p_mw_abs = stats.mannwhitneyu(np.abs(s_in), np.abs(s_out), alternative="greater")

        rho_bar, vif, t_cam, p_cam = camera_vif_test(emat, gvec, list(tset), bg["stat"])

        # R21 clean Liver OVXC/SC directional shift on same target set
        r21_sub = r21_liv_id[r21_liv_id["R21_Liv_Mean"] >= 20.0]
        t_r21 = list(tset & set(r21_sub.index))
        if len(t_r21) >= 15:
            r_in = r21_sub.loc[t_r21, "R21_Liv_OVXC_lfc"].to_numpy()
            r_out = r21_sub.loc[~r21_sub.index.isin(t_r21), "R21_Liv_OVXC_lfc"].to_numpy()
            u_r21, p_r21 = stats.mannwhitneyu(r_in, r_out, alternative="two-sided")
            z_r21 = (u_r21 - len(r_in) * len(r_out) / 2.0) / np.sqrt(len(r_in) * len(r_out) * (len(r_in) + len(r_out) + 1.0) / 12.0)
        else:
            z_r21, p_r21 = np.nan, np.nan

        bm_dir = "Decreased_in_BM" if lig == "Igf1_Proxy" else c33.loc[c33["Ligand_Symbol"] == lig, "BM_Direction"].iloc[0]
        bm_ratio = 199.4 if lig == "Igf1_Proxy" else float(df_01a.loc[df_01a["Ligand"] == lig, "BM_over_Liver_TPM_Ratio"].iloc[0])

        sub_rows.append({
            "Contrast": cname,
            "Ligand": lig,
            "BM_Direction": bm_dir,
            "BM_over_Liver_TPM_Ratio": bm_ratio,
            "N_Targets_Expressed": m,
            "N_DEG_All": n_all,
            "N_DEG_Up": n_up,
            "N_DEG_Down": n_dn,
            "Unsigned_Fisher_OR": round(or_all, 3),
            "Unsigned_Fisher_p": p_all,
            "Up_Fisher_OR": round(or_up, 3),
            "Up_Fisher_p": p_up,
            "Down_Fisher_OR": round(or_dn, 3),
            "Down_Fisher_p": p_dn,
            "Signed_MW_Z": round(z_mw, 3),
            "Signed_MW_2Sided_p": p_mw_2s,
            "Unsigned_MW_AbsStat_p": p_mw_abs,
            "Camera_RhoBar": round(rho_bar, 4) if pd.notna(rho_bar) else np.nan,
            "Camera_VIF": round(vif, 2) if pd.notna(vif) else np.nan,
            "Camera_t": round(t_cam, 3) if pd.notna(t_cam) else np.nan,
            "Camera_p": p_cam,
            "R21_Liv_OVXC_Z": round(z_r21, 3) if pd.notna(z_r21) else np.nan,
            "R21_Liv_OVXC_p": p_r21,
        })
    sdf = pd.DataFrame(sub_rows)
    for col in ["Unsigned_Fisher_p", "Up_Fisher_p", "Down_Fisher_p", "Signed_MW_2Sided_p", "Unsigned_MW_AbsStat_p", "Camera_p"]:
        sdf[col.replace("_p", "_BH_q")] = bh_fdr(sdf[col])
    nn_rows.append(sdf)

df_01b = pd.concat(nn_rows, ignore_index=True)
df_01b.to_csv(TAB_DIR / "01b_Liver_SignedNicheNet_CameraVIF_4Contrasts.csv", index=False)
for cname in ["Primary_OVXE_vs_SC", "Clean10_OVXE_vs_SC", "Primary_OVXE_vs_OVXC"]:
    sub = df_01b[df_01b["Contrast"] == cname].sort_values("Signed_MW_2Sided_p")
    n_s = int((sub["Signed_MW_2Sided_BH_q"] < 0.05).sum())
    n_f = int((sub["Unsigned_Fisher_BH_q"] < 0.05).sum())
    n_u = int((sub["Up_Fisher_BH_q"] < 0.05).sum())
    n_c = int((sub["Camera_BH_q"] < 0.05).sum())
    print(f"  {cname:22s}: Signed_MW q<0.05={n_s:2d}/24, Unsigned_Fisher q<0.05={n_f:2d}/24, Up_Fisher q<0.05={n_u:2d}/24, Camera q<0.05={n_c:2d}/24")
    print(sub.head(8)[["Ligand","N_DEG_Up","N_DEG_Down","Unsigned_Fisher_OR","Unsigned_Fisher_BH_q","Signed_MW_Z","Signed_MW_2Sided_BH_q","Camera_VIF","Camera_p"]].to_string(index=False))

# =========================================================================
# TABLE 01c: Same-Rat (n=9) Muscle-Carryover-Adjusted BM Residual Partial Correlations
#            on 6 Leave-LR-Out Liver Functional Modules
# =========================================================================
print("\n=== TABLE 01c: Same-Rat (n=9) Muscle-Adjusted Bone -> Liver Module Partial Correlations ===")
bm_cw = cw[cw["Tissue"] == "Bone"].set_index("Genetic_Rat_ID")
liv_cw = cw[cw["Tissue"] == "Liver"].set_index("Genetic_Rat_ID")
# Exclude Liver-7 & Liver-8 (SNP mixture) -> strictly 9 clean genetically matched rats!
liv_cw_clean = liv_cw[~liv_cw["Sample_ID"].isin(["Liver-7", "Liver-8"])]
rats9 = [r for r in liv_cw_clean.index if r in bm_cw.index]
bm_s9 = [bm_cw.loc[r, "Sample_ID"] for r in rats9]
liv_s9 = [liv_cw_clean.loc[r, "Sample_ID"] for r in rats9]
grps9 = np.array([liv_cw_clean.loc[r, "Group"] for r in rats9])
clk9 = meta_liv.set_index("sample").loc[liv_s9, "clock_z"].to_numpy(dtype=float)
m133_all = meta_bm.loc[bm_sids, "muscle133_z"].to_numpy(dtype=float)
grps_bm12 = meta_bm.loc[bm_sids, "group"].to_numpy()
bm12_idx_map = {s: i for i, s in enumerate(bm_sids)}
idx9_in_bm12 = [bm12_idx_map[s] for s in bm_s9]
grp_dummies9 = pd.get_dummies(grps9, drop_first=True, dtype=float).to_numpy()

print(f"Matched clean Bone-Liver pairs (n={len(rats9)}): {list(zip(rats9, bm_s9, liv_s9, grps9))}")

# Compute muscle-carryover-adjusted Bone log2CPM for all genes
def get_bm_adj9(gene: str) -> np.ndarray:
    y12 = lc_sym.loc[gene, bm_sids].to_numpy(dtype=float)
    y12_adj = resid_within_group(y12, m133_all, grps_bm12)
    return y12_adj[idx9_in_bm12]

liver_modules = {
    "Liv_ECM_HSC_Integrin": ["Col1a1", "Col1a2", "Col3a1", "Des", "Loxl1", "Ctgf", "Timp1", "Itgb1", "Itgav", "Itgb5", "Pecam1", "Vwf"],
    "Liv_AA_Urea_Catabolism": ["Sds", "Gpt", "Gls2", "Ass1", "Asl", "Cps1", "Arg1", "Got1", "Hal"],
    "Liv_DNL_Steatosis": ["Srebf1", "Fasn", "Mlxipl", "Acaca", "Scd", "Elovl6"],
    "Liv_ER_UPR_Proteostasis": ["Xbp1", "Atf6", "Hspa5", "Eif2ak3", "Pdia4", "Calr", "Hsp90b1", "Canx", "Dnajb11", "Sec61a1", "Pdia3", "Pdia6"],
    "Liv_GH_ER_Klb_WntReceptors": ["Lifr", "Prlr", "Ghr", "Lepr", "Klb", "Lrp6", "Lrp5", "Lrp1", "Ptch1", "Tgfbr1"],
    "Liv_Hepatokine_PancreasAxis": ["Ahsg", "Serpinb1a", "Spp1", "Gdf2", "Fstl1"],
    "Liv_Zone1_Periportal": ["Ass1", "Asl", "Cps1", "Sds", "Gls2", "Hal", "Pck1", "Arg1", "Cyp2f4", "Pck2"],
    "Liv_Zone3_Pericentral": ["Glul", "Cyp2e1", "Cyp1a2", "Lgr5", "Axin2", "Oat", "Rgn", "Cyp2a1"],
}

def module_score9(genes: list[str], exclude_gene: str = "") -> np.ndarray:
    use = [g for g in genes if g in lc_sym.index and g != exclude_gene]
    X = lc_sym.loc[use, liv_s9].to_numpy(dtype=float)
    Z = (X - X.mean(axis=1, keepdims=True)) / (X.std(axis=1, keepdims=True) + 1e-8)
    return Z.mean(axis=0)

mod_rows = []
for r in c33.itertuples(index=False):
    lig = r.Ligand_Symbol
    if lig not in lc_sym.index:
        continue
    bx = get_bm_adj9(lig)
    lx = lc_sym.loc[lig, liv_s9].to_numpy(dtype=float) if lig in lc_sym.index else np.zeros(len(rats9))
    has_local = float(np.std(lx)) > 0.05
    bm_ratio = float(df_01a.loc[df_01a["Ligand"] == lig, "BM_over_Liver_TPM_Ratio"].iloc[0])

    for mname, mgenes in liver_modules.items():
        my = module_score9(mgenes, exclude_gene=lig)
        r_raw, p_raw, _ = partial_corr_df(bx, my, None)
        r_loc, p_loc, _ = partial_corr_df(bx, my, lx) if has_local else (r_raw, p_raw, 7)
        r_clk, p_clk, _ = partial_corr_df(bx, my, clk9)
        r_lc, p_lc, _ = partial_corr_df(bx, my, np.column_stack([lx, clk9])) if has_local else (r_clk, p_clk, 6)
        r_grp, p_grp, _ = partial_corr_df(bx, my, grp_dummies9)
        flips_loc, minr_loc = loo_stability(bx, my, lx if has_local else None)
        flips_clk, minr_clk = loo_stability(bx, my, clk9)

        mod_rows.append({
            "Bone_Ligand": lig,
            "BM_Direction": r.BM_Direction,
            "BM_over_Liver_TPM_Ratio": bm_ratio,
            "Liver_Module_NoLR": mname,
            "Has_Local_Liver_Expr": has_local,
            "Raw_r": round(r_raw, 3), "Raw_p": p_raw,
            "CtrlLocal_r": round(r_loc, 3), "CtrlLocal_p": p_loc,
            "ClkAdj_r": round(r_clk, 3), "ClkAdj_p": p_clk,
            "LocClk_r": round(r_lc, 3), "LocClk_p": p_lc,
            "WithinGrp_r": round(r_grp, 3), "WithinGrp_p": p_grp,
            "LOO_Flips_CtrlLocal": flips_loc,
            "LOO_Flips_ClkAdj": flips_clk,
            "LOO_MinAbsR_ClkAdj": round(minr_clk, 3) if pd.notna(minr_clk) else np.nan,
        })

df_01c = pd.DataFrame(mod_rows)
for pcol in ["Raw_p", "CtrlLocal_p", "ClkAdj_p", "LocClk_p", "WithinGrp_p"]:
    df_01c[pcol.replace("_p", "_BH_q")] = bh_fdr(df_01c[pcol])
df_01c = df_01c.sort_values("ClkAdj_p")
df_01c.to_csv(TAB_DIR / "01c_SameRat_n9_MuscleAdj_Bone_to_LiverModules_PartialCorr.csv", index=False)
print(f"Total Bone-Ligand x Liver-Module pairs: {len(df_01c)}")
print(f"  CtrlLocal BH q<0.05 (LOO=0): {((df_01c['CtrlLocal_BH_q']<0.05) & (df_01c['LOO_Flips_CtrlLocal']==0)).sum()}")
print(f"  ClkAdj BH q<0.05 (LOO=0):    {((df_01c['ClkAdj_BH_q']<0.05) & (df_01c['LOO_Flips_ClkAdj']==0)).sum()}")
print(f"  LocClk p<0.05 (LOO=0):       {((df_01c['LocClk_p']<0.05) & (df_01c['LOO_Flips_ClkAdj']==0)).sum()}")
print(df_01c.head(20)[["Bone_Ligand","Liver_Module_NoLR","CtrlLocal_r","CtrlLocal_BH_q","ClkAdj_r","ClkAdj_BH_q","LocClk_r","LocClk_p","WithinGrp_r","LOO_Flips_ClkAdj"]].to_string(index=False))

# =========================================================================
# TABLE 01d: Gene-Level Same-Rat (n=9) Bone-Secretome -> Liver OVXE DEGs
#            (NicheNet targets + Canonical Receptor-Signaling Cascade DEGs)
# =========================================================================
print("\n=== TABLE 01d: Gene-Level Same-Rat (n=9) Bone-Secretome -> Liver OVXE DEG Candidates ===")
liv_sig_df = liv_des["Primary_OVXE_vs_SC"]
liv_sig_df = liv_sig_df[np.isfinite(liv_sig_df["padj"]) & (liv_sig_df["padj"] < 0.05)].copy()
liv_sig_ids = set(liv_sig_df["Gene_ID"])
id2sym = dict(zip(liv_des["Primary_OVXE_vs_SC"]["Gene_ID"], liv_des["Primary_OVXE_vs_SC"]["Gene_Symbol"]))
sym2id = dict(zip(liv_des["Primary_OVXE_vs_SC"]["Gene_Symbol"], liv_des["Primary_OVXE_vs_SC"]["Gene_ID"]))

# Canonical receptor-cascade pairs in Liver (Bone Ligand -> curated direct Liver receptors & downstream cascade DEGs)
canonical_liver_axes = {
    "Postn": ["Itgav", "Itgb1", "Itgb3", "Itgb5", "Stab1", "Stab2", "Col1a1", "Col1a2", "Col3a1", "Mmp2", "Des", "Ctgf", "Loxl1", "Pecam1", "Vwf", "Spp1", "Fn1", "Tgfbi", "Sds", "Gpt", "Gls2"],
    "Igfbp2": ["Insr", "Igf1r", "Irs1", "Irs2", "Ghr", "Lifr", "Prlr", "Lepr", "Klb", "Srebf1", "Fasn", "Mlxipl", "Xbp1", "Atf6", "Ahsg", "Serpinb1a", "Angptl4", "Slc22a5"],
    "Pappa2": ["Insr", "Igf1r", "Irs1", "Irs2", "Ghr", "Lifr", "Prlr", "Lepr", "Klb", "Srebf1", "Fasn", "Mlxipl", "Ahsg", "Serpinb1a", "Angptl4", "Slc22a5"],
    "Sema3g": ["Plxna4", "Plxna1", "Nrp1", "Nrp2", "Pecam1", "Vwf", "Klb", "Fgfr1", "Ahsg", "Spp1", "Gdf2", "Serpinb1a"],
    "Dlk1": ["Notch1", "Notch2", "Notch3", "Rbpj", "Hes1", "Hey1", "Hey2", "Srebf1", "Fasn", "Col1a1", "Col3a1", "Ctgf", "Des", "Spp1"],
    "Gdf10": ["Acvr1b", "Acvr2b", "Tgfbr1", "Bmpr2", "Smad2", "Smad3", "Smad4", "Inhba", "Gdf2", "Col1a1", "Col3a1", "Mmp2", "Ctgf", "Ahsg"],
    "Sost": ["Lrp5", "Lrp6", "Lrp4", "Lrp1", "Ctnnb1", "Axin2", "Glul", "Lgr5", "Srebf1", "Fasn", "Ghr", "Lifr"],
    "Dkk3": ["Kremen1", "Kremen2", "Lrp5", "Lrp6", "Sds", "Gpt", "Gls2", "Ass1", "Asl", "Cps1", "Arg1", "Xbp1", "Atf6"],
    "Ihh": ["Ptch1", "Ptch2", "Smo", "Gli1", "Gli2", "Gli3", "Hhip", "Ghr", "Lifr", "Prlr", "Col1a1", "Col3a1", "Spp1"],
    "Ostn": ["Npr3", "Npr1", "Npr2", "Pecam1", "Vwf", "Fgfr1", "Klb"],
    "Wnt16": ["Lrp5", "Lrp6", "Fzd4", "Ctnnb1", "Axin2", "Xbp1", "Atf6", "Hspa5", "Col1a1", "Srebf1"],
    "Mmp2": ["Pecam1", "Fgfr1", "Col1a1", "Col3a1", "Sds", "Gpt", "Gls2", "Ass1", "Asl", "Spp1"],
    "Serpine1": ["Lrp1", "Plau", "Plaur", "Col1a1", "Col3a1", "Mmp2", "Xbp1", "Atf6", "Ahsg", "Serpinb1a"],
}

# Build deduplicated candidate (Bone_Ligand, Liver_DEG) pairs from BOTH:
# (a) Bone-enriched (BM/Liver >= 1.5x or Igfbp2) NicheNet targets that are Liver OVXE DEGs
# (b) Canonical receptor-cascade pairs that are Liver OVXE DEGs
cand_pairs = []
seen_pairs = set()

# Priority bone-enriched ligands + Igfbp2
focus_ligs = df_01a[(df_01a["BM_over_Liver_TPM_Ratio"] >= 1.5) | (df_01a["Ligand"] == "Igfbp2")]["Ligand"].tolist()
for lig in focus_ligs:
    nn_key = "Igf1_Proxy" if lig in ("Igfbp2", "Pappa2") else lig
    # NicheNet targets in Liver OVXE DEGs
    nn_tids = set(nn_clean[nn_clean["ligand_mouse"] == nn_key]["target_rat_GeneID"]) & liv_sig_ids
    for gid in nn_tids:
        gsym = id2sym.get(gid)
        if gsym and gsym in lc_sym.index and (lig, gsym) not in seen_pairs:
            seen_pairs.add((lig, gsym))
            cand_pairs.append((lig, gsym, "NicheNet_Target"))
    # Canonical cascade targets in Liver OVXE DEGs
    for gsym in canonical_liver_axes.get(lig, []):
        gid = sym2id.get(gsym)
        if gid in liv_sig_ids and gsym in lc_sym.index and (lig, gsym) not in seen_pairs:
            seen_pairs.add((lig, gsym))
            cand_pairs.append((lig, gsym, "Canonical_Receptor_Cascade"))

# Core circadian clock genes to flag (matching TA reaudit discipline!)
CLOCK_GENES = {"Arntl", "Clock", "Per1", "Per2", "Per3", "Cry1", "Cry2", "Nr1d1", "Nr1d2", "Dbp", "Tef", "Hlf", "Nfil3", "Ciart", "Rorc", "Bhlhe40", "Bhlhe41", "Npas2"}

# Cache BM adjusted vectors
bm_adj_cache = {lig: get_bm_adj9(lig) for lig in set(x[0] for x in cand_pairs) if lig in lc_sym.index}
liv_loc_cache = {lig: lc_sym.loc[lig, liv_s9].to_numpy(dtype=float) for lig in bm_adj_cache}

gene_rows = []
for lig, tgene, src in cand_pairs:
    if lig not in bm_adj_cache or tgene == lig:
        continue
    bx = bm_adj_cache[lig]
    lx = liv_loc_cache[lig]
    has_local = float(np.std(lx)) > 0.05
    ty = lc_sym.loc[tgene, liv_s9].to_numpy(dtype=float)

    r_raw, p_raw, _ = partial_corr_df(bx, ty, None)
    r_loc, p_loc, _ = partial_corr_df(bx, ty, lx) if has_local else (r_raw, p_raw, 7)
    r_clk, p_clk, _ = partial_corr_df(bx, ty, clk9)
    r_lc, p_lc, _ = partial_corr_df(bx, ty, np.column_stack([lx, clk9])) if has_local else (r_clk, p_clk, 6)
    r_grp, p_grp, _ = partial_corr_df(bx, ty, grp_dummies9)
    flips_loc, _ = loo_stability(bx, ty, lx if has_local else None)
    flips_clk, _ = loo_stability(bx, ty, clk9)

    lv_o = lo_sym.loc[tgene]
    lv_c = loc_sym.loc[tgene] if tgene in loc_sym.index else None
    lv_oe = loe_sym.loc[tgene] if tgene in loe_sym.index else None
    lv_c10 = lc10_sym.loc[tgene] if tgene in lc10_sym.index else None

    gene_rows.append({
        "Bone_Ligand": lig,
        "BM_Direction": c33.loc[c33["Ligand_Symbol"] == lig, "BM_Direction"].iloc[0],
        "BM_over_Liver_TPM_Ratio": float(df_01a.loc[df_01a["Ligand"] == lig, "BM_over_Liver_TPM_Ratio"].iloc[0]),
        "Liver_DEG": tgene,
        "Evidence_Source": src,
        "Is_Clock_Gene": tgene in CLOCK_GENES,
        "Liv_OVXC_lfc": round(float(lv_c["log2FoldChange"]), 3) if lv_c is not None and pd.notna(lv_c["log2FoldChange"]) else np.nan,
        "Liv_OVXE_lfc": round(float(lv_o["log2FoldChange"]), 3),
        "Liv_OVXE_q": float(lv_o["padj"]),
        "Liv_Clean10_q": float(lv_c10["padj"]) if lv_c10 is not None and pd.notna(lv_c10["padj"]) else np.nan,
        "Liv_OEOC_lfc": round(float(lv_oe["log2FoldChange"]), 3) if lv_oe is not None and pd.notna(lv_oe["log2FoldChange"]) else np.nan,
        "Liv_OEOC_q": float(lv_oe["padj"]) if lv_oe is not None and pd.notna(lv_oe["padj"]) else np.nan,
        "Raw_r": round(r_raw, 3), "Raw_p": p_raw,
        "CtrlLocal_r": round(r_loc, 3), "CtrlLocal_p": p_loc,
        "ClkAdj_r": round(r_clk, 3), "ClkAdj_p": p_clk,
        "LocClk_r": round(r_lc, 3), "LocClk_p": p_lc,
        "WithinGrp_r": round(r_grp, 3), "WithinGrp_p": p_grp,
        "LOO_Flips_CtrlLocal": flips_loc,
        "LOO_Flips_ClkAdj": flips_clk,
    })

df_01d = pd.DataFrame(gene_rows)
for pcol in ["Raw_p", "CtrlLocal_p", "ClkAdj_p", "LocClk_p"]:
    df_01d[pcol.replace("_p", "_BH_q")] = bh_fdr(df_01d[pcol])

# Assign Tier (matching TA_Muscle_Bone_Secretome_Reaudit criteria, excluding clock genes)
def assign_tier(row):
    if row["Is_Clock_Gene"]:
        return "Excluded_ClockGene"
    if (row["CtrlLocal_BH_q"] < 0.05) and (row["ClkAdj_p"] < 0.05) and (row["LOO_Flips_CtrlLocal"] == 0) and (row["LOO_Flips_ClkAdj"] == 0):
        if pd.notna(row["WithinGrp_p"]) and row["WithinGrp_p"] < 0.05 and np.sign(row["WithinGrp_r"]) == np.sign(row["CtrlLocal_r"]):
            return "Tier1A_AllControls_Incl_WithinGrp"
        return "Tier1B_CtrlLocalFDR_and_ClkAdj_LOO0"
    if (row["CtrlLocal_BH_q"] < 0.05) and (row["LOO_Flips_CtrlLocal"] == 0):
        return "Tier2_CtrlLocalFDR_LOO0"
    return "Background"

df_01d["Candidate_Tier"] = df_01d.apply(assign_tier, axis=1)
df_01d = df_01d.sort_values(["Candidate_Tier", "LocClk_p"])
df_01d.to_csv(TAB_DIR / "01d_Liver_OVXE_DEGs_BoneSecretome_Candidates_Ranked.csv", index=False)

print("Candidate Tier counts (pairs):")
print(df_01d["Candidate_Tier"].value_counts().to_dict())
t1_genes = df_01d[df_01d["Candidate_Tier"].str.startswith("Tier1")]["Liver_DEG"].nunique()
t12_genes = df_01d[df_01d["Candidate_Tier"].str.startswith("Tier")]["Liver_DEG"].nunique()
print(f"Unique Liver DEGs: Tier1={t1_genes}, Tier1+Tier2={t12_genes}")
print("\nTop 25 Tier-1 Bone-Secretome -> Liver OVXE DEG pairs:")
t1_sub = df_01d[df_01d["Candidate_Tier"].str.startswith("Tier1")].sort_values("LocClk_p")
print(t1_sub.head(25)[["Bone_Ligand","Liver_DEG","Evidence_Source","Liv_OVXE_lfc","CtrlLocal_r","CtrlLocal_BH_q","ClkAdj_r","ClkAdj_p","WithinGrp_r","WithinGrp_p","Candidate_Tier"]].to_string(index=False))

# =========================================================================
# TABLE 01e: KEGG & Reactome & GO ORA on Bone-Secretome-Coupled Liver OVXE DEGs
#            (Tier 1+2 unique Liver DEGs vs expressed Liver background, using frozen Rat GMTs)
# =========================================================================
print("\n=== TABLE 01e: Pathway ORA on Bone-Secretome-Coupled Liver OVXE DEGs (Tier 1+2) ===")
gmt_dir = LIV_PKG / "05_Pathway_Enrichment_GO_KEGG_Reactome_GSEA" / "gene_sets"
bg_liv_ids = set(liv_des["Primary_OVXE_vs_SC"][liv_des["Primary_OVXE_vs_SC"]["baseMean"] >= 20.0]["Gene_ID"])
coupled_syms = set(df_01d[df_01d["Candidate_Tier"].str.startswith("Tier")]["Liver_DEG"])
coupled_ids = {sym2id[s] for s in coupled_syms if s in sym2id} & bg_liv_ids
print(f"Coupled Liver DEG Entrez IDs in bg (baseMean>=20): {len(coupled_ids)} / bg={len(bg_liv_ids)}")

def parse_gmt(path: Path) -> list[tuple[str, str, set[int]]]:
    sets = []
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3:
                term_id = parts[0]
                desc = parts[1]
                genes = set()
                for g in parts[2:]:
                    if g.isdigit():
                        genes.add(int(g))
                if len(genes) >= 10:
                    sets.append((term_id, desc, genes))
    return sets

ora_rows = []
for db_name, gmt_fn in [("KEGG", "rat_KEGG.gmt"), ("Reactome", "rat_Reactome.gmt"), ("GO", "rat_GO_gene_sets_10_1000.gmt")]:
    gsets = parse_gmt(gmt_dir / gmt_fn)
    sub_ora = []
    N_bg = len(bg_liv_ids)
    K_q = len(coupled_ids)
    for tid, desc, gset in gsets:
        gs_bg = gset & bg_liv_ids
        M = len(gs_bg)
        if M < 10 or M > 800:
            continue
        ov = gs_bg & coupled_ids
        k = len(ov)
        if k < 3:
            continue
        p = float(stats.hypergeom.sf(k - 1, N_bg, M, K_q))
        fe = (k / K_q) / (M / N_bg)
        ov_syms = sorted([id2sym.get(x, str(x)) for x in ov])
        sub_ora.append({
            "DB": db_name,
            "Term_ID": tid,
            "Term_Name": desc if desc and desc != tid else tid,
            "Set_Size_in_Bg": M,
            "Overlap_Count": k,
            "Fold_Enrichment": round(fe, 2),
            "p_value": p,
            "Overlap_Genes": ";".join(ov_syms[:15]),
        })
    sdf = pd.DataFrame(sub_ora)
    if len(sdf):
        sdf["BH_q"] = bh_fdr(sdf["p_value"])
        ora_rows.append(sdf)

df_01e = pd.concat(ora_rows, ignore_index=True).sort_values(["DB", "BH_q", "p_value"])
df_01e.to_csv(TAB_DIR / "01e_ORA_BoneSecretome_Coupled_LiverDEGs.csv", index=False)
for db in ["KEGG", "Reactome", "GO"]:
    sub = df_01e[(df_01e["DB"] == db) & (df_01e["BH_q"] < 0.05)].sort_values("BH_q")
    print(f"\n  [{db}] FDR < 0.05 terms: {len(sub)}")
    print(sub.head(10)[["Term_Name","Overlap_Count","Fold_Enrichment","BH_q","Overlap_Genes"]].to_string(index=False))

print("\nPillar 1 complete!")
