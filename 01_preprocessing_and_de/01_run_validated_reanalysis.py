"""
01_run_validated_reanalysis.py
Executes the complete audit-corrected reanalysis addressing all methodological, statistical,
data-lineage, and biological annotation issues identified in the 2026-11-18 validation audit:
  1) Unifies all 4 organs onto a single primary R DESeq2/edgeR pipeline (eliminating 11/13 vs 11/16 DEG mismatches).
  2) Reconstructs Osteoclast.xlsx qPCR from raw matched-prep Ct values at the biological animal level (n=2-3/group),
     eliminating the invalid 2^-SQRT(...) pseudo-SEM and unmatched S-2 reference Ct bug.
  3) Stratifies BM secreted candidates strictly into Tier 1 (Primary OVXE_vs_SC q < 0.05: 36 genes) vs
     Tier 2 (OVX/Alcohol main-effect only: 96 genes), separating qPCR subpopulation genes (Mstn, Bmp2).
  4) Cleans L-R annotations (excluding MMP2->FGFR1 ectodomain shedding and CTRP5->ADIPOR2 from agonist edges;
     tagging Direct Agonist vs Antagonist/Decoy vs Indirect IGF-Bioavailability Proxy; reporting alternative organ TPMs).
  5) Evaluates NicheNet target enrichment with Camera inter-gene correlation (VIF) adjustment, single-entry IGF1 proxy,
     Dual vs Untargeted, Dual vs Single-Direction, and expression/degree-matched empirical permutation nulls.
  6) Recomputes matched-rat (TA n=10, Liver n=9, Fat_n11 n=9, Fat_n9 n=7) correlations using strictly
     predictor-free GO pathway scores (Leave-LR-Out) and apples-to-apples covariate conditioning (exact df, 95% CI, BH-FDR q, LOO).
"""
from __future__ import annotations

import os
import warnings
warnings.filterwarnings("ignore")

from pathlib import Path
import numpy as np
import pandas as pd
import openpyxl
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE = Path(r"D:\HN00222960")
OUT_DIR = BASE / "outputs" / "BM_Interactome_Validated_Revision_2026-11-18"
TAB_DIR = OUT_DIR / "tables"
FIG_DIR = OUT_DIR / "figures"
TAB_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

EXPR_PATH = BASE / "Macrogen n=3" / "result_RNAseq" / "Expression_profile" / "StringTie" / "Expression_Profile.rn6.gene.txt"
FAT_RERUN_DIR = BASE / "outputs" / "Fat_Rerun_and_Marrow_PC1_Model_2026-10-28"
RANKS_DIR = BASE / "outputs" / "OVX_Aging_Senescence_2026-10-21" / "ranks"
BM_SEC_LINK_DIR = BASE / "outputs" / "BM_Secretory_Factors_Link_2026-10-28"
BM_DE_MUS_PATH = BM_SEC_LINK_DIR / "BM_DE_all_genes_muscle.csv.gz"
UNI_SEC_PATH = BM_SEC_LINK_DIR / "resources" / "uniprot_rat_secreted_KW0964.tsv"
CDB_PATH = BASE / "outputs" / "OVX_Macrogen_Comparison_2026-10-13" / "ConnectomeDB2025_rat.csv"
NICHENET_PATH = BM_SEC_LINK_DIR / "resources" / "NicheNet_v2_mouse_top250_targets_rat.csv.gz"
GMT_PATH = BASE / "outputs" / "OVX_GO_GSEA_2026-10-19" / "rat_GO_gene_sets_10_1000.gmt"
CROSSWALK_PATH = BASE / "outputs" / "BM_First_Cumulative_Hypothesis_2026-11-13" / "tables" / "Genetic_Animal_Crosswalk_48libs.csv"
BM1113_TAB = BASE / "outputs" / "BM_First_Cumulative_Hypothesis_2026-11-13" / "tables"
QPCR_XLSX = BASE / "OVX-Osteoclast" / "Osteoclast-Real time" / "Osteoclast.xlsx"


def zscore_1d(arr: np.ndarray) -> np.ndarray:
    a = np.asarray(arr, dtype=float)
    sd = np.nanstd(a)
    return np.zeros_like(a) if sd < 1e-9 else (a - np.nanmean(a)) / sd


def residualize(y: np.ndarray, cov: np.ndarray) -> np.ndarray:
    c = np.asarray(cov, dtype=float)
    if c.ndim == 1:
        c = c[:, None]
    X = np.column_stack([np.ones(len(y)), c])
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    return y - X @ beta


def corr_with_ci(x: np.ndarray, y: np.ndarray, cov: np.ndarray | None = None) -> tuple[float, float, int, float, float]:
    """Returns (r, two_sided_p, df, ci95_low, ci95_high) with exact rank-adjusted residual degrees of freedom."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    n = len(x)
    if cov is None:
        r = float(np.corrcoef(x, y)[0, 1])
        df = n - 2
        n_eff = n
    else:
        c = np.asarray(cov, dtype=float)
        if c.ndim == 1:
            c = c[:, None]
        X = np.column_stack([np.ones(n), c])
        rk = int(np.linalg.matrix_rank(X))
        rx = residualize(x, c)
        ry = residualize(y, c)
        r = float(np.corrcoef(rx, ry)[0, 1])
        df = n - rk - 1
        n_eff = df + 2

    if df <= 0 or not np.isfinite(r):
        return r, np.nan, df, np.nan, np.nan
    if abs(r) >= 1.0 - 1e-12:
        return float(np.sign(r)), 0.0 if df > 0 else np.nan, df, np.nan, np.nan

    t_stat = r * np.sqrt(df / max(1.0 - r * r, 1e-15))
    pval = float(2.0 * stats.t.sf(abs(t_stat), df=df))
    if n_eff > 3:
        z = np.arctanh(np.clip(r, -0.999999, 0.999999))
        se_z = 1.0 / np.sqrt(n_eff - 3)
        ci_lo = float(np.tanh(z - 1.959964 * se_z))
        ci_hi = float(np.tanh(z + 1.959964 * se_z))
    else:
        ci_lo, ci_hi = np.nan, np.nan
    return r, pval, df, ci_lo, ci_hi


# =============================================================================
# PART 1: Unified Primary R DESeq2 / edgeR Pipeline Summary Across All 4 Organs
# =============================================================================
def run_part1_unified_de() -> dict[tuple[str, str], pd.DataFrame]:
    print("[Part 1] Loading unified primary R DESeq2/edgeR models across BM, Liver, TA, Fat_n9, Fat_n11...")
    de_map: dict[tuple[str, str], pd.DataFrame] = {}

    # BM muscle-adjusted & unadjusted from Fat_Rerun_and_Marrow_PC1_Model_2026-10-28
    bm_mus = pd.read_csv(FAT_RERUN_DIR / "fit_bm_muscle.csv.gz")
    bm_mus["Gene_ID"] = bm_mus["Gene_ID"].astype(int)
    bm_base = pd.read_csv(FAT_RERUN_DIR / "fit_bm_base.csv.gz")
    bm_base["Gene_ID"] = bm_base["Gene_ID"].astype(int)

    for c in bm_mus["contrast"].unique():
        sub = bm_mus[bm_mus["contrast"] == c].copy().set_index("Gene_ID")
        de_map[("BM", c)] = sub.rename(columns={
            "DESeq2_lfc": "lfc", "DESeq2_stat": "stat", "DESeq2_p": "p", "DESeq2_q": "q",
            "edgeR_lfc": "edgeR_log2FC", "edgeR_q": "edgeR_BH_q"
        })
        sub_b = bm_base[bm_base["contrast"] == c].copy().set_index("Gene_ID")
        de_map[("BM_Unadj", c)] = sub_b.rename(columns={
            "DESeq2_lfc": "lfc", "DESeq2_stat": "stat", "DESeq2_p": "p", "DESeq2_q": "q",
            "edgeR_lfc": "edgeR_log2FC", "edgeR_q": "edgeR_BH_q"
        })

    # Liver & TA from R DESeq2 (~ ovx * alcohol)
    for org, prefix in [("Liver", "Liver"), ("TA", "TA_muscle")]:
        for c in ["SE_vs_SC", "OVXC_vs_SC", "OVXE_vs_SC", "OVXE_vs_OVXC", "OVXE_vs_SE", "Interaction"]:
            df = pd.read_csv(RANKS_DIR / f"{prefix}__{c}__all_genes.csv")
            df["Gene_ID"] = df["Gene_ID"].astype(int)
            df = df.rename(columns={
                "log2FoldChange": "lfc", "BH_q_all_finite_tests": "q", "pvalue": "p"
            }).set_index("Gene_ID")
            de_map[(org, c)] = df[["Gene_Symbol", "baseMean", "lfc", "stat", "p", "q", "edgeR_log2FC", "edgeR_BH_q"]]

    # Fat_n9 & Fat_n11 from R DESeq2
    for org, fn in [("Fat_n9", "fit_fat_minus3.csv.gz"), ("Fat_n11", "fit_fat_minus24.csv.gz")]:
        fdf = pd.read_csv(FAT_RERUN_DIR / fn)
        fdf["Gene_ID"] = fdf["Gene_ID"].astype(int)
        for c in fdf["contrast"].unique():
            sub = fdf[fdf["contrast"] == c].copy().set_index("Gene_ID")
            de_map[(org, c)] = sub.rename(columns={
                "DESeq2_lfc": "lfc", "DESeq2_stat": "stat", "DESeq2_p": "p", "DESeq2_q": "q",
                "edgeR_lfc": "edgeR_log2FC", "edgeR_q": "edgeR_BH_q"
            })

    # Compute Clock_Phase_Z sensitivity directly on the exact unified R DESeq2 OVXE_vs_SC DEG sets!
    expr = pd.read_csv(EXPR_PATH, sep="\t")
    expr["Gene_ID"] = expr["Gene_ID"].astype(int)
    cw = pd.read_csv(CROSSWALK_PATH)
    meta_bm = pd.read_csv(FAT_RERUN_DIR / "meta_bm.csv").rename(columns={"Unnamed: 0": "Sample_ID"}).set_index("Sample_ID")

    org_samples = {
        "BM": cw[cw["Tissue"] == "Bone"]["Sample_ID"].tolist(),
        "TA": cw[cw["Tissue"] == "TA"]["Sample_ID"].tolist(),
        "Liver": cw[cw["Tissue"] == "Liver"]["Sample_ID"].tolist(),
        "Fat_n9": [s for s in cw[cw["Tissue"] == "Fat"]["Sample_ID"] if s not in ("5F2-24", "5F2-26", "5F2-211")],
        "Fat_n11": [s for s in cw[cw["Tissue"] == "Fat"]["Sample_ID"] if s not in ("5F2-24",)],
    }
    cw_idx = cw.set_index("Sample_ID")

    rc_cols_all = [f"{s}_Read_Count" for s in cw["Sample_ID"]]
    rc_gid = expr[["Gene_ID"] + rc_cols_all].groupby("Gene_ID").sum()
    rc_gid.columns = cw["Sample_ID"].tolist()
    logcpm_gid = np.log2(rc_gid.div(rc_gid.sum(axis=0), axis=1) * 1e6 + 1.0)

    summary_rows = []
    for org, label in [
        ("BM", "Bone Marrow (Muscle-Adj. R DESeq2)"),
        ("TA", "Skeletal Muscle (TA, R DESeq2)"),
        ("Liver", "Liver (R DESeq2)"),
        ("Fat_n9", "Clean WAT (Fat_n9, Strict Purified)"),
        ("Fat_n11", "WAT Sensitivity (Fat_n11, -5F2-24)"),
    ]:
        sids = org_samples[org]
        n_se = int((de_map[(org, "SE_vs_SC")]["q"] < 0.05).sum())
        n_ovxc = int((de_map[(org, "OVXC_vs_SC")]["q"] < 0.05).sum())
        ovxe_tbl = de_map[(org, "OVXE_vs_SC")]
        sig_ovxe = ovxe_tbl[ovxe_tbl["q"] < 0.05].copy()
        n_ovxe = len(sig_ovxe)
        n_int = int((de_map[(org, "Interaction")]["q"] < 0.05).sum())
        n_edger = int((ovxe_tbl["edgeR_BH_q"] < 0.05).sum())

        # Linear model ~ Group + Clock_Phase_Z (+ muscle133_z for BM) across all tested genes in organ
        tested_gids = [g for g in ovxe_tbl.index[np.isfinite(ovxe_tbl["stat"])] if g in logcpm_gid.index]
        grp_ser = cw_idx.loc[sids, "Group"]
        clk_vec = cw_idx.loc[sids, "Clock_Phase_Z"].to_numpy(dtype=float)
        # Dummy coding with SC as reference: SE, OVXC, OVXE
        X_cols = [
            np.ones(len(sids)),
            (grp_ser == "SE").astype(float).to_numpy(),
            (grp_ser == "OVXC").astype(float).to_numpy(),
            (grp_ser == "OVXE").astype(float).to_numpy(),
            clk_vec,
        ]
        if org == "BM":
            X_cols.append(meta_bm.loc[sids, "muscle133_z"].to_numpy(dtype=float))
        X = np.column_stack(X_cols)
        df_resid = len(sids) - X.shape[1]
        XtX_inv = np.linalg.inv(X.T @ X)
        se_scale = np.sqrt(XtX_inv[3, 3])

        Y = logcpm_gid.loc[tested_gids, sids].to_numpy(dtype=float)  # G x N
        B = Y @ X @ XtX_inv.T  # G x p
        resid = Y - B @ X.T
        s2 = np.sum(resid ** 2, axis=1) / df_resid
        t_ovxe = B[:, 3] / np.maximum(np.sqrt(s2) * se_scale, 1e-12)
        p_clk = 2.0 * stats.t.sf(np.abs(t_ovxe), df=df_resid)
        q_clk = multipletests(p_clk, method="fdr_bh")[1]
        clk_df = pd.DataFrame({"clk_lfc": B[:, 3], "clk_p": p_clk, "clk_q": q_clk}, index=tested_gids)

        sig_common = sig_ovxe.index.intersection(clk_df.index)
        same_dir = np.sign(sig_ovxe.loc[sig_common, "lfc"]) == np.sign(clk_df.loc[sig_common, "clk_lfc"])
        n_clk_raw05 = int((same_dir & (clk_df.loc[sig_common, "clk_p"] < 0.05)).sum())
        n_clk_q10 = int((same_dir & (clk_df.loc[sig_common, "clk_q"] < 0.10)).sum())
        n_clk_q05 = int((same_dir & (clk_df.loc[sig_common, "clk_q"] < 0.05)).sum())

        summary_rows.append({
            "Organ_Key": org,
            "Organ_Label": label,
            "N_Libraries": len(sids),
            "Group_Sample_Counts": "/".join(str(int((grp_ser == g).sum())) for g in ["SC", "SE", "OVXC", "OVXE"]),
            "N_Tested_Genes": len(tested_gids),
            "SE_vs_SC_DEGs_q05": n_se,
            "OVXC_vs_SC_DEGs_q05": n_ovxc,
            "OVXE_vs_SC_DEGs_q05": n_ovxe,
            "OVXE_vs_SC_edgeR_q05": n_edger,
            "Interaction_DEGs_q05": n_int,
            "ClockAdj_SameDir_Nominal_p05": n_clk_raw05,
            "ClockAdj_SameDir_Nominal_Pct": round(100.0 * n_clk_raw05 / max(n_ovxe, 1), 1),
            "ClockAdj_SameDir_FDR_q10": n_clk_q10,
            "ClockAdj_SameDir_FDR_q10_Pct": round(100.0 * n_clk_q10 / max(n_ovxe, 1), 1),
            "ClockAdj_SameDir_FDR_q05": n_clk_q05,
            "ClockAdj_Residual_df": df_resid,
        })

    sum_df = pd.DataFrame(summary_rows)
    sum_df.to_csv(TAB_DIR / "Unified_FourOrgan_DESeq2_Summary.csv", index=False)
    print(sum_df.to_string(index=False))
    return de_map


# =============================================================================
# PART 2: Raw Osteoclast.xlsx qPCR Matched-Prep & Per-Animal Delta-Ct Reconstruction
# =============================================================================
def run_part2_qpcr_reconstruct() -> tuple[pd.DataFrame, pd.DataFrame]:
    print("\n[Part 2] Reconstructing Osteoclast.xlsx qPCR from matched-prep raw Ct values (eliminating pseudo-SEM)...")
    wb = openpyxl.load_workbook(QPCR_XLSX, data_only=True)

    # Exact block start rows in each set sheet (BM block = r0..r0+7; Spleen block = r0+32..r0+39)
    # Wait: let's dynamically locate every gene block header in column A across ['1-2nd set', '3-4th set', '5-7th', '8-9th']!
    gene_name_clean = {
        "No 164-TRAP": "TRAP",
        "No 168-CaII": "CA2",
        "Cathepsin K": "CTSK",
        "NFATc-1": "NFATc1",
        "c-Fos": "FOS",
        "MMP-9": "MMP9",
        "RANK": "RANK",
        "Myostatin": "MSTN",
        "BMP-7": "BMP7",
        "BMP7": "BMP7",
        "BMP-4": "BMP4",
        "BMP-2": "BMP2",
        "BMP2": "BMP2",
        "TGF-beta 1": "TGFB1",
        "TGF-beta1": "TGFB1",
        "IGF-1": "IGF1",
    }

    def valid_ct(v) -> float:
        if v is None:
            return np.nan
        try:
            fv = float(v)
            return fv if (5.0 < fv < 37.5) else np.nan
        except Exception:
            return np.nan

    animal_records = []
    for sh_name in ["1-2nd set", "3-4th set", "5-7th", "8-9th"]:
        ws = wb[sh_name]
        for r in range(1, ws.max_row + 1):
            a_val = ws.cell(r, 1).value
            if a_val is None:
                continue
            a_str = str(a_val).strip()
            matched_gene = None
            for k, v in gene_name_clean.items():
                if k.lower() in a_str.lower():
                    matched_gene = v
                    break
            if matched_gene is None:
                continue

            # Check BM block (rows r..r+7) and Spleen block (find next 8-row Spleen block starting at r+32 or scan r+28..r+40)
            s_start = None
            for cand_r in range(r + 24, min(r + 42, ws.max_row + 1)):
                b_str = str(ws.cell(cand_r, 2).value or "")
                if "-S-1-" in b_str:
                    s_start = cand_r
                    break

            blocks = [("BM", r)]
            if s_start is not None:
                blocks.append(("Spleen", s_start))

            for tissue, b_row in blocks:
                for offset in range(8):
                    rr = b_row + offset
                    sid_p1 = str(ws.cell(rr, 2).value or "").strip()
                    grp_raw = str(ws.cell(rr, 3).value or "").strip().replace("-", "")
                    # Prep 2 sample ID is 16 rows below in col B (rr + 16)
                    sid_p2 = str(ws.cell(rr + 16, 2).value or "").strip() if (rr + 16 <= ws.max_row) else sid_p1
                    rat_p1 = sid_p1.split("-")[0] if "-" in sid_p1 else sid_p1
                    rat_p2 = sid_p2.split("-")[0] if "-" in sid_p2 else rat_p1

                    # Target Ct: Prep 1 = cols F(6), G(7); Prep 2 = cols H(8), I(9)
                    t_p1 = np.nanmean([valid_ct(ws.cell(rr, 6).value), valid_ct(ws.cell(rr, 7).value)])
                    t_p2 = np.nanmean([valid_ct(ws.cell(rr, 8).value), valid_ct(ws.cell(rr, 9).value)])

                    # HPRT Ct: Prep 1 = cols AD(30), AE(31); Prep 2 = cols AF(32), AG(33)
                    h_p1 = np.nanmean([valid_ct(ws.cell(rr, 30).value), valid_ct(ws.cell(rr, 31).value)])
                    h_p2 = np.nanmean([valid_ct(ws.cell(rr, 32).value), valid_ct(ws.cell(rr, 33).value)])

                    # b-actin Ct: Prep 1 = cols AQ(43), AR(44); Prep 2 = cols AS(45), AT(46)
                    ac_p1 = np.nanmean([valid_ct(ws.cell(rr, 43).value), valid_ct(ws.cell(rr, 44).value)])
                    ac_p2 = np.nanmean([valid_ct(ws.cell(rr, 45).value), valid_ct(ws.cell(rr, 46).value)])

                    # Note: In Spleen rows, check if AQ..AT mistakenly points to B-1 actin ("390-B-1-1" in AM34)!
                    am_id = str(ws.cell(rr, 39).value or "")
                    actin_is_same_tissue = (("-S-" in am_id) if tissue == "Spleen" else ("-B-" in am_id))

                    # Within-prep matched dCt (cancels cDNA dilution shifts!)
                    dct_h_p1 = (t_p1 - h_p1) if (np.isfinite(t_p1) and np.isfinite(h_p1)) else np.nan
                    dct_h_p2 = (t_p2 - h_p2) if (np.isfinite(t_p2) and np.isfinite(h_p2)) else np.nan

                    dct_a_p1 = (t_p1 - ac_p1) if (actin_is_same_tissue and np.isfinite(t_p1) and np.isfinite(ac_p1)) else np.nan
                    dct_a_p2 = (t_p2 - ac_p2) if (actin_is_same_tissue and np.isfinite(t_p2) and np.isfinite(ac_p2)) else np.nan

                    # If rat_p1 == rat_p2 (same biological rat across B-1 and B-2), average preps into 1 biological replicate!
                    # If rat_p1 != rat_p2 (e.g. 391 in B-1 vs 392 in B-2), keep as separate biological IDs or clearly record Prep1/Prep2!
                    if rat_p1 == rat_p2 or not rat_p2:
                        dct_h = float(np.nanmean([dct_h_p1, dct_h_p2]))
                        dct_a = float(np.nanmean([dct_a_p1, dct_a_p2]))
                        dct_geo = float(np.nanmean([dct_h, dct_a])) if (np.isfinite(dct_h) and np.isfinite(dct_a)) else dct_h
                        animal_records.append({
                            "Sheet": sh_name, "Gene": matched_gene, "Tissue": tissue, "Group": grp_raw,
                            "Rat_ID": rat_p1, "Prep_Note": "Avg_Prep1_Prep2",
                            "dCt_HPRT": round(dct_h, 4) if np.isfinite(dct_h) else np.nan,
                            "dCt_Actin": round(dct_a, 4) if np.isfinite(dct_a) else np.nan,
                            "dCt_DualRef": round(dct_geo, 4) if np.isfinite(dct_geo) else np.nan,
                            "Actin_Tissue_Matched": actin_is_same_tissue,
                        })
                    else:
                        # 391 (Prep 1) vs 392 (Prep 2) in SC!
                        if np.isfinite(dct_h_p1):
                            dg1 = float(np.nanmean([dct_h_p1, dct_a_p1])) if np.isfinite(dct_a_p1) else dct_h_p1
                            animal_records.append({
                                "Sheet": sh_name, "Gene": matched_gene, "Tissue": tissue, "Group": grp_raw,
                                "Rat_ID": rat_p1, "Prep_Note": "Prep1_Only(391)",
                                "dCt_HPRT": round(float(dct_h_p1), 4),
                                "dCt_Actin": round(float(dct_a_p1), 4) if np.isfinite(dct_a_p1) else np.nan,
                                "dCt_DualRef": round(dg1, 4),
                                "Actin_Tissue_Matched": actin_is_same_tissue,
                            })
                        if np.isfinite(dct_h_p2):
                            dg2 = float(np.nanmean([dct_h_p2, dct_a_p2])) if np.isfinite(dct_a_p2) else dct_h_p2
                            animal_records.append({
                                "Sheet": sh_name, "Gene": matched_gene, "Tissue": tissue, "Group": grp_raw,
                                "Rat_ID": rat_p2, "Prep_Note": "Prep2_Only(392)",
                                "dCt_HPRT": round(float(dct_h_p2), 4),
                                "dCt_Actin": round(float(dct_a_p2), 4) if np.isfinite(dct_a_p2) else np.nan,
                                "dCt_DualRef": round(dg2, 4),
                                "Actin_Tissue_Matched": actin_is_same_tissue,
                            })

    anim_df = pd.DataFrame(animal_records)
    # Deduplicate if any gene appears in two sheets (keep first complete sheet)
    anim_df = anim_df.drop_duplicates(subset=["Gene", "Tissue", "Group", "Rat_ID"], keep="first")

    # Compute SC baseline mean dCt_HPRT per (Gene, Tissue) to obtain per-animal Fold = 2^-(dCt - mean_SC_dCt)
    sc_means = anim_df[anim_df["Group"] == "SC"].groupby(["Gene", "Tissue"])["dCt_HPRT"].mean().to_dict()
    sc_means_act = anim_df[anim_df["Group"] == "SC"].groupby(["Gene", "Tissue"])["dCt_Actin"].mean().to_dict()

    anim_df["ddCt_vs_SC_HPRT"] = [
        r.dCt_HPRT - sc_means.get((r.Gene, r.Tissue), np.nan) for r in anim_df.itertuples()
    ]
    anim_df["RelFold_HPRT"] = np.power(2.0, -anim_df["ddCt_vs_SC_HPRT"])
    anim_df["ddCt_vs_SC_Actin"] = [
        r.dCt_Actin - sc_means_act.get((r.Gene, r.Tissue), np.nan) for r in anim_df.itertuples()
    ]
    anim_df["RelFold_Actin"] = np.power(2.0, -anim_df["ddCt_vs_SC_Actin"])
    anim_df.to_csv(TAB_DIR / "qPCR_PerAnimal_DeltaCt_Reconstructed.csv", index=False)

    # Summarize per Gene & Tissue + Paired Rat (BM vs Spleen) OVXE vs SC contrast
    qpcr_sum_rows = []
    for gene in anim_df["Gene"].unique():
        sub_bm = anim_df[(anim_df["Gene"] == gene) & (anim_df["Tissue"] == "BM")]
        sub_sp = anim_df[(anim_df["Gene"] == gene) & (anim_df["Tissue"] == "Spleen")]

        def grp_fold_stats(df_t: pd.DataFrame, g: str, col: str = "dCt_HPRT", sc_m: float = 0.0):
            vals = df_t.loc[df_t["Group"] == g, col].dropna().to_numpy()
            if len(vals) == 0 or not np.isfinite(sc_m):
                return np.nan, np.nan, np.nan, 0
            folds = 2.0 ** (-(vals - sc_m))
            # Geometric mean fold (= 2^-mean(ddCt)), min animal fold, max animal fold, N biological animals
            geo_fold = float(2.0 ** (-(np.mean(vals) - sc_m)))
            return geo_fold, float(np.min(folds)), float(np.max(folds)), len(vals)

        sc_bm = sc_means.get((gene, "BM"), np.nan)
        sc_sp = sc_means.get((gene, "Spleen"), np.nan)
        sc_bm_a = sc_means_act.get((gene, "BM"), np.nan)

        bm_ovxe_f, bm_lo, bm_hi, n_bm_ovxe = grp_fold_stats(sub_bm, "OVXE", "dCt_HPRT", sc_bm)
        bm_ovxc_f, _, _, _ = grp_fold_stats(sub_bm, "OVXC", "dCt_HPRT", sc_bm)
        bm_se_f, _, _, _ = grp_fold_stats(sub_bm, "SE", "dCt_HPRT", sc_bm)
        bm_ovxe_act, _, _, _ = grp_fold_stats(sub_bm, "OVXE", "dCt_Actin", sc_bm_a)

        sp_ovxe_f, sp_lo, sp_hi, n_sp_ovxe = grp_fold_stats(sub_sp, "OVXE", "dCt_HPRT", sc_sp)

        # Paired within-animal (dCt_BM - dCt_Spleen) shift between OVXE and SC
        piv = anim_df[anim_df["Gene"] == gene].pivot_table(index=["Group", "Rat_ID"], columns="Tissue", values="dCt_HPRT")
        if "BM" in piv.columns and "Spleen" in piv.columns:
            piv_ok = piv.dropna()
            # Lower dCt = higher expression -> Expr_log2(BM/Spleen) = -(dCt_BM - dCt_Spleen)
            log2_bm_over_sp = -(piv_ok["BM"] - piv_ok["Spleen"])
            sc_diff = log2_bm_over_sp.loc["SC"].to_numpy() if "SC" in log2_bm_over_sp.index.get_level_values(0) else np.array([])
            ovxe_diff = log2_bm_over_sp.loc["OVXE"].to_numpy() if "OVXE" in log2_bm_over_sp.index.get_level_values(0) else np.array([])
            if len(sc_diff) >= 2 and len(ovxe_diff) >= 2:
                dd_inter = float(np.mean(ovxe_diff) - np.mean(sc_diff))
                t_st, p_inter = stats.ttest_ind(ovxe_diff, sc_diff, equal_var=True)
            else:
                dd_inter, p_inter = np.nan, np.nan
        else:
            dd_inter, p_inter = np.nan, np.nan

        qpcr_sum_rows.append({
            "Gene": gene,
            "BM_N_SC": int((sub_bm["Group"] == "SC").sum()),
            "BM_N_OVXE": n_bm_ovxe,
            "BM_SE_GeoFold_HPRT": round(bm_se_f, 3) if np.isfinite(bm_se_f) else np.nan,
            "BM_OVXC_GeoFold_HPRT": round(bm_ovxc_f, 3) if np.isfinite(bm_ovxc_f) else np.nan,
            "BM_OVXE_GeoFold_HPRT": round(bm_ovxe_f, 3) if np.isfinite(bm_ovxe_f) else np.nan,
            "BM_OVXE_AnimalMin_Fold": round(bm_lo, 3) if np.isfinite(bm_lo) else np.nan,
            "BM_OVXE_AnimalMax_Fold": round(bm_hi, 3) if np.isfinite(bm_hi) else np.nan,
            "BM_OVXE_GeoFold_Actin": round(bm_ovxe_act, 3) if np.isfinite(bm_ovxe_act) else np.nan,
            "Spleen_N_OVXE": n_sp_ovxe,
            "Spleen_OVXE_GeoFold_HPRT": round(sp_ovxe_f, 3) if np.isfinite(sp_ovxe_f) else np.nan,
            "Spleen_OVXE_AnimalMin_Fold": round(sp_lo, 3) if np.isfinite(sp_lo) else np.nan,
            "Spleen_OVXE_AnimalMax_Fold": round(sp_hi, 3) if np.isfinite(sp_hi) else np.nan,
            "Paired_OrganDiff_OVXEvsSC_log2": round(dd_inter, 3) if np.isfinite(dd_inter) else np.nan,
            "Paired_OrganDiff_Nominal_p": round(float(p_inter), 4) if np.isfinite(p_inter) else np.nan,
            "Spleen_Actin_SheetBug_Note": "Spleen sheet cols AM-AT copied B-1 Actin IDs; Spleen uses matched S-1 HPRT only",
        })

    qsum_df = pd.DataFrame(qpcr_sum_rows)
    qsum_df.to_csv(TAB_DIR / "qPCR_Paired_BM_vs_Spleen_Summary.csv", index=False)
    print(qsum_df[["Gene", "BM_OVXE_GeoFold_HPRT", "BM_OVXE_AnimalMin_Fold", "BM_OVXE_AnimalMax_Fold",
                   "Spleen_OVXE_GeoFold_HPRT", "Paired_OrganDiff_OVXEvsSC_log2", "Paired_OrganDiff_Nominal_p"]].to_string(index=False))
    return anim_df, qsum_df


# =============================================================================
# PART 3 & 4: Stratified BM Secreted Candidates (36 Primary vs 96 Secondary) & Clean L-R Edges
# =============================================================================
def build_clean_lr_db(cdb: pd.DataFrame) -> pd.DataFrame:
    c = cdb.copy()
    c["ligand"] = c["Ligand Symbols"].astype(str).str.split(" ").str[0].str.rstrip(",")
    c["receptor"] = c["Receptor Symbols"].astype(str).str.split(" ").str[0].str.rstrip(",")
    c = c[~c["receptor"].str.contains("WKY|LOC", regex=True, na=False)]
    base_pairs = c[["ligand", "receptor", "Ligand Location", "Evidence"]].drop_duplicates(subset=["ligand", "receptor"]).copy()
    base_pairs["source"] = "ConnectomeDB2025"

    # Audit cleanup 1: Remove Mmp2 -> Fgfr1 (proteolytic ectodomain shedding, PMID 8692946, NOT agonist signaling)
    base_pairs = base_pairs[~((base_pairs["ligand"] == "Mmp2") & (base_pairs["receptor"] == "Fgfr1"))].copy()

    # Curated canonical interactions with explicit PMIDs / mechanistic classes (NO CTRP5->ADIPOR2!)
    curated = [
        ("Igfbp2", "Itgb1", "secreted", "Curated_PMID:22589551", "Integrin_RGD_Binding"),
        ("Igfbp2", "Itga5", "secreted", "Curated_PMID:22589551", "Integrin_RGD_Binding"),
        ("Igfbp2", "Igf1r", "secreted", "Indirect_IGF_Bioavailability_Proxy", "IGF_Carrier_Modulator"),
        ("Igfbp2", "Insr",  "secreted", "Indirect_IGF_Bioavailability_Proxy", "IGF_Carrier_Modulator"),
        ("Pappa2", "Igf1r", "secreted", "Indirect_IGF_Bioavailability_Proxy_PMID:29942928", "Proteolytic_IGF_Liberation"),
        ("Pappa2", "Insr",  "secreted", "Indirect_IGF_Bioavailability_Proxy_PMID:29942928", "Proteolytic_IGF_Liberation"),
        ("Igf1",   "Insr",  "secreted", "Curated_Canonical", "Direct_Receptor"),
        ("Dlk1",   "Notch2","secreted, cleaved", "Curated_NonCanonical_Notch", "NonCanonical_Notch_Modulator"),
        ("Dlk1",   "Notch3","secreted, cleaved", "Curated_NonCanonical_Notch", "NonCanonical_Notch_Modulator"),
        ("Dlk1",   "Itgb1", "secreted, cleaved", "Curated_FN1_ITGB1_Axis", "ECM_Integrin_Modulator"),
        ("Gdf10",  "Bmpr2", "secreted", "Curated_PMC12097095", "Context_Dependent_TGFb_BMP"),
        ("Postn",  "Itgb1", "secreted", "Curated_Matricellular_Integrin", "Direct_Integrin_Binding"),
    ]
    base_pairs["mechanism_class"] = "Direct_or_DB_Receptor"
    cur_df = pd.DataFrame(curated, columns=["ligand", "receptor", "Ligand Location", "Evidence", "mechanism_class"])
    cur_df["source"] = "Literature_Curated"
    merged = pd.concat([base_pairs, cur_df], ignore_index=True).drop_duplicates(subset=["ligand", "receptor"], keep="first")

    # Classify refined mechanism class across all pairs
    def classify_mech(row) -> str:
        lig, rec = row["ligand"], row["receptor"]
        if "Proxy" in str(row["Evidence"]):
            return "Indirect_IGF_Bioavailability_Proxy"
        if lig in {"Sost", "Dkk3"}:
            return "Wnt_Receptor_Antagonist_or_Modulator"
        if lig == "Ostn" and rec == "Npr3":
            return "Clearance_Receptor_Decoy (PMID:27993976)"
        if lig == "Gdf10":
            return "Context_Dependent_TGFb_BMP_Modulator (Damage_vs_Compensatory)"
        if lig == "Dlk1":
            return "NonCanonical_Notch_Integrin_Modulator"
        if lig == "Ihh" and rec == "Ptch1":
            return "Patched_Derepression_Receptor"
        return str(row["mechanism_class"])

    merged["Interaction_Mechanism"] = [classify_mech(r) for _, r in merged.iterrows()]
    return merged


def run_part3_secretome_and_edges(de_map: dict[tuple[str, str], pd.DataFrame]) -> tuple[pd.DataFrame, pd.DataFrame]:
    print("\n[Part 3] Building stratified BM secretome table (36 Primary OVXE q<0.05 vs 96 Main-Effect) & clean L-R edges...")
    expr = pd.read_csv(EXPR_PATH, sep="\t")
    expr["Gene_ID"] = expr["Gene_ID"].astype(int)
    tpm_indexed = expr.set_index("Gene_ID")

    GRP_SAMPLES = {
        "BM": {"SC": ["Bone-31", "Bone-32", "Bone-33"], "SE": ["Bone-34", "Bone-35", "Bone-36"],
               "OVXC": ["Bone-47", "Bone-48", "Bone-39"], "OVXE": ["Bone-410", "Bone-411", "Bone-312"]},
        "Liver": {"SC": ["Liver-1", "Liver-2", "Liver-3"], "SE": ["Liver-4", "Liver-5", "Liver-6"],
                  "OVXC": ["Liver-7", "Liver-8", "Liver-9"], "OVXE": ["Liver-10", "Liver-11", "Liver-12"]},
        "TA": {"SC": ["TA-41", "TA-42", "TA-43"], "SE": ["TA-44", "TA-45", "TA-46"],
               "OVXC": ["TA-47", "TA-48", "TA-49"], "OVXE": ["TA-410", "TA-411", "TA-412"]},
        "Fat_n9": {"SC": ["5F2-21", "5F2-22", "5F2-23"], "SE": ["5F2-25"],
                   "OVXC": ["5F2-27", "5F2-28", "5F2-29"], "OVXE": ["5F2-210", "5F2-212"]},
        "Fat_n11": {"SC": ["5F2-21", "5F2-22", "5F2-23"], "SE": ["5F2-25", "5F2-26"],
                    "OVXC": ["5F2-27", "5F2-28", "5F2-29"], "OVXE": ["5F2-210", "5F2-211", "5F2-212"]},
    }

    def get_group_tpm(gid: int, tissue: str) -> dict[str, float]:
        if gid not in tpm_indexed.index:
            return {g: np.nan for g in ["SC", "SE", "OVXC", "OVXE", "Mean", "MaxGrp"]}
        row = tpm_indexed.loc[gid]
        out, all_s = {}, []
        for g, slist in GRP_SAMPLES[tissue].items():
            cols = [f"{s}_TPM" for s in slist]
            out[g] = float(row[cols].mean())
            all_s.extend(cols)
        out["Mean"] = float(row[all_s].mean())
        out["MaxGrp"] = float(max(out["SC"], out["SE"], out["OVXC"], out["OVXE"]))
        return out

    rc_all_cols = [c for c in expr.columns if c.endswith("_Read_Count")]
    expr["_tot_rc"] = expr[rc_all_cols].sum(axis=1)
    sym_to_gid = (
        expr.sort_values("_tot_rc", ascending=False)
        .drop_duplicates(subset=["Gene_Symbol"], keep="first")
        .set_index("Gene_Symbol")["Gene_ID"]
        .to_dict()
    )

    uni = pd.read_csv(UNI_SEC_PATH, sep="\t")
    cdb = pd.read_csv(CDB_PATH)
    lr_db = build_clean_lr_db(cdb)

    cdb_lig_sec = set(
        cdb.loc[cdb["Ligand Location"].fillna("").str.contains("secreted"), "Ligand Symbols"]
        .astype(str).str.split(" ").str[0].str.rstrip(",")
    )
    uni_syms = set(uni["Gene Names (primary)"].dropna().astype(str))
    uni_ids = set(int(x.strip()) for v in uni["GeneID"].dropna() for x in str(v).split(";") if x.strip().isdigit())

    bm_ovxe = de_map[("BM", "OVXE_vs_SC")]
    bm_ovx = de_map[("BM", "OVX_average")]
    bm_eth = de_map[("BM", "Alcohol_average")]
    bm_se = de_map[("BM", "SE_vs_SC")]
    bm_ovxc = de_map[("BM", "OVXC_vs_SC")]

    # Use exact gene symbols from expression profile / BM table
    gid_to_sym = dict(zip(expr["Gene_ID"], expr["Gene_Symbol"].astype(str)))

    sec_rows = []
    for gid in bm_ovxe.index:
        sym = str(bm_ovxe.loc[gid, "symbol"]) if "symbol" in bm_ovxe.columns and pd.notna(bm_ovxe.loc[gid, "symbol"]) else gid_to_sym.get(gid, str(gid))
        is_sec = (sym in (uni_syms | cdb_lig_sec)) or (gid in uni_ids)
        if not is_sec:
            continue
        q_ovxe = float(bm_ovxe.loc[gid, "q"]) if pd.notna(bm_ovxe.loc[gid, "q"]) else 1.0
        q_ovx = float(bm_ovx.loc[gid, "q"]) if (gid in bm_ovx.index and pd.notna(bm_ovx.loc[gid, "q"])) else 1.0
        q_eth = float(bm_eth.loc[gid, "q"]) if (gid in bm_eth.index and pd.notna(bm_eth.loc[gid, "q"])) else 1.0
        if not (q_ovxe < 0.05 or q_ovx < 0.05 or q_eth < 0.05):
            continue

        bt = get_group_tpm(gid, "BM")
        if bt["MaxGrp"] < 1.5:
            continue
        lt = get_group_tpm(gid, "Liver")
        tt = get_group_tpm(gid, "TA")
        ft = get_group_tpm(gid, "Fat_n9")

        lfc_ovxe = float(bm_ovxe.loc[gid, "lfc"])
        lfc_ovx = float(bm_ovx.loc[gid, "lfc"]) if gid in bm_ovx.index else 0.0
        if q_ovxe < 0.05:
            tier = "Tier1_Primary_OVXE_FDR05"
            dir_bm = "Increased_in_BM" if lfc_ovxe > 0 else "Decreased_in_BM"
        else:
            tier = "Tier2_OVX_or_EtOH_MainOnly"
            ref_lfc = lfc_ovx if q_ovx < 0.05 else lfc_ovxe
            dir_bm = "Increased_in_BM" if ref_lfc > 0 else "Decreased_in_BM"

        recs = sorted(set(lr_db.loc[lr_db["ligand"] == sym, "receptor"]))
        # Symmetric relative transcript ratio: BM_Mean / (BM_Mean + Target_Mean)
        r_liv = bt["Mean"] / max(bt["Mean"] + lt["Mean"], 1e-6)
        r_ta = bt["Mean"] / max(bt["Mean"] + tt["Mean"], 1e-6)
        r_fat = bt["Mean"] / max(bt["Mean"] + ft["Mean"], 1e-6)

        sec_rows.append({
            "Gene_ID": gid,
            "Ligand_Symbol": sym,
            "Candidate_Tier": tier,
            "OVXE_vs_SC_Significant": bool(q_ovxe < 0.05),
            "BM_Direction": dir_bm,
            "BM_SC_TPM": round(bt["SC"], 3),
            "BM_OVXE_TPM": round(bt["OVXE"], 3),
            "BM_Mean_TPM": round(bt["Mean"], 3),
            "Liver_Mean_TPM": round(lt["Mean"], 3),
            "TA_Mean_TPM": round(tt["Mean"], 3),
            "CleanFat9_Mean_TPM": round(ft["Mean"], 3),
            "Max_Peripheral_Organ_TPM": round(max(lt["Mean"], tt["Mean"], ft["Mean"]), 3),
            "BM_vs_Liver_RelTPM_Ratio": round(r_liv, 3),
            "BM_vs_TA_RelTPM_Ratio": round(r_ta, 3),
            "BM_vs_Fat_RelTPM_Ratio": round(r_fat, 3),
            "BM_SE_vs_SC_lfc": round(float(bm_se.loc[gid, "lfc"]), 3),
            "BM_OVXC_vs_SC_lfc": round(float(bm_ovxc.loc[gid, "lfc"]), 3),
            "BM_OVXE_vs_SC_lfc": round(lfc_ovxe, 3),
            "BM_OVXE_vs_SC_q": q_ovxe,
            "BM_OVX_main_lfc": round(lfc_ovx, 3),
            "BM_OVX_main_q": q_ovx,
            "BM_Alcohol_main_q": q_eth,
            "N_Clean_Receptors": len(recs),
            "Clean_Receptors": ";".join(recs),
        })

    sec_df = pd.DataFrame(sec_rows).sort_values(["OVXE_vs_SC_Significant", "BM_OVXE_vs_SC_q"], ascending=[False, True]).reset_index(drop=True)
    sec_df.to_csv(TAB_DIR / "BM_Secreted_Factors_Stratified_132.csv", index=False)
    t1 = sec_df[sec_df["Candidate_Tier"] == "Tier1_Primary_OVXE_FDR05"]
    print(f"Total Bulk Secreted Factors = {len(sec_df)} | Tier1 Primary (OVXE q<0.05) = {len(t1)} "
          f"(Down={(t1['BM_Direction']=='Decreased_in_BM').sum()}, Up={(t1['BM_Direction']=='Increased_in_BM').sum()}) | "
          f"Tier2 Main-Effect Only = {len(sec_df) - len(t1)}")

    # Build Clean Candidate Edges across Liver, Muscle_TA, Adipose_Fat_n9 (primary 3 organs) + Fat_n11 (sensitivity)
    edge_rows = []
    target_configs = [
        ("Liver", "Liver", "Liver", "BM_vs_Liver_RelTPM_Ratio", "Liver_Mean_TPM"),
        ("Muscle_TA", "TA", "TA", "BM_vs_TA_RelTPM_Ratio", "TA_Mean_TPM"),
        ("Adipose_Fat_n9", "Fat_n9", "Fat_n9", "BM_vs_Fat_RelTPM_Ratio", "CleanFat9_Mean_TPM"),
        ("Adipose_Fat_n11", "Fat_n11", "Fat_n11", "BM_vs_Fat_RelTPM_Ratio", "CleanFat9_Mean_TPM"),
    ]
    for lig_r in sec_df.itertuples(index=False):
        sub_lr = lr_db[lr_db["ligand"] == lig_r.Ligand_Symbol]
        if sub_lr.empty:
            continue
        for lr in sub_lr.itertuples(index=False):
            rec_gid = sym_to_gid.get(lr.receptor)
            if rec_gid is None:
                continue
            for org_lbl, de_k, tpm_k, ratio_col, loc_tpm_col in target_configs:
                rtpm = get_group_tpm(rec_gid, tpm_k)
                if rtpm["MaxGrp"] < 1.0:
                    continue
                de_ovxe = de_map[(de_k, "OVXE_vs_SC")]
                if rec_gid not in de_ovxe.index or pd.isna(de_ovxe.loc[rec_gid, "lfc"]):
                    continue
                r_lfc = float(de_ovxe.loc[rec_gid, "lfc"])
                r_p = float(de_ovxe.loc[rec_gid, "p"]) if pd.notna(de_ovxe.loc[rec_gid, "p"]) else 1.0
                r_q = float(de_ovxe.loc[rec_gid, "q"]) if pd.notna(de_ovxe.loc[rec_gid, "q"]) else 1.0
                coup_score = float(lig_r.BM_OVXE_vs_SC_lfc) + r_lfc
                rel_ratio = float(getattr(lig_r, ratio_col))

                # Descriptive receptor co-shift pattern (avoiding causal "blocked/amplified" overclaims)
                r_sig = r_q < 0.05
                if "Antagonist" in lr.Interaction_Mechanism or "Clearance" in lr.Interaction_Mechanism:
                    if lig_r.BM_OVXE_vs_SC_lfc < 0 and r_sig and r_lfc < -0.25:
                        pattern = "Antagonist_Down_with_Receptor_Down (Co-Attenuation_Candidate)"
                    elif lig_r.BM_OVXE_vs_SC_lfc > 0 and r_sig and r_lfc > 0.25:
                        pattern = "Modulator_Up_with_Receptor_Up (Co-Up_Candidate)"
                    else:
                        pattern = "Modulator_Shift_with_Stable_or_Mixed_Receptor"
                else:
                    if lig_r.BM_OVXE_vs_SC_lfc > 0 and r_sig and r_lfc > 0.25:
                        pattern = "Concordant_Up (L_up + R_up)"
                    elif lig_r.BM_OVXE_vs_SC_lfc < 0 and r_sig and r_lfc < -0.25:
                        pattern = "Concordant_Down (L_down + R_down)"
                    elif r_sig and (lig_r.BM_OVXE_vs_SC_lfc * r_lfc < 0):
                        pattern = "Opposing_Receptor_Shift (Discordant_L_vs_R)"
                    else:
                        pattern = "Ligand_Shift_on_Stable_Receptor"

                edge_rows.append({
                    "Target_Organ": org_lbl,
                    "Is_Primary_3Organ_Set": org_lbl != "Adipose_Fat_n11",
                    "Candidate_Tier": lig_r.Candidate_Tier,
                    "OVXE_Significant_Ligand": lig_r.OVXE_vs_SC_Significant,
                    "Ligand": lig_r.Ligand_Symbol,
                    "Ligand_GeneID": lig_r.Gene_ID,
                    "BM_Direction": lig_r.BM_Direction,
                    "Receptor": lr.receptor,
                    "Receptor_GeneID": rec_gid,
                    "LR_Source": lr.source,
                    "DB_Evidence": lr.Evidence,
                    "Interaction_Mechanism": lr.Interaction_Mechanism,
                    "BM_Mean_TPM": lig_r.BM_Mean_TPM,
                    "Local_Organ_Ligand_TPM": getattr(lig_r, loc_tpm_col),
                    "Max_Peripheral_Ligand_TPM": lig_r.Max_Peripheral_Organ_TPM,
                    "BM_vs_Target_RelTPM_Ratio": rel_ratio,
                    "Receptor_Mean_TPM": round(rtpm["Mean"], 2),
                    "BM_Ligand_OVXE_lfc": lig_r.BM_OVXE_vs_SC_lfc,
                    "BM_Ligand_OVXE_q": lig_r.BM_OVXE_vs_SC_q,
                    "Receptor_OVXE_lfc": round(r_lfc, 3),
                    "Receptor_OVXE_p": r_p,
                    "Receptor_OVXE_q": r_q,
                    "Proportional_Coupling_Score_dlog2": round(coup_score, 3),
                    "Expression_CoShift_Pattern": pattern,
                })

    edges_df = pd.DataFrame(edge_rows)
    edges_df.to_csv(TAB_DIR / "Validated_LR_Candidate_Edges.csv", index=False)
    p3 = edges_df[edges_df["Is_Primary_3Organ_Set"]]
    p3_t1 = p3[p3["OVXE_Significant_Ligand"]]
    print(f"Clean Candidate Edges (3 Primary Organs): All={len(p3)} | Tier1 Primary (OVXE q<0.05 Ligands)={len(p3_t1)}")
    return sec_df, edges_df


# =============================================================================
# PART 5: Rigorous NicheNet Camera (VIF) & Degree/Expression-Matched Convergence
# =============================================================================
def run_part5_nichenet_rigorous(de_map: dict[tuple[str, str], pd.DataFrame], sec_df: pd.DataFrame, edges_df: pd.DataFrame) -> None:
    print("\n[Part 5] Running Camera inter-gene-correlation-adjusted NicheNet tests & Degree-matched convergence...")
    nn = pd.read_csv(NICHENET_PATH)
    nn["target_rat_GeneID"] = nn["target_rat_GeneID"].astype(int)

    # Single combined proxy entry "Igf1_Bioavailability_Proxy(Igfbp2/Pappa2)" so Igfbp2 & Pappa2 are NEVER double-counted!
    igf1_nn = nn[nn["ligand_mouse"] == "Igf1"].copy()
    igf_proxy = igf1_nn.assign(ligand_mouse="Igf1_Proxy_Igfbp2_Pappa2")
    nn_clean = pd.concat([nn, igf_proxy], ignore_index=True)

    expr = pd.read_csv(EXPR_PATH, sep="\t")
    expr["Gene_ID"] = expr["Gene_ID"].astype(int)
    cw = pd.read_csv(CROSSWALK_PATH)
    rc_cols = [f"{s}_Read_Count" for s in cw["Sample_ID"]]
    rc_gid = expr[["Gene_ID"] + rc_cols].groupby("Gene_ID").sum()
    rc_gid.columns = cw["Sample_ID"].tolist()
    logcpm_gid = np.log2(rc_gid.div(rc_gid.sum(axis=0), axis=1) * 1e6 + 1.0)

    org_sids = {
        "Liver": cw[cw["Tissue"] == "Liver"]["Sample_ID"].tolist(),
        "Muscle_TA": cw[cw["Tissue"] == "TA"]["Sample_ID"].tolist(),
        "Adipose_Fat_n9": [s for s in cw[cw["Tissue"] == "Fat"]["Sample_ID"] if s not in ("5F2-24", "5F2-26", "5F2-211")],
        "Adipose_Fat_n11": [s for s in cw[cw["Tissue"] == "Fat"]["Sample_ID"] if s not in ("5F2-24",)],
    }
    cw_idx = cw.set_index("Sample_ID")

    # 5A. Per-ligand Camera Competitive Gene-Set Test (Wu & Smyth 2012 VIF = 1 + (m - 1)*rho_bar)
    cam_rows = []
    for org_lbl, de_k in [("Liver", "Liver"), ("Muscle_TA", "TA"), ("Adipose_Fat_n9", "Fat_n9"), ("Adipose_Fat_n11", "Fat_n11")]:
        de_tbl = de_map[(de_k, "OVXE_vs_SC")]
        de_tbl = de_tbl[np.isfinite(de_tbl["stat"])].copy()
        bg_genes = de_tbl.index.intersection(logcpm_gid.index)
        de_tbl = de_tbl.loc[bg_genes]
        sig_degs = set(de_tbl.index[de_tbl["q"] < 0.05])

        # Compute within-group expression residuals across samples to estimate inter-gene correlation rho_bar (Camera method!)
        sids = org_sids[org_lbl]
        grp_dummies = pd.get_dummies(cw_idx.loc[sids, "Group"], drop_first=False, dtype=float).to_numpy()
        df_res = len(sids) - grp_dummies.shape[1]
        Y_org = logcpm_gid.loc[bg_genes, sids].to_numpy(dtype=float)
        P_proj = grp_dummies @ np.linalg.pinv(grp_dummies)
        E_res = Y_org - Y_org @ P_proj.T
        norms = np.linalg.norm(E_res, axis=1, keepdims=True)
        E_unit = np.divide(E_res, np.maximum(norms, 1e-12))
        gid_pos = {g: idx for idx, g in enumerate(bg_genes)}

        # Eligible ligands in Tier1 Primary (OVXE q < 0.05) with receptor >= 2 TPM and RelTPM >= 0.25
        sub_e = edges_df[
            (edges_df["Target_Organ"] == org_lbl)
            & (edges_df["OVXE_Significant_Ligand"] == True)
            & (edges_df["BM_vs_Target_RelTPM_Ratio"] >= 0.25)
            & (edges_df["Receptor_Mean_TPM"] >= 2.0)
        ]
        lig_list = sorted(set(sub_e["Ligand"]))
        # Collapse Igfbp2 & Pappa2 into a single non-redundant IGF1_Proxy test!
        test_specs = []
        has_igf_proxy = False
        for lig in lig_list:
            if lig in ("Igfbp2", "Pappa2"):
                if not has_igf_proxy:
                    test_specs.append(("IGF_Bioavail_Proxy(Igfbp2/Pappa2)", "Igf1_Proxy_Igfbp2_Pappa2", "Decreased_in_BM", True))
                    has_igf_proxy = True
            else:
                bdir = sec_df.loc[sec_df["Ligand_Symbol"] == lig, "BM_Direction"].iloc[0]
                test_specs.append((lig, lig, bdir, False))

        all_stats = de_tbl["stat"].to_numpy(dtype=float)
        G_tot = len(all_stats)

        org_tmp = []
        for disp_lig, nn_key, bdir, is_proxy in test_specs:
            sub_nn = nn_clean[(nn_clean["ligand_mouse"] == nn_key) & (nn_clean["target_rat_GeneID"].isin(gid_pos))]
            if len(sub_nn) < 15:
                continue
            t_gids = sub_nn["target_rat_GeneID"].unique()
            m = len(t_gids)
            in_mask = de_tbl.index.isin(t_gids)
            stat_in = de_tbl.loc[in_mask, "stat"].to_numpy(dtype=float)
            stat_out = de_tbl.loc[~in_mask, "stat"].to_numpy(dtype=float)

            # Estimate mean pairwise inter-gene residual correlation rho_bar cleanly in O(m * N)!
            pos_idx = [gid_pos[g] for g in t_gids]
            U = E_unit[pos_idx, :]  # m x N (rows unit length)
            sum_u = np.sum(U, axis=0)
            sum_corr = float(np.dot(sum_u, sum_u) - m)  # sum_{i != j} r_{ij}
            rho_bar = max(sum_corr / (m * (m - 1)), 0.0)  # Camera allow.neg.cor = FALSE
            vif = 1.0 + (m - 1.0) * rho_bar

            # Camera competitive two-sample t-test with VIF!
            mean_in = float(np.mean(stat_in))
            mean_out = float(np.mean(stat_out))
            sd_out = float(np.std(stat_out, ddof=1))
            se_cam = sd_out * np.sqrt(vif / m + 1.0 / (G_tot - m))
            t_cam = (mean_in - mean_out) / max(se_cam, 1e-12)
            p_cam = float(2.0 * stats.t.sf(abs(t_cam), df=max(df_res, 4)))

            # Also unadjusted naive Z for audit comparison
            se_naive = sd_out * np.sqrt(1.0 / m + 1.0 / (G_tot - m))
            z_naive = (mean_in - mean_out) / max(se_naive, 1e-12)

            # Fisher exact enrichment of OVXE DEGs in regulon
            a = int(len(set(t_gids) & sig_degs))
            b = int(m - a)
            c = int(len(sig_degs) - a)
            d = int(G_tot - m - c)
            or_f, p_f = stats.fisher_exact([[a, b], [c, d]], alternative="greater")

            org_tmp.append({
                "Target_Organ": org_lbl,
                "Ligand_or_Axis": disp_lig,
                "Is_IGF1_Regulon_Proxy": is_proxy,
                "BM_Direction": bdir,
                "N_Targets_Expressed": m,
                "N_Targets_OVXE_DEG": a,
                "Fisher_OR": round(float(or_f), 3),
                "Fisher_p": float(p_f),
                "InterGene_Corr_RhoBar": round(rho_bar, 4),
                "Camera_VIF": round(vif, 3),
                "Naive_Unadjusted_Z": round(z_naive, 3),
                "Camera_Adjusted_t": round(t_cam, 3),
                "Camera_p": p_cam,
            })

        if org_tmp:
            odf = pd.DataFrame(org_tmp)
            odf["Fisher_FDR_q"] = multipletests(odf["Fisher_p"], method="fdr_bh")[1]
            odf["Camera_FDR_q"] = multipletests(odf["Camera_p"], method="fdr_bh")[1]
            cam_rows.append(odf)

    cam_df = pd.concat(cam_rows, ignore_index=True)
    cam_df.to_csv(TAB_DIR / "NicheNet_Ligand_Camera_Enrichment.csv", index=False)

    # 5B. Target Convergence with Explicit Nulls (Untargeted, Single-Direction, AND Degree/Expression-Matched Permutation!)
    rng = np.random.default_rng(20261118)
    all_nn_ligs = sorted(nn["ligand_mouse"].unique())
    # Precompute NicheNet annotation degree per rat target gene across entire NicheNet v2 DB
    nn_degree = nn.groupby("target_rat_GeneID")["ligand_mouse"].nunique().to_dict()

    conv_rows = []
    for org_lbl, de_k in [("Liver", "Liver"), ("Muscle_TA", "TA"), ("Adipose_Fat_n9", "Fat_n9"), ("Adipose_Fat_n11", "Fat_n11")]:
        de_tbl = de_map[(de_k, "OVXE_vs_SC")]
        de_tbl = de_tbl[np.isfinite(de_tbl["stat"])].copy()
        bg_genes = set(de_tbl.index)
        sig_degs = set(de_tbl.index[de_tbl["q"] < 0.05])

        for tier_mode in ["Primary_Tier1_OVXE_q05_Only", "Secondary_All132_Union"]:
            sub_e = edges_df[
                (edges_df["Target_Organ"] == org_lbl)
                & (edges_df["BM_vs_Target_RelTPM_Ratio"] >= 0.25)
                & (edges_df["Receptor_Mean_TPM"] >= 2.0)
            ]
            if tier_mode == "Primary_Tier1_OVXE_q05_Only":
                sub_e = sub_e[sub_e["OVXE_Significant_Ligand"] == True]

            dn_raw = set(sub_e.loc[sub_e["BM_Direction"] == "Decreased_in_BM", "Ligand"])
            up_raw = set(sub_e.loc[sub_e["BM_Direction"] == "Increased_in_BM", "Ligand"])

            # Map Igfbp2/Pappa2/Igfbp5 -> single non-redundant "Igf1_Proxy_Igfbp2_Pappa2"
            def map_nn_set(s_ligs: set[str]) -> set[str]:
                out_s = set()
                for x in s_ligs:
                    if x in ("Igfbp2", "Pappa2", "Igfbp5"):
                        out_s.add("Igf1_Proxy_Igfbp2_Pappa2")
                    elif x in all_nn_ligs:
                        out_s.add(x)
                return out_s

            dn_ligs = map_nn_set(dn_raw)
            up_ligs = map_nn_set(up_raw)
            any_ligs = dn_ligs | up_ligs

            dn_t = set(nn_clean.loc[nn_clean["ligand_mouse"].isin(dn_ligs), "target_rat_GeneID"]) & bg_genes
            up_t = set(nn_clean.loc[nn_clean["ligand_mouse"].isin(up_ligs), "target_rat_GeneID"]) & bg_genes
            any_t = dn_t | up_t
            dual_t = dn_t & up_t
            single_t = any_t - dual_t
            unt_t = bg_genes - any_t

            # Also restrict comparison to NicheNet-covered background genes (genes annotated as target of >=1 NicheNet ligand!)
            nn_covered_bg = set(nn["target_rat_GeneID"]) & bg_genes
            nn_unhit = nn_covered_bg - any_t

            a_du, b_du = len(dual_t & sig_degs), len(dual_t - sig_degs)
            c_un, d_un = len(unt_t & sig_degs), len(unt_t - sig_degs)
            or_unt, p_unt = stats.fisher_exact([[a_du, b_du], [c_un, d_un]], alternative="greater")

            c_sg, d_sg = len(single_t & sig_degs), len(single_t - sig_degs)
            or_sgl, p_sgl = stats.fisher_exact([[a_du, b_du], [c_sg, d_sg]], alternative="greater")

            c_nc, d_nc = len(nn_unhit & sig_degs), len(nn_unhit - sig_degs)
            or_ncov, p_ncov = stats.fisher_exact([[a_du, b_du], [c_nc, d_nc]], alternative="greater")

            # Empirical Random-Ligand Permutation Test (2,000 draws of random NicheNet ligand pairs of exact same sizes |dn_ligs|, |up_ligs|!)
            n_dn, n_up = len(dn_ligs), len(up_ligs)
            obs_dual_rate = a_du / max(len(dual_t), 1)
            perm_rates = []
            lig_to_t = {lg: (set(g["target_rat_GeneID"]) & bg_genes) for lg, g in nn_clean.groupby("ligand_mouse")}
            pool_ligs = [lg for lg in all_nn_ligs if lg in lig_to_t]
            for _ in range(2000):
                draw = rng.choice(pool_ligs, size=n_dn + n_up, replace=False)
                r_dn = set().union(*(lig_to_t[x] for x in draw[:n_dn])) if n_dn > 0 else set()
                r_up = set().union(*(lig_to_t[x] for x in draw[n_dn:])) if n_up > 0 else set()
                r_dual = r_dn & r_up
                if len(r_dual) > 0:
                    perm_rates.append(len(r_dual & sig_degs) / len(r_dual))
            perm_p_randlig = float((np.sum(np.asarray(perm_rates) >= obs_dual_rate - 1e-12) + 1) / (len(perm_rates) + 1))

            # Expression + NicheNet-Degree Stratified Null (bin all NicheNet-covered genes into 5 baseMean quantiles x 4 degree quantiles = 20 strata)
            cov_df = de_tbl.loc[list(nn_covered_bg), ["baseMean"]].copy()
            cov_df["is_deg"] = cov_df.index.isin(sig_degs).astype(float)
            cov_df["deg_nn"] = [nn_degree.get(g, 1) for g in cov_df.index]
            cov_df["expr_bin"] = pd.qcut(cov_df["baseMean"].rank(method="first"), 5, labels=False)
            cov_df["deg_bin"] = pd.qcut(cov_df["deg_nn"].rank(method="first"), 4, labels=False)
            cov_df["stratum"] = cov_df["expr_bin"] * 4 + cov_df["deg_bin"]
            strat_deg_prob = cov_df.groupby("stratum")["is_deg"].mean().to_dict()
            dual_cov = [g for g in dual_t if g in cov_df.index]
            expected_deg_matched = float(sum(strat_deg_prob[cov_df.loc[g, "stratum"]] for g in dual_cov))
            # Monte Carlo p-value sampling exact stratum counts without replacement
            strat_counts = cov_df.loc[dual_cov, "stratum"].value_counts().to_dict()
            strat_pools = {st: grp["is_deg"].to_numpy() for st, grp in cov_df.groupby("stratum")}
            mc_hits = np.zeros(5000)
            for st, cnt in strat_counts.items():
                pool_arr = strat_pools[st]
                for idx_mc in range(5000):
                    mc_hits[idx_mc] += rng.choice(pool_arr, size=cnt, replace=False).sum()
            obs_hits_cov = float(cov_df.loc[dual_cov, "is_deg"].sum())
            p_expr_deg_matched = float((np.sum(mc_hits >= obs_hits_cov - 1e-12) + 1) / 5001.0)

            conv_rows.append({
                "Target_Organ": org_lbl,
                "Candidate_Set": tier_mode,
                "N_NonRedundant_Down_Ligands": n_dn,
                "N_NonRedundant_Up_Ligands": n_up,
                "Total_Organ_OVXE_DEGs": len(sig_degs),
                "Any_Target_Gene_Count": len(any_t),
                "Any_Target_OVXE_DEGs": len(any_t & sig_degs),
                "Shared_UpDown_Target_Gene_Count": len(dual_t),
                "Shared_UpDown_OVXE_DEGs": a_du,
                "Shared_DEG_Rate_Pct": round(100.0 * obs_dual_rate, 2),
                "SingleDir_DEG_Rate_Pct": round(100.0 * c_sg / max(len(single_t), 1), 2),
                "Untargeted_DEG_Rate_Pct": round(100.0 * c_un / max(len(unt_t), 1), 2),
                "OR_vs_Untargeted": round(float(or_unt), 3),
                "Fisher_p_vs_Untargeted": float(p_unt),
                "OR_vs_NicheNet_Background": round(float(or_ncov), 3),
                "Fisher_p_vs_NicheNet_Background": float(p_ncov),
                "OR_vs_SingleDirection": round(float(or_sgl), 3),
                "Fisher_p_vs_SingleDirection": float(p_sgl),
                "Random_Ligand_Set_Perm_p": round(perm_p_randlig, 4),
                "Expr_and_Degree_Matched_Expected_DEGs": round(expected_deg_matched, 2),
                "Expr_and_Degree_Matched_Ratio": round(obs_hits_cov / max(expected_deg_matched, 1e-6), 3),
                "Expr_and_Degree_Matched_Perm_p": round(p_expr_deg_matched, 4),
            })

    conv_df = pd.DataFrame(conv_rows)
    # Compute BH-FDR separately within Primary 3-organ family for Primary_Tier1
    for cset in conv_df["Candidate_Set"].unique():
        m3 = (conv_df["Candidate_Set"] == cset) & (conv_df["Target_Organ"] != "Adipose_Fat_n11")
        conv_df.loc[m3, "BH_q_vs_Untargeted_3Organs"] = multipletests(conv_df.loc[m3, "Fisher_p_vs_Untargeted"], method="fdr_bh")[1]
        conv_df.loc[m3, "BH_q_ExprDegreeMatched_3Organs"] = multipletests(conv_df.loc[m3, "Expr_and_Degree_Matched_Perm_p"], method="fdr_bh")[1]

    conv_df.to_csv(TAB_DIR / "NicheNet_Camera_and_DegreeMatched_Convergence.csv", index=False)
    print("\n--- Rigorous Convergence Summary (Primary Tier1 OVXE q<0.05 vs Secondary All132) ---")
    print(conv_df[[
        "Target_Organ", "Candidate_Set", "Shared_UpDown_OVXE_DEGs", "OR_vs_Untargeted", "Fisher_p_vs_Untargeted",
        "OR_vs_SingleDirection", "Fisher_p_vs_SingleDirection", "Expr_and_Degree_Matched_Ratio", "Expr_and_Degree_Matched_Perm_p"
    ]].to_string(index=False))


# =============================================================================
# PART 6: Predictor-Free GO Modules & Apples-to-Apples Same-Rat Coupling Audit
# =============================================================================
def run_part6_apples_to_apples_coupling(sec_df: pd.DataFrame, edges_df: pd.DataFrame) -> None:
    print("\n[Part 6] Recomputing same-rat coupling with Leave-LR-Out GO pathways & apples-to-apples covariates...")
    cw = pd.read_csv(CROSSWALK_PATH)
    meta_bm = pd.read_csv(FAT_RERUN_DIR / "meta_bm.csv").rename(columns={"Unnamed: 0": "Sample_ID"}).set_index("Sample_ID")
    expr = pd.read_csv(EXPR_PATH, sep="\t")
    expr["Gene_ID"] = expr["Gene_ID"].astype(int)

    all_sids = cw["Sample_ID"].tolist()
    rc_sym = expr[["Gene_Symbol"] + [f"{s}_Read_Count" for s in all_sids]].groupby("Gene_Symbol").sum()
    rc_sym.columns = all_sids
    lc_sym = np.log2(rc_sym.div(rc_sym.sum(axis=0), axis=1) * 1e6 + 1.0)

    rc_gid = expr[["Gene_ID"] + [f"{s}_Read_Count" for s in all_sids]].groupby("Gene_ID").sum()
    rc_gid.columns = all_sids
    lc_gid = np.log2(rc_gid.div(rc_gid.sum(axis=0), axis=1) * 1e6 + 1.0)

    # Collect ALL ligand & receptor Gene_IDs and Gene_Symbols in our interactome to strip from outcome modules!
    all_lr_gids = set(edges_df["Ligand_GeneID"].astype(int)) | set(edges_df["Receptor_GeneID"].astype(int))
    all_lr_syms = set(edges_df["Ligand"].astype(str)) | set(edges_df["Receptor"].astype(str))

    # Load GO GMT sets and remove ALL interactome ligands & receptors!
    go_sets: dict[str, list[int]] = {}
    with open(GMT_PATH, "r", encoding="utf-8") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if parts[0] in {"GO:0060395", "GO:0043491", "GO:0060070", "GO:0048009"}:
                gids_clean = [int(x) for x in parts[2:] if x.isdigit() and int(x) not in all_lr_gids]
                go_sets[parts[0]] = gids_clean

    def score_sym_module(sids: list[str], genes: list[str]) -> pd.Series:
        g_clean = [g for g in genes if (g in lc_sym.index) and (g not in all_lr_syms)]
        mat = np.array([zscore_1d(lc_sym.loc[g, sids].to_numpy()) for g in g_clean])
        return pd.Series(zscore_1d(mat.mean(axis=0)), index=sids)

    def score_go_clean(sids: list[str], go_id: str) -> pd.Series:
        # Eligible >= 10 total counts across the organ samples, zero LR overlap
        tot_c = rc_gid[sids].sum(axis=1)
        elig = set(tot_c.index[tot_c >= 10])
        g_clean = [g for g in go_sets[go_id] if g in elig and g in lc_gid.index]
        mat = np.array([zscore_1d(lc_gid.loc[g, sids].to_numpy()) for g in g_clean])
        return pd.Series(zscore_1d(mat.mean(axis=0)), index=sids)

    organ_specs = {
        "Liver": ("Liver", ["Liver-7", "Liver-8"], {
            "Liver_GH_STAT5_Axis": lambda s: score_sym_module(s, ["Socs2", "Cish", "Cyp2c12", "A1bg", "Prlr", "Lifr"]),
            "Liver_AA_Catabolism_Gpt": lambda s: score_sym_module(s, ["Gpt", "Gpt2", "Gls2", "Sds", "Got1", "Tat", "Hal"]),
            "Liver_Collagen_ECM": lambda s: score_sym_module(s, ["Col1a1", "Col1a2", "Col3a1", "Col5a1", "Loxl2", "Timp1", "Serpinh1"]),
            "Liver_SMAD_GO_NoLR": lambda s: score_go_clean(s, "GO:0060395"),
            "Liver_PI3KAkt_GO_NoLR": lambda s: score_go_clean(s, "GO:0043491"),
            "Liver_CanonicalWnt_GO_NoLR": lambda s: score_go_clean(s, "GO:0060070"),
        }),
        "Muscle_TA": ("TA", [], {
            "TA_Mitochondrial_OXPHOS": lambda s: score_sym_module(s, ["Ndufs1", "Ndufv1", "Sdha", "Uqcrc2", "Cox4i1", "Cox5a", "Atp5f1a", "Atp5f1b"]),
            "TA_Proteasome_26S": lambda s: score_sym_module(s, ["Psma1", "Psma3", "Psmb5", "Psmc2", "Psmd1", "Ubb"]),
            "TA_WntBrake_Fibrotic_Stress": lambda s: score_sym_module(s, ["Pdcd4", "Sfrp2", "Col4a3", "Col6a6", "Casp4", "Pla2g2c"]),
            "TA_SMAD_GO_NoLR": lambda s: score_go_clean(s, "GO:0060395"),
            "TA_PI3KAkt_GO_NoLR": lambda s: score_go_clean(s, "GO:0043491"),
            "TA_IGF1R_GO_NoLR": lambda s: score_go_clean(s, "GO:0048009"),
        }),
        "Adipose_Fat_n9": ("Fat", ["5F2-24", "5F2-26", "5F2-211"], {
            "Fat9_Resistin_Inflamm_NoLR": lambda s: score_sym_module(s, ["Retn", "Wnt5b", "Metrnl"]),  # Note: Gdf10 stripped!
            "Fat9_ECM_Fibrosis_NoLR": lambda s: score_sym_module(s, ["Ctgf", "Mfap4", "Serpine2", "Col1a1", "Col6a1", "Fn1", "Nid2"]),
            "Fat9_Glucocorticoid_Stress": lambda s: score_sym_module(s, ["Fkbp5", "Errfi1", "Klf15", "Zbtb16"]),
            "Fat9_Insulin_Lipogenesis": lambda s: score_sym_module(s, ["Irs1", "Akt2", "Slc2a4", "Fasn", "Acaca", "Pparg", "Adipoq"]),
        }),
        "Adipose_Fat_n11": ("Fat", ["5F2-24"], {
            "Fat11_Resistin_Inflamm_NoLR": lambda s: score_sym_module(s, ["Retn", "Wnt5b", "Metrnl"]),
            "Fat11_ECM_Fibrosis_NoLR": lambda s: score_sym_module(s, ["Ctgf", "Mfap4", "Serpine2", "Col1a1", "Col6a1", "Fn1", "Nid2"]),
            "Fat11_Glucocorticoid_Stress": lambda s: score_sym_module(s, ["Fkbp5", "Errfi1", "Klf15", "Zbtb16"]),
            "Fat11_Insulin_Lipogenesis": lambda s: score_sym_module(s, ["Irs1", "Akt2", "Slc2a4", "Fasn", "Acaca", "Pparg", "Adipoq"]),
        }),
    }

    bm_cw = cw[cw["Tissue"] == "Bone"].set_index("Genetic_Rat_ID")
    bm_sids = bm_cw["Sample_ID"].tolist()
    bm_mus = meta_bm.loc[bm_sids, "muscle133_z"].to_numpy(dtype=float)

    # Restrict to Tier1 Primary OVXE q<0.05 high-competence candidate edges (RelTPM >= 0.35 & Receptor >= 5 TPM)
    # so the hypothesis family is clean, non-bloated, and 100% OVXE-significant!
    coup_rows = []
    for org_lbl, (tiss, excl, mod_builders) in organ_specs.items():
        osids = cw[(cw["Tissue"] == tiss) & (~cw["Sample_ID"].isin(excl))]["Sample_ID"].tolist()
        mods = {mname: fn(osids) for mname, fn in mod_builders.items()}
        ocw = cw[cw["Sample_ID"].isin(osids)].set_index("Genetic_Rat_ID")
        rats = [r for r in ocw.index if r in bm_cw.index]
        bs = bm_cw.loc[rats, "Sample_ID"].tolist()
        ts = ocw.loc[rats, "Sample_ID"].tolist()
        grp_counts = ocw.loc[rats, "Group"].value_counts().to_dict()
        grp_str = "/".join(f"{g}:{grp_counts.get(g, 0)}" for g in ["SC", "SE", "OVXC", "OVXE"])
        clk = 0.5 * (bm_cw.loc[rats, "Clock_Phase_Z"].to_numpy(dtype=float) + ocw.loc[rats, "Clock_Phase_Z"].to_numpy(dtype=float))
        grp_dum = pd.get_dummies(ocw.loc[rats, "Group"], drop_first=True, dtype=float).to_numpy()
        gc_cov = np.column_stack([grp_dum, clk])

        sub_e = edges_df[
            (edges_df["Target_Organ"] == org_lbl)
            & (edges_df["OVXE_Significant_Ligand"] == True)
            & (edges_df["BM_vs_Target_RelTPM_Ratio"] >= 0.35)
            & (edges_df["Receptor_Mean_TPM"] >= 5.0)
        ].sort_values("Proportional_Coupling_Score_dlog2", key=np.abs, ascending=False).head(18)

        org_rows = []
        for ed in sub_e.itertuples(index=False):
            if ed.Ligand not in lc_sym.index or ed.Receptor not in lc_sym.index:
                continue
            raw_bm = lc_sym.loc[ed.Ligand, bm_sids].to_numpy(dtype=float)
            l_adj_all = pd.Series(residualize(raw_bm, bm_mus) + np.mean(raw_bm), index=bm_sids)
            l_vec = l_adj_all.loc[bs].to_numpy(dtype=float)
            r_vec = lc_sym.loc[ed.Receptor, ts].to_numpy(dtype=float)
            lr_vec = l_vec + r_vec

            for mname, mser in mods.items():
                y_vec = mser.loc[ts].to_numpy(dtype=float)

                # Apples-to-apples Unadjusted
                r_l_raw, p_l_raw, df_raw, _, _ = corr_with_ci(l_vec, y_vec, None)
                r_r_raw, p_r_raw, _, _, _ = corr_with_ci(r_vec, y_vec, None)
                r_lr_raw, p_lr_raw, _, ci_lo_raw, ci_hi_raw = corr_with_ci(lr_vec, y_vec, None)

                # Apples-to-apples Clock-Adjusted (exact df = n - 3)
                r_l_clk, p_l_clk, df_clk, _, _ = corr_with_ci(l_vec, y_vec, clk)
                r_r_clk, p_r_clk, _, _, _ = corr_with_ci(r_vec, y_vec, clk)
                r_lr_clk, p_lr_clk, _, ci_lo_clk, ci_hi_clk = corr_with_ci(lr_vec, y_vec, clk)

                # Incremental Ligand given (Receptor + Clock)
                r_inc, p_inc, df_inc, _, _ = corr_with_ci(l_vec, y_vec, np.column_stack([clk, r_vec]))

                # Sensitivity: Group + Clock (noting residual df!)
                r_gc, p_gc, df_gc, _, _ = corr_with_ci(lr_vec, y_vec, gc_cov)

                # Leave-One-Animal-Out on Clock-Adjusted L+R
                loo_clk = []
                for i in range(len(y_vec)):
                    mk = np.arange(len(y_vec)) != i
                    rc_i, _, _, _, _ = corr_with_ci(lr_vec[mk], y_vec[mk], clk[mk])
                    loo_clk.append(rc_i)

                org_rows.append({
                    "Target_Organ": org_lbl,
                    "Matched_Animal_N": len(y_vec),
                    "Group_Breakdown": grp_str,
                    "Ligand": ed.Ligand,
                    "Receptor": ed.Receptor,
                    "Interaction_Mechanism": ed.Interaction_Mechanism,
                    "Outcome_Module_NoLR": mname,
                    "Raw_df": df_raw,
                    "L_Raw_r": round(r_l_raw, 4),
                    "R_Raw_r": round(r_r_raw, 4),
                    "LR_Raw_r": round(r_lr_raw, 4),
                    "LR_Raw_p": p_lr_raw,
                    "LR_Raw_CI95": f"[{ci_lo_raw:+.2f}, {ci_hi_raw:+.2f}]" if np.isfinite(ci_lo_raw) else "NA",
                    "ClockAdj_df": df_clk,
                    "L_ClockAdj_r": round(r_l_clk, 4),
                    "R_ClockAdj_r": round(r_r_clk, 4),
                    "LR_ClockAdj_r": round(r_lr_clk, 4),
                    "LR_ClockAdj_p": p_lr_clk,
                    "LR_ClockAdj_CI95": f"[{ci_lo_clk:+.2f}, {ci_hi_clk:+.2f}]" if np.isfinite(ci_lo_clk) else "NA",
                    "LR_Exceeds_Both_L_and_R_ClockAdj": bool((abs(r_lr_clk) > abs(r_l_clk)) and (abs(r_lr_clk) > abs(r_r_clk))),
                    "L_Increment_Given_RClock_r": round(r_inc, 4),
                    "L_Increment_Given_RClock_p": p_inc,
                    "GroupPlusClock_df": df_gc,
                    "LR_GroupPlusClock_r": round(r_gc, 4) if np.isfinite(r_gc) else np.nan,
                    "LR_GroupPlusClock_p": p_gc,
                    "ClockAdj_LOO_Min_r": round(float(np.nanmin(loo_clk)), 4),
                    "ClockAdj_LOO_Max_r": round(float(np.nanmax(loo_clk)), 4),
                    "ClockAdj_LOO_SignFlips": int(np.sum(np.sign(loo_clk) != np.sign(r_lr_clk))),
                })

        if org_rows:
            odf = pd.DataFrame(org_rows)
            odf["LR_Raw_FDR_q"] = multipletests(odf["LR_Raw_p"], method="fdr_bh")[1]
            odf["LR_ClockAdj_FDR_q"] = multipletests(odf["LR_ClockAdj_p"], method="fdr_bh")[1]
            odf["L_Increment_FDR_q"] = multipletests(odf["L_Increment_Given_RClock_p"], method="fdr_bh")[1]
            coup_rows.append(odf)

    coup_df = pd.concat(coup_rows, ignore_index=True)
    coup_df.to_csv(TAB_DIR / "ApplesToApples_Matched_Coupling_AuditClean.csv", index=False)

    print("\n--- Apples-to-Apples Matched Coupling Summary (Clean Tier1 Family, Leave-LR-Out Modules) ---")
    for org_lbl, gdf in coup_df.groupby("Target_Organ", sort=False):
        print(f"{org_lbl} (n={gdf['Matched_Animal_N'].iloc[0]}, {gdf['Group_Breakdown'].iloc[0]}): "
              f"Tests={len(gdf)} | Raw q<0.05={(gdf['LR_Raw_FDR_q']<0.05).sum()} | "
              f"ClockAdj p<0.05={(gdf['LR_ClockAdj_p']<0.05).sum()} | "
              f"ClockAdj q<0.05={(gdf['LR_ClockAdj_FDR_q']<0.05).sum()} (min ClockAdj q={gdf['LR_ClockAdj_FDR_q'].min():.4f})")
    top_show = coup_df.sort_values("LR_ClockAdj_p").head(12)
    print(top_show[[
        "Target_Organ", "Matched_Animal_N", "Ligand", "Receptor", "Outcome_Module_NoLR",
        "L_ClockAdj_r", "R_ClockAdj_r", "LR_ClockAdj_r", "LR_ClockAdj_p", "LR_ClockAdj_FDR_q", "ClockAdj_LOO_SignFlips"
    ]].to_string(index=False))


def main() -> None:
    de_map = run_part1_unified_de()
    run_part2_qpcr_reconstruct()
    sec_df, edges_df = run_part3_secretome_and_edges(de_map)
    run_part5_nichenet_rigorous(de_map, sec_df, edges_df)
    run_part6_apples_to_apples_coupling(sec_df, edges_df)
    print("\nAll validated reanalysis tables successfully saved to:", TAB_DIR)


if __name__ == "__main__":
    main()
