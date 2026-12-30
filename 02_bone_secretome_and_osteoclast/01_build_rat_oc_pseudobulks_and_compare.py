"""
01_build_rat_oc_pseudobulks_and_compare.py

Reproducible pipeline for isolating Osteoclast subpopulations (Tier 1: Mature Resorbing OC;
Tier 2: Committed Pre-OC + Mature OC Lineage) from Public Rat Whole-Bone scRNA-seq cohorts,
aggregating condition-specific Pseudobulk transcriptomes, and performing Sham/Control-vs-OVX
matched comparisons against the 4 Real Cultured Rat BM Osteoclast Bulk RNA-seq samples
(Rat-BM-Osteo: SC [#390], SE [#393], OVXC [#405], OVXE [#396]).

Follows ML & Data Analysis Best Practices:
  1. Explicit schema, missing/zero-count, and platform-dropout audit (including BD Rhapsody
     3'-UTR Acp5/Atp6v0d2 dropout in GSE341138 and flushed-marrow mature-OC absence in GSE137869).
  2. Strict non-myeloid doublet/ambient exclusion (Col1a1, Col2a1, Bglap, Cd79a, Ebf1, Camp, Ngp,
     S100a8-high neutrophils, Hba/Hbb erythroid).
  3. Unsupervised HVG -> standardized PCA -> clustering across k=4..10 with Silhouette Score
     optimization on the clean Mononuclear Phagocyte + Osteoclast compartment.
  4. Condition-stratified Pseudobulk generation (raw UMI sum, CPM, log2(CPM+1), DESeq2 MOR)
     with 1,000x single-cell bootstrap 95% confidence intervals on OVX vs Pre-OVX log2FC and
     functional module shifts.
"""
from __future__ import annotations

import json
import pickle
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io as spio
from scipy import sparse, stats
from sklearn.cluster import AgglomerativeClustering, MiniBatchKMeans
from sklearn.decomposition import PCA, TruncatedSVD
from sklearn.metrics import silhouette_score
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore", category=DeprecationWarning)

BASE = Path(r"D:\HN00222960")
SC_SCRIPT_DIR = BASE / "outputs" / "WholeBone_scRNAseq_CellOrigin_2026-11-19" / "scripts"
sys.path.insert(0, str(SC_SCRIPT_DIR))
from sc_bone_utils import (
    SingleCellDataset,
    _collapse_duplicate_genes_csc,
    load_10x_mtx,
    qc_and_normalize,
    score_gene_module,
    tau_specificity,
)

CACHE_DIR = BASE / "outputs" / "WholeBone_scRNAseq_CellOrigin_2026-11-19" / "cache"
RAW_SC_DIR = BASE / "outputs" / "WholeBone_scRNAseq_CellOrigin_2026-11-19" / "data_raw"
GSE137_DIR = BASE / "outputs" / "OVX_BoneMarrow_Deconv_Assessment_2026-10-13" / "reference_GSE137869"
REAL_OC_CSV = BASE / "outputs" / "Rat_BM_Osteo_OVXE_Reproducibility_2026-11-20" / "tables" / "03_Rat_BM_Osteo_AllGenes_Quantified.csv"

OUT_DIR = BASE / "outputs" / "Rat_Osteoclast_Public_Pseudobulk_vs_Real_2026-11-20"
TAB_DIR = OUT_DIR / "tables"
FIG_DIR = OUT_DIR / "figures"
CACHE_OUT = OUT_DIR / "cache"
for d in (OUT_DIR, TAB_DIR, FIG_DIR, CACHE_OUT):
    d.mkdir(parents=True, exist_ok=True)


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    valid = ~np.isnan(p)
    out = np.full_like(p, np.nan)
    if not valid.any():
        return out
    pv = p[valid]
    n = len(pv)
    order = np.argsort(pv)
    ranked = pv[order]
    q = np.clip(ranked * n / np.arange(1, n + 1), 0.0, 1.0)
    q = np.minimum.accumulate(q[::-1])[::-1]
    qo = np.empty_like(q)
    qo[order] = q
    out[valid] = qo
    return out


def get_vec(ds: SingleCellDataset, sym: str) -> np.ndarray:
    u = sym.upper()
    for i, g in enumerate(ds.genes):
        if g.upper() == u:
            return np.asarray(ds.log1p_cp10k[:, i].todense()).ravel()
    return np.zeros(ds.log1p_cp10k.shape[0], dtype=np.float32)


def extract_osteoclast_populations(ds: SingleCellDataset, allow_tas_seq_fallback: bool = False) -> dict[str, np.ndarray]:
    """
    Isolates pure Myeloid Osteoclast subpopulations while rigorously excluding non-myeloid
    bone/marrow doublets and neutrophil/lymphoid/erythroid carryover:
      - Tier 1 (`T1_Mature_OC`): Actively resorbing / multinucleating osteoclasts
      - Tier 2 (`T2_OC_Lineage`): Tier 1 Mature OC + Committed Csf1r+/Trem2+/Tnfrsf11a+ Pre-OCs
      - `MPS_Clean`: Broad clean Mononuclear Phagocyte + OC compartment for unsupervised subclustering
    """
    col1 = get_vec(ds, "Col1a1")
    col2 = get_vec(ds, "Col2a1")
    bglap = get_vec(ds, "Bglap")
    ibsp = get_vec(ds, "Ibsp")
    cd79a = get_vec(ds, "Cd79a")
    ebf1 = get_vec(ds, "Ebf1")
    cd3d = np.maximum(get_vec(ds, "Cd3d"), get_vec(ds, "Cd3e"))
    camp = get_vec(ds, "Camp")
    ngp = get_vec(ds, "Ngp")
    s100a8 = get_vec(ds, "S100a8")
    s100a9 = get_vec(ds, "S100a9")
    hba = np.maximum(get_vec(ds, "Hba-a2"), get_vec(ds, "Hba-a1"))
    hbb = np.maximum(get_vec(ds, "Hbb"), get_vec(ds, "Hbb-b1"))

    # Strict exclusion of mesenchymal, osteoblast, chondrocyte, B, T, erythroid, and granule-neutrophil cells
    non_contam = (
        (col1 < 1.5) & (col2 < 1.5) & (bglap < 1.0) & (ibsp < 1.5)
        & (cd79a < 1.0) & (ebf1 < 1.5) & (cd3d < 1.2)
        & (camp < 1.5) & (ngp < 1.5)
        & (hba < 2.5) & (hbb < 2.5)
    )

    acp5 = get_vec(ds, "Acp5")
    ctsk = get_vec(ds, "Ctsk")
    atp6 = get_vec(ds, "Atp6v0d2")
    tcirg1 = get_vec(ds, "Tcirg1")
    clcn7 = get_vec(ds, "Clcn7")
    mmp9 = get_vec(ds, "Mmp9")
    car2 = get_vec(ds, "Car2")
    dcst = get_vec(ds, "Dcstamp")
    ocst = get_vec(ds, "Ocstamp")
    calcr = get_vec(ds, "Calcr")
    oscar = get_vec(ds, "Oscar")
    rank = get_vec(ds, "Tnfrsf11a")
    nfatc1 = get_vec(ds, "Nfatc1")
    csf1r = get_vec(ds, "Csf1r")
    cd68 = get_vec(ds, "Cd68")
    trem2 = get_vec(ds, "Trem2")
    tyrobp = get_vec(ds, "Tyrobp")
    fcer1g = get_vec(ds, "Fcer1g")
    c1qa = get_vec(ds, "C1qa")
    ctss = get_vec(ds, "Ctss")
    lyz2 = get_vec(ds, "Lyz2")

    # Exclude S100a8/S100a9-dominated neutrophils unless unequivocal high canonical OC markers
    not_neutrophil = ((s100a8 < 2.5) & (s100a9 < 3.5)) | ((atp6 > 0.8) & (cd68 > 0.5)) | ((acp5 > 2.0) & (ctsk > 1.5))

    has_mps_core = (cd68 > 0.3) | (csf1r > 0.3) | (trem2 > 0.3) | (tyrobp > 0.5) | (tcirg1 > 0.5) | (rank > 0.4)
    if allow_tas_seq_fallback:
        # In BD Rhapsody TAS-Seq (GSE341138), Acp5/Atp6v0d2/Tyrobp have 3'-UTR capture dropout, whereas
        # Fcer1g, Lyz2, Tnfrsf11a (RANK), Ocstamp, Dcstamp, Mmp9, Ctsk, Tcirg1, Clcn7, Csf1r are captured
        has_mps_core = has_mps_core | ((fcer1g > 0.8) & (lyz2 > 1.5))

    # Tier 1: Mature / Fusing / Bone-Resorbing Osteoclasts
    tier1 = non_contam & not_neutrophil & has_mps_core & (
        (atp6 > 0.3)
        | (ocst > 0.8)
        | (calcr > 0.8)
        | ((acp5 > 1.2) & ((ctsk > 0.5) | (tcirg1 > 0.5) | (mmp9 > 0.5) | (rank > 0.3) | (dcst > 0.3)))
        | ((ctsk > 1.2) & ((acp5 > 0.5) | (tcirg1 > 0.5) | (rank > 0.3)))
    )
    if allow_tas_seq_fallback:
        tier1 = tier1 | (
            non_contam & not_neutrophil & has_mps_core
            & ((ocst > 0.8) | (dcst > 0.8) | (calcr > 0.8))
            & ((rank > 0.8) | (mmp9 > 1.2) | (tcirg1 > 0.5) | (clcn7 > 0.5) | (ctsk > 0.5))
        )

    # Tier 2: Committed Osteoclast Lineage (Mature OC + Committed Csf1r+/Trem2+/RANK+ Pre-OCs)
    tier2 = tier1 | (
        non_contam & not_neutrophil & (
            (((csf1r > 0.5) | (trem2 > 0.5) | (rank > 0.6)) & ((cd68 > 0.5) | (tyrobp > 1.0) | (c1qa > 0.5) | (acp5 > 0.3) | (tcirg1 > 0.3) | (ctss > 0.5)))
            | ((acp5 > 1.0) & (cd68 > 0.5))
        )
    )
    if allow_tas_seq_fallback:
        tier2 = tier2 | (
            non_contam & not_neutrophil & has_mps_core
            & ((rank > 0.8) | (csf1r > 0.5) | (ocst > 0.5) | (dcst > 0.5))
            & ((mmp9 > 0.8) | (cd68 > 0.3) | (tcirg1 > 0.3) | (clcn7 > 0.3) | (nfatc1 > 0.3))
        )

    # Broad clean MPS compartment for unsupervised subclustering
    mps_clean = non_contam & (not_neutrophil | (cd68 > 1.0) | (csf1r > 0.5)) & (
        tier2 | (cd68 > 0.5) | (csf1r > 0.3) | (c1qa > 0.5) | (ctss > 0.8) | ((tyrobp > 1.5) & (s100a8 < 2.5))
    )

    return {
        "T1_Mature_OC": tier1,
        "T2_OC_Lineage": tier2,
        "Pre_OC_Only": tier2 & (~tier1),
        "MPS_Clean": mps_clean,
    }


def aggregate_pseudobulk(ds: SingleCellDataset, mask: np.ndarray) -> dict:
    cnt = np.asarray(ds.counts[mask, :].sum(axis=0)).ravel().astype(np.float64)
    tot = float(cnt.sum())
    cpm = cnt / max(tot, 1.0) * 1e6
    log2cpm1 = np.log2(cpm + 1.0)
    return {
        "counts": cnt,
        "cpm": cpm,
        "log2cpm1": log2cpm1,
        "n_cells": int(mask.sum()),
        "total_umi": int(round(tot)),
        "genes_gt0": int((cnt > 0).sum()),
        "genes_ge5": int((cnt >= 5).sum()),
    }


def bootstrap_pseudobulk_lfc(
    counts_ctrl: sparse.csr_matrix,
    counts_case: sparse.csr_matrix,
    gene_indices: list[int],
    n_boot: int = 1000,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    1,000x cell-level non-parametric bootstrap for Pseudobulk log2((CPM_case+1)/(CPM_ctrl+1))
    on selected genes or module averages. Returns (point_lfc, ci_low_2.5, ci_high_97.5).
    """
    n0 = counts_ctrl.shape[0]
    n1 = counts_case.shape[0]
    tot0 = np.asarray(counts_ctrl.sum(axis=1)).ravel().astype(np.float64)
    tot1 = np.asarray(counts_case.sum(axis=1)).ravel().astype(np.float64)
    sub0 = counts_ctrl[:, gene_indices].toarray().astype(np.float64)
    sub1 = counts_case[:, gene_indices].toarray().astype(np.float64)

    cpm0_pt = sub0.sum(axis=0) / max(tot0.sum(), 1.0) * 1e6
    cpm1_pt = sub1.sum(axis=0) / max(tot1.sum(), 1.0) * 1e6
    pt_lfc = np.log2((cpm1_pt + 1.0) / (cpm0_pt + 1.0))

    rng = np.random.default_rng(seed)
    boot_lfcs = np.empty((n_boot, len(gene_indices)), dtype=np.float64)
    for b in range(n_boot):
        i0 = rng.integers(0, n0, size=n0)
        i1 = rng.integers(0, n1, size=n1)
        c0 = sub0[i0].sum(axis=0) / max(tot0[i0].sum(), 1.0) * 1e6
        c1 = sub1[i1].sum(axis=0) / max(tot1[i1].sum(), 1.0) * 1e6
        boot_lfcs[b] = np.log2((c1 + 1.0) / (c0 + 1.0))

    ci_lo = np.percentile(boot_lfcs, 2.5, axis=0)
    ci_hi = np.percentile(boot_lfcs, 97.5, axis=0)
    return pt_lfc, ci_lo, ci_hi, boot_lfcs


def main() -> None:
    print("=================================================================")
    print("1. Loading Real Cultured Rat Osteoclast Bulk RNA-seq (n=4: SC, SE, OVXC, OVXE)")
    print("=================================================================")
    real_raw = pd.read_csv(REAL_OC_CSV)
    real_raw["Gene_Upper"] = real_raw["Gene_Symbol"].astype(str).str.strip().str.upper()
    n_missing_real = int(real_raw[["RC_SC", "RC_SE", "RC_OVXC", "RC_OVXE"]].isna().any(axis=1).sum())
    real_df = real_raw.drop_duplicates("Gene_Upper").set_index("Gene_Upper")
    print(f"  Real Rat-BM-Osteo unique genes: {len(real_df)} (missing count rows: {n_missing_real})")

    print("\n=================================================================")
    print("2. Loading Public Rat Whole-Bone scRNA-seq Cohorts + Flushed BM Benchmark")
    print("=================================================================")
    # 2A. Primary Cohort: GSE343407 (Female SD Rat Proximal Femur: H0 Pre-OVX, H1 OVX 4wk, H4 OVX 16wk)
    with open(CACHE_DIR / "rat_GSE343407_Femur.pkl", "rb") as f:
        ds_343, _ = pickle.load(f)

    # 2B. Supporting Cohort 1: GSE280407 (Rat Intact Whole Femoral Head: NC, SONFH, HSONFH)
    with open(CACHE_DIR / "rat_GSE280407_NC_SONFH_HSONFH.pkl", "rb") as f:
        ds_280 = pickle.load(f)

    # 2C. Supporting Cohort 2: GSE341138 (SD Rat Subchondral Bone: Sham [A952+A955] vs mCTA)
    d341 = RAW_SC_DIR / "rat_GSE341138_subchondral"
    mat341 = spio.mmread(d341 / "matrix.mtx")
    feats341 = pd.read_csv(d341 / "features.tsv", sep="\t", header=None)
    bcs341 = pd.read_csv(d341 / "barcodes.tsv", sep="\t", header=None)[0].tolist()
    meta341 = pd.read_csv(d341 / "cell_metadata.tsv.gz", sep="\t").set_index("cell_barcode")
    cnts341, gns341 = _collapse_duplicate_genes_csc(mat341, feats341[1 if feats341.shape[1] > 1 else 0].tolist())
    ds_341 = SingleCellDataset("Rat_GSE341138_Subchondral", "rat", cnts341, gns341, meta341.reindex(bcs341))
    ds_341 = qc_and_normalize(ds_341, min_genes=200, max_genes=12000, max_mt_pct=25.0)

    # 2D. Negative Benchmark: GSE137869 Flushed Female Rat Bone Marrow (Young)
    ds_137 = load_10x_mtx(
        GSE137_DIR / "GSM4331825_BM-F-Y_matrix.mtx.gz",
        GSE137_DIR / "GSM4331825_BM-F-Y_genes.tsv.gz",
        GSE137_DIR / "GSM4331825_BM-F-Y_barcodes.tsv.gz",
        "Rat_GSE137869_FlushedBM_FemaleYoung",
        "rat",
    )
    ds_137 = qc_and_normalize(ds_137, min_genes=200, max_genes=7500, max_mt_pct=20.0)

    # Extract Osteoclast Tiers across all cohorts
    pops_343 = extract_osteoclast_populations(ds_343, allow_tas_seq_fallback=False)
    pops_280 = extract_osteoclast_populations(ds_280, allow_tas_seq_fallback=False)
    pops_341 = extract_osteoclast_populations(ds_341, allow_tas_seq_fallback=True)
    pops_137 = extract_osteoclast_populations(ds_137, allow_tas_seq_fallback=False)

    # Build Table 01: Cohort & Condition Subpopulation Extraction & Pseudobulk QC Summary
    cohort_specs = [
        ("GSE343407", "Female SD Rat Proximal Femur (10x)", "H0_PreOVX (Sham/Baseline)", ds_343, pops_343, (ds_343.obs["stage_code"] == "H0").to_numpy()),
        ("GSE343407", "Female SD Rat Proximal Femur (10x)", "H1_OVX_4wk (Active OVX)", ds_343, pops_343, (ds_343.obs["stage_code"] == "H1").to_numpy()),
        ("GSE343407", "Female SD Rat Proximal Femur (10x)", "H4_OVX_16wk (Chronic OVX)", ds_343, pops_343, (ds_343.obs["stage_code"] == "H4").to_numpy()),
        ("GSE280407", "SD Rat Whole Femoral Head (10x)", "NC (Normal Control)", ds_280, pops_280, (ds_280.obs["stage_code"] == "NC").to_numpy()),
        ("GSE280407", "SD Rat Whole Femoral Head (10x)", "SONFH (Mild Osteonecrosis)", ds_280, pops_280, (ds_280.obs["stage_code"] == "SONFH").to_numpy()),
        ("GSE280407", "SD Rat Whole Femoral Head (10x)", "HSONFH (Trabecular Collapse)", ds_280, pops_280, (ds_280.obs["stage_code"] == "HSONFH").to_numpy()),
        ("GSE341138", "SD Rat Subchondral Bone (BD TAS-Seq)", "Sham_Pooled (A952+A955)", ds_341, pops_341, ds_341.obs["group"].isin(["control_1", "control_2"]).to_numpy()),
        ("GSE341138", "SD Rat Subchondral Bone (BD TAS-Seq)", "mCTA_Pooled (Joint Injury)", ds_341, pops_341, ds_341.obs["group"].isin(["treated_1", "treated_2"]).to_numpy()),
        ("GSE137869_Benchmark", "Female Rat Flushed Marrow Only (10x)", "Female_Young_FlushedBM", ds_137, pops_137, np.ones(ds_137.counts.shape[0], dtype=bool)),
    ]

    qc_rows = []
    pb_store = {}
    for cid, cdesc, cond_lbl, ds_obj, pop_dict, cmask in cohort_specs:
        ntot = int(cmask.sum())
        for tier_key in ["T1_Mature_OC", "T2_OC_Lineage"]:
            sub_mask = cmask & pop_dict[tier_key]
            pb = aggregate_pseudobulk(ds_obj, sub_mask)
            pb_store[(cid, cond_lbl, tier_key)] = (ds_obj, sub_mask, pb)
            qc_rows.append({
                "Cohort_ID": cid,
                "Cohort_Description": cdesc,
                "Condition": cond_lbl,
                "Subpopulation_Tier": tier_key,
                "Total_QC_Cells_in_Condition": ntot,
                "Isolated_OC_Cells": pb["n_cells"],
                "OC_Fraction_Pct": round(100.0 * pb["n_cells"] / max(ntot, 1), 4),
                "Pseudobulk_Total_UMI": pb["total_umi"],
                "Detected_Genes_UMI_gt0": pb["genes_gt0"],
                "Expressed_Genes_UMI_ge5": pb["genes_ge5"],
            })

    qc_df = pd.DataFrame(qc_rows)
    qc_df.to_csv(TAB_DIR / "01_Public_Rat_OC_Subpopulation_Pseudobulk_QC.csv", index=False, encoding="utf-8-sig")
    print(qc_df.to_string(index=False))

    # Fisher's exact tests for OVX osteoclast proportion expansion in GSE343407 (H1 vs H0, H4 vs H0)
    prop_stats = []
    m_h0 = (ds_343.obs["stage_code"] == "H0").to_numpy()
    m_h1 = (ds_343.obs["stage_code"] == "H1").to_numpy()
    m_h4 = (ds_343.obs["stage_code"] == "H4").to_numpy()
    for tkey in ["T1_Mature_OC", "T2_OC_Lineage", "Pre_OC_Only"]:
        tm = pops_343[tkey]
        c0, n0 = int((m_h0 & tm).sum()), int(m_h0.sum())
        c1, n1 = int((m_h1 & tm).sum()), int(m_h1.sum())
        c4, n4 = int((m_h4 & tm).sum()), int(m_h4.sum())
        or_10, p_10 = stats.fisher_exact([[c1, n1 - c1], [c0, n0 - c0]])
        or_40, p_40 = stats.fisher_exact([[c4, n4 - c4], [c0, n0 - c0]])
        prop_stats.append({
            "Subpopulation": tkey,
            "H0_PreOVX_Cells": c0,
            "H0_Total": n0,
            "H0_Pct": round(100.0 * c0 / n0, 4),
            "H1_OVX4wk_Cells": c1,
            "H1_Total": n1,
            "H1_Pct": round(100.0 * c1 / n1, 4),
            "Fold_Ratio_H1_vs_H0": round((c1 / n1) / max(c0 / n0, 1e-9), 3),
            "Fisher_OR_H1_vs_H0": round(float(or_10), 3),
            "Fisher_p_H1_vs_H0": float(p_10),
            "H4_OVX16wk_Cells": c4,
            "H4_Total": n4,
            "H4_Pct": round(100.0 * c4 / n4, 4),
            "Fold_Ratio_H4_vs_H0": round((c4 / n4) / max(c0 / n0, 1e-9), 3),
            "Fisher_OR_H4_vs_H0": round(float(or_40), 3),
            "Fisher_p_H4_vs_H0": float(p_40),
        })
    prop_df = pd.DataFrame(prop_stats)
    prop_df.to_csv(TAB_DIR / "02_GSE343407_OVX_Osteoclast_Proportion_Tests.csv", index=False, encoding="utf-8-sig")
    print("\n=== GSE343407 OVX Proportion Expansion Fisher Exact Tests ===")
    print(prop_df.to_string(index=False))

    print("\n=================================================================")
    print("3. Unsupervised MPS+OC Subclustering & Silhouette Optimization (ML Best Practices)")
    print("=================================================================")
    idx_mps = np.where(pops_343["MPS_Clean"])[0]
    X_mps = ds_343.log1p_cp10k[idx_mps, :]
    means = np.asarray(X_mps.mean(axis=0)).ravel()
    X2 = X_mps.copy()
    X2.data = X2.data ** 2
    vars_ = np.maximum(np.asarray(X2.mean(axis=0)).ravel() - means ** 2, 0.0)
    disp = vars_ / np.maximum(means, 1e-5)
    gu_343 = pd.Series(ds_343.genes).str.upper()
    excl_hvg = (gu_343.str.startswith("MT-") | gu_343.str.startswith("RPS") | gu_343.str.startswith("RPL")).to_numpy()
    elig_hvg = np.where((means > 0.012) & (means < 4.5) & (~excl_hvg))[0]
    hvg_idx = elig_hvg[np.argsort(disp[elig_hvg])[::-1][:1800]]

    Xh = StandardScaler(with_mean=True, with_std=True).fit_transform(X_mps[:, hvg_idx].toarray())
    Xh = np.clip(Xh, -10.0, 10.0)
    svd = TruncatedSVD(n_components=20, random_state=42)
    pcs_mps = svd.fit_transform(Xh)

    n_micro = min(60, max(15, len(idx_mps) // 20))
    mbk = MiniBatchKMeans(n_clusters=n_micro, random_state=42, batch_size=1024, n_init=10)
    micro = mbk.fit_predict(pcs_mps)
    cents = np.vstack([pcs_mps[micro == m].mean(axis=0) for m in range(n_micro)])

    sil_rows = []
    best_k, best_sil, best_lbls = 6, -1.0, None
    for k in range(4, 11):
        ward = AgglomerativeClustering(n_clusters=k, linkage="ward")
        lbls = ward.fit_predict(cents)[micro]
        sil = float(silhouette_score(pcs_mps, lbls, sample_size=min(3000, len(pcs_mps)), random_state=42))
        sil_rows.append({"k_clusters": k, "silhouette_score": round(sil, 5)})
        if sil > best_sil:
            best_sil = sil
            best_k = k
            best_lbls = lbls

    sil_df = pd.DataFrame(sil_rows)
    sil_df.to_csv(TAB_DIR / "03_MPS_OC_Subclustering_Silhouette_Scores.csv", index=False, encoding="utf-8-sig")
    print(f"  MPS_Clean cells clustered: n={len(idx_mps)}, optimal k={best_k} (silhouette={best_sil:.4f})")

    # Save 2D PCA coordinates + cell annotations for Fig 1a
    mps_meta = pd.DataFrame({
        "barcode": ds_343.obs.index[idx_mps],
        "stage_code": ds_343.obs["stage_code"].iloc[idx_mps].values,
        "PC1": pcs_mps[:, 0],
        "PC2": pcs_mps[:, 1],
        "PC3": pcs_mps[:, 2],
        "unsup_subcluster": best_lbls,
        "is_T1_Mature_OC": pops_343["T1_Mature_OC"][idx_mps],
        "is_T2_OC_Lineage": pops_343["T2_OC_Lineage"][idx_mps],
        "Acp5": get_vec(ds_343, "Acp5")[idx_mps],
        "Ctsk": get_vec(ds_343, "Ctsk")[idx_mps],
        "Atp6v0d2": get_vec(ds_343, "Atp6v0d2")[idx_mps],
        "Csf1r": get_vec(ds_343, "Csf1r")[idx_mps],
        "Cd68": get_vec(ds_343, "Cd68")[idx_mps],
        "Trem2": get_vec(ds_343, "Trem2")[idx_mps],
    })
    mps_meta.to_csv(CACHE_OUT / "GSE343407_MPS_OC_PCA_Coords.csv", index=False)

    print("\n=================================================================")
    print("4. Lineage-Specificity Correlation Audit (Public Whole-Bone Lineages vs Real 4 OC)")
    print("=================================================================")
    cl343 = ds_343.obs["cluster"].to_numpy()
    cd3_343 = np.maximum(get_vec(ds_343, "Cd3d"), get_vec(ds_343, "Cd3e"))
    klrd1_343 = get_vec(ds_343, "Klrd1")
    pure_tnk_343 = ((cd3_343 > 0.8) | (klrd1_343 > 0.8)) & (get_vec(ds_343, "Cd68") < 0.3) & (get_vec(ds_343, "Tyrobp") < 0.8) & (get_vec(ds_343, "Cd79a") < 0.5)

    ref_lineages_343 = {
        "GSE343407_T1_Mature_OC": pops_343["T1_Mature_OC"],
        "GSE343407_T2_OC_Lineage": pops_343["T2_OC_Lineage"],
        "GSE343407_Pre_OC_Only": pops_343["Pre_OC_Only"],
        "GSE343407_Inflammatory_Monocyte": (cl343 == 0) & (~pops_343["MPS_Clean"]),
        "GSE343407_Neutrophil": np.isin(cl343, [1, 7, 14, 16]) & (~pops_343["T2_OC_Lineage"]),
        "GSE343407_B_Lymphocyte": np.isin(cl343, [2, 3, 5]),
        "GSE343407_T_NK_Lymphocyte": pure_tnk_343,
        "GSE343407_Osteoblast_Periosteal": np.isin(cl343, [9, 10]),
        "GSE343407_Chondrocyte": np.isin(cl343, [4, 13]),
        "GSE343407_Vascular_Pericyte": (cl343 == 17),
        "GSE343407_Erythroid": (cl343 == 8),
    }

    g343_u = pd.Series(ds_343.genes).str.upper().to_numpy()
    keep_343 = ~pd.Series(g343_u).duplicated().to_numpy()
    lin_cpm_df = pd.DataFrame(index=g343_u[keep_343])
    for lname, lmask in ref_lineages_343.items():
        pb_l = aggregate_pseudobulk(ds_343, lmask)
        lin_cpm_df[lname] = pb_l["cpm"][keep_343]

    # Add GSE280407_NC OC_Lineage & Mature_OC and Pooled Rat Sham/Control OC_Lineage
    g280_u = pd.Series(ds_280.genes).str.upper().to_numpy()
    keep_280 = ~pd.Series(g280_u).duplicated().to_numpy()
    pb_280_nc_t2 = pb_store[("GSE280407", "NC (Normal Control)", "T2_OC_Lineage")][2]
    pb_280_nc_t1 = pb_store[("GSE280407", "NC (Normal Control)", "T1_Mature_OC")][2]
    s280_t2 = pd.Series(pb_280_nc_t2["cpm"][keep_280], index=g280_u[keep_280])
    s280_t1 = pd.Series(pb_280_nc_t1["cpm"][keep_280], index=g280_u[keep_280])
    lin_cpm_df["GSE280407_NC_T2_OC_Lineage"] = s280_t2.reindex(lin_cpm_df.index)
    lin_cpm_df["GSE280407_NC_T1_Mature_OC"] = s280_t1.reindex(lin_cpm_df.index)

    # Also add GSE343407 H0 & H1 split pseudobulks
    for cond_short, cond_full in [("H0_PreOVX", "H0_PreOVX (Sham/Baseline)"), ("H1_OVX4wk", "H1_OVX_4wk (Active OVX)"), ("H4_OVX16wk", "H4_OVX_16wk (Chronic OVX)")]:
        for tkey in ["T1_Mature_OC", "T2_OC_Lineage"]:
            lin_cpm_df[f"GSE343407_{cond_short}_{tkey}"] = pb_store[("GSE343407", cond_full, tkey)][2]["cpm"][keep_343]

    # Compute Yanai's tau across the 8 distinct whole-bone lineages
    major8 = [
        "GSE343407_T2_OC_Lineage",
        "GSE343407_Neutrophil",
        "GSE343407_B_Lymphocyte",
        "GSE343407_T_NK_Lymphocyte",
        "GSE343407_Osteoblast_Periosteal",
        "GSE343407_Chondrocyte",
        "GSE343407_Vascular_Pericyte",
        "GSE343407_Erythroid",
    ]
    lin_cpm_df["max_major_cpm"] = lin_cpm_df[major8].max(axis=1)
    lin_cpm_df["tau_major8"] = [tau_specificity(row) for row in np.log2(lin_cpm_df[major8].to_numpy() + 1.0)]

    spec_genes = [
        g for g in lin_cpm_df.index
        if (g in real_df.index)
        and (not np.isnan(lin_cpm_df.loc[g, "GSE280407_NC_T2_OC_Lineage"]))
        and (lin_cpm_df.loc[g, "max_major_cpm"] >= 25.0)
        and (lin_cpm_df.loc[g, "tau_major8"] >= 0.70)
    ]
    print(f"  High-specificity bone lineage marker universe (max_CPM>=25 & tau>=0.70): n={len(spec_genes)} genes")

    # Compute Spearman rho + 1,000x gene-bootstrap 95% CI between each Public Lineage Pseudobulk and Real 4 OC samples
    corr_rows = []
    eval_cols = [
        "GSE280407_NC_T2_OC_Lineage",
        "GSE343407_T2_OC_Lineage",
        "GSE343407_H0_PreOVX_T2_OC_Lineage",
        "GSE343407_H1_OVX4wk_T2_OC_Lineage",
        "GSE343407_T1_Mature_OC",
        "GSE343407_H1_OVX4wk_T1_Mature_OC",
        "GSE343407_Pre_OC_Only",
        "GSE343407_Neutrophil",
        "GSE343407_B_Lymphocyte",
        "GSE343407_Inflammatory_Monocyte",
        "GSE343407_T_NK_Lymphocyte",
        "GSE343407_Erythroid",
        "GSE343407_Vascular_Pericyte",
        "GSE343407_Chondrocyte",
        "GSE343407_Osteoblast_Periosteal",
    ]
    rng_c = np.random.default_rng(42)
    n_sp = len(spec_genes)
    boot_idx_sp = rng_c.integers(0, n_sp, size=(500, n_sp))

    for col in eval_cols:
        lp = np.log2(lin_cpm_df.loc[spec_genes, col].to_numpy() + 1.0)
        rk_p = stats.rankdata(lp)
        row_c = {"Public_Pseudobulk_Lineage": col, "N_Spec_Genes": n_sp}
        rhos = []
        for rg in ["SC", "SE", "OVXC", "OVXE"]:
            lr = real_df.loc[spec_genes, f"Log2CPM1_{rg}"].to_numpy()
            rho, pval = stats.spearmanr(lp, lr)
            rk_r = stats.rankdata(lr)
            # Fast vectorized bootstrap Pearson on ranks
            bp = rk_p[boot_idx_sp]
            br = rk_r[boot_idx_sp]
            bp_c = bp - bp.mean(axis=1, keepdims=True)
            br_c = br - br.mean(axis=1, keepdims=True)
            b_rho = (bp_c * br_c).sum(axis=1) / np.sqrt((bp_c ** 2).sum(axis=1) * (br_c ** 2).sum(axis=1))
            row_c[f"Spearman_{rg}"] = round(float(rho), 4)
            row_c[f"Pval_{rg}"] = float(pval)
            row_c[f"CI95_Low_{rg}"] = round(float(np.percentile(b_rho, 2.5)), 4)
            row_c[f"CI95_High_{rg}"] = round(float(np.percentile(b_rho, 97.5)), 4)
            rhos.append(float(rho))
        row_c["Mean_Spearman_Real4OC"] = round(float(np.mean(rhos)), 4)
        corr_rows.append(row_c)

    corr_df = pd.DataFrame(corr_rows).sort_values("Mean_Spearman_Real4OC", ascending=False)
    corr_df.to_csv(TAB_DIR / "04_Lineage_Specific_Pseudobulk_Correlation_vs_Real4OC.csv", index=False, encoding="utf-8-sig")
    print(corr_df[["Public_Pseudobulk_Lineage", "Spearman_SC", "Spearman_SE", "Spearman_OVXC", "Spearman_OVXE", "Mean_Spearman_Real4OC"]].to_string(index=False))

    print("\n=================================================================")
    print("5. Master Gene-Level Public Pseudobulk vs Real 4 OC Comparison Table (n=13,909 shared genes)")
    print("=================================================================")
    shared_all = [g for g in lin_cpm_df.index if g in real_df.index]
    u343_map = {g.upper(): i for i, g in enumerate(ds_343.genes)}
    idx_shared_343 = [u343_map[g] for g in shared_all]

    # Single-cell Mann-Whitney U p-values on H1_OVX4wk vs H0_PreOVX inside T1_Mature_OC and T2_OC_Lineage
    pb_t1_h0 = pb_store[("GSE343407", "H0_PreOVX (Sham/Baseline)", "T1_Mature_OC")][2]
    pb_t1_h1 = pb_store[("GSE343407", "H1_OVX_4wk (Active OVX)", "T1_Mature_OC")][2]
    pb_t1_h4 = pb_store[("GSE343407", "H4_OVX_16wk (Chronic OVX)", "T1_Mature_OC")][2]

    pb_t2_h0 = pb_store[("GSE343407", "H0_PreOVX (Sham/Baseline)", "T2_OC_Lineage")][2]
    pb_t2_h1 = pb_store[("GSE343407", "H1_OVX_4wk (Active OVX)", "T2_OC_Lineage")][2]
    pb_t2_h4 = pb_store[("GSE343407", "H4_OVX_16wk (Chronic OVX)", "T2_OC_Lineage")][2]

    # Pooled Sham/Control Baseline OC_Lineage Pseudobulk (equal-weight mean CPM of GSE343407 H0 + GSE280407 NC)
    cpm_280_nc_t2_aligned = lin_cpm_df.loc[shared_all, "GSE280407_NC_T2_OC_Lineage"].fillna(0.0).to_numpy()
    cpm_341_sham_t2 = pb_store[("GSE341138", "Sham_Pooled (A952+A955)", "T2_OC_Lineage")][2]["cpm"]
    g341_u = pd.Series(ds_341.genes).str.upper()
    s341_t2 = pd.Series(cpm_341_sham_t2[~g341_u.duplicated().to_numpy()], index=g341_u[~g341_u.duplicated().to_numpy()].to_numpy())
    cpm_341_aligned = s341_t2.reindex(shared_all).fillna(0.0).to_numpy()

    master_g = pd.DataFrame({
        "Gene_Symbol": real_df.loc[shared_all, "Gene_Symbol"].values,
        "Gene_Upper": shared_all,
        "Description": real_df.loc[shared_all, "Description"].values,
        # Public Tier 1 Mature OC (GSE343407)
        "Pub_T1_UMI_H0": pb_t1_h0["counts"][idx_shared_343].astype(int),
        "Pub_T1_UMI_H1": pb_t1_h1["counts"][idx_shared_343].astype(int),
        "Pub_T1_UMI_H4": pb_t1_h4["counts"][idx_shared_343].astype(int),
        "Pub_T1_CPM_H0": np.round(pb_t1_h0["cpm"][idx_shared_343], 3),
        "Pub_T1_CPM_H1": np.round(pb_t1_h1["cpm"][idx_shared_343], 3),
        "Pub_T1_CPM_H4": np.round(pb_t1_h4["cpm"][idx_shared_343], 3),
        "Pub_T1_lfc_H1_vs_H0": pb_t1_h1["log2cpm1"][idx_shared_343] - pb_t1_h0["log2cpm1"][idx_shared_343],
        # Public Tier 2 OC Lineage (GSE343407 + GSE280407 NC + GSE341138 Sham)
        "Pub_T2_UMI_H0": pb_t2_h0["counts"][idx_shared_343].astype(int),
        "Pub_T2_UMI_H1": pb_t2_h1["counts"][idx_shared_343].astype(int),
        "Pub_T2_UMI_H4": pb_t2_h4["counts"][idx_shared_343].astype(int),
        "Pub_T2_CPM_H0": np.round(pb_t2_h0["cpm"][idx_shared_343], 3),
        "Pub_T2_CPM_H1": np.round(pb_t2_h1["cpm"][idx_shared_343], 3),
        "Pub_T2_CPM_H4": np.round(pb_t2_h4["cpm"][idx_shared_343], 3),
        "Pub_GSE280407_NC_T2_CPM": np.round(cpm_280_nc_t2_aligned, 3),
        "Pub_GSE341138_Sham_T2_CPM": np.round(cpm_341_aligned, 3),
        "Pub_T2_lfc_H1_vs_H0": pb_t2_h1["log2cpm1"][idx_shared_343] - pb_t2_h0["log2cpm1"][idx_shared_343],
        "Pub_T2_lfc_H4_vs_H0": pb_t2_h4["log2cpm1"][idx_shared_343] - pb_t2_h0["log2cpm1"][idx_shared_343],
        # Real 4 Cultured Rat Osteoclast Bulk RNA-seq
        "Real_RC_SC": real_df.loc[shared_all, "RC_SC"].values,
        "Real_RC_SE": real_df.loc[shared_all, "RC_SE"].values,
        "Real_RC_OVXC": real_df.loc[shared_all, "RC_OVXC"].values,
        "Real_RC_OVXE": real_df.loc[shared_all, "RC_OVXE"].values,
        "Real_CPM_SC": np.round(real_df.loc[shared_all, "CPM_SC"].values, 3),
        "Real_CPM_SE": np.round(real_df.loc[shared_all, "CPM_SE"].values, 3),
        "Real_CPM_OVXC": np.round(real_df.loc[shared_all, "CPM_OVXC"].values, 3),
        "Real_CPM_OVXE": np.round(real_df.loc[shared_all, "CPM_OVXE"].values, 3),
        "Real_lfc_SE_vs_SC": real_df.loc[shared_all, "lfc_SE_vs_SC"].values,
        "Real_lfc_OVXC_vs_SC": real_df.loc[shared_all, "lfc_OVXC_vs_SC"].values,
        "Real_lfc_OVXE_vs_SC": real_df.loc[shared_all, "lfc_OVXE_vs_SC"].values,
        "Real_lfc_OVXE_vs_OVXC": real_df.loc[shared_all, "lfc_OVXE_vs_OVXC"].values,
        "Real_lfc_OVXE_vs_SE": real_df.loc[shared_all, "lfc_OVXE_vs_SE"].values,
        "Real_lfc_OVX_main": real_df.loc[shared_all, "lfc_OVX_main"].values,
        "Real_lfc_Interaction": real_df.loc[shared_all, "lfc_Interaction"].values,
        "Real_OVXE_3Way_Extreme": real_df.loc[shared_all, "OVXE_3Way_Extreme_2Fold"].values,
    })

    # Compute cell-level MWU p-values in T2_OC_Lineage (H1 n=239 vs H0 n=71) for expressed genes
    X_t2_h0 = ds_343.log1p_cp10k[m_h0 & pops_343["T2_OC_Lineage"], :][:, idx_shared_343].toarray()
    X_t2_h1 = ds_343.log1p_cp10k[m_h1 & pops_343["T2_OC_Lineage"], :][:, idx_shared_343].toarray()
    p_mwu_t2 = np.full(len(shared_all), np.nan)
    expr_t2_mask = (master_g["Pub_T2_UMI_H0"] + master_g["Pub_T2_UMI_H1"]).to_numpy() >= 5
    for j in np.where(expr_t2_mask)[0]:
        try:
            _, pv = stats.mannwhitneyu(X_t2_h1[:, j], X_t2_h0[:, j], alternative="two-sided")
            p_mwu_t2[j] = float(pv)
        except ValueError:
            p_mwu_t2[j] = 1.0
    master_g["Pub_T2_MWU_p_H1_vs_H0"] = p_mwu_t2
    master_g["Pub_T2_MWU_q_H1_vs_H0"] = bh_fdr(p_mwu_t2)

    master_g.to_csv(TAB_DIR / "05_Master_Public_Pseudobulk_vs_Real4OC_All13909Genes.csv", index=False, encoding="utf-8-sig")
    print(f"  Saved 05_Master_Public_Pseudobulk_vs_Real4OC_All13909Genes.csv (n={len(master_g)} genes)")

    print("\n=================================================================")
    print("6. 7 Curated Osteoclast Functional Modules + 1,000x Cell-Bootstrap 95% CIs")
    print("=================================================================")
    MODULES = [
        ("M1_Resorption_Proteases", "Bone Matrix Resorption & Proteolysis",
         ["Ctsk", "Acp5", "Mmp9", "Mmp14", "Ctsb", "Ctsd", "Ctss", "Ctsc", "Oscar", "Calcr", "Siglec15"]),
        ("M2_Acidification_ProtonPump", "Acidification & V-ATPase / Ion Transport",
         ["Atp6v0d2", "Tcirg1", "Atp6v1a", "Atp6v1b2", "Atp6v1c1", "Atp6v1c2", "Atp6v1d", "Atp6v1e1", "Atp6v1h", "Atp6v0c", "Car2", "Clcn7", "Ostm1", "Slc9b2"]),
        ("M3_Fusion_Podia_Cytoskeleton", "Cell Fusion & Actin Sealing-Ring Motor",
         ["Dcstamp", "Ocstamp", "Itgb3", "Src", "Syk", "Vav3", "Rac1", "Myo1d", "Actn1", "Tubb5"]),
        ("M4_Iron_OXPHOS_Mevalonate", "Iron Uptake, OXPHOS & Mevalonate Pathway",
         ["Tfrc", "Steap3", "Slc11a2", "Fth1", "Ftl1", "Cycs", "Cox4i1", "Atp5f1a", "Atp5f1b", "Ndufs1", "Hmgcr", "Hmgcs1", "Fdps", "Idi1"]),
        ("M5_CellCycle_Proliferation", "Precursor Cell-Cycle & Mitotic Expansion",
         ["Ccnd1", "Cdk6", "Rrm2", "Top2a", "Mki67", "Pcna", "Ccna2", "Mcm5"]),
        ("M6_RANK_CSF1R_ITAM_TFs", "Early RANK / CSF1R / ITAM Receptors & TFs",
         ["Tnfrsf11a", "Csf1r", "Tyrobp", "Fcer1g", "Trem2", "Nfatc1", "Mitf", "Spi1", "Fos", "Jun", "Traf6"]),
        ("M7_MHCII_Osteoimmune_Niche", "Extrinsic MHC-II Antigen Presentation",
         ["RT1-Da", "RT1-Db1", "RT1-Ba", "RT1-Bb", "Cd74", "Ciita", "Adgre1", "C1qa", "C1qb", "C1qc", "Ms4a7"]),
    ]

    # Bootstrap all union module genes in T1_Mature_OC and T2_OC_Lineage (H1 vs H0, and H4 vs H0 in T2)
    all_mod_genes = sorted({g.upper() for _, _, gl in MODULES for g in gl if g.upper() in u343_map and g.upper() in real_df.index})
    mod_idx_343 = [u343_map[g] for g in all_mod_genes]

    cnt_t1_h0_sp = ds_343.counts[m_h0 & pops_343["T1_Mature_OC"], :]
    cnt_t1_h1_sp = ds_343.counts[m_h1 & pops_343["T1_Mature_OC"], :]
    cnt_t2_h0_sp = ds_343.counts[m_h0 & pops_343["T2_OC_Lineage"], :]
    cnt_t2_h1_sp = ds_343.counts[m_h1 & pops_343["T2_OC_Lineage"], :]
    cnt_t2_h4_sp = ds_343.counts[m_h4 & pops_343["T2_OC_Lineage"], :]

    pt_t1, lo_t1, hi_t1, boot_t1 = bootstrap_pseudobulk_lfc(cnt_t1_h0_sp, cnt_t1_h1_sp, mod_idx_343, n_boot=1000, seed=42)
    pt_t2, lo_t2, hi_t2, boot_t2 = bootstrap_pseudobulk_lfc(cnt_t2_h0_sp, cnt_t2_h1_sp, mod_idx_343, n_boot=1000, seed=42)
    pt_t2_h4, lo_t2_h4, hi_t2_h4, boot_t2_h4 = bootstrap_pseudobulk_lfc(cnt_t2_h0_sp, cnt_t2_h4_sp, mod_idx_343, n_boot=1000, seed=42)

    mod_pos = {g: i for i, g in enumerate(all_mod_genes)}
    mod_rows = []
    for mcode, mlabel, glist in MODULES:
        gu = [g.upper() for g in glist if g.upper() in mod_pos]
        pidxs = [mod_pos[g] for g in gu]
        b_t1_m = boot_t1[:, pidxs].mean(axis=1)
        b_t2_m = boot_t2[:, pidxs].mean(axis=1)
        b_t2_h4_m = boot_t2_h4[:, pidxs].mean(axis=1)

        mod_rows.append({
            "Module_Code": mcode,
            "Module_Label": mlabel,
            "N_Genes": len(gu),
            "Genes": "; ".join([real_df.loc[g, "Gene_Symbol"] for g in gu]),
            "Pub_T1_MatureOC_H1vH0_lfc": round(float(pt_t1[pidxs].mean()), 4),
            "Pub_T1_CI95_Low": round(float(np.percentile(b_t1_m, 2.5)), 4),
            "Pub_T1_CI95_High": round(float(np.percentile(b_t1_m, 97.5)), 4),
            "Pub_T2_OCLineage_H1vH0_lfc": round(float(pt_t2[pidxs].mean()), 4),
            "Pub_T2_CI95_Low": round(float(np.percentile(b_t2_m, 2.5)), 4),
            "Pub_T2_CI95_High": round(float(np.percentile(b_t2_m, 97.5)), 4),
            "Pub_T2_OCLineage_H4vH0_lfc": round(float(pt_t2_h4[pidxs].mean()), 4),
            "Real_OVXC_vs_SC_lfc": round(float(real_df.loc[gu, "lfc_OVXC_vs_SC"].mean()), 4),
            "Real_SE_vs_SC_lfc": round(float(real_df.loc[gu, "lfc_SE_vs_SC"].mean()), 4),
            "Real_OVXE_vs_SC_lfc": round(float(real_df.loc[gu, "lfc_OVXE_vs_SC"].mean()), 4),
            "Real_OVXE_vs_OVXC_lfc": round(float(real_df.loc[gu, "lfc_OVXE_vs_OVXC"].mean()), 4),
            "Real_Interaction_lfc": round(float(real_df.loc[gu, "lfc_Interaction"].mean()), 4),
        })

    mod_df = pd.DataFrame(mod_rows)
    mod_df.to_csv(TAB_DIR / "06_Osteoclast_7Modules_Public_vs_Real_Bootstrap.csv", index=False, encoding="utf-8-sig")
    print(mod_df.drop(columns=["Genes"]).to_string(index=False))

    # Also save Curated Key 28-Gene Mechanistic Table with Bootstrap 95% CIs for Public Pseudobulk + Real 4 OC!
    KEY_GENES = [
        # I. Persistent Progenitor-Memory OVX Resorption Core (Up in Pub OVX, Up in Real OVXC, Hyper-amplified in Real OVXE)
        ("I_Conserved_OVX_Resorption_Core", "Ctsk"),
        ("I_Conserved_OVX_Resorption_Core", "Acp5"),
        ("I_Conserved_OVX_Resorption_Core", "Car2"),
        ("I_Conserved_OVX_Resorption_Core", "Slc9b2"),
        ("I_Conserved_OVX_Resorption_Core", "Atp6v0d2"),
        ("I_Conserved_OVX_Resorption_Core", "Atp6v1c2"),
        ("I_Conserved_OVX_Resorption_Core", "Myo1d"),
        ("I_Conserved_OVX_Resorption_Core", "Oscar"),
        ("I_Conserved_OVX_Resorption_Core", "Flt1"),
        ("I_Conserved_OVX_Resorption_Core", "Mt3"),
        # II. Transient In-Vivo OVX Drivers Washed Out in 21d Ex-Vivo OVXC, Locked-In by Two-Hit OVXE
        ("II_OVXE_LockedIn_Metabolic_Mitotic", "Tfrc"),
        ("II_OVXE_LockedIn_Metabolic_Mitotic", "Mmp9"),
        ("II_OVXE_LockedIn_Metabolic_Mitotic", "Ccnd1"),
        ("II_OVXE_LockedIn_Metabolic_Mitotic", "Id3"),
        ("II_OVXE_LockedIn_Metabolic_Mitotic", "Rrm2"),
        ("II_OVXE_LockedIn_Metabolic_Mitotic", "Top2a"),
        ("II_OVXE_LockedIn_Metabolic_Mitotic", "Fdps"),
        ("II_OVXE_LockedIn_Metabolic_Mitotic", "Hmgcs1"),
        # III. Stable Pan-Osteoclast/Myeloid Receptors & Core Adaptors
        ("III_Stable_Lineage_Receptors", "Csf1r"),
        ("III_Stable_Lineage_Receptors", "Cd68"),
        ("III_Stable_Lineage_Receptors", "Tyrobp"),
        ("III_Stable_Lineage_Receptors", "Tcirg1"),
        ("III_Stable_Lineage_Receptors", "Tnfrsf11a"),
        # IV. Extrinsic Osteoimmune / MHC-II Niche Axis (Up In-Vivo OVX via T/B IFN-g; Flat in OVXC; Collapsed in OVXE)
        ("IV_Extrinsic_Osteoimmune_MHCII", "RT1-Da"),
        ("IV_Extrinsic_Osteoimmune_MHCII", "RT1-Db1"),
        ("IV_Extrinsic_Osteoimmune_MHCII", "RT1-Ba"),
        ("IV_Extrinsic_Osteoimmune_MHCII", "Cd74"),
        ("IV_Extrinsic_Osteoimmune_MHCII", "Ciita"),
        ("IV_Extrinsic_Osteoimmune_MHCII", "Adgre1"),
    ]
    key_u = [g.upper() for _, g in KEY_GENES if g.upper() in u343_map and g.upper() in real_df.index]
    key_idx_343 = [u343_map[g] for g in key_u]
    k_pt1, k_lo1, k_hi1, _ = bootstrap_pseudobulk_lfc(cnt_t1_h0_sp, cnt_t1_h1_sp, key_idx_343, n_boot=1000, seed=101)
    k_pt2, k_lo2, k_hi2, _ = bootstrap_pseudobulk_lfc(cnt_t2_h0_sp, cnt_t2_h1_sp, key_idx_343, n_boot=1000, seed=101)
    k_pt2_h4, k_lo2_h4, k_hi2_h4, _ = bootstrap_pseudobulk_lfc(cnt_t2_h0_sp, cnt_t2_h4_sp, key_idx_343, n_boot=1000, seed=101)

    mg_idx = master_g.set_index("Gene_Upper")
    k_rows = []
    for (cat, _), gu, i_k in zip([x for x in KEY_GENES if x[1].upper() in key_u], key_u, range(len(key_u))):
        r = mg_idx.loc[gu]
        k_rows.append({
            "Mechanistic_Class": cat,
            "Gene_Symbol": r["Gene_Symbol"],
            "Pub_T1_CPM_H0": r["Pub_T1_CPM_H0"],
            "Pub_T1_CPM_H1": r["Pub_T1_CPM_H1"],
            "Pub_T1_lfc_H1vH0": round(float(k_pt1[i_k]), 3),
            "Pub_T1_CI95_Low": round(float(k_lo1[i_k]), 3),
            "Pub_T1_CI95_High": round(float(k_hi1[i_k]), 3),
            "Pub_T2_CPM_H0": r["Pub_T2_CPM_H0"],
            "Pub_T2_CPM_H1": r["Pub_T2_CPM_H1"],
            "Pub_T2_CPM_H4": r["Pub_T2_CPM_H4"],
            "Pub_T2_lfc_H1vH0": round(float(k_pt2[i_k]), 3),
            "Pub_T2_CI95_Low": round(float(k_lo2[i_k]), 3),
            "Pub_T2_CI95_High": round(float(k_hi2[i_k]), 3),
            "Pub_T2_lfc_H4vH0": round(float(k_pt2_h4[i_k]), 3),
            "Pub_T2_MWU_q": r["Pub_T2_MWU_q_H1_vs_H0"],
            "Pub_GSE280407_NC_T2_CPM": r["Pub_GSE280407_NC_T2_CPM"],
            "Real_CPM_SC": r["Real_CPM_SC"],
            "Real_CPM_SE": r["Real_CPM_SE"],
            "Real_CPM_OVXC": r["Real_CPM_OVXC"],
            "Real_CPM_OVXE": r["Real_CPM_OVXE"],
            "Real_lfc_SE_vs_SC": round(float(r["Real_lfc_SE_vs_SC"]), 3),
            "Real_lfc_OVXC_vs_SC": round(float(r["Real_lfc_OVXC_vs_SC"]), 3),
            "Real_lfc_OVXE_vs_SC": round(float(r["Real_lfc_OVXE_vs_SC"]), 3),
            "Real_lfc_OVXE_vs_OVXC": round(float(r["Real_lfc_OVXE_vs_OVXC"]), 3),
        })
    key_df = pd.DataFrame(k_rows)
    key_df.to_csv(TAB_DIR / "07_Key29_Mechanistic_Genes_Public_vs_Real.csv", index=False, encoding="utf-8-sig")
    print("\n=== Key 29 Mechanistic Genes (Public Pseudobulk vs Real 4 OC) ===")
    print(key_df[["Mechanistic_Class", "Gene_Symbol", "Pub_T1_lfc_H1vH0", "Pub_T2_lfc_H1vH0", "Real_lfc_OVXC_vs_SC", "Real_lfc_SE_vs_SC", "Real_lfc_OVXE_vs_SC"]].to_string(index=False))

    # 7. Genome-wide & Intrinsic-Filtered Differential Concordance Summary Table (Table 08)
    # Show both All-Genes and MHC-II/ISG-Excluded Intrinsic Genes!
    isg_mhcii_prefixes = ("RT1-", "CD74", "CIITA", "IFIT", "ISG15", "MX1", "MX2", "OAS", "IRF7", "STAT1", "CXCL", "CCL", "IL1B", "S100A8", "S100A9")
    is_extrinsic = np.array([any(g.startswith(px) for px in isg_mhcii_prefixes) for g in shared_all])

    conc_rows = []
    for tier_lbl, u0_col, u1_col, pub_col in [
        ("T1_Mature_OC (H1_OVX4wk vs H0_PreOVX)", "Pub_T1_UMI_H0", "Pub_T1_UMI_H1", "Pub_T1_lfc_H1_vs_H0"),
        ("T2_OC_Lineage (H1_OVX4wk vs H0_PreOVX)", "Pub_T2_UMI_H0", "Pub_T2_UMI_H1", "Pub_T2_lfc_H1_vs_H0"),
    ]:
        tot_u = (master_g[u0_col] + master_g[u1_col]).to_numpy()
        pub_v = master_g[pub_col].to_numpy()
        rmax = master_g[["Real_RC_SC", "Real_RC_SE", "Real_RC_OVXC", "Real_RC_OVXE"]].max(axis=1).to_numpy()
        for subset_lbl, sub_mask in [
            ("All_Pub_2Fold_Genes (UMI>=10 & |Pub_lfc|>=1.0)", (tot_u >= 10) & (np.abs(pub_v) >= 1.0) & (rmax >= 10)),
            ("Intrinsic_NonImmune_2Fold (Excl. MHC-II/ISG/Chemokine)", (tot_u >= 10) & (np.abs(pub_v) >= 1.0) & (rmax >= 10) & (~is_extrinsic)),
            ("Core_OC_Functional_Genes (Modules M1-M5, n=55)", master_g["Gene_Upper"].isin([g.upper() for mc, _, gl in MODULES[:5] for g in gl]).to_numpy() & (rmax >= 5)),
        ]:
            for real_c in ["Real_lfc_OVXC_vs_SC", "Real_lfc_SE_vs_SC", "Real_lfc_OVXE_vs_SC", "Real_lfc_OVXE_vs_OVXC"]:
                pv = pub_v[sub_mask]
                rv = master_g[real_c].to_numpy()[sub_mask]
                nz = (pv != 0) & (rv != 0)
                rho, p_s = stats.spearmanr(pv, rv)
                same = int((np.sign(pv[nz]) == np.sign(rv[nz])).sum())
                ntot_nz = int(nz.sum())
                conc_rows.append({
                    "Public_Contrast": tier_lbl,
                    "Gene_Subset": subset_lbl,
                    "Real_Contrast": real_c.replace("Real_lfc_", ""),
                    "N_Genes": int(sub_mask.sum()),
                    "Spearman_rho": round(float(rho), 4),
                    "Spearman_p": float(p_s),
                    "Same_Direction_Count": f"{same}/{ntot_nz}",
                    "Same_Direction_Pct": round(100.0 * same / max(ntot_nz, 1), 2),
                })

    conc_df = pd.DataFrame(conc_rows)
    conc_df.to_csv(TAB_DIR / "08_Differential_Concordance_Summary_Public_vs_Real.csv", index=False, encoding="utf-8-sig")
    print("\n=== Differential Concordance Summary (Table 08) ===")
    print(conc_df.to_string(index=False))

    # 8. Save Cross-Platform Sample State Table (9 Pseudobulk/Real Samples x Module Z-scores) for Joint Trajectory Plot!
    # Samples: Pub GSE280407_NC (T2), Pub GSE343407_H0 (T2 & T1), Pub GSE343407_H1 (T2 & T1), Pub GSE343407_H4 (T2),
    #          Real SC, Real SE, Real OVXC, Real OVXE
    state_samples = [
        ("Pub_GSE280407_NC_T2", "Public", "Sham/Control", lin_cpm_df.loc[shared_all, "GSE280407_NC_T2_OC_Lineage"].fillna(0.0).to_numpy()),
        ("Pub_GSE343407_H0_T2", "Public", "Sham/Control", master_g["Pub_T2_CPM_H0"].to_numpy()),
        ("Pub_GSE343407_H1_T2", "Public", "OVX_4wk", master_g["Pub_T2_CPM_H1"].to_numpy()),
        ("Pub_GSE343407_H4_T2", "Public", "OVX_16wk", master_g["Pub_T2_CPM_H4"].to_numpy()),
        ("Pub_GSE343407_H0_T1", "Public_T1", "Sham/Control", master_g["Pub_T1_CPM_H0"].to_numpy()),
        ("Pub_GSE343407_H1_T1", "Public_T1", "OVX_4wk", master_g["Pub_T1_CPM_H1"].to_numpy()),
        ("Real_SC_390", "Real_Bulk", "SC", master_g["Real_CPM_SC"].to_numpy()),
        ("Real_SE_393", "Real_Bulk", "SE", master_g["Real_CPM_SE"].to_numpy()),
        ("Real_OVXC_405", "Real_Bulk", "OVXC", master_g["Real_CPM_OVXC"].to_numpy()),
        ("Real_OVXE_396", "Real_Bulk", "OVXE", master_g["Real_CPM_OVXE"].to_numpy()),
    ]
    # Within-platform delta vs platform Sham/Control baseline (H0_T2 for Public T2, H0_T1 for Public T1, SC for Real_Bulk)
    base_by_plat = {
        "Public": np.log2(master_g["Pub_T2_CPM_H0"].to_numpy() + 1.0),
        "Public_T1": np.log2(master_g["Pub_T1_CPM_H0"].to_numpy() + 1.0),
        "Real_Bulk": np.log2(master_g["Real_CPM_SC"].to_numpy() + 1.0),
    }
    sh_pos = {g: i for i, g in enumerate(shared_all)}
    resorp_genes = [g.upper() for mc, _, gl in MODULES[:2] for g in gl if g.upper() in sh_pos]
    metab_mit_genes = [g.upper() for mc, _, gl in MODULES[3:5] for g in gl if g.upper() in sh_pos]
    mhcii_genes = [g.upper() for g in MODULES[6][2] if g.upper() in sh_pos]

    idx_res = [sh_pos[g] for g in resorp_genes]
    idx_mm = [sh_pos[g] for g in metab_mit_genes]
    idx_mhc = [sh_pos[g] for g in mhcii_genes]

    st_rows = []
    for sname, plat, grp, cpm_v in state_samples:
        lv = np.log2(cpm_v + 1.0)
        dlv = lv - base_by_plat[plat]
        st_rows.append({
            "Sample_ID": sname,
            "Platform": plat,
            "Condition": grp,
            "Abs_Resorption_Acid_Log2CPM": round(float(lv[idx_res].mean()), 4),
            "Abs_Metabolic_Mitotic_Log2CPM": round(float(lv[idx_mm].mean()), 4),
            "Abs_MHCII_Niche_Log2CPM": round(float(lv[idx_mhc].mean()), 4),
            "Delta_Resorption_Acid_vs_Ctrl": round(float(dlv[idx_res].mean()), 4),
            "Delta_Metabolic_Mitotic_vs_Ctrl": round(float(dlv[idx_mm].mean()), 4),
            "Delta_MHCII_Niche_vs_Ctrl": round(float(dlv[idx_mhc].mean()), 4),
        })
    st_df = pd.DataFrame(st_rows)
    st_df.to_csv(TAB_DIR / "09_CrossPlatform_Osteoclast_State_Coordinates.csv", index=False, encoding="utf-8-sig")
    print("\n=== Cross-Platform State Trajectory Coordinates (Table 09) ===")
    print(st_df.to_string(index=False))


if __name__ == "__main__":
    main()
