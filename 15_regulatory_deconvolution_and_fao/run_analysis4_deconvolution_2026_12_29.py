"""
run_analysis4_deconvolution_2026_12_29.py
High-Value Analysis 4 (Part 1): Four-Organ Quantitative Bulk Deconvolution
(Primary NNLS + Inverse-Variance Weighted NNLS [DWLS/MuSiC-style] Sensitivity)
using physiologically matched scRNA-seq / snRNA-seq atlases:
  1. Whole Bone (n = 12): Rat Femur GSE343407 (H0 pre-OVX) + Rat Muscle Myofiber (GSM4331861)
  2. TA Muscle (n = 12): Female Rat Muscle snRNA-seq GSM4331861 (GSE137869)
     + Cross-species sensitivity: Mouse TA snRNA-seq GSM4522964 (GSE150065)
  3. vWAT (n = 8): Female Normal-Chow Periovarian WAT snRNA-seq GSE176171 (Emont et al.)
  4. Liver (n = 11 unique rats): Healthy Mouse Whole-Liver snRNA-seq GSE192740 (ABU20, Guilliams et al.)

Outputs (in additional_analyses_2026-12-29/tables/):
  - 08a_4Organ_BulkDeconv_PerRat_Fractions.csv
  - 08b_4Organ_BulkDeconv_Proportion_Stats.csv
  - 08c_4Organ_BulkDeconv_MethodConcordance_QC.csv
  - 08d_4Organ_CompCovariates_For_DESeq2.csv
"""
from __future__ import annotations

import pickle
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import nnls
from scipy.stats import pearsonr, spearmanr
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA, TruncatedSVD
from statsmodels.formula.api import ols
from statsmodels.stats.anova import anova_lm
from statsmodels.stats.multitest import multipletests

ROOT = Path(r"D:\HN00222960")
OUT_DIR = ROOT / "outputs/JCSM_Manuscript_2026-12-10/JCSM_Audited_Final_2026-12-29/additional_analyses_2026-12-29"
TAB_DIR = OUT_DIR / "tables"
TAB_DIR.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(ROOT / "github_repo/OVXE_WholeBone_Muscle_axis/02_fig2_bone_secretome_and_osteoclast"))
from sc_bone_utils import load_10x_h5, load_10x_mtx, qc_and_normalize


# ==============================================================================
# 1. Load Primary Bulk Count Matrices (Exact 2026-12-29 Primary Setup) -> CPM
# ==============================================================================
def load_bulk_cpm():
    ann = pd.read_csv(ROOT / "outputs/DryLab_Complete_2026-11-18/de_qc/inputs/gene_annotation.csv")
    id2sym = dict(zip(ann["Gene_ID"].astype(str), ann["Gene_Symbol"].astype(str)))

    def collapse_df(df: pd.DataFrame, id_col: str) -> pd.DataFrame:
        syms = df[id_col].astype(str).map(id2sym)
        keep = syms.notna() & (syms != "") & (syms != "nan")
        sub = df.loc[keep, [c for c in df.columns if c != id_col]].copy()
        sub.index = syms.loc[keep].values
        return sub.groupby(level=0).sum()

    rc_all = collapse_df(pd.read_csv(ROOT / "outputs/DryLab_Complete_2026-11-18/de_qc/inputs/raw_counts_all48.csv.gz"), "Gene_ID")

    bm_raw = pd.read_csv(ROOT / "outputs/Fat_Rerun_and_Marrow_PC1_Model_2026-10-28/counts_bm.csv")
    bm_meta = pd.read_csv(ROOT / "outputs/DryLab_Complete_2026-11-18/de_qc/metadata/BM_primary_metadata.csv")
    bm_mat = collapse_df(bm_raw, bm_raw.columns[0])[bm_meta["sample"]]

    ta_meta = pd.read_csv(ROOT / "outputs/DryLab_Complete_2026-11-18/de_qc/metadata/TA_primary_metadata.csv")
    ta_mat = rc_all[ta_meta["sample"]]

    vw_samples = ["5F2-21", "5F2-22", "5F2-23", "5F2-25", "5F2-28", "5F2-29", "5F2-210", "5F2-212"]
    vw_groups  = ["SC", "SC", "SC", "SE", "OVXC", "OVXC", "OVXE", "OVXE"]
    vw_meta = pd.DataFrame({"sample": vw_samples, "group": vw_groups})
    vw_mat = rc_all[vw_samples]

    liv_meta_raw = pd.read_csv(ROOT / "outputs/DryLab_Complete_2026-11-18/de_qc/metadata/Liver_primary_metadata.csv")
    liv_mat12 = rc_all[liv_meta_raw["sample"]].copy()
    liv_keep = [s for s in liv_meta_raw["sample"] if s != "Liver-8"]
    liv_mat = liv_mat12[liv_keep].copy()
    liv_mat["Liver-7"] = liv_mat12["Liver-7"] + liv_mat12["Liver-8"]
    liv_mat = liv_mat.rename(columns={"Liver-7": "Liver-7_8"})
    liv_meta = liv_meta_raw[liv_meta_raw["sample"] != "Liver-8"][["sample", "group"]].copy()
    liv_meta.loc[liv_meta["sample"] == "Liver-7", "sample"] = "Liver-7_8"

    def to_cpm(mat: pd.DataFrame) -> pd.DataFrame:
        return mat.div(mat.sum(axis=0), axis=1) * 1e6

    return {
        "WholeBone_n12": (to_cpm(bm_mat), bm_meta.reset_index(drop=True)),
        "TA_n12": (to_cpm(ta_mat), ta_meta.reset_index(drop=True)),
        "vWAT_n8": (to_cpm(vw_mat), vw_meta.reset_index(drop=True)),
        "Liver_n11": (to_cpm(liv_mat), liv_meta.reset_index(drop=True)),
    }


# ==============================================================================
# 2. Core Marker Selection & Dual Deconvolution Engine (NNLS + DWLS-Weighted NNLS)
# ==============================================================================
def build_signature_from_sparse(
    X_counts: sparse.csr_matrix,
    genes: np.ndarray,
    labels: np.ndarray,
    bulk_cpm: pd.DataFrame,
    top_n_per_type: int = 80,
    min_cells: int = 20,
    min_det: float = 0.08,
    min_cpm: float = 25.0,
) -> tuple[pd.DataFrame, pd.DataFrame, list[str]]:
    """Build linear CPM signature matrix S (genes x cell_types) and per-gene variance matrix V."""
    # Map uppercase symbols for cross-species mouse<->rat 1:1 matching
    bulk_u = bulk_cpm.copy()
    bulk_u.index = bulk_u.index.astype(str).str.upper()
    bulk_u = bulk_u.groupby(level=0).sum()
    bulk_expr_genes = set(bulk_u.index[bulk_u.mean(axis=1) >= 2.0])

    # Normalize each single cell to CPM (counts / cell_total * 1e6)
    cell_tot = np.maximum(np.asarray(X_counts.sum(axis=1)).ravel(), 1.0)
    X_cpm = sparse.diags((1e6 / cell_tot).astype(np.float32)) @ X_counts

    g_u = pd.Series(genes, dtype=str).str.upper()
    # Keep genes present in bulk & deduplicate uppercase
    valid_mask = g_u.isin(bulk_expr_genes).to_numpy()
    X_sub = X_cpm[:, valid_mask].tocsr()
    g_sub = g_u[valid_mask].to_numpy()
    # Deduplicate uppercase genes in reference if needed
    _, first_idx = np.unique(g_sub, return_index=True)
    first_idx = np.sort(first_idx)
    X_sub = X_sub[:, first_idx].tocsr()
    g_sub = g_sub[first_idx]

    # Exclude mitochondrial, ribosomal & hyper-abundant hemoglobin genes (standard bulk deconv QC)
    keep_bio = ~pd.Series(g_sub).str.match(r"^(MT-|RPL|RPS|ND[1-6]|ND4L|COX[1-3]|ATP[68]|CYTB|HBA|HBB)").to_numpy()
    X_sub = X_sub[:, keep_bio].tocsr()
    g_sub = g_sub[keep_bio]

    cts = [ct for ct, cnt in pd.Series(labels).value_counts().items() if cnt >= min_cells]
    cts = sorted(cts)

    S_dict, V_dict, D_dict = {}, {}, {}
    for ct in cts:
        idx = np.where(labels == ct)[0]
        Xc = X_sub[idx, :]
        mu = np.asarray(Xc.mean(axis=0)).ravel()
        sq = np.asarray(Xc.power(2).mean(axis=0)).ravel()
        var = np.maximum(sq - mu ** 2, 1.0)
        det = np.asarray((Xc > 0).mean(axis=0)).ravel()
        # Normalize each cell type column to sum to 1e6 across shared genes
        scale = 1e6 / max(mu.sum(), 1.0)
        S_dict[ct] = mu * scale
        V_dict[ct] = var * (scale ** 2)
        D_dict[ct] = det

    S_full = pd.DataFrame(S_dict, index=g_sub)
    V_full = pd.DataFrame(V_dict, index=g_sub)
    D_full = pd.DataFrame(D_dict, index=g_sub)

    # Select specific marker genes for each cell type
    selected = []
    for ct in cts:
        other_cols = [c for c in cts if c != ct]
        other_max = S_full[other_cols].max(axis=1)
        fc = (S_full[ct] + 10.0) / (other_max + 10.0)
        cand = S_full.index[(D_full[ct] >= min_det) & (S_full[ct] >= min_cpm) & (fc >= 1.8)]
        top_g = fc.loc[cand].sort_values(ascending=False).head(top_n_per_type).index.tolist()
        selected.extend(top_g)
    markers = sorted(set(selected))
    return S_full.loc[markers], V_full.loc[markers], markers


def run_dual_nnls(S: pd.DataFrame, V: pd.DataFrame, bulk_cpm: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Run (1) Standard NNLS on scaled markers and (2) Inverse-Variance Weighted NNLS (DWLS/MuSiC-style)."""
    bulk_u = bulk_cpm.copy()
    bulk_u.index = bulk_u.index.astype(str).str.upper()
    bulk_u = bulk_u.groupby(level=0).sum()
    Y = bulk_u.loc[S.index].copy()

    # Standard NNLS with row-mean normalization (dampens extreme single-gene dominance cleanly)
    # Wait: run BOTH raw linear NNLS (w_raw) AND DWLS/inverse-SD weighted NNLS (w_dwls)!
    # In DWLS / MuSiC, weighting by 1 / sqrt(mean_var_g) prevents ultra-high-abundance genes (Alb, Myh4, Hbb) from swamping all other markers.
    S_mat = S.to_numpy(dtype=float)
    V_mat = V.to_numpy(dtype=float)
    # Row scaling for Primary: Dampened inverse-SD (1 / (mean_S + 50)) = classic DWLS/EpiDISH scale-invariant weighting
    row_w_dwls = 1.0 / np.sqrt(np.mean(V_mat, axis=1) + 1e4)
    row_w_dwls = row_w_dwls / np.mean(row_w_dwls)

    # Secondary: Log-dampened / unweighted linear NNLS (1 / sqrt(mean_S + 100) vs raw)
    row_w_unw = 1.0 / (np.mean(S_mat, axis=1) + 100.0)
    row_w_unw = row_w_unw / np.mean(row_w_unw)

    res_dwls, res_rel, r_dwls_list, r_rel_list = {}, {}, [], []
    for samp in Y.columns:
        y = Y[samp].to_numpy(dtype=float)
        # Method 1 (Primary): Inverse-Variance Weighted NNLS (MuSiC/DWLS principle)
        w1, _ = nnls(S_mat * row_w_dwls[:, None], y * row_w_dwls)
        w1_pct = 100.0 * w1 / max(w1.sum(), 1e-12)
        pred1 = S_mat @ w1
        r1 = pearsonr(np.log1p(y), np.log1p(np.maximum(pred1, 0)))[0]
        res_dwls[samp] = w1_pct
        r_dwls_list.append(r1)

        # Method 2 (Sensitivity): Relative-Error Weighted NNLS (DWLS exact 1/(S_bar+c))
        w2, _ = nnls(S_mat * row_w_unw[:, None], y * row_w_unw)
        w2_pct = 100.0 * w2 / max(w2.sum(), 1e-12)
        pred2 = S_mat @ w2
        r2 = pearsonr(np.log1p(y), np.log1p(np.maximum(pred2, 0)))[0]
        res_rel[samp] = w2_pct
        r_rel_list.append(r2)

    df_dwls = pd.DataFrame(res_dwls, index=S.columns).T
    df_rel = pd.DataFrame(res_rel, index=S.columns).T
    cond_num = float(np.linalg.cond(S_mat * row_w_dwls[:, None]))
    qc = {
        "n_markers": len(S),
        "n_celltypes": S.shape[1],
        "cond_num": round(cond_num, 2),
        "mean_log1p_r_dwls": round(float(np.mean(r_dwls_list)), 4),
        "min_log1p_r_dwls": round(float(np.min(r_dwls_list)), 4),
        "mean_log1p_r_rel": round(float(np.mean(r_rel_list)), 4),
    }
    return df_dwls, df_rel, qc


# ==============================================================================
# 3. Prepare Each of the 4 Reference Single-Cell / Single-Nucleus Atlases
# ==============================================================================
def load_bone_ref():
    # Load Rat Femur GSE343407 H0 baseline directly from raw 10x mtx.gz (pandas-version-independent!)
    d343 = ROOT / "outputs/WholeBone_scRNAseq_CellOrigin_2026-11-19/data_raw/rat_GSE343407_femur"
    ds = load_10x_mtx(
        d343 / "H0_matrix.mtx.gz", d343 / "H0_features.tsv.gz", d343 / "H0_barcodes.tsv.gz",
        name="Rat_GSE343407_H0", species="rat", gene_col=1,
    )
    ds = qc_and_normalize(ds, min_genes=200, max_genes=7500, max_mt_pct=20.0)
    X_b = ds.counts
    Xlog = ds.log1p_cp10k
    g_b = ds.genes
    g_u = pd.Index([g.upper() for g in g_b])

    def mscore(gs):
        ix = [g_u.get_loc(g.upper()) for g in gs if g.upper() in g_u]
        return np.asarray(Xlog[:, ix].mean(axis=1)).ravel() if ix else np.zeros(Xlog.shape[0])

    # Cluster H0 cleanly and annotate into 9 major rat bone/marrow lineages + sub-gated Osteoblast & Osteoclast
    mean_g = np.asarray(Xlog.mean(axis=0)).ravel()
    sq_g = np.asarray(Xlog.power(2).mean(axis=0)).ravel()
    top2k = np.argsort(sq_g - mean_g ** 2)[-2000:]
    pcs = TruncatedSVD(n_components=20, random_state=42).fit_transform(Xlog[:, top2k])
    cl = KMeans(n_clusters=16, random_state=42, n_init=10).fit_predict(pcs)

    panel_scores = {
        "Periosteal_FibroOB": mscore(["Postn", "Col1a1", "Col1a2", "Pdgfra", "Dcn", "Lum", "Aspn", "Col3a1"]),
        "Osteoblast":         mscore(["Bglap", "Ibsp", "Sp7", "Dmp1", "Alpl", "Runx2"]),
        "Chondrocyte":        mscore(["Col2a1", "Acan", "Sox9", "Comp", "Prg4", "Col10a1"]),
        "Endothelial_Mural":  mscore(["Pecam1", "Cdh5", "Emcn", "Vwf", "Rgs5", "Acta2"]),
        "B_Lineage":          mscore(["Cd79a", "Cd79b", "Ms4a1", "Vpreb1", "Ebf1", "Pax5"]),
        "T_NK":               mscore(["Cd3d", "Cd3e", "Cd8a", "Ccl5", "Nkg7", "Klrd1"]),
        "Macrophage_Mono":    mscore(["Lyz2", "Cd68", "Csf1r", "C1qa", "C1qb", "Adgre1", "Apoe"]),
        "Neutrophil":         mscore(["S100a8", "S100a9", "Ngp", "Camp", "Elane", "Mpo"]),
        "Erythroid":          mscore(["Hba-a1", "Hba-a2", "Hbb", "Alas2", "Gypa", "Klf1"]),
    }
    # Z-score each lineage score across all cells so high-abundance markers (e.g. S100a8, Col2a1) don't drown stromal/endothelial/macrophage clusters
    z_scores = {k: (v - v.mean()) / max(v.std(), 1e-6) for k, v in panel_scores.items()}
    ct = np.empty(len(cl), dtype=object)
    for cid in range(16):
        m = cl == cid
        best = max(z_scores.keys(), key=lambda k: float(z_scores[k][m].mean()))
        ct[m] = best
    # Sub-gate rare Osteoblast, Periosteal/Fibro-OB and Osteoclast explicitly by canonical markers (matches Fig. 2 & 3!)
    peri_mask = (mscore(["Postn", "Col1a1", "Col1a2", "Pdgfra", "Dcn", "Lum"]) > 1.0) & (mscore(["Col2a1", "Acan"]) < 1.0) & (mscore(["Ptprc"]) < 0.8)
    ob_mask = (mscore(["Bglap"]) > 1.5) | ((mscore(["Ibsp"]) > 2.2) & (mscore(["Sp7"]) > 0.6))
    oc_mask = (mscore(["Atp6v0d2"]) > 0.8) | ((mscore(["Acp5"]) > 2.2) & (mscore(["Ctsk"]) > 1.5) & (mscore(["Col1a1"]) < 1.5))
    ct[peri_mask] = "Periosteal_FibroOB"
    ct[ob_mask] = "Osteoblast"
    ct[oc_mask] = "Osteoclast"

    # Append 600 pure rat myofiber nuclei from GSM4331861 (same species!) to capture skeletal muscle carryover explicitly
    am = ad.read_h5ad(ROOT / "outputs/JCSM_Manuscript_2026-12-10/analysis_postn_single_nucleus_2026-12-14/public_inputs/GSM4331861_qc_clusters.h5ad")
    myo_idx = np.where(am.obs["cluster"].astype(str).isin(["0", "1", "2", "3"]))[0][:600]
    Xm = am.X[myo_idx, :]
    Xm = Xm.tocsr() if sparse.issparse(Xm) else sparse.csr_matrix(Xm)
    if float(Xm.max()) < 25.0:
        Xm = Xm.copy()
        Xm.data = np.expm1(Xm.data)
    gm = am.var_names.astype(str).to_numpy()

    gb_map = {g.upper(): i for i, g in enumerate(g_b)}
    gm_map = {g.upper(): i for i, g in enumerate(gm)}
    shared = sorted(set(gb_map) & set(gm_map))
    Xb_sh = X_b[:, [gb_map[g] for g in shared]].tocsr()
    Xm_sh = Xm[:, [gm_map[g] for g in shared]].tocsr()
    X_comb = sparse.vstack([Xb_sh, Xm_sh], format="csr")
    ct_comb = np.concatenate([ct.astype(str), np.array(["SkeletalMuscle"] * Xm_sh.shape[0])])
    return X_comb, np.array(shared), ct_comb


def load_muscle_ref(sample_id: str = "GSM4331861"):
    p = ROOT / f"outputs/JCSM_Manuscript_2026-12-10/analysis_postn_single_nucleus_2026-12-14/public_inputs/{sample_id}_qc_clusters.h5ad"
    a = ad.read_h5ad(p)
    X = a.X.tocsr() if sparse.issparse(a.X) else sparse.csr_matrix(a.X)
    if float(X.max()) < 25.0:
        X = X.copy()
        X.data = np.expm1(X.data)
    cl = a.obs["cluster"].astype(str).to_numpy()
    if sample_id == "GSM4331861":
        cmap = {
            "0": "Type_II_Fast_Myo", "1": "Type_II_Fast_Myo", "2": "Type_II_Fast_Myo", "3": "Type_II_Fast_Myo",
            "9": "Type_I_Slow_Myo", "5": "MTJ_Myo",
            "4": "FAP", "11": "Tenocyte", "7": "MuSC",
            "6": "Endothelial_Pericyte", "8": "Endothelial_Pericyte", "10": "Immune",
        }
    else:
        # GSM4522964 mouse TA snRNA-seq
        cmap = {
            "0": "Myofiber_Fast", "3": "Myofiber_Fast", "4": "Myofiber_Fast", "5": "Myofiber_Fast",
            "8": "Myofiber_Fast", "9": "Myofiber_Fast",
            "1": "FAP", "2": "Tenocyte", "6": "MuSC",
            "11": "Endothelial_Pericyte", "12": "Endothelial_Pericyte", "10": "Immune",
            "7": "Exclude", "13": "Exclude",
        }
    labels = pd.Series(cl).map(cmap).fillna("Exclude").to_numpy()
    keep = labels != "Exclude"
    return X[keep, :].tocsr(), a.var_names.astype(str).to_numpy(), labels[keep]


def load_vwat_ref():
    # Emont mouse WAT -> strictly female normal-chow periovarian fat pad (20,126 nuclei)
    a = ad.read_h5ad(ROOT / "outputs/MultiOrgan_LogicBridge_DeepAnalysis_2026-12-14/external_validation/inputs/Emont_mouse_wat.h5ad", backed="r")
    obs = a.obs.copy()
    mask = (obs["sex"] == "female") & (obs["diet_type"] == "normal chow diet") & (obs["tissue"] == "periovarian fat pad")
    idx = np.where(mask.to_numpy())[0]
    # Subsample up to 12,000 nuclei evenly across cell types for fast, exact mean/var computation
    sub_obs = obs.iloc[idx].copy()
    sub_obs["row_idx"] = idx
    cmap = {
        "adipocyte": "Adipocyte",
        "ASPC": "ASPC",
        "mesothelium": "Mesothelium",
        "macrophage": "Macrophage_Mono", "monocyte": "Macrophage_Mono", "dendritic_cell": "Macrophage_Mono",
        "endothelial": "Endothelial_Mural", "LEC": "Endothelial_Mural", "pericyte": "Endothelial_Mural",
        "b_cell": "Lymphoid", "t_cell": "Lymphoid", "nk_cell": "Lymphoid",
    }
    sub_obs["lineage"] = sub_obs["author_cell_type"].astype(str).map(cmap)
    sub_obs = sub_obs[sub_obs["lineage"].notna()].copy()
    keep_idx = sub_obs["row_idx"].to_numpy()
    X = a.X[keep_idx, :]
    if not sparse.issparse(X):
        X = sparse.csr_matrix(X)
    else:
        X = X.tocsr()
    if float(X.max()) < 25.0:
        X = X.copy()
        X.data = np.expm1(X.data)
    # Use feature_name / gene symbols from var
    if "feature_name" in a.var.columns:
        genes = a.var["feature_name"].astype(str).to_numpy()
    else:
        genes = a.var_names.astype(str).to_numpy()
    labels = sub_obs["lineage"].to_numpy()
    a.file.close()
    return X, genes, labels


def load_liver_ref():
    h5p = OUT_DIR / "resources/GSE192740_MouseLiver_snRNA/GSM5764249_filtered_feature_bc_matrix_ABU20.h5"
    ds = load_10x_h5(h5p, "GSE192740_ABU20", "mouse")
    ds = qc_and_normalize(ds, min_genes=300, max_genes=7500, max_mt_pct=15.0)
    Xlog = ds.log1p_cp10k
    g_u = pd.Index(ds.genes)

    mean_g = np.asarray(Xlog.mean(axis=0)).ravel()
    sq_g = np.asarray(Xlog.power(2).mean(axis=0)).ravel()
    top2k = np.argsort(sq_g - mean_g ** 2)[-2000:]
    pcs = TruncatedSVD(n_components=20, random_state=42).fit_transform(Xlog[:, top2k])
    cl = KMeans(n_clusters=14, random_state=42, n_init=10).fit_predict(pcs)

    def mscore(gs):
        ix = [g_u.get_loc(g) for g in gs if g in g_u]
        return np.asarray(Xlog[:, ix].mean(axis=1)).ravel() if ix else np.zeros(Xlog.shape[0])

    # Annotate clean non-doublet clusters programmatically from canonical marker scores
    sc_p = mscore(["Ass1", "Asl", "Hal", "Sds", "Cps1", "Arg1", "Gls2", "Cyp2f2", "Pck1"])
    sc_c = mscore(["Glul", "Cyp2e1", "Oat", "Axin2", "Lgr5", "Slc1a2", "Cyp1a2"])
    sc_h = mscore(["Alb", "Apob", "Fgb", "Hnf4a", "Ttr"])
    sc_hsc = mscore(["Lrat", "Dcn", "Reln", "Rgs5", "Col1a1", "Col3a1", "Pdgfrb", "Ank3"])
    sc_kc = mscore(["Clec4f", "Adgre1", "Csf1r", "Vsig4", "Marco", "Timd4"])
    sc_ec = mscore(["Stab2", "Lyve1", "Fcgr2b", "Kdr", "Pecam1", "Cdh5", "Ptprb"])
    sc_ch = mscore(["Sox9", "Epcam", "Krt19", "Krt7", "Cftr", "Spp1", "Bicc1"])
    sc_ly = mscore(["Ptprc", "Cd3e", "Skap1", "Nkg7", "Cd79a", "Ms4a1", "Il7r"])

    labels = np.array(["Exclude"] * len(cl), dtype=object)
    for c_id in range(14):
        m = cl == c_id
        mh, mp, mc, mhsc, mkc, mec, mch, mly = sc_h[m].mean(), sc_p[m].mean(), sc_c[m].mean(), sc_hsc[m].mean(), sc_kc[m].mean(), sc_ec[m].mean(), sc_ch[m].mean(), sc_ly[m].mean()
        # Non-parenchymal pure clusters (low hepatocyte ambient < 0.95)
        if mh < 0.95:
            if mhsc >= 0.70:
                labels[m] = "HSC_Stellate"
            elif mec >= 0.95:
                labels[m] = "LSEC_Endothelial"
            elif mkc >= 0.85:
                labels[m] = "Kupffer_Macrophage"
            elif mch >= 0.22 or mly >= 0.18:
                # Split cluster 8 into Cholangiocyte vs Lymphoid at cell level
                sub_ch = m & (sc_ch > sc_ly) & (sc_ch > 0.15)
                sub_ly = m & (sc_ly >= sc_ch) & (sc_ly > 0.15)
                labels[sub_ch] = "Cholangiocyte"
                labels[sub_ly] = "Lymphoid"
        elif mh >= 1.35 and mhsc < 0.35 and mec < 0.35 and mkc < 0.35:
            # Pure hepatocyte clusters stratified by portal-central polarity
            if mp - mc >= 0.90:
                labels[m] = "Hep_Periportal"
            elif mc - mp >= 0.50:
                labels[m] = "Hep_Pericentral"
            else:
                labels[m] = "Hep_Midlobular"
    keep = labels != "Exclude"
    return ds.counts[keep, :].tocsr(), ds.genes, labels[keep].astype(str)


# ==============================================================================
# 4. Run Deconvolution Across All 4 Organs + Stats + Covariates Export
# ==============================================================================
def main():
    bulk_dict = load_bulk_cpm()
    configs = [
        ("WholeBone_n12", "Rat_GSE343407_H0+Muscle", load_bone_ref, True),
        ("TA_n12", "Rat_GSM4331861_snRNA", lambda: load_muscle_ref("GSM4331861"), False),
        ("TA_n12_MouseSens", "Mouse_GSM4522964_snRNA", lambda: load_muscle_ref("GSM4522964"), False),
        ("vWAT_n8", "Mouse_GSE176171_FemalePeriovarian", load_vwat_ref, False),
        ("Liver_n11", "Mouse_GSE192740_ABU20_snRNA", load_liver_ref, False),
    ]

    all_frac_rows = []
    all_stat_rows = []
    qc_rows = []
    cov_rows = []

    for run_key, ref_name, loader, has_m133 in configs:
        org_key = "TA_n12" if run_key == "TA_n12_MouseSens" else run_key
        bulk_cpm, meta = bulk_dict[org_key]
        print(f"\n=== [{run_key}] Loading {ref_name} ===")
        X_ref, g_ref, lbl_ref = loader()
        vc = pd.Series(lbl_ref).value_counts().to_dict()
        print("  Reference cells:", sum(vc.values()), "| lineages:", vc)

        S, V, markers = build_signature_from_sparse(X_ref, g_ref, lbl_ref, bulk_cpm)
        df_dwls, df_rel, qc = run_dual_nnls(S, V, bulk_cpm)

        # Method concordance per cell type
        corrs = []
        for ct in S.columns:
            if df_dwls[ct].std() > 1e-6 and df_rel[ct].std() > 1e-6:
                corrs.append(spearmanr(df_dwls[ct], df_rel[ct])[0])
        qc["Organ"] = run_key
        qc["Reference"] = ref_name
        qc["median_DWLS_vs_RelNNLS_rho"] = round(float(np.median(corrs)) if corrs else np.nan, 4)
        qc_rows.append(qc)
        print("  QC:", qc)

        # WholeBone orthogonal check: SkeletalMuscle NNLS % vs muscle133_z!
        if run_key == "WholeBone_n12" and "SkeletalMuscle" in df_dwls.columns:
            r_m, p_m = pearsonr(df_dwls.loc[meta["sample"], "SkeletalMuscle"], meta["muscle133_z"])
            rho_m, pm_s = spearmanr(df_dwls.loc[meta["sample"], "SkeletalMuscle"], meta["muscle133_z"])
            print(f"  *** ORTHOGONAL CHECK WholeBone NNLS SkeletalMuscle % vs muscle133_z: Pearson r={r_m:.4f} (P={p_m:.2e}), Spearman rho={rho_m:.4f} (P={pm_s:.2e}) ***")

        # Save per-rat fractions
        df_m = meta.copy()
        for ct in S.columns:
            df_m[f"DWLS_{ct}"] = df_dwls.loc[df_m["sample"], ct].values
            df_m[f"RelNNLS_{ct}"] = df_rel.loc[df_m["sample"], ct].values
        df_m["Organ"] = run_key
        df_m["OVX"] = df_m["group"].str.startswith("OVX").astype(int)
        df_m["EtOH"] = df_m["group"].str.endswith("E").astype(int)

        for _, row in df_m.iterrows():
            for ct in S.columns:
                all_frac_rows.append({
                    "Organ": run_key, "Reference": ref_name,
                    "sample": row["sample"], "group": row["group"],
                    "CellType": ct,
                    "Pct_DWLS": round(float(row[f"DWLS_{ct}"]), 3),
                    "Pct_RelNNLS": round(float(row[f"RelNNLS_{ct}"]), 3),
                })

        # Compute group-difference stats on DWLS proportions
        stat_local = []
        for ct in S.columns:
            col = f"DWLS_{ct}"
            gmeans = df_m.groupby("group")[col].mean().to_dict()
            # Skip strictly zero lineages (all < 0.01%)
            if df_m[col].max() < 0.05:
                stat_local.append({
                    "Organ": run_key, "CellType": ct,
                    "SC": 0.0, "SE": 0.0, "OVXC": 0.0, "OVXE": 0.0,
                    "Delta_OE_SC": 0.0, "P_OE_SC": 1.0, "Delta_OE_OC": 0.0, "P_OE_OC": 1.0,
                    "P_OVX": 1.0, "P_EtOH": 1.0, "P_Int": 1.0,
                })
                continue
            if has_m133 and ct != "SkeletalMuscle":
                f_a = ols(f"Q('{col}') ~ C(OVX) * C(EtOH) + muscle133_z", data=df_m).fit()
                f_g = ols(f"Q('{col}') ~ C(group, Treatment('SC')) + muscle133_z", data=df_m).fit()
                f_o = ols(f"Q('{col}') ~ C(group, Treatment('OVXC')) + muscle133_z", data=df_m).fit()
            else:
                f_a = ols(f"Q('{col}') ~ C(OVX) * C(EtOH)", data=df_m).fit()
                f_g = ols(f"Q('{col}') ~ C(group, Treatment('SC'))", data=df_m).fit()
                f_o = ols(f"Q('{col}') ~ C(group, Treatment('OVXC'))", data=df_m).fit()
            an = anova_lm(f_a, typ=2)
            k_oesc = [k for k in f_g.params.index if "OVXE" in k][0]
            k_oeoc = [k for k in f_o.params.index if "OVXE" in k][0]
            stat_local.append({
                "Organ": run_key, "CellType": ct,
                "SC": round(gmeans.get("SC", np.nan), 2),
                "SE": round(gmeans.get("SE", np.nan), 2),
                "OVXC": round(gmeans.get("OVXC", np.nan), 2),
                "OVXE": round(gmeans.get("OVXE", np.nan), 2),
                "Delta_OE_SC": round(float(f_g.params[k_oesc]), 2),
                "P_OE_SC": round(float(f_g.pvalues[k_oesc]), 4),
                "Delta_OE_OC": round(float(f_o.params[k_oeoc]), 2),
                "P_OE_OC": round(float(f_o.pvalues[k_oeoc]), 4),
                "P_OVX": round(float(an.loc["C(OVX)", "PR(>F)"]), 4),
                "P_EtOH": round(float(an.loc["C(EtOH)", "PR(>F)"]), 4),
                "P_Int": round(float(an.loc["C(OVX):C(EtOH)", "PR(>F)"]), 4),
            })
        sl = pd.DataFrame(stat_local)
        sl["FDR_OE_SC"] = multipletests(sl["P_OE_SC"], method="fdr_bh")[1].round(4)
        sl["FDR_OE_OC"] = multipletests(sl["P_OE_OC"], method="fdr_bh")[1].round(4)
        all_stat_rows.append(sl)
        print(sl[["CellType", "SC", "SE", "OVXC", "OVXE", "Delta_OE_SC", "P_OE_SC", "FDR_OE_SC", "P_OVX", "P_EtOH"]].to_string(index=False))

        # Export CLR-PCA composition covariates for R DESeq2/limma composition-adjusted sensitivity
        if run_key != "TA_n12_MouseSens":
            frac_mat = df_dwls.loc[df_m["sample"]].copy()
            # For WholeBone, exclude SkeletalMuscle from non-muscle bone CLR-PCA (since muscle133_z is already in model)
            if run_key == "WholeBone_n12" and "SkeletalMuscle" in frac_mat.columns:
                frac_for_pca = frac_mat.drop(columns=["SkeletalMuscle"])
            else:
                frac_for_pca = frac_mat
            # Keep lineages with mean >= 1% for stable CLR-PCA
            active_cols = [c for c in frac_for_pca.columns if frac_for_pca[c].mean() >= 1.0]
            if len(active_cols) < 2:
                active_cols = list(frac_for_pca.columns)
            P_clr = np.log(frac_for_pca[active_cols].to_numpy(dtype=float) + 0.5)
            P_clr = P_clr - P_clr.mean(axis=1, keepdims=True)
            pca = PCA(n_components=min(2, P_clr.shape[1], P_clr.shape[0] - 1))
            pcs = pca.fit_transform(P_clr)
            pc1 = (pcs[:, 0] - pcs[:, 0].mean()) / max(pcs[:, 0].std(), 1e-8)
            has_pc2 = (pcs.shape[1] > 1) and (float(pca.explained_variance_ratio_[1]) > 0.01) and (float(pcs[:, 1].std()) > 1e-6)
            pc2 = (pcs[:, 1] - pcs[:, 1].mean()) / pcs[:, 1].std() if has_pc2 else np.zeros(len(pc1))

            # Pick key biologically focal lineage per organ for single-lineage sensitivity
            focal_map = {
                "WholeBone_n12": "Periosteal_FibroOB",
                "TA_n12": "Type_II_Fast_Myo",
                "vWAT_n8": "Adipocyte",
                "Liver_n11": "Hep_Periportal",
            }
            focal_ct = focal_map[run_key]
            focal_v = frac_mat[focal_ct].to_numpy(dtype=float) if focal_ct in frac_mat.columns else np.zeros(len(pc1))
            if np.std(focal_v) < 1e-6:
                # Fallback to highest-variance active lineage
                focal_ct = max(active_cols, key=lambda c: float(frac_mat[c].std()))
                focal_v = frac_mat[focal_ct].to_numpy(dtype=float)
            focal_z = (focal_v - focal_v.mean()) / max(focal_v.std(), 1e-8)

            for i, sname in enumerate(df_m["sample"]):
                cov_rows.append({
                    "Organ": run_key, "sample": sname, "group": df_m.iloc[i]["group"],
                    "CompPC1_z": round(float(pc1[i]), 5),
                    "CompPC2_z": round(float(pc2[i]), 5),
                    "CompPC1_VarExp": round(float(pca.explained_variance_ratio_[0]), 4),
                    "Focal_CellType": focal_ct,
                    "Focal_Pct": round(float(focal_v[i]), 3),
                    "Focal_z": round(float(focal_z[i]), 5),
                })

    pd.DataFrame(all_frac_rows).to_csv(TAB_DIR / "08a_4Organ_BulkDeconv_PerRat_Fractions.csv", index=False)
    pd.concat(all_stat_rows, ignore_index=True).to_csv(TAB_DIR / "08b_4Organ_BulkDeconv_Proportion_Stats.csv", index=False)
    pd.DataFrame(qc_rows).to_csv(TAB_DIR / "08c_4Organ_BulkDeconv_MethodConcordance_QC.csv", index=False)
    pd.DataFrame(cov_rows).to_csv(TAB_DIR / "08d_4Organ_CompCovariates_For_DESeq2.csv", index=False)
    print("\nSaved 08a..08d bulk deconvolution tables successfully!")


if __name__ == "__main__":
    main()
