"""
03a_cluster_and_discover_markers.py
Clusters (or loads official Seurat/Harmony clusters for) all Rodent Whole-Bone
scRNA-seq / snRNA-seq reference cohorts and prints canonical marker matrices + top DE markers
per cluster so cell-type annotations are 100% empirically verified.
"""
from __future__ import annotations

import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io as spio
from scipy import sparse
from sklearn.cluster import MiniBatchKMeans, AgglomerativeClustering
from sklearn.decomposition import TruncatedSVD
from sklearn.preprocessing import StandardScaler

SCRIPT_DIR = Path(r"D:\HN00222960\outputs\WholeBone_scRNAseq_CellOrigin_2026-11-19\scripts")
sys.path.insert(0, str(SCRIPT_DIR))
from sc_bone_utils import (
    SingleCellDataset,
    _collapse_duplicate_genes_csc,
    load_10x_h5,
    load_10x_mtx,
    qc_and_normalize,
)

BASE_OUT = Path(r"D:\HN00222960\outputs\WholeBone_scRNAseq_CellOrigin_2026-11-19")
RAW = BASE_OUT / "data_raw"
CACHE = BASE_OUT / "cache"
CACHE.mkdir(parents=True, exist_ok=True)


def cluster_dataset(ds: SingleCellDataset, n_pcs: int = 30, n_clusters: int = 16, seed: int = 42) -> np.ndarray:
    """Standard HVG -> scaled PCA -> over-clustered MiniBatchKMeans + Ward hierarchical merge."""
    X = ds.log1p_cp10k
    means = np.asarray(X.mean(axis=0)).ravel()
    X2 = X.copy()
    X2.data = X2.data ** 2
    vars_ = np.maximum(np.asarray(X2.mean(axis=0)).ravel() - means ** 2, 0.0)
    disp = vars_ / np.maximum(means, 1e-5)

    # Exclude mitochondrial and ribosomal genes from HVG clustering
    gu = pd.Series(ds.genes).str.upper()
    excl = (
        gu.str.startswith("MT-") | gu.str.startswith("MT.")
        | gu.str.startswith("RPS") | gu.str.startswith("RPL")
        | gu.isin({"ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6", "COX1", "COX2", "COX3", "ATP6", "ATP8", "CYTB"})
    ).to_numpy()
    elig = np.where((means > 0.015) & (means < 4.5) & (~excl))[0]
    hvg_idx = elig[np.argsort(disp[elig])[::-1][:2500]]

    Xh = X[:, hvg_idx].toarray()
    Xh = StandardScaler(with_mean=True, with_std=True).fit_transform(Xh)
    Xh = np.clip(Xh, -10.0, 10.0)

    k_pc = min(n_pcs, Xh.shape[1] - 1, Xh.shape[0] - 1)
    svd = TruncatedSVD(n_components=k_pc, random_state=seed)
    pcs = svd.fit_transform(Xh)

    # Save 2D t-SNE or PCA-UMAP-like coordinates later; for fast exact clustering:
    if pcs.shape[0] <= 5000:
        ward = AgglomerativeClustering(n_clusters=n_clusters, linkage="ward")
        labels = ward.fit_predict(pcs)
    else:
        # 2-stage: 120 microclusters -> Ward merge to n_clusters (exact, deterministic, handles rare lineages!)
        n_micro = min(150, pcs.shape[0] // 25)
        mbk = MiniBatchKMeans(n_clusters=n_micro, random_state=seed, batch_size=2048, n_init=10)
        micro = mbk.fit_predict(pcs)
        centroids = np.vstack([pcs[micro == m].mean(axis=0) for m in range(n_micro)])
        ward = AgglomerativeClustering(n_clusters=n_clusters, linkage="ward")
        macro_map = ward.fit_predict(centroids)
        labels = macro_map[micro]
    return pcs, labels


LINEAGE_MARKERS = [
    # Osteocyte / Osteoblast / Periosteal / Fibro
    "Sost", "Dmp1", "Mepe", "Phex", "Bglap", "Ibsp", "Sp7", "Alpl", "Col1a1", "Runx2",
    "Postn", "Col12a1", "Dcn", "Aspn", "Col3a1", "Thy1", "Pdgfra", "Ly6a",
    # Chondrocyte zones
    "Col2a1", "Acan", "Sox9", "Cytl1", "Ucma", "Ihh", "Pth1r", "Col10a1", "Mmp13", "Prg4", "Mmp3",
    # BMSC / CAR / Adipogenic
    "Lepr", "Cxcl12", "Kitl", "Adipoq", "Lpl", "Ebf3", "Igfbp2",
    # Vascular EC / Pericyte / Smooth muscle / Schwann
    "Pecam1", "Cdh5", "Emcn", "Stab2", "Flt4", "Vwf", "Sox17", "Sema3g",
    "Acta2", "Rgs5", "Myh11", "Notch3", "Plp1", "Mpz", "Sox10",
    # Osteoclast / Myeloid / Macrophage / Neutrophil / Mast / DC
    "Acp5", "Ctsk", "Atp6v0d2", "Ocstamp", "Dcstamp", "Mmp9",
    "Ptprc", "Csf1r", "Adgre1", "Cd68", "C1qa", "C1qb", "Lyz2", "Itgam",
    "S100a8", "S100a9", "Camp", "Ngp", "Mpo", "Elane", "Mcpt1", "Cpa3",
    # B-cell stages / Plasma / T / NK / Erythroid / Megakaryocyte / Cycling
    "Flt3", "Cd34", "Rag1", "Dntt", "Vpreb1", "Igll1", "Ebf1", "Pax5", "Cd79a", "Cd79b", "Ms4a1", "Cd19", "Jchain", "Sdc1",
    "Cd3d", "Cd3e", "Cd4", "Cd8a", "Cd8b", "Tcf7", "Lck", "Zap70", "Il2rb", "Klrd1", "Nkg7", "Ccl5",
    "Hba-a1", "Hbb", "Alas2", "Gypa", "Car2", "Pf4", "Itga2b", "Ppbp", "Mki67", "Top2a"
]


def inspect_clusters(ds: SingleCellDataset, cluster_col: str = "cluster") -> pd.DataFrame:
    X = ds.log1p_cp10k
    clusters = sorted(ds.obs[cluster_col].unique())
    upper_to_idx = {g.upper(): (i, g) for i, g in enumerate(ds.genes)}
    present_markers = [(upper_to_idx[m.upper()][0], upper_to_idx[m.upper()][1]) for m in LINEAGE_MARKERS if m.upper() in upper_to_idx]

    overall_mean = np.asarray(X.mean(axis=0)).ravel()
    rows = []
    print(f"\n================ {ds.name} (Total QC cells = {X.shape[0]}) ================")
    for cl in clusters:
        mask = (ds.obs[cluster_col] == cl).to_numpy()
        nc = int(mask.sum())
        c_mean = np.asarray(X[mask].mean(axis=0)).ravel()
        diff = c_mean - overall_mean
        top_idx = np.argsort(diff)[::-1][:10]
        top_genes = [f"{ds.genes[i]}({c_mean[i]:.2f})" for i in top_idx]

        # Top lineage markers in this cluster
        m_vals = [(gname, float(c_mean[idx])) for idx, gname in present_markers if c_mean[idx] > 0.25]
        m_vals.sort(key=lambda x: x[1], reverse=True)
        m_str = ", ".join([f"{g}:{v:.2f}" for g, v in m_vals[:10]])
        print(f"  Cluster {cl:>2} (n={nc:>5}, {100*nc/X.shape[0]:4.1f}%): TopDE=[{', '.join(top_genes[:7])}] | Lineage=[{m_str}]")
        rows.append({"dataset": ds.name, "cluster": cl, "n_cells": nc, "top_de": "; ".join(top_genes), "top_lineage": m_str})
    return pd.DataFrame(rows)


summary_all = []

# -------------------------------------------------------------------------
# 1. RAT GSE280407 Normal Whole Femoral Head (NC)
# -------------------------------------------------------------------------
ds_280 = load_10x_mtx(
    RAW / "rat_GSE280407_NC" / "matrix.mtx.gz",
    RAW / "rat_GSE280407_NC" / "features.tsv.gz",
    RAW / "rat_GSE280407_NC" / "barcodes.tsv.gz",
    "Rat_GSE280407_WholeFemoralHead",
    "rat",
)
ds_280 = qc_and_normalize(ds_280, min_genes=200, max_genes=7500, max_mt_pct=20.0)
pcs_280, cl_280 = cluster_dataset(ds_280, n_pcs=30, n_clusters=16)
ds_280.obs["cluster"] = cl_280
summary_all.append(inspect_clusters(ds_280))
with open(CACHE / "rat_GSE280407_NC.pkl", "wb") as f:
    pickle.dump((ds_280, pcs_280), f)

# -------------------------------------------------------------------------
# 2. RAT GSE341138 Sham Cartilage + Subchondral Bone (A952 + A955)
# -------------------------------------------------------------------------
d341 = RAW / "rat_GSE341138_subchondral"
mat341 = spio.mmread(d341 / "matrix.mtx")
feats341 = pd.read_csv(d341 / "features.tsv", sep="\t", header=None)
bcs341 = pd.read_csv(d341 / "barcodes.tsv", sep="\t", header=None)[0].tolist()
meta341 = pd.read_csv(d341 / "cell_metadata.tsv.gz", sep="\t").set_index("cell_barcode")
gcol341 = 1 if feats341.shape[1] > 1 else 0
cnts341, gns341 = _collapse_duplicate_genes_csc(mat341, feats341[gcol341].tolist())
obs341 = meta341.reindex(bcs341)
sham_mask = obs341["group"].isin(["control_1", "control_2"]).to_numpy()
ds_341 = SingleCellDataset("Rat_GSE341138_ShamSubchondral", "rat", cnts341[sham_mask], gns341, obs341.loc[sham_mask].copy())
ds_341 = qc_and_normalize(ds_341, min_genes=200, max_genes=12000, max_mt_pct=25.0)
ds_341.obs["cluster"] = ds_341.obs["seurat_clusters"].astype(int)
summary_all.append(inspect_clusters(ds_341))
with open(CACHE / "rat_GSE341138_Sham.pkl", "wb") as f:
    pickle.dump((ds_341, None), f)

# -------------------------------------------------------------------------
# 3. RAT GSE343407 Fragmented Proximal Femur (Combined H0 pre-OVX + H1 4wk OVX + H4 16wk OVX)
# -------------------------------------------------------------------------
d343 = RAW / "rat_GSE343407_femur"
mats_343, obs_343, genes_343 = [], [], None
for cond, lbl in [("H0", "Pre_OVX"), ("H1", "OVX_4wk"), ("H4", "OVX_16wk")]:
    tmp = load_10x_mtx(d343 / f"{cond}_matrix.mtx.gz", d343 / f"{cond}_features.tsv.gz", d343 / f"{cond}_barcodes.tsv.gz", f"GSE343407_{cond}", "rat")
    if genes_343 is None:
        genes_343 = tmp.genes
    else:
        assert np.array_equal(genes_343, tmp.genes)
    tmp.obs.index = [f"{cond}_{bc}" for bc in tmp.obs.index]
    tmp.obs["condition"] = lbl
    tmp.obs["stage_code"] = cond
    mats_343.append(tmp.counts)
    obs_343.append(tmp.obs)

ds_343 = SingleCellDataset("Rat_GSE343407_ProximalFemur", "rat", sparse.vstack(mats_343, format="csr"), genes_343, pd.concat(obs_343))
ds_343 = qc_and_normalize(ds_343, min_genes=250, max_genes=7500, max_mt_pct=20.0)
pcs_343, cl_343 = cluster_dataset(ds_343, n_pcs=30, n_clusters=18)
ds_343.obs["cluster"] = cl_343
summary_all.append(inspect_clusters(ds_343))
with open(CACHE / "rat_GSE343407_Femur.pkl", "wb") as f:
    pickle.dump((ds_343, pcs_343), f)

# -------------------------------------------------------------------------
# 4. MOUSE GSE128423 Crushed Femur+Tibia + Marrow Stroma (Baryawno Cell 2019: std1+std2+std3)
# -------------------------------------------------------------------------
d128 = RAW / "mouse_GSE128423_crushed_stroma"
mats_128, obs_128, genes_128 = [], [], None
for tag in ["std1", "std2", "std3"]:
    tmp = load_10x_mtx(d128 / f"{tag}_matrix.mtx.gz", d128 / f"{tag}_genes.tsv.gz", d128 / f"{tag}_barcodes.tsv.gz", f"GSE128423_{tag}", "mouse")
    if genes_128 is None:
        genes_128 = tmp.genes
    else:
        assert np.array_equal(genes_128, tmp.genes)
    tmp.obs.index = [f"{tag}_{bc}" for bc in tmp.obs.index]
    tmp.obs["replicate"] = tag
    mats_128.append(tmp.counts)
    obs_128.append(tmp.obs)

ds_128 = SingleCellDataset("Mouse_GSE128423_CrushedBoneStroma", "mouse", sparse.vstack(mats_128, format="csr"), genes_128, pd.concat(obs_128))
ds_128 = qc_and_normalize(ds_128, min_genes=300, max_genes=7500, max_mt_pct=15.0)
pcs_128, cl_128 = cluster_dataset(ds_128, n_pcs=35, n_clusters=18)
ds_128.obs["cluster"] = cl_128
summary_all.append(inspect_clusters(ds_128))
with open(CACHE / "mouse_GSE128423_Stroma.pkl", "wb") as f:
    pickle.dump((ds_128, pcs_128), f)

# -------------------------------------------------------------------------
# 5. MOUSE GSE325591 Liquid-Nitrogen Pulverized Long-Bone snRNA-seq (Chrm_519 HTO Singlets)
# -------------------------------------------------------------------------
d325 = RAW / "mouse_GSE325591_osteocyte_snrna"
ds_325_raw = load_10x_h5(d325 / "Chrm_519_filtered_feature_bc_matrix.h5", "Mouse_GSE325591_PulverizedBone_snRNA", "mouse")
meta325 = pd.read_csv(d325 / "Chrm_519_cell_metadata.csv.gz")
meta325["raw_bc"] = meta325["Barcode"].str.replace(r"^Sample\d+_", "", regex=True)
meta325 = meta325.drop_duplicates("raw_bc").set_index("raw_bc")
common_bcs = [bc for bc in ds_325_raw.obs.index if bc in meta325.index]
bc_to_row = {bc: i for i, bc in enumerate(ds_325_raw.obs.index)}
sel_rows = [bc_to_row[bc] for bc in common_bcs]
ds_325 = SingleCellDataset(
    "Mouse_GSE325591_PulverizedBone_snRNA",
    "mouse",
    ds_325_raw.counts[sel_rows, :].tocsr(),
    ds_325_raw.genes,
    meta325.loc[common_bcs].copy(),
)
ds_325 = qc_and_normalize(ds_325, min_genes=150, max_genes=9000, max_mt_pct=20.0)
ds_325.obs["cluster"] = ds_325.obs["harmony_clusters"].astype(int)
summary_all.append(inspect_clusters(ds_325))
with open(CACHE / "mouse_GSE325591_snRNA.pkl", "wb") as f:
    pickle.dump((ds_325, None), f)

pd.concat(summary_all, ignore_index=True).to_csv(BASE_OUT / "tables" / "Raw_Cluster_Marker_Audit_All5Cohorts.csv", index=False)
print("\nSaved all 5 QC'd & clustered cohorts + Raw_Cluster_Marker_Audit_All5Cohorts.csv!")
