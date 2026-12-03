"""
sc_bone_utils.py
Core utilities for loading 10x Genomics scRNA-seq / snRNA-seq matrices (.mtx.gz, .h5),
performing QC & CP10K log1p normalization, computing exact Tirosh/Seurat expression-matched
module scores, and quantifying cell-type specificity & enrichment of Whole-Bone DEGs.
"""
from __future__ import annotations

import gzip
import tarfile
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

import h5py
import numpy as np
import pandas as pd
from scipy import io as spio
from scipy import sparse, stats


@dataclass
class SingleCellDataset:
    name: str
    species: str  # "rat" or "mouse"
    counts: sparse.csr_matrix  # shape: (n_cells, n_genes), raw UMI/read counts
    genes: np.ndarray          # shape: (n_genes,), unique gene symbols
    obs: pd.DataFrame          # shape: (n_cells, ...), index = barcode
    log1p_cp10k: sparse.csr_matrix | None = None


def _collapse_duplicate_genes_csc(mat_genes_by_cells: sparse.spmatrix, gene_symbols: Sequence[str]) -> tuple[sparse.csr_matrix, np.ndarray]:
    """Convert (n_genes_raw, n_cells) sparse matrix to (n_cells, n_unique_genes) CSR, summing duplicate symbols."""
    cleaned = pd.Series(gene_symbols, dtype=str).str.strip()
    valid_mask = (cleaned != "") & (cleaned.str.lower() != "nan") & (~cleaned.isna())
    mat_csr = mat_genes_by_cells.tocsr()
    if not valid_mask.all():
        mat_csr = mat_csr[valid_mask.to_numpy(), :]
        cleaned = cleaned[valid_mask].reset_index(drop=True)

    codes, uniques = pd.factorize(cleaned, sort=True)
    if len(uniques) < len(cleaned):
        # Sparse indicator aggregation: (n_unique, n_raw) @ (n_raw, n_cells)
        agg = sparse.csr_matrix(
            (np.ones(len(codes), dtype=np.float32), (codes, np.arange(len(codes)))),
            shape=(len(uniques), len(codes)),
        )
        mat_csr = agg @ mat_csr

    # Transpose to (n_cells, n_unique_genes) CSR
    cells_by_genes = mat_csr.T.tocsr().astype(np.float32)
    return cells_by_genes, uniques.to_numpy(dtype=str)


def load_10x_mtx(
    mtx_path: Path,
    features_path: Path,
    barcodes_path: Path,
    name: str,
    species: str,
    gene_col: int = 1,
) -> SingleCellDataset:
    """Load 10x Genomics MatrixMarket (.mtx.gz + features/genes.tsv.gz + barcodes.tsv.gz)."""
    with gzip.open(barcodes_path, "rt", encoding="utf-8") as fb:
        barcodes = [ln.strip().split("\t")[0] for ln in fb if ln.strip()]

    genes_raw = []
    with gzip.open(features_path, "rt", encoding="utf-8") as ff:
        for ln in ff:
            if not ln.strip():
                continue
            parts = ln.rstrip("\n\r").split("\t")
            sym = parts[gene_col] if len(parts) > gene_col else parts[0]
            genes_raw.append(sym)

    with gzip.open(mtx_path, "rb") as fm:
        mat = spio.mmread(fm)  # (n_genes, n_cells)

    if mat.shape[0] != len(genes_raw) and mat.shape[1] == len(genes_raw):
        mat = mat.T

    counts, genes = _collapse_duplicate_genes_csc(mat, genes_raw)
    obs = pd.DataFrame(index=pd.Index(barcodes, name="barcode"))
    obs["dataset"] = name
    return SingleCellDataset(name=name, species=species, counts=counts, genes=genes, obs=obs)


def load_10x_h5(h5_path: Path, name: str, species: str) -> SingleCellDataset:
    """Load 10x Genomics v3 / CellRanger HDF5 filtered_feature_bc_matrix.h5."""
    with h5py.File(h5_path, "r") as f:
        grp = f["matrix"]
        data = grp["data"][:]
        indices = grp["indices"][:]
        indptr = grp["indptr"][:]
        shape = tuple(grp["shape"][:])  # (n_features, n_barcodes)
        barcodes = [b.decode("utf-8") for b in grp["barcodes"][:]]
        feat = grp["features"]
        names = [n.decode("utf-8") for n in feat["name"][:]]
        if "feature_type" in feat:
            ftypes = [t.decode("utf-8") for t in feat["feature_type"][:]]
        else:
            ftypes = ["Gene Expression"] * len(names)

    # Construct CSC of shape (n_features, n_cells)
    mat_csc = sparse.csc_matrix((data, indices, indptr), shape=shape)
    gex_mask = np.array([ft == "Gene Expression" for ft in ftypes], dtype=bool)
    if not gex_mask.all():
        mat_csc = mat_csc.tocsr()[gex_mask, :]
        names = [n for n, keep in zip(names, gex_mask) if keep]

    counts, genes = _collapse_duplicate_genes_csc(mat_csc, names)
    obs = pd.DataFrame(index=pd.Index(barcodes, name="barcode"))
    obs["dataset"] = name
    return SingleCellDataset(name=name, species=species, counts=counts, genes=genes, obs=obs)


def qc_and_normalize(
    ds: SingleCellDataset,
    min_genes: int = 200,
    max_genes: int = 7500,
    max_mt_pct: float = 20.0,
    target_sum: float = 1e4,
) -> SingleCellDataset:
    """Apply standard droplet QC and compute log1p(CP10K)."""
    X = ds.counts
    n_counts = np.asarray(X.sum(axis=1)).ravel()
    n_genes = np.asarray((X > 0).sum(axis=1)).ravel()

    g_upper = pd.Series(ds.genes).str.upper()
    mt_mask = (
        g_upper.str.startswith("MT-")
        | g_upper.str.startswith("MT.")
        | g_upper.isin({"ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6", "COX1", "COX2", "COX3", "ATP6", "ATP8", "CYTB"})
    ).to_numpy()

    if mt_mask.any():
        mt_counts = np.asarray(X[:, mt_mask].sum(axis=1)).ravel()
        pct_mt = np.where(n_counts > 0, 100.0 * mt_counts / n_counts, 0.0)
    else:
        pct_mt = np.zeros_like(n_counts, dtype=float)

    ds.obs["n_counts"] = n_counts
    ds.obs["n_genes"] = n_genes
    ds.obs["pct_mt"] = pct_mt

    keep = (n_genes >= min_genes) & (n_genes <= max_genes) & (pct_mt <= max_mt_pct) & (n_counts > 0)
    X_sub = X[keep, :].tocsr()
    obs_sub = ds.obs.loc[keep].copy()

    # CP10K + log1p
    sf = target_sum / np.maximum(np.asarray(X_sub.sum(axis=1)).ravel(), 1.0)
    X_norm = sparse.diags(sf.astype(np.float32)) @ X_sub
    X_log = X_norm.copy()
    X_log.data = np.log1p(X_log.data)

    return SingleCellDataset(
        name=ds.name,
        species=ds.species,
        counts=X_sub,
        genes=ds.genes,
        obs=obs_sub,
        log1p_cp10k=X_log.tocsr(),
    )


def score_gene_module(
    ds: SingleCellDataset,
    gene_list: Sequence[str],
    n_bins: int = 24,
    n_ctrl: int = 50,
    seed: int = 42,
) -> tuple[np.ndarray, list[str]]:
    """
    Exact Seurat AddModuleScore / Scanpy score_genes implementation (Tirosh et al., Science 2016):
    Matches each target gene with `n_ctrl` background genes from the same expression quantile bin,
    returning (cell_scores, matched_genes).Case-insensitive matching preserves exact gene names.
    """
    assert ds.log1p_cp10k is not None, "Call qc_and_normalize first."
    X = ds.log1p_cp10k
    upper_to_idx = {g.upper(): i for i, g in enumerate(ds.genes)}
    target_indices = []
    matched_names = []
    seen = set()
    for g in gene_list:
        gu = str(g).strip().upper()
        if gu in upper_to_idx and gu not in seen:
            idx = upper_to_idx[gu]
            target_indices.append(idx)
            matched_names.append(ds.genes[idx])
            seen.add(gu)

    if len(target_indices) == 0:
        return np.zeros(X.shape[0], dtype=np.float32), []

    gene_means = np.asarray(X.mean(axis=0)).ravel()
    # Filter to expressed genes (>0) for background binning
    expr_Order = np.argsort(gene_means)
    bins = np.zeros(len(gene_means), dtype=int)
    bin_edges = np.linspace(0, len(gene_means), n_bins + 1, dtype=int)
    for b in range(n_bins):
        bins[expr_Order[bin_edges[b]:bin_edges[b + 1]]] = b

    rng = np.random.default_rng(seed)
    target_set = set(target_indices)
    ctrl_indices = []
    for tidx in target_indices:
        b = bins[tidx]
        candidates = [i for i in np.where(bins == b)[0] if i not in target_set]
        if len(candidates) == 0:
            continue
        k = min(n_ctrl, len(candidates))
        ctrl_indices.extend(rng.choice(candidates, size=k, replace=False).tolist())

    target_mean = np.asarray(X[:, target_indices].mean(axis=1)).ravel()
    if len(ctrl_indices) > 0:
        # Weight each unique or repeated control index exact to Seurat AddModuleScore
        ctrl_arr = np.array(ctrl_indices, dtype=int)
        uniq_c, counts_c = np.unique(ctrl_arr, return_counts=True)
        w = counts_c.astype(np.float32) / float(len(ctrl_arr))
        ctrl_mean = np.asarray(X[:, uniq_c] @ w).ravel()
    else:
        ctrl_mean = 0.0

    return (target_mean - ctrl_mean).astype(np.float32), matched_names


def tau_specificity(vec: np.ndarray) -> float:
    """Yanai et al. (2005) tissue/cell-type specificity index tau in [0, 1]."""
    v = np.maximum(np.asarray(vec, dtype=float), 0.0)
    vmax = np.max(v)
    if vmax <= 1e-12 or len(v) <= 1:
        return 0.0
    return float(np.sum(1.0 - v / vmax) / (len(v) - 1))
