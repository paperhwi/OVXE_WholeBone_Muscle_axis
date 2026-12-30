"""Map the manuscript's POSTN candidates in public mouse muscle expression profiles."""

import argparse
import gzip
from io import BytesIO
from pathlib import Path
import tarfile

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import io, sparse, stats
from statsmodels.stats.multitest import multipletests


HERE = Path(__file__).resolve().parent
INPUT = HERE / "public_inputs"
OUT = HERE.parent.parent
OUTPUT_PREFIX = HERE / "tables"
OUTPUT_PREFIX.mkdir(exist_ok=True)

MARKERS = {
    "FAP": "Pdgfra Cd34 Dcn Lum Col15a1 Pi16 Dpep1 Col3a1 Apod",
    "Tenocyte": "Scx Mkx Tnmd Col11a1 Fmod Thbs4 Egr1 Kera",
    "Myonuclear": "Ttn Acta1 Ryr1 Dmd Myh1 Myh2 Myh4 Myh7 Neb",
    "MTJ": "Col22a1 Adamts20 Ankrd1 Flnc Tnnt1 Ttn",
    "NMJ": "Chrne Ache Chrna1 Musk Etv5 Ttn",
    "MuSC": "Pax7 Vcam1 Megf10 Calcr Myf5",
    "Myogenic_activated": "Myod1 Myog Myh3 Des Tmem8c",
    "Endothelial": "Pecam1 Cdh5 Kdr Emcn Vwf",
    "Pericyte": "Rgs5 Pdgfrb Notch3 Cspg4 Kcnj8",
    "Smooth_muscle": "Myh11 Acta2 Tagln Cnn1",
    "Immune": "Ptprc Lst1 Adgre1 Cd68 Lyz2 Cd3d Ms4a1",
    "Schwann": "Plp1 Mpz S100b Sox10",
    "Adipocyte": "Adipoq Plin1 Cidec Fabp4",
    "Bone": "Bglap Sp7 Dmp1 Sost Ibsp Bglap2",
}
RECEIVER = "Itgav Itgb1 Itgb3 Itgb5 Tgfbr1 Tgfbr2 Smad2 Smad3 Smad4".split()
STATE = "Sfrp2 Col6a6 Fap Myod1 Sdc4 Pax7 Acta2 Pparg".split()
CANONICAL = {"Postn": "ligand"}
DATA = {
    "GSM4522964": ("GSM4522964_Tib.tar.gz", "GSE150065", "Dos Santos adult female TA", "baseline", "snRNA"),
    "GSM4522963": ("GSM4522963_Quad.tar.gz", "GSE150065", "Dos Santos adult female quadriceps", "baseline", "snRNA"),
    "GSM6617505": ("GSE214892_complete.tar", "GSE214892", "CTX-injured TA, day 5 (pooled)", "CTX", "scRNA"),
    "GSM6617506": ("GSE214892_complete.tar", "GSE214892", "PBS TA, day 5 (pooled)", "PBS", "scRNA"),
    "GSM4331861": ("GSM4331861_Muscle-F-Y", "GSE137869", "Ma female young SD skeletal muscle (pooled)", "baseline", "snRNA"),
    "GSM6215662": ("GSM6215662_TA_WT_12M", "GSE205629", "Taglietti WT SD rat TA 12 months", "baseline", "scRNA"),
}
RAT = {"GSM4331861", "GSM6215662"}


def save(df, name):
    df.to_csv(OUTPUT_PREFIX / name, index=False, encoding="utf-8-sig", float_format="%.8g")


def families():
    prior = pd.read_csv(OUT / "TA_Muscle_Bone_Secretome_Reaudit_2026-11-20/tables/"
                        "02_TA_OVXE_DEGs_BoneSecretome_Candidates_Ranked.csv")
    ranks = pd.read_csv(OUT / "OVX_Aging_Senescence_2026-10-21/ranks/TA_muscle__OVXE_vs_SC__all_genes.csv")
    info = ranks.drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")
    orth = pd.read_csv(OUT / "BM_Secretory_Factors_Link_2026-10-28/resources/RGD_rat_mouse_orthologs_1to1.csv")
    orth = orth.drop_duplicates("RAT_GENE_NCBI_GENE_ID", keep=False).set_index("RAT_GENE_NCBI_GENE_ID")
    screened = prior[(~prior.Is_Clock_Gene) & prior.TA_DEG.isin(ranks.loc[ranks.baseMean.ge(20), "Gene_Symbol"])]
    assert screened.TA_DEG.nunique() == 84
    panels = {"ligand": list(CANONICAL), "POSTN_candidate": prior.loc[prior.Bone_Ligand.eq("Postn"), "TA_DEG"],
              "integrin_TGFB": RECEIVER, "TA_state": STATE, "pooled_ligand_84": sorted(set(screened.TA_DEG))}
    rows = []
    for panel, rat_genes in panels.items():
        for gene in rat_genes:
            gid = info.loc[gene, "Gene_ID"] if gene in info.index else None
            mapped = orth.loc[gid, "MOUSE_ORTHOLOG_SYMBOL"] if gid in orth.index else None
            # For a case-identical mouse symbol, expression is shown with a provenance flag.
            mouse = mapped if isinstance(mapped, str) else gene
            rows.append(dict(panel=panel, rat_gene=gene, mouse_gene=mouse,
                             orthology_source="RGD_1to1" if isinstance(mapped, str) else "same_symbol_unverified"))
    return pd.DataFrame(rows)


def unpack_matrix(archive, filtered_only=False):
    def member(suffix):
        paths = [m for m in archive.getmembers() if m.isfile()
                 and (not filtered_only or "filtered_feature_bc_matrix/" in m.name)
                 and (m.name.endswith(suffix) or m.name.endswith(suffix + ".gz")
                      or (suffix == "features.tsv" and m.name.endswith(("genes.tsv", "genes.tsv.gz"))))]
        if filtered_only and len(paths) > 1:
            paths = [m for m in paths if m.name.endswith(".gz")]
        if len(paths) != 1:
            raise ValueError(f"Expected one {suffix}: {[m.name for m in paths]}")
        stream = archive.extractfile(paths[0])
        if paths[0].name.endswith(".gz"):
            return gzip.GzipFile(fileobj=stream)
        return stream

    with member("matrix.mtx") as f:
        X = io.mmread(f).tocsr().transpose().tocsr()
    with member("features.tsv") as f:
        genes = pd.read_csv(f, sep="\t", header=None)
    with member("barcodes.tsv") as f:
        barcodes = pd.read_csv(f, sep="\t", header=None)[0]
    obj = ad.AnnData(X, obs=pd.DataFrame(index=pd.Index(barcodes.to_numpy(), dtype=str)),
                     var=pd.DataFrame({"gene_ids": genes[0].to_numpy()}, index=pd.Index(genes[1].to_numpy(), dtype=str)))
    obj.var_names_make_unique()
    return obj


def load(sid):
    file = INPUT / DATA[sid][0]
    if sid in RAT:
        with gzip.open(str(file) + "_matrix.mtx.gz", "rb") as f:
            X = io.mmread(f).transpose().tocsr()
        gene_suffix = "genes" if sid == "GSM4331861" else "features"
        genes = pd.read_csv(str(file) + f"_{gene_suffix}.tsv.gz", sep="\t", header=None)
        barcodes = pd.read_csv(str(file) + "_barcodes.tsv.gz", sep="\t", header=None)[0]
        obj = ad.AnnData(X, obs=pd.DataFrame(index=pd.Index(barcodes.to_numpy(), dtype=str)),
                         var=pd.DataFrame({"gene_ids": genes[0].to_numpy()}, index=pd.Index(genes[1].to_numpy(), dtype=str)))
        obj.var_names_make_unique()
        return obj
    with tarfile.open(file) as archive:
        if sid.startswith("GSM661"):
            nested, = [m for m in archive.getmembers() if m.name.split("/")[-1].startswith(sid) and m.isfile()]
            with archive.extractfile(nested) as f, tarfile.open(fileobj=BytesIO(f.read())) as subset:
                return unpack_matrix(subset, filtered_only=True)
        return unpack_matrix(archive)


def panel_for_stats(family, sid=None):
    symbols = family.rat_gene if sid in RAT else family.mouse_gene
    return sorted(set(symbols) | {g for marker_set in MARKERS.values() for g in marker_set.split()})


def matrix_symbols(family, obj, sid):
    symbols = "rat_gene" if sid in RAT else "mouse_gene"
    matchup = family[symbols].copy()
    if "gene_ids" in obj.var:
        id_for_septin4 = "ENSRNOG00000007367" if sid in RAT else "ENSMUSG00000020486"
        candidates = obj.var_names[obj.var.gene_ids.eq(id_for_septin4)]
        if len(candidates) == 1:
            matchup.loc[family.rat_gene.eq("Sept4")] = candidates[0]
    return matchup


def quantify(obj, groupby, sid, wanted):
    labels = obj.obs[groupby]
    genes = [gene for gene in wanted if gene in obj.var_names]
    reduced = obj[:, genes].X.tocsr()
    total = np.asarray(obj.X.sum(axis=1)).ravel()
    rows = []
    for label in sorted(labels.unique()):
        mask = labels.eq(label).to_numpy()
        X = reduced[mask]
        each = pd.DataFrame(dict(
            sample=sid, label=str(label), gene=genes, n_profiles=int(mask.sum()),
            n_detected=np.asarray((X > 0).sum(axis=0)).ravel(),
            n_at_least_2=np.asarray((X >= 2).sum(axis=0)).ravel(),
            sum_umi=np.asarray(X.sum(axis=0)).ravel(),
            total_umi=total[mask].sum(), median_profile_umi=np.median(total[mask]),
        ))
        each["detection_pct"] = 100 * each.n_detected / each.n_profiles
        each["pseudobulk_CPM"] = each.sum_umi / each.total_umi * 1e6
        rows.append(each)
    return pd.concat(rows, ignore_index=True)


def preprocess(sid, family):
    obj = load(sid)
    if obj.X.min() < 0 or not np.isfinite(obj.X.data).all():
        raise ValueError("Input contains invalid counts")
    raw_n = obj.n_obs
    raw_umi = np.asarray(obj.X.sum(axis=1)).ravel()
    obj.var["mt"] = obj.var_names.str.lower().str.startswith("mt-")
    sc.pp.calculate_qc_metrics(obj, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    keep = obj.obs.n_genes_by_counts.ge(200) & obj.obs.pct_counts_mt.lt(20) & (raw_umi > 0)
    obj = obj[keep].copy()
    assert obj.obs_names.is_unique and obj.var_names.is_unique
    markers = panel_for_stats(family, sid)
    # Omit evaluated ligand/target genes so the expression readout cannot drive cluster assignments.
    symbols = "rat_gene" if sid in RAT else "mouse_gene"
    outcomes = set(family.loc[family.panel.isin(["ligand", "POSTN_candidate", "TA_state", "integrin_TGFB"]), symbols])
    features = ~obj.var_names.isin(outcomes | set(obj.var_names[obj.var.mt]))
    cluster = obj[:, features].copy()
    sc.pp.normalize_total(cluster, target_sum=1e4)
    sc.pp.log1p(cluster)
    sc.pp.highly_variable_genes(cluster, n_top_genes=2500)
    sc.pp.pca(cluster, n_comps=40, mask_var="highly_variable", random_state=1729)
    sc.pp.neighbors(cluster, n_neighbors=18, n_pcs=30, random_state=1729)
    sc.tl.leiden(cluster, key_added="cluster", resolution=0.95, flavor="igraph", n_iterations=2, random_state=1729)
    obj.obs["cluster"] = cluster.obs.cluster.astype(str)
    obj.obsm["X_pca"] = cluster.obsm["X_pca"][:, :8]
    obj.write_h5ad(INPUT / f"{sid}_qc_clusters.h5ad", compression="gzip")
    save(quantify(obj, "cluster", sid, markers), f"clusters_{sid}.csv")
    summary = obj.obs.groupby("cluster", sort=True, observed=True).agg(
        n_profiles=("total_counts", "size"), median_UMI=("total_counts", "median"),
        median_genes=("n_genes_by_counts", "median"), median_mt_pct=("pct_counts_mt", "median")
    ).reset_index().assign(sample=sid, input_profiles=raw_n, retained_profiles=obj.n_obs)
    save(summary, f"qc_{sid}.csv")


def summarize(sids, family):
    labels = pd.read_csv(HERE / "cluster_labels.csv", dtype=str)
    if labels.duplicated(["sample", "cluster"]).any():
        raise ValueError("Duplicated sample and cluster in label map")
    profiles, assign, availability, focus = [], [], [], []
    for sid in sids:
        obj = ad.read_h5ad(INPUT / f"{sid}_qc_clusters.h5ad")
        label = labels.loc[labels["sample"].eq(sid)].set_index("cluster")
        obj.obs["cell_type"] = obj.obs.cluster.map(label.cell_type)
        if obj.obs.cell_type.isna().any():
            raise ValueError(f"{sid} contains unlabeled clusters")
        use = obj.obs.cell_type.ne("exclude")
        # Keep cluster labels in the audit; pool clusters assigned the same broad identity.
        assign.append(obj.obs[["cluster", "cell_type", "total_counts", "n_genes_by_counts"]].reset_index().assign(sample=sid))
        sample_families = family.assign(matrix_symbol=matrix_symbols(family, obj, sid))
        genes = sorted(set(panel_for_stats(family, sid)) | set(sample_families.matrix_symbol))
        quant = quantify(obj[use], "cell_type", sid, genes)
        quant["contrast_context"] = DATA[sid][3]
        quant["study"] = DATA[sid][1]
        quant["assay"] = DATA[sid][4]
        quant["species"] = "rat" if sid in RAT else "mouse"
        profiles.append(quant)
        availability.append(sample_families.assign(
            sample=sid, present_in_matrix=sample_families.matrix_symbol.isin(obj.var_names)))
        focus.append(sample_families[sample_families.panel.ne("pooled_ligand_84")].merge(
            quant, left_on="matrix_symbol", right_on="gene"))
    joined = pd.concat(profiles, ignore_index=True)
    save(pd.concat(assign, ignore_index=True), "01_profile_annotations.csv")
    save(pd.concat(availability, ignore_index=True), "02_gene_panels_and_coverage.csv")
    save(joined, "03_nucleus_cell_type_expression.csv")
    key = pd.concat(focus, ignore_index=True)
    save(key, "04_focus_gene_expression.csv")
    gene = key.loc[key.rat_gene.eq("Postn")].drop_duplicates(["sample", "label"]).copy()
    gene["pct_of_captured_Postn_UMI"] = 100 * gene.sum_umi / gene.groupby("sample").sum_umi.transform("sum")
    save(gene, "05_Postn_by_cell_type.csv")
    receptor = []
    for sid in sids:
        obj = ad.read_h5ad(INPUT / f"{sid}_qc_clusters.h5ad")
        label = labels.loc[labels["sample"].eq(sid)].set_index("cluster")
        for cell_type in sorted(set(label.cell_type) - {"exclude"}):
            group = obj[obj.obs.cluster.isin(label.index[label.cell_type.eq(cell_type)])]
            for a, b in [("Itgav", "Itgb3"), ("Itgav", "Itgb5"), ("Itgav", "Itgb1"), ("Tgfbr1", "Tgfbr2")]:
                if a not in group.var_names or b not in group.var_names:
                    continue
                positive = np.asarray((group[:, [a, b]].X > 0).sum(axis=1)).ravel()
                count = int((positive == 2).sum())
                receptor.append(dict(sample=sid, label=cell_type, subunit_a=a, subunit_b=b,
                                     n_profiles=len(group), n_codetected=count, pct_codetected=100*count/len(group)))
    save(pd.DataFrame(receptor), "06_receptor_subunits_codetection.csv")


def matched_rat_bulk(family):
    metadata = pd.read_csv(OUT / "BM_First_Cumulative_Hypothesis_2026-11-13/tables/"
                           "Genetic_Animal_Crosswalk_48libs.csv")
    bone = metadata[metadata.Tissue.eq("Bone")].set_index("Genetic_Rat_ID")
    ta = metadata[metadata.Tissue.eq("TA")].set_index("Genetic_Rat_ID")
    rats = ta.index[ta.index.isin(bone.index)]
    if len(rats) != 10 or not ta.loc[rats, "Group"].equals(bone.loc[rats, "Group"]):
        raise ValueError("Unexpected original rat bone–TA cohort")
    binfo = pd.read_csv(OUT / "Fat_Rerun_and_Marrow_PC1_Model_2026-10-28/meta_bm.csv", index_col=0)
    bone_samples, ta_samples = bone.loc[rats, "Sample_ID"], ta.loc[rats, "Sample_ID"]
    file = OUT.parent / "Macrogen n=3/result_RNAseq/Expression_profile/StringTie/Expression_Profile.rn6.gene.txt"
    count_table = pd.read_csv(file, sep="\t", usecols=["Gene_Symbol"] + [s + "_Read_Count" for s in metadata.Sample_ID])
    count = count_table.groupby("Gene_Symbol").sum()
    count.columns = count.columns.str.removesuffix("_Read_Count")
    log_cpm = np.log2(1 + 1e6 * count.divide(count.sum()))
    muscle_score = binfo.loc[bone.Sample_ID, "muscle133_z"].to_numpy()
    bone_cleaning = np.column_stack([pd.get_dummies(binfo.loc[bone.Sample_ID, "group"], dtype=float), muscle_score])
    original = log_cpm.loc["Postn", bone.Sample_ID].to_numpy()
    slope = np.linalg.lstsq(bone_cleaning, original, rcond=None)[0][-1]
    clean = pd.Series(original - slope*muscle_score, index=bone.Sample_ID)
    inputs = {"bone_Postn": clean.loc[bone_samples].to_numpy(),
              "local_TA_Postn": log_cpm.loc["Postn", ta_samples].to_numpy()}
    groups = np.column_stack([np.ones(len(rats)), pd.get_dummies(ta.loc[rats, "Group"], drop_first=True, dtype=float)])
    rows = []
    for gene in family.loc[family.panel.eq("POSTN_candidate"), "rat_gene"]:
        y = log_cpm.loc[gene, ta_samples].to_numpy()
        for pred, other in [("bone_Postn", "local_TA_Postn"), ("local_TA_Postn", "bone_Postn")]:
            x = inputs[pred]
            Z = np.column_stack([groups, inputs[other]])
            residuals = [a - Z @ np.linalg.lstsq(Z, a, rcond=None)[0] for a in (x, y)]
            r = stats.pearsonr(*residuals).statistic
            df = len(x) - np.linalg.matrix_rank(Z) - 1
            t = r * np.sqrt(df / max(1 - r*r, 1e-15))
            p = 2 * stats.t.sf(abs(t), df)
            zz = np.column_stack([Z, x])
            beta = np.linalg.lstsq(zz, y, rcond=None)[0][-1]
            se = np.sqrt(np.sum((y - zz @ np.linalg.lstsq(zz, y, rcond=None)[0]) ** 2) / df
                         / np.sum(residuals[0] ** 2))
            margin = stats.t.ppf(.975, df) * se
            rows.append(dict(source=pred, target=gene, n=len(x), df=df, partial_r=r, p=p,
                             beta=beta, beta_CI_low=beta-margin, beta_CI_high=beta+margin))
    result = pd.DataFrame(rows)
    result["BH_q_14"] = multipletests(result.p, method="fdr_bh")[1]
    canonical = pd.read_csv(OUT / "TA_Muscle_Bone_Secretome_Reaudit_2026-11-20/tables/"
                            "01a_Canonical33_Bone_vs_TA_TPM_Origin.csv")
    save(canonical.loc[canonical.Ligand.eq("Postn")], "07a_rat_bulk_Postn_contrasts.csv")
    save(result, "07b_matched_rat_bone_vs_local_Postn.csv")


def achilles_author_labels(family):
    prefix = "GSE138515_Bl6_Ach_scRNAseq_"
    meta = pd.read_csv(INPUT / (prefix + "metadata.txt.gz"), sep="\t", index_col="CELL ID")
    wanted = set(panel_for_stats(family))
    with pd.read_csv(INPUT / (prefix + "rawcounts.txt.gz"), sep="\t", index_col=0, chunksize=1000) as source:
        pieces = []
        for block in source:
            pieces.append(block.loc[block.index.isin(wanted)])
    expressed = pd.concat(pieces)
    if set(meta.index) != set(expressed.columns) or not expressed.index.is_unique:
        raise ValueError("Achilles barcode or gene mismatch")
    quantities = expressed.T.loc[meta.index].join(meta)
    rows = []
    for (sample, label), table in quantities.groupby(["SAMPLE", "LABEL"]):
        x = table.loc[:, expressed.index]
        rows.append(pd.DataFrame(dict(
            sample=sample, author_label=label, gene=x.columns, n_cells=len(x),
            n_detected=(x > 0).sum(axis=0).to_numpy(), n_at_least_2=(x >= 2).sum(axis=0).to_numpy(),
            sum_umi=x.sum(axis=0).to_numpy(), total_umi=table["# UMI"].sum(),
        )))
    result = pd.concat(rows, ignore_index=True)
    result["detection_pct"] = 100 * result.n_detected / result.n_cells
    result["pseudobulk_CPM"] = 1e6 * result.sum_umi / result.total_umi
    save(result, "08_achilles_author_cell_type_by_sample.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["prepare", "summarize"])
    parser.add_argument("samples", nargs="+", choices=list(DATA))
    args = parser.parse_args()
    family = families()
    if args.mode == "prepare":
        for sid in args.samples:
            preprocess(sid, family)
    else:
        summarize(args.samples, family)
        matched_rat_bulk(family)
        achilles_author_labels(family)
