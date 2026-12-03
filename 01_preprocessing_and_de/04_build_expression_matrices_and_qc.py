#!/usr/bin/env python3
"""
04_build_expression_matrices_and_qc.py
Compiles HISAT2 alignment metrics, featureCounts strandedness & gene matrices (Raw, CPM, log2CPM,
per-tissue DESeq2 median-of-ratios normalized counts), tissue marker purity audit, circadian
Clock_Phase_Z synchronization, PCA/Run401-402 batch diagnostics, and Macrogen n=3 cross-cohort concordance.
"""
import os, re, glob
import numpy as np
import pandas as pd
from scipy import stats

QC_OUT = r"D:\HN00222960\outputs\R21FNQ0722_40Tissue_FASTQ_QC_2026-12-01"
ALIGN_OUT = r"D:\HN00222960\outputs\R21FNQ0722_40Tissue_Alignment_Quant_SNP_2026-12-01"
MACROGEN_EXPR = r"D:\HN00222960\Macrogen n=3\result_RNAseq\Expression_profile\StringTie\Expression_Profile.rn6.gene.txt"

QUANT_DIR = os.path.join(ALIGN_OUT, "quantification")
LOG_DIR = os.path.join(ALIGN_OUT, "logs")
TAB_DIR = os.path.join(ALIGN_OUT, "tables")
SNP_DIR = os.path.join(ALIGN_OUT, "snp_audit")
os.makedirs(TAB_DIR, exist_ok=True)

ss = pd.read_csv(os.path.join(QC_OUT, "tables", "R21FNQ0722_Master_QC_and_Sample_Sheet.csv"))
anno = pd.read_csv(os.path.join(ALIGN_OUT, "reference", "rn6_NCBI_106_gene_annotation.tsv"), sep="\t", dtype={"Gene_ID": str})
sids = ss["Standard_Sample_ID"].tolist()

# ------------------------------------------------------------------------------
# 1. Parse HISAT2 summary + idxstats + featureCounts s1/s2 summaries
# ------------------------------------------------------------------------------
def parse_hisat2_summary(path):
    txt = open(path, encoding="utf-8").read()
    def get_int(pattern):
        m = re.search(pattern, txt)
        return int(m.group(1)) if m else 0
    def get_flt(pattern):
        m = re.search(pattern, txt)
        return float(m.group(1)) if m else np.nan
    total = get_int(r"Total reads:\s+(\d+)")
    unmap = get_int(r"Aligned 0 time:\s+(\d+)")
    uniq = get_int(r"Aligned 1 time:\s+(\d+)")
    multi = get_int(r"Aligned >1 times:\s+(\d+)")
    overall = get_flt(r"Overall alignment rate:\s+([\d.]+)%")
    return {
        "HISAT2_Input_Reads": total,
        "HISAT2_Unique_Reads": uniq,
        "HISAT2_Unique_Pct": round(uniq / max(total, 1) * 100.0, 2),
        "HISAT2_Multi_Reads": multi,
        "HISAT2_Multi_Pct": round(multi / max(total, 1) * 100.0, 2),
        "HISAT2_Unmapped_Reads": unmap,
        "HISAT2_Unmapped_Pct": round(unmap / max(total, 1) * 100.0, 2),
        "HISAT2_Overall_Align_Pct": round(overall, 2),
    }

def parse_idxstats(path):
    tot, chrm, chrx, chry = 0, 0, 0, 0
    with open(path, encoding="utf-8") as f:
        for ln in f:
            p = ln.strip().split("\t")
            if len(p) >= 3 and p[0] != "*":
                m = int(p[2])
                tot += m
                if p[0] == "chrM": chrm = m
                elif p[0] == "chrX": chrx = m
                elif p[0] == "chrY": chry = m
    return {
        "BAM_Total_Mapped_Alignments": tot,
        "chrM_Pct_Mapped": round(chrm / max(tot, 1) * 100.0, 2),
        "chrX_Pct_Mapped": round(chrx / max(tot, 1) * 100.0, 3),
        "chrY_Mapped_Reads": chry,
        "chrY_RPM": round(chry / max(tot, 1) * 1e6, 2),
    }

def parse_fc_summary(path):
    df_s = pd.read_csv(path, sep="\t", index_col=0)
    df_s.columns = [os.path.basename(c).replace(".sorted.bam", "") for c in df_s.columns]
    return df_s

fc_s1_sum = parse_fc_summary(os.path.join(QUANT_DIR, "featureCounts_s1_forward_raw.txt.summary"))
fc_s2_sum = parse_fc_summary(os.path.join(QUANT_DIR, "featureCounts_s2_reverse_qc.txt.summary"))

# Load raw counts matrix (s1 forward primary)
fc_raw = pd.read_csv(os.path.join(QUANT_DIR, "featureCounts_s1_forward_raw.txt"), sep="\t", comment="#")
fc_raw["Geneid"] = fc_raw["Geneid"].astype(str)
fc_raw = fc_raw.rename(columns={c: os.path.basename(c).replace(".sorted.bam", "") for c in fc_raw.columns[6:]})
fc_raw = fc_raw.rename(columns={"Geneid": "Gene_ID", "Length": "Exon_Length"})
fc_mat = fc_raw[["Gene_ID", "Exon_Length"] + sids].copy()

# Merge full annotation (37,991 genes)
meta_genes = anno.merge(fc_mat[["Gene_ID", "Exon_Length"]], on="Gene_ID", how="right")
counts_df = meta_genes.merge(fc_mat[["Gene_ID"] + sids], on="Gene_ID", how="left")
counts_num = counts_df[sids].values.astype(np.float64)

# Library sizes (total assigned counts per sample)
lib_sizes = counts_num.sum(axis=0)
cpm_num = counts_num / np.maximum(lib_sizes, 1.0) * 1e6
log2cpm_num = np.log2(cpm_num + 1.0)

# Per-tissue DESeq2 median-of-ratios normalization (across the 4 groups within each tissue)
deseq_norm_num = np.zeros_like(counts_num)
for t, sub in ss.groupby("Tissue_Code"):
    idxs = [sids.index(s) for s in sub["Standard_Sample_ID"].tolist()]
    sub_cnt = counts_num[:, idxs]
    # Geometric mean across 4 samples for genes with all counts > 0
    pos_mask = np.all(sub_cnt > 0, axis=1)
    if pos_mask.sum() >= 100:
        log_geo = np.mean(np.log(sub_cnt[pos_mask]), axis=1, keepdims=True)
        ratios = np.exp(np.log(sub_cnt[pos_mask]) - log_geo)
        sfs = np.median(ratios, axis=0)
        sfs = sfs / np.exp(np.mean(np.log(sfs)))
    else:
        sfs = sub_cnt.sum(axis=0) / np.mean(sub_cnt.sum(axis=0))
    deseq_norm_num[:, idxs] = sub_cnt / sfs[np.newaxis, :]

# Export full expression matrices (Raw, CPM, log2CPM, PerTissue DESeq2 Norm)
gene_cols = ["Gene_ID", "Gene_Symbol", "gene_biotype", "GTF_Chrom", "GTF_Start", "GTF_End", "GTF_Strand", "Exon_Length"]
raw_out = pd.concat([counts_df[gene_cols], pd.DataFrame(counts_num.astype(int), columns=sids)], axis=1)
cpm_out = pd.concat([counts_df[gene_cols], pd.DataFrame(np.round(cpm_num, 4), columns=sids)], axis=1)
l2_out  = pd.concat([counts_df[gene_cols], pd.DataFrame(np.round(log2cpm_num, 4), columns=sids)], axis=1)
dsq_out = pd.concat([counts_df[gene_cols], pd.DataFrame(np.round(deseq_norm_num, 3), columns=sids)], axis=1)

raw_out.to_csv(os.path.join(QUANT_DIR, "R21FNQ0722_40samples_Raw_Counts.tsv"), sep="\t", index=False)
raw_out.to_csv(os.path.join(QUANT_DIR, "R21FNQ0722_40samples_Raw_Counts.csv"), index=False, encoding="utf-8-sig")
cpm_out.to_csv(os.path.join(QUANT_DIR, "R21FNQ0722_40samples_CPM.tsv"), sep="\t", index=False)
l2_out.to_csv(os.path.join(QUANT_DIR, "R21FNQ0722_40samples_log2CPM.tsv"), sep="\t", index=False)
dsq_out.to_csv(os.path.join(QUANT_DIR, "R21FNQ0722_40samples_PerTissue_DESeq2_NormCounts.tsv"), sep="\t", index=False)

# Also export Osteoclast 4-sample featureCounts
ost_fc_path = os.path.join(QUANT_DIR, "featureCounts_osteoclast4_s1_forward_raw.txt")
if os.path.exists(ost_fc_path):
    ofc = pd.read_csv(ost_fc_path, sep="\t", comment="#")
    ofc["Geneid"] = ofc["Geneid"].astype(str)
    ofc = ofc.rename(columns={c: os.path.basename(c).replace(".sorted.bam", "") for c in ofc.columns[6:]})
    ofc = ofc.rename(columns={"Geneid": "Gene_ID", "Length": "Exon_Length"})
    oc_cols = ["Osteoclast_SC", "Osteoclast_SE", "Osteoclast_OVXC", "Osteoclast_OVXE"]
    oc_m = anno.merge(ofc[["Gene_ID", "Exon_Length"] + oc_cols], on="Gene_ID", how="right")
    oc_m.to_csv(os.path.join(QUANT_DIR, "Osteoclast4_Hisat2_FeatureCounts_s1_Raw.tsv"), sep="\t", index=False)

# Build symbol-indexed log2CPM matrix (sum duplicate symbols cleanly by taking max-mean Gene_ID per symbol)
l2_sym = l2_out.copy()
l2_sym["_mean"] = l2_sym[sids].mean(axis=1)
l2_sym = l2_sym.sort_values("_mean", ascending=False).drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")[sids]

raw_sym = raw_out.copy()
raw_sym["_sum"] = raw_sym[sids].sum(axis=1)
raw_sym = raw_sym.sort_values("_sum", ascending=False).drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")[sids]

dsq_sym = dsq_out.copy()
dsq_sym["_sum"] = dsq_sym[sids].sum(axis=1)
dsq_sym = dsq_sym.sort_values("_sum", ascending=False).drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")[sids]

# ------------------------------------------------------------------------------
# 2. Per-Sample Alignment, Strandedness & Gene Detection Table
# ------------------------------------------------------------------------------
pc_mask = (counts_df["gene_biotype"] == "protein_coding").values
rrna_mask = (counts_df["gene_biotype"] == "rRNA").values

aln_rows = []
for idx_s, sid in enumerate(sids):
    h_d = parse_hisat2_summary(os.path.join(LOG_DIR, f"{sid}.hisat2_summary.txt"))
    i_d = parse_idxstats(os.path.join(LOG_DIR, f"{sid}.idxstats.txt"))
    s1_a = int(fc_s1_sum.loc["Assigned", sid])
    s2_a = int(fc_s2_sum.loc["Assigned", sid])
    s1_tot = int(fc_s1_sum[sid].sum())
    s1_nofeat = int(fc_s1_sum.loc["Unassigned_NoFeatures", sid])
    s1_multi = int(fc_s1_sum.loc["Unassigned_MultiMapping", sid])
    s1_ambig = int(fc_s1_sum.loc["Unassigned_Ambiguity", sid])
    s1_unmap = int(fc_s1_sum.loc["Unassigned_Unmapped", sid])
    strand_pct = round(s1_a / max(s1_a + s2_a, 1) * 100.0, 2)

    cnt_col = counts_num[:, idx_s]
    det1 = int((cnt_col >= 1).sum())
    det10 = int((cnt_col >= 10).sum())
    pc_det10 = int(((cnt_col >= 10) & pc_mask).sum())
    rrna_pct = round(float(cnt_col[rrna_mask].sum()) / max(s1_a, 1) * 100.0, 3)

    row = {"Standard_Sample_ID": sid}
    row.update(h_d)
    row.update(i_d)
    row.update({
        "FC_Assigned_Forward_s1": s1_a,
        "FC_Assigned_Forward_Pct": round(s1_a / max(s1_tot, 1) * 100.0, 2),
        "FC_Assigned_Reverse_s2": s2_a,
        "Forward_Strand_Specificity_Pct": strand_pct,
        "FC_Unassigned_NoFeatures_Pct": round(s1_nofeat / max(s1_tot, 1) * 100.0, 2),
        "FC_Unassigned_MultiMapping_Pct": round(s1_multi / max(s1_tot, 1) * 100.0, 2),
        "FC_Unassigned_Ambiguity_Pct": round(s1_ambig / max(s1_tot, 1) * 100.0, 2),
        "FC_Unassigned_Unmapped_Pct": round(s1_unmap / max(s1_tot, 1) * 100.0, 2),
        "Annotated_rRNA_Pct_of_Assigned": rrna_pct,
        "Genes_Detected_GE1": det1,
        "Genes_Detected_GE10": det10,
        "ProteinCoding_Detected_GE10": pc_det10,
    })
    aln_rows.append(row)

aln_df = ss.merge(pd.DataFrame(aln_rows), on="Standard_Sample_ID", how="left")

# Merge SNP Identity Audit if already present
snp_audit_path = os.path.join(SNP_DIR, "R21FNQ0722_40Sample_SNP_Identity_Audit.csv")
if os.path.exists(snp_audit_path):
    snp_a = pd.read_csv(snp_audit_path)
    snp_keep = [
        "Standard_Sample_ID", "SNPs_Called_of_Panel", "Min_SameRat_GT_Concordance",
        "Median_SameRat_GT_Concordance", "Max_DiffRat_GT_Concordance", "Min_SameRat_BAF_r",
        "Skewed_BAF_Pct_DP20", "Best_Osteoclast_Match", "Best_Osteoclast_GT_Conc",
        "Best_Macrogen_Genetic_Rat", "Best_Macrogen_GT_Conc", "Sex_Call", "SNP_Identity_Verdict"
    ]
    aln_df = aln_df.merge(snp_a[snp_keep], on="Standard_Sample_ID", how="left")

# ------------------------------------------------------------------------------
# 3. Tissue Marker Purity & Contamination Audit + Circadian Clock_Phase_Z
# ------------------------------------------------------------------------------
MARKERS = {
    "Liver": ["Alb", "Apoa1", "Fgb", "Serpina1", "Cyp2e1"],
    "WAT_Adipocyte": ["Adipoq", "Plin1", "Fabp4", "Lep", "Retn"],
    "BAT_Thermogenic": ["Ucp1", "Cidea", "Dio2", "Ppargc1a", "Cox7a1"],
    "Pancreas_Exocrine": ["Prss1", "Prss2", "Cpa1", "Cela2a", "Pnlip"],
    "Muscle_General": ["Acta1", "Ckm", "Tnnt3", "Myh4", "Mylpf"],
    "Muscle_Slow_Soleus": ["Myh7", "Tnni1", "Tnnc1", "Myl2", "Myl3"],
    "Lymphoid_Contam": ["Cd79a", "Ms4a1", "Cd3e", "Cd19", "Cd79b"],
    "Urothelium_Contam": ["Upk1b", "Upk3a", "Upk2", "Krt20"],
}

marker_scores = pd.DataFrame(index=sids)
for panel_name, glist in MARKERS.items():
    present = [g for g in glist if g in l2_sym.index]
    if present:
        marker_scores[f"Marker_{panel_name}"] = l2_sym.loc[present].mean(axis=0).round(3)
    else:
        marker_scores[f"Marker_{panel_name}"] = np.nan

# Individual diagnostic genes
for g in ["Alb", "Adipoq", "Ucp1", "Cpa1", "Acta1", "Ckm", "Myh7", "Myh4", "Cd79a", "Upk1b", "Dbp", "Arntl"]:
    if g in l2_sym.index:
        marker_scores[f"Expr_{g}"] = l2_sym.loc[g].round(3)

marker_scores = marker_scores.reset_index().rename(columns={"index": "Standard_Sample_ID"})
marker_scores.to_csv(os.path.join(TAB_DIR, "03_Tissue_Marker_Purity_Audit.csv"), index=False, encoding="utf-8-sig")

# Compute per-tissue within-tissue Z-scored Clock_Phase_Z across the 4 rats
POS_CLOCK = [g for g in ["Dbp", "Per1", "Per2", "Per3", "Nr1d1", "Nr1d2", "Tef", "Ciart"] if g in l2_sym.index]
NEG_CLOCK = [g for g in ["Arntl", "Clock", "Npas2"] if g in l2_sym.index]
clock_z = {}
for t, sub in ss.groupby("Tissue_Code"):
    tsids = sub["Standard_Sample_ID"].tolist()
    pos_mat = l2_sym.loc[POS_CLOCK, tsids].values
    neg_mat = l2_sym.loc[NEG_CLOCK, tsids].values
    pos_z = (pos_mat - pos_mat.mean(axis=1, keepdims=True)) / np.maximum(pos_mat.std(axis=1, keepdims=True), 1e-6)
    neg_z = (neg_mat - neg_mat.mean(axis=1, keepdims=True)) / np.maximum(neg_mat.std(axis=1, keepdims=True), 1e-6)
    cz = pos_z.mean(axis=0) - neg_z.mean(axis=0)
    for s, val in zip(tsids, cz):
        clock_z[s] = round(float(val), 4)

aln_df["Clock_Phase_Z"] = aln_df["Standard_Sample_ID"].map(clock_z)
aln_df = aln_df.merge(marker_scores[["Standard_Sample_ID", "Marker_Liver", "Marker_WAT_Adipocyte", "Marker_BAT_Thermogenic", "Marker_Pancreas_Exocrine", "Marker_Muscle_General", "Marker_Muscle_Slow_Soleus", "Marker_Lymphoid_Contam"]], on="Standard_Sample_ID", how="left")
aln_df.to_csv(os.path.join(TAB_DIR, "01_R21FNQ0722_40Sample_Alignment_Quant_SNP_Master.csv"), index=False, encoding="utf-8-sig")

# ------------------------------------------------------------------------------
# 4. Global PCA (All 40, Non-Pancreas 36, and 20 Skeletal Muscles for Run401/402 Audit)
# ------------------------------------------------------------------------------
def run_pca(mat_df, n_top=2000):
    X = mat_df.values.T  # samples x genes
    vars_g = X.var(axis=0)
    top_idx = np.argsort(vars_g)[::-1][:min(n_top, X.shape[1])]
    Xs = X[:, top_idx]
    Xs = Xs - Xs.mean(axis=0, keepdims=True)
    U, S, Vt = np.linalg.svd(Xs, full_matrices=False)
    coords = U[:, :5] * S[:5]
    ve = (S ** 2) / np.sum(S ** 2) * 100.0
    out = pd.DataFrame(coords, index=mat_df.columns, columns=[f"PC{k}" for k in range(1, 6)])
    return out, ve[:5]

pca40, ve40 = run_pca(l2_sym[sids], 2000)
pca40.round(4).to_csv(os.path.join(TAB_DIR, "04a_PCA_All40_Top2000.csv"))

mus_sids = ss[ss["Tissue_System"] == "Skeletal_Muscle"]["Standard_Sample_ID"].tolist()
pca20_mus, ve20_mus = run_pca(l2_sym[mus_sids], 2000)
pca20_mus.round(4).to_csv(os.path.join(TAB_DIR, "04b_PCA_Muscle20_Top2000.csv"))

# Sample-sample Spearman correlation matrix across all 40 samples (protein-coding expressed genes)
pc_l2 = l2_out[l2_out["gene_biotype"] == "protein_coding"][sids]
pc_l2_filt = pc_l2[pc_l2.max(axis=1) >= 2.0]
corr40 = pc_l2_filt.corr(method="spearman")
corr40.round(4).to_csv(os.path.join(TAB_DIR, "04c_Spearman_Correlation_40x40.csv"))

# ------------------------------------------------------------------------------
# 5. Per-Tissue Exploratory Candidate Counts (n=1/group descriptive, Both RC>=10 & |log2FC|>=1)
# ------------------------------------------------------------------------------
CONTRASTS = [("SE_vs_SC", "SE", "SC"), ("OVXC_vs_SC", "OVXC", "SC"), ("OVXE_vs_SC", "OVXE", "SC"),
             ("OVXE_vs_OVXC", "OVXE", "OVXC"), ("OVXE_vs_SE", "OVXE", "SE")]
fc_summary_rows = []
for t in ss.sort_values("Tissue_Order")["Tissue_Code"].drop_duplicates():
    sub = ss[ss["Tissue_Code"] == t].set_index("Group_Code")
    row = {"Tissue_Code": t, "Flowcell_Batch": sub.loc["SC", "Flowcell_Batch_Status"]}
    for cname, num_g, den_g in CONTRASTS:
        s_num, s_den = sub.loc[num_g, "Standard_Sample_ID"], sub.loc[den_g, "Standard_Sample_ID"]
        r_num, r_den = raw_out[s_num].values, raw_out[s_den].values
        d_num, d_den = dsq_out[s_num].values, dsq_out[s_den].values
        mask = (r_num >= 10) & (r_den >= 10)
        lfc = np.log2((d_num[mask] + 0.5) / (d_den[mask] + 0.5))
        n_up = int((lfc >= 1.0).sum())
        n_dn = int((lfc <= -1.0).sum())
        row[f"{cname}_Tested"] = int(mask.sum())
        row[f"{cname}_2Fold_Total"] = n_up + n_dn
        row[f"{cname}_Up"] = n_up
        row[f"{cname}_Down"] = n_dn
    fc_summary_rows.append(row)
fc_sum_df = pd.DataFrame(fc_summary_rows)
fc_sum_df.to_csv(os.path.join(TAB_DIR, "05_PerTissue_Descriptive_2Fold_Summary_n1.csv"), index=False, encoding="utf-8-sig")

# ------------------------------------------------------------------------------
# 6. Cross-Cohort Concordance: R21FNQ0722 (n=1) vs Macrogen (n=3) in Liver, Fat, TA
# ------------------------------------------------------------------------------
mac = pd.read_csv(MACROGEN_EXPR, sep="\t", dtype={"Gene_ID": str})
# Clean sample sets matching prior validated analyses (Fat_Clean excludes 5F2-24, 5F2-26, 5F2-211)
SHARED_TISSUES = [
    ("Liver", "Liver", ["Liver-1_Read_Count", "Liver-2_Read_Count", "Liver-3_Read_Count"],
                       ["Liver-10_Read_Count", "Liver-11_Read_Count", "Liver-12_Read_Count"]),
    ("Fat",   "Fat_Clean", ["5F2-21_Read_Count", "5F2-22_Read_Count", "5F2-23_Read_Count"],
                           ["5F2-210_Read_Count", "5F2-212_Read_Count"]),
    ("TA",    "TA", ["TA-41_Read_Count", "TA-42_Read_Count", "TA-43_Read_Count"],
                    ["TA-410_Read_Count", "TA-411_Read_Count", "TA-412_Read_Count"]),
]

conc_rows = []
for r21_t, mac_lbl, mac_sc_cols, mac_oe_cols in SHARED_TISSUES:
    sub = ss[ss["Tissue_Code"] == r21_t].set_index("Group_Code")
    s_sc, s_oe = sub.loc["SC", "Standard_Sample_ID"], sub.loc["OVXE", "Standard_Sample_ID"]

    # R21 per-gene CPM & log2FC
    r21_df = pd.DataFrame({
        "Gene_ID": raw_out["Gene_ID"].astype(str),
        "Gene_Symbol": raw_out["Gene_Symbol"],
        "r21_sc_rc": raw_out[s_sc].values,
        "r21_oe_rc": raw_out[s_oe].values,
        "r21_sc_norm": dsq_out[s_sc].values,
        "r21_oe_norm": dsq_out[s_oe].values,
        "r21_mean_log2cpm": 0.5 * (l2_out[s_sc].values + l2_out[s_oe].values),
    })

    # Macrogen CPM for SC and OVXE
    mac_sub = mac[["Gene_ID"] + mac_sc_cols + mac_oe_cols].copy()
    for c in mac_sc_cols + mac_oe_cols:
        mac_sub[c] = pd.to_numeric(mac_sub[c], errors="coerce").fillna(0.0)
        tot_c = mac_sub[c].sum()
        mac_sub[c + "_cpm"] = mac_sub[c] / max(tot_c, 1.0) * 1e6
    mac_sub["mac_sc_cpm"] = mac_sub[[c + "_cpm" for c in mac_sc_cols]].mean(axis=1)
    mac_sub["mac_oe_cpm"] = mac_sub[[c + "_cpm" for c in mac_oe_cols]].mean(axis=1)
    mac_sub["mac_mean_log2cpm"] = np.log2(0.5 * (mac_sub["mac_sc_cpm"] + mac_sub["mac_oe_cpm"]) + 1.0)
    mac_sub["mac_sc_rc_min"] = mac_sub[mac_sc_cols].mean(axis=1)
    mac_sub["mac_oe_rc_min"] = mac_sub[mac_oe_cols].mean(axis=1)

    m = r21_df.merge(mac_sub[["Gene_ID", "mac_sc_cpm", "mac_oe_cpm", "mac_mean_log2cpm", "mac_sc_rc_min", "mac_oe_rc_min"]], on="Gene_ID", how="inner")
    # Baseline expression level correlation (all expressed genes >=10 reads in both cohorts)
    expr_m = m[(m["r21_sc_rc"] + m["r21_oe_rc"] >= 20) & (m["mac_sc_rc_min"] + m["mac_oe_rc_min"] >= 20)].copy()
    expr_m["r21_lfc"] = np.log2((expr_m["r21_oe_norm"] + 0.5) / (expr_m["r21_sc_norm"] + 0.5))
    expr_m["mac_lfc"] = np.log2((expr_m["mac_oe_cpm"] + 0.5) / (expr_m["mac_sc_cpm"] + 0.5))

    rho_expr, p_expr = stats.spearmanr(expr_m["r21_mean_log2cpm"], expr_m["mac_mean_log2cpm"])
    rho_lfc_all, p_lfc_all = stats.spearmanr(expr_m["r21_lfc"], expr_m["mac_lfc"])

    # Strong Macrogen OVXE vs SC shifts (|mac_lfc| >= 1.0)
    strong = expr_m[(expr_m["mac_lfc"].abs() >= 1.0) & (expr_m["r21_sc_rc"] >= 10) & (expr_m["r21_oe_rc"] >= 10)]
    if len(strong) >= 10:
        rho_strong, p_strong = stats.spearmanr(strong["r21_lfc"], strong["mac_lfc"])
        sign_agree = float((np.sign(strong["r21_lfc"]) == np.sign(strong["mac_lfc"])).mean() * 100.0)
    else:
        rho_strong, p_strong, sign_agree = np.nan, np.nan, np.nan

    # Both >= 2-fold changed
    both2 = strong[strong["r21_lfc"].abs() >= 1.0]
    sign_both2 = float((np.sign(both2["r21_lfc"]) == np.sign(both2["mac_lfc"])).mean() * 100.0) if len(both2) >= 5 else np.nan

    conc_rows.append({
        "R21_Tissue": r21_t,
        "Macrogen_Tissue": mac_lbl,
        "Shared_Expressed_Genes": len(expr_m),
        "Baseline_Expr_Spearman_rho": round(float(rho_expr), 4),
        "OVXE_vs_SC_AllGenes_LFC_rho": round(float(rho_lfc_all), 4),
        "OVXE_vs_SC_AllGenes_LFC_p": float(p_lfc_all),
        "Macrogen_2Fold_Genes_N": len(strong),
        "Macrogen_2Fold_LFC_rho": round(float(rho_strong), 4) if np.isfinite(rho_strong) else np.nan,
        "Macrogen_2Fold_LFC_p": float(p_strong) if np.isfinite(p_strong) else np.nan,
        "Macrogen_2Fold_Sign_Concordance_Pct": round(sign_agree, 2) if np.isfinite(sign_agree) else np.nan,
        "Both_2Fold_Genes_N": len(both2),
        "Both_2Fold_Sign_Concordance_Pct": round(sign_both2, 2) if np.isfinite(sign_both2) else np.nan,
    })

conc_df = pd.DataFrame(conc_rows)
conc_df.to_csv(os.path.join(TAB_DIR, "06_CrossCohort_R21_vs_Macrogen_Concordance.csv"), index=False, encoding="utf-8-sig")

# Save PCA variance explained metadata
pd.DataFrame({
    "Analysis": ["All40_Top2000"] * 5 + ["Muscle20_Top2000"] * 5,
    "PC": [f"PC{k}" for k in range(1, 6)] * 2,
    "VarExplained_Pct": np.concatenate([np.round(ve40, 2), np.round(ve20_mus, 2)]),
}).to_csv(os.path.join(TAB_DIR, "04d_PCA_Variance_Explained.csv"), index=False)

print("=== ALIGNMENT & QUANTIFICATION SUMMARY ===")
print(f"HISAT2 Overall Align % : mean={aln_df['HISAT2_Overall_Align_Pct'].mean():.2f}% (range {aln_df['HISAT2_Overall_Align_Pct'].min():.2f}-{aln_df['HISAT2_Overall_Align_Pct'].max():.2f}%)")
print(f"Forward Strand Spec %  : mean={aln_df['Forward_Strand_Specificity_Pct'].mean():.2f}% (range {aln_df['Forward_Strand_Specificity_Pct'].min():.2f}-{aln_df['Forward_Strand_Specificity_Pct'].max():.2f}%)")
print(f"FC Assigned (-s 1) %   : mean={aln_df['FC_Assigned_Forward_Pct'].mean():.2f}% (non-Pancreas {aln_df[aln_df['Tissue_Code']!='Pancreas']['FC_Assigned_Forward_Pct'].mean():.2f}%, Pancreas {aln_df[aln_df['Tissue_Code']=='Pancreas']['FC_Assigned_Forward_Pct'].mean():.2f}%)")
print(f"Protein-Coding >=10 RC : non-Pancreas {aln_df[aln_df['Tissue_Code']!='Pancreas']['ProteinCoding_Detected_GE10'].min()}-{aln_df[aln_df['Tissue_Code']!='Pancreas']['ProteinCoding_Detected_GE10'].max()}, Pancreas {aln_df[aln_df['Tissue_Code']=='Pancreas']['ProteinCoding_Detected_GE10'].min()}-{aln_df[aln_df['Tissue_Code']=='Pancreas']['ProteinCoding_Detected_GE10'].max()}")
print("\n=== Tissue Mean Alignment & Detection ===")
print(aln_df.groupby(["Tissue_Order", "Tissue_Code"])[["HISAT2_Overall_Align_Pct", "HISAT2_Unique_Pct", "Forward_Strand_Specificity_Pct", "FC_Assigned_Forward_Pct", "chrM_Pct_Mapped", "ProteinCoding_Detected_GE10"]].mean().round(2).to_string())
print("\n=== Cross-Cohort Concordance (R21FNQ0722 n=1 vs Macrogen n=3) ===")
print(conc_df.to_string(index=False))
print("\n=== Clock_Phase_Z across 10 Tissues x 4 Rats ===")
print(aln_df.pivot(index="Tissue_Code", columns="Group_Code", values="Clock_Phase_Z")[["SC", "SE", "OVXC", "OVXE"]].round(2).to_string())
print("\n=== PCA Variance Explained ===")
print("All40 PC1-5:", np.round(ve40, 2), "| Muscle20 PC1-5:", np.round(ve20_mus, 2))
