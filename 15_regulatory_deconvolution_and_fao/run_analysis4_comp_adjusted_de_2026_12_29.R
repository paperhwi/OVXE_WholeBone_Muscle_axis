# run_analysis4_comp_adjusted_de_2026_12_29.R
# High-Value Analysis 4 (Part 2): Composition-Adjusted Primary DESeq2 Sensitivity Audit
# Tests whether flagship DEGs across all 4 replicated organs reflect intrinsic cell-state
# reprogramming vs bulk cell-composition shifts:
#   Model A (Primary):       ~ group (+ muscle133_z for WholeBone)
#   Model B (Focal-Lineage): ~ group (+ muscle133_z) + Focal_z (e.g. TA FAP %, Bone Periosteal %, vWAT Adipocyte %, Liver Periportal %)
#   Model C (Global CompPC): ~ group (+ muscle133_z) + CompPC1_z (+ CompPC2_z where n >= 11)
# Reports transcriptome-wide log2FC Spearman rho & exact flagship gene survival (log2FC, P, BH FDR).

suppressPackageStartupMessages({
  library(DESeq2)
})

OUT_DIR <- "D:/HN00222960/outputs/JCSM_Manuscript_2026-12-10/JCSM_Audited_Final_2026-12-29/additional_analyses_2026-12-29"
TAB_DIR <- file.path(OUT_DIR, "tables")

ann <- read.csv("D:/HN00222960/outputs/DryLab_Complete_2026-11-18/de_qc/inputs/gene_annotation.csv", stringsAsFactors = FALSE)
rc_all <- read.csv("D:/HN00222960/outputs/DryLab_Complete_2026-11-18/de_qc/inputs/raw_counts_all48.csv.gz", check.names = FALSE, stringsAsFactors = FALSE)
id2sym <- setNames(ann$Gene_Symbol, as.character(ann$Gene_ID))

collapse_by_symbol <- function(df, id_col = "Gene_ID") {
  syms <- id2sym[as.character(df[[id_col]])]
  keep <- !is.na(syms) & nzchar(syms)
  mat <- as.matrix(df[keep, setdiff(colnames(df), id_col), drop = FALSE])
  mode(mat) <- "numeric"
  round(rowsum(mat, group = syms[keep], reorder = FALSE))
}
mat_all <- collapse_by_symbol(rc_all, "Gene_ID")

# Primary organ matrices
bm_raw <- read.csv("D:/HN00222960/outputs/Fat_Rerun_and_Marrow_PC1_Model_2026-10-28/counts_bm.csv", check.names = FALSE, stringsAsFactors = FALSE)
bm_meta <- read.csv("D:/HN00222960/outputs/DryLab_Complete_2026-11-18/de_qc/metadata/BM_primary_metadata.csv", stringsAsFactors = FALSE)
bm_mat <- collapse_by_symbol(bm_raw, colnames(bm_raw)[1])[, bm_meta$sample, drop = FALSE]

ta_meta <- read.csv("D:/HN00222960/outputs/DryLab_Complete_2026-11-18/de_qc/metadata/TA_primary_metadata.csv", stringsAsFactors = FALSE)
ta_mat <- mat_all[, ta_meta$sample, drop = FALSE]

vw_samples <- c("5F2-21", "5F2-22", "5F2-23", "5F2-25", "5F2-28", "5F2-29", "5F2-210", "5F2-212")
vw_meta <- data.frame(sample = vw_samples, group = c("SC","SC","SC","SE","OVXC","OVXC","OVXE","OVXE"), stringsAsFactors = FALSE)
vw_mat <- mat_all[, vw_samples, drop = FALSE]

liv_meta_raw <- read.csv("D:/HN00222960/outputs/DryLab_Complete_2026-11-18/de_qc/metadata/Liver_primary_metadata.csv", stringsAsFactors = FALSE)
liv_mat12 <- mat_all[, liv_meta_raw$sample, drop = FALSE]
liv_mat <- liv_mat12[, liv_meta_raw$sample != "Liver-8", drop = FALSE]
liv_mat[, "Liver-7"] <- liv_mat12[, "Liver-7"] + liv_mat12[, "Liver-8"]
colnames(liv_mat)[colnames(liv_mat) == "Liver-7"] <- "Liver-7_8"
liv_meta <- liv_meta_raw[liv_meta_raw$sample != "Liver-8", c("sample", "group"), drop = FALSE]
liv_meta$sample[liv_meta$sample == "Liver-7"] <- "Liver-7_8"

covs <- read.csv(file.path(TAB_DIR, "08d_4Organ_CompCovariates_For_DESeq2.csv"), stringsAsFactors = FALSE)

FLAGSHIP <- list(
  WholeBone_n12 = list(contrast = c("OVXE", "SC"), genes = c("Igfbp2","Pappa2","Sost","Sema3g","Postn","Wnt16","Dlk1","Gdf10","Mmp3","Aspn","Cxcl13","Dkk3")),
  TA_n12        = list(contrast = c("OVXE", "SC"), genes = c("Sfrp2","Col6a6","Fap","Dgat2","Myod1","Sdc4","Fndc5","Wnt16","Nppc","Pla2g2c","Cpt1b","Ppara","Bnip3")),
  vWAT_n8       = list(contrast = c("OVXE", "OVXC"), genes = c("Scd","Scd2","Agt","Fkbp5","Pik3r1","Zbtb16","Tsc22d3","Fasn","Elovl6","Acaca")),
  vWAT_n8_OESC  = list(contrast = c("OVXE", "SC"), genes = c("Mfap4","Serpine2","Ctgf","Retn","Zbtb16","Tsc22d3","Scd","Agt","Fkbp5")),
  Liver_n11     = list(contrast = c("OVXE", "SC"), genes = c("Sds","Gpt","Gls2","Ass1","Asl","Rhbg","Col1a1","Srebf1","Fasn","Lifr","Ghr","Spp1","Ahsg","Nucb2","A1bg","Crat","Cpt2"))
)

run_deseq_pair <- function(mat, meta_df, formula_str, contrast_vec) {
  keep <- rowSums(mat) >= 10
  mat <- mat[keep, , drop = FALSE]
  meta_df$group <- factor(meta_df$group, levels = c("SC", "SE", "OVXC", "OVXE"))
  dds <- DESeqDataSetFromMatrix(countData = mat, colData = meta_df, design = as.formula(formula_str))
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = c("group", contrast_vec[1], contrast_vec[2]), independentFiltering = FALSE)
  df <- as.data.frame(res)
  df$Gene_Symbol <- rownames(df)
  df
}

org_specs <- list(
  WholeBone_n12 = list(mat = bm_mat, meta = bm_meta, base_f = "~ muscle133_z + group",
                       focal_f = "~ muscle133_z + Focal_z + group",
                       pc_f = "~ muscle133_z + CompPC1_z + CompPC2_z + group"),
  TA_n12        = list(mat = ta_mat, meta = ta_meta, base_f = "~ group",
                       focal_f = "~ Focal_z + group",
                       pc_f = "~ CompPC1_z + CompPC2_z + group"),
  vWAT_n8       = list(mat = vw_mat, meta = vw_meta, base_f = "~ group",
                       focal_f = "~ Focal_z + group",
                       pc_f = "~ CompPC1_z + group"),
  Liver_n11     = list(mat = liv_mat, meta = liv_meta, base_f = "~ group",
                       focal_f = "~ Focal_z + group",
                       pc_f = "~ CompPC1_z + CompPC2_z + group")
)

summary_rows <- list()
gene_rows <- list()

for (org in names(org_specs)) {
  sp <- org_specs[[org]]
  c_org <- covs[covs$Organ == org, ]
  meta_j <- merge(sp$meta, c_org[, c("sample", "CompPC1_z", "CompPC2_z", "Focal_CellType", "Focal_z")], by = "sample", sort = FALSE)
  # Ensure exact column order match
  meta_j <- meta_j[match(colnames(sp$mat), meta_j$sample), ]
  focal_nm <- meta_j$Focal_CellType[1]

  contrasts_to_run <- if (org == "vWAT_n8") list(vWAT_n8 = c("OVXE","OVXC"), vWAT_n8_OESC = c("OVXE","SC")) else setNames(list(FLAGSHIP[[org]]$contrast), org)

  for (fk in names(contrasts_to_run)) {
    cv <- contrasts_to_run[[fk]]
    cat(sprintf("\nRunning DESeq2 composition sensitivity for %s (%s vs %s; focal=%s)...\n", fk, cv[1], cv[2], focal_nm))
    pc_formula <- sp$pc_f
    if (grepl("CompPC2_z", pc_formula) && (sd(meta_j$CompPC2_z) < 1e-4)) {
      pc_formula <- sub("\\+ CompPC2_z ", "", pc_formula)
    }
    r_base  <- run_deseq_pair(sp$mat, meta_j, sp$base_f, cv)
    r_focal <- run_deseq_pair(sp$mat, meta_j, sp$focal_f, cv)
    r_pc    <- run_deseq_pair(sp$mat, meta_j, pc_formula, cv)

    # Genome-wide log2FC rank concordance & DEG counts
    ok_bf <- is.finite(r_base$log2FoldChange) & is.finite(r_focal$log2FoldChange)
    ok_bp <- is.finite(r_base$log2FoldChange) & is.finite(r_pc$log2FoldChange)
    rho_bf <- cor(r_base$log2FoldChange[ok_bf], r_focal$log2FoldChange[ok_bf], method = "spearman")
    rho_bp <- cor(r_base$log2FoldChange[ok_bp], r_pc$log2FoldChange[ok_bp], method = "spearman")

    n_base  <- sum(r_base$padj < 0.05, na.rm = TRUE)
    n_focal <- sum(r_focal$padj < 0.05, na.rm = TRUE)
    n_pc    <- sum(r_pc$padj < 0.05, na.rm = TRUE)

    # Check direction retention among primary DEGs
    deg_b <- r_base$Gene_Symbol[!is.na(r_base$padj) & r_base$padj < 0.05]
    same_sign_focal <- if (length(deg_b) > 0) mean(sign(r_base[deg_b, "log2FoldChange"]) == sign(r_focal[deg_b, "log2FoldChange"]), na.rm = TRUE) else NA_real_
    same_sign_pc    <- if (length(deg_b) > 0) mean(sign(r_base[deg_b, "log2FoldChange"]) == sign(r_pc[deg_b, "log2FoldChange"]), na.rm = TRUE) else NA_real_
    retain_fdr_focal <- if (length(deg_b) > 0) sum(r_focal[deg_b, "padj"] < 0.05, na.rm = TRUE) else 0L
    retain_fdr_pc    <- if (length(deg_b) > 0) sum(r_pc[deg_b, "padj"] < 0.05, na.rm = TRUE) else 0L

    summary_rows[[fk]] <- data.frame(
      Run = fk, Organ = org, Contrast = paste0(cv[1], "_vs_", cv[2]),
      Focal_Lineage = focal_nm,
      Primary_DEGs = n_base,
      FocalAdj_DEGs = n_focal,
      Primary_Retained_FocalAdj = retain_fdr_focal,
      SignRetention_FocalAdj_pct = round(100 * same_sign_focal, 1),
      Genome_Spearman_Base_vs_Focal = round(rho_bf, 4),
      CompPCAdj_DEGs = n_pc,
      Primary_Retained_CompPC = retain_fdr_pc,
      SignRetention_CompPC_pct = round(100 * same_sign_pc, 1),
      Genome_Spearman_Base_vs_CompPC = round(rho_bp, 4),
      stringsAsFactors = FALSE
    )

    for (g in FLAGSHIP[[fk]]$genes) {
      if (!(g %in% rownames(r_base))) next
      gene_rows[[paste0(fk, "_", g)]] <- data.frame(
        Run = fk, Organ = org, Contrast = paste0(cv[1], "_vs_", cv[2]),
        Focal_Lineage = focal_nm, Gene_Symbol = g,
        Base_LFC = round(r_base[g, "log2FoldChange"], 3),
        Base_P = signif(r_base[g, "pvalue"], 3),
        Base_FDR = signif(r_base[g, "padj"], 3),
        FocalAdj_LFC = round(r_focal[g, "log2FoldChange"], 3),
        FocalAdj_P = signif(r_focal[g, "pvalue"], 3),
        FocalAdj_FDR = signif(r_focal[g, "padj"], 3),
        CompPC_LFC = round(r_pc[g, "log2FoldChange"], 3),
        CompPC_P = signif(r_pc[g, "pvalue"], 3),
        CompPC_FDR = signif(r_pc[g, "padj"], 3),
        stringsAsFactors = FALSE
      )
    }
  }
}

sum_df <- do.call(rbind, summary_rows)
gen_df <- do.call(rbind, gene_rows)
write.csv(sum_df, file.path(TAB_DIR, "08e_4Organ_CompAdjusted_DESeq2_Summary.csv"), row.names = FALSE)
write.csv(gen_df, file.path(TAB_DIR, "08f_4Organ_FlagshipGenes_CompAdjusted_DESeq2.csv"), row.names = FALSE)

cat("\n=== COMPOSITION-ADJUSTED DESeq2 SUMMARY ===\n")
print(sum_df, row.names = FALSE)
cat("\n=== FLAGSHIP GENES: PRIMARY vs FOCAL-LINEAGE ADJ vs COMP-PC ADJ ===\n")
print(gen_df, row.names = FALSE)
