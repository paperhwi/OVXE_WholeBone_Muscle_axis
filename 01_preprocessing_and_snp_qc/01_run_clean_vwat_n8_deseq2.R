# -*- coding: utf-8 -*-
# 01_run_clean_vwat_n8_deseq2.R
# Runs exact 2x2 factorial DESeq2 + edgeR on Clean vWAT n=8 (excluding contaminated 5F2-24/26/211 AND SNP-mismatched 5F2-27)
# plus reproduces n=9 sensitivity (excluding only 5F2-24/26/211) and extracts normalized VST/log2CPM matrices for all 4 organs
# (Whole-Bone, TA, Liver, vWAT) for downstream Camera VIF and Same-Rat partial correlation analyses.

suppressMessages({
  library(DESeq2)
  library(edgeR)
})

base_dir <- "D:/HN00222960"
out_dir  <- file.path(base_dir, "outputs", "Muscle_Serum_Adipose_Axis_DeepAnalysis_2026-12-09")
tab_dir  <- file.path(out_dir, "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# Load raw counts (all 48 Macrogen samples) & fat metadata
fat_dir <- file.path(base_dir, "outputs", "Fat_Rerun_and_Marrow_PC1_Model_2026-10-28")
cnt_fat <- as.matrix(read.csv(file.path(fat_dir, "counts_fat.csv"), row.names = 1, check.names = FALSE))
meta_fat <- read.csv(file.path(fat_dir, "meta_fat.csv"), row.names = 1)
meta_fat$ovx     <- factor(meta_fat$ovx, levels = c("Sham", "OVX"))
meta_fat$alcohol <- factor(meta_fat$alcohol, levels = c("Control", "Alcohol"))
stopifnot(all(colnames(cnt_fat) == rownames(meta_fat)))

CW <- list(
  SE_vs_SC        = c(0, 1, 0),
  OVXE_vs_OVXC    = c(0, 1, 1),
  OVXC_vs_SC      = c(1, 0, 0),
  OVXE_vs_SE      = c(1, 0, 1),
  OVXE_vs_SC      = c(1, 1, 1),
  OVX_average     = c(1, 0, 0.5),
  Alcohol_average = c(0, 1, 0.5),
  Interaction     = c(0, 0, 1)
)

cvec <- function(cn, w) {
  v <- setNames(numeric(length(cn)), cn)
  io <- grep("^ovx_?OVX(_vs_Sham)?$", cn)
  ia <- grep("^alcohol_?Alcohol(_vs_Control)?$", cn)
  ii <- grep("^ovxOVX[.:]alcoholAlcohol$", cn)
  stopifnot(length(io) == 1, length(ia) == 1, length(ii) == 1)
  v[io] <- w[1]; v[ia] <- w[2]; v[ii] <- w[3]
  v
}

run_fit <- function(drop_vec, label) {
  keep <- !(colnames(cnt_fat) %in% drop_vec)
  cnt  <- cnt_fat[, keep]
  meta <- meta_fat[keep, , drop = FALSE]
  cnt  <- cnt[rowSums(cnt) >= 10, ]
  cat(sprintf("%s: %d libs, %d genes; group counts: %s\n",
              label, ncol(cnt), nrow(cnt),
              paste(table(meta$group)[c("SC","SE","OVXC","OVXE")], collapse="/")))
  dds <- DESeq(DESeqDataSetFromMatrix(cnt, meta, ~ ovx * alcohol), quiet = TRUE)
  cn  <- resultsNames(dds)
  y   <- calcNormFactors(DGEList(cnt))
  X   <- model.matrix(~ ovx * alcohol, meta)
  qf  <- glmQLFit(estimateDisp(y, X, robust = TRUE), X, robust = TRUE)

  out <- list()
  for (k in names(CW)) {
    r <- results(dds, contrast = cvec(cn, CW[[k]]), independentFiltering = FALSE)
    t <- glmQLFTest(qf, contrast = cvec(colnames(X), CW[[k]]))$table
    out[[k]] <- data.frame(
      Gene_ID = rownames(r), contrast = k,
      baseMean = signif(r$baseMean, 5),
      DESeq2_lfc = signif(r$log2FoldChange, 6),
      DESeq2_lfcSE = signif(r$lfcSE, 5),
      DESeq2_stat = signif(r$stat, 7),
      DESeq2_p = signif(r$pvalue, 5),
      DESeq2_q = signif(p.adjust(r$pvalue, "BH"), 5),
      edgeR_lfc = signif(t$logFC, 6),
      edgeR_F = signif(t$F, 5),
      edgeR_p = signif(t$PValue, 5),
      edgeR_q = signif(p.adjust(t$PValue, "BH"), 5)
    )
  }
  res_df <- do.call(rbind, out)
  gz <- gzfile(file.path(tab_dir, sprintf("01_DESeq2_edgeR_%s.csv.gz", label)), "w")
  write.csv(res_df, gz, row.names = FALSE)
  close(gz)

  # Save normalized log2(DESeq2 norm counts + 1) for Camera VIF and Same-Rat Coupling
  norm_l2 <- log2(counts(dds, normalized = TRUE) + 1.0)
  write.csv(norm_l2, file.path(tab_dir, sprintf("01_NormLog2_%s.csv", label)))

  # Print quick DEG counts summary
  for (k in c("OVXE_vs_SC", "OVXC_vs_SC", "SE_vs_SC", "OVXE_vs_OVXC", "Interaction")) {
    sub <- res_df[res_df$contrast == k, ]
    n_q <- sum(!is.na(sub$DESeq2_q) & sub$DESeq2_q < 0.05)
    n_up <- sum(!is.na(sub$DESeq2_q) & sub$DESeq2_q < 0.05 & sub$DESeq2_lfc > 0)
    n_dn <- sum(!is.na(sub$DESeq2_q) & sub$DESeq2_q < 0.05 & sub$DESeq2_lfc < 0)
    cat(sprintf("  [%s] %-14s: %d DEGs (Up=%d, Dn=%d)\n", label, k, n_q, n_up, n_dn))
  }
}

run_fit(c("5F2-24", "5F2-211", "5F2-26", "5F2-27"), "vWAT_clean_n8")
run_fit(c("5F2-24", "5F2-211", "5F2-26"),           "vWAT_n9_sens")

# Also export DESeq2 normalized log2 matrices for TA (n=12), Bone (n=12), Liver (n=12) from raw_counts_all48.csv.gz
raw48 <- read.csv(gzfile(file.path(base_dir, "outputs", "DryLab_Complete_2026-11-18", "de_qc", "inputs", "raw_counts_all48.csv.gz")),
                  row.names = 1, check.names = FALSE)
meta48 <- read.csv(file.path(base_dir, "outputs", "DryLab_Complete_2026-11-18", "de_qc", "metadata", "all48_metadata.csv"))

for (tis in c("TA", "Bone", "Liver")) {
  sub_m <- meta48[meta48$Tissue == tis, ]
  samps <- sub_m$sample
  cmat  <- as.matrix(raw48[, samps])
  cmat  <- cmat[rowSums(cmat) >= 10, ]
  rownames(sub_m) <- samps
  sub_m$ovx     <- factor(sub_m$ovx, levels = c("Sham", "OVX"))
  sub_m$alcohol <- factor(sub_m$alcohol, levels = c("Control", "Alcohol"))
  dds_t <- estimateSizeFactors(DESeqDataSetFromMatrix(cmat, sub_m, ~ ovx * alcohol))
  nl2_t <- log2(counts(dds_t, normalized = TRUE) + 1.0)
  write.csv(nl2_t, file.path(tab_dir, sprintf("01_NormLog2_Macrogen_%s_n12.csv", tis)))
  cat(sprintf("Exported NormLog2 for Macrogen %s: %d genes x %d samples\n", tis, nrow(nl2_t), ncol(nl2_t)))
}
cat("Step 1 R script complete.\n")
