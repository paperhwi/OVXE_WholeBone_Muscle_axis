suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
})

# ==============================================================================
# 04_deseq2_only_vs_edger_camera_comparison.R
# Exact 1:1 comparison in Macrogen TA (n = 12, 2x2 factorial):
#  1) Gene-level: DESeq2 Wald (primary) vs edgeR QL (sensitivity) across all 118 focus genes
#  2) Module-level (8 pre-specified TA FAP/niche modules x 5 contrasts):
#     (A) DESeq2 Wald-stat Wilcoxon/MWU (ignores inter-gene correlation, r = 0)
#     (B) DESeq2 Wald-stat cameraPR (fixed inter.gene.cor = 0.01)
#     (C) DESeq2 Normalized-Count Animal-Level Module Z-score OLS 2x2 (true n=12, df=8, respects r!)
#     (D) Standard edgeR-TMM + limma-voom + camera(inter.gene.cor = NA) (estimates empirical r per module)
# ==============================================================================

root <- "D:/HN00222960"
out_dir <- file.path(root, "outputs", "TA_FAP_TierA_StateAudit_2026-12-10")
tab_dir <- file.path(out_dir, "tables")
mac_dir <- file.path(root, "outputs", "DryLab_Complete_2026-11-18", "de_qc")

annotation <- read.csv(file.path(mac_dir, "inputs", "gene_annotation.csv"), stringsAsFactors = FALSE)
rna48 <- read.csv(gzfile(file.path(mac_dir, "inputs", "raw_counts_all48.csv.gz")),
                  row.names = 1, check.names = FALSE)
m48 <- read.csv(file.path(mac_dir, "metadata", "all48_metadata.csv"), stringsAsFactors = FALSE)

ta_m <- m48[m48$Tissue == "TA", , drop = FALSE]
rownames(ta_m) <- ta_m$sample
ta_m$ovx <- factor(ta_m$ovx, levels = c("Sham", "OVX"))
ta_m$alcohol <- factor(ta_m$alcohol, levels = c("Control", "Alcohol"))

ta_c <- as.matrix(rna48[, ta_m$sample, drop = FALSE])
ta_c <- ta_c[rowSums(ta_c) >= 10, , drop = FALSE]
sym <- annotation$Gene_Symbol[match(rownames(ta_c), annotation$Gene_ID)]

modules <- list(
  `01_Pan_FAP_Core`                  = c("Pdgfra", "Cd34", "Dcn", "Lum", "Gsn", "Vim", "Osr1", "Thy1", "Mfap5", "Clec3b", "Fbln1"),
  `02_FAP_Homeostatic_Dpp4_Pi16`     = c("Dpp4", "Pi16", "Cd55", "Sema3c", "Efemp1", "Igfbp6", "Has1", "Anxa3", "Cxcl14", "Ackr3", "Cd248"),
  `03_FAP_WntBrake_ECM_Remodeling`   = c("Sfrp2", "Sfrp4", "Fap", "Col6a6", "Col14a1", "Col3a1", "Col1a1", "Col1a2", "Lox", "Loxl1", "Mmp2", "Mmp14", "Timp2", "Fn1"),
  `04_FAP_Myofibroblast_Contractile` = c("Acta2", "Postn", "Tagln", "Myl9", "Cthrc1", "Tnc", "Serpine1", "Ctgf", "Tgfb1", "Thbs4", "Adam12", "Lrrc15"),
  `05_FAP_Adipogenic_IMAT`           = c("Pparg", "Cebpa", "Adipoq", "Plin1", "Fabp4", "Lep", "Lpl", "Cd36", "Retn", "Cfd", "Dgat2", "Fasn"),
  `06_MuSC_Myogenesis`               = c("Pax7", "Myod1", "Myog", "Myf5", "Sdc4", "Sdc3", "Itga7", "Vcam1", "Calcr", "Hey1", "Heyl", "Notch3", "Cdh15"),
  `07_Endothelial_Vascular`          = c("Pecam1", "Cdh5", "Kdr", "Tek", "Vwf", "Flt1", "Emcn", "Tie1", "Esam", "Cldn5"),
  `08_Macrophage_Immune`             = c("Ptprc", "Cd68", "Adgre1", "Mrc1", "C1qa", "C1qb", "C1qc", "Csf1r", "Itgam", "Cd163", "Lyz2")
)

contrasts_mat <- rbind(
  OVXC_vs_SC    = c(0, 1, 0, 0),
  SE_vs_SC      = c(0, 0, 1, 0),
  OVXE_vs_OVXC  = c(0, 0, 1, 1),
  OVXE_vs_SC    = c(0, 1, 1, 1),
  Interaction   = c(0, 0, 0, 1)
)

X <- model.matrix(~ ovx * alcohol, data = ta_m)
dds <- DESeq(DESeqDataSetFromMatrix(countData = round(ta_c), colData = ta_m, design = ~ ovx * alcohol), quiet = TRUE)
dge <- calcNormFactors(DGEList(counts = ta_c))
vm  <- voom(dge, X, plot = FALSE)

norm_l2 <- log2(counts(dds, normalized = TRUE) + 1.0)
idx_list <- lapply(modules, function(gs) which(!is.na(sym) & sym %in% gs))

# Precompute DESeq2 animal-level module Z-scores (n = 12 rats)
mod_z_mat <- sapply(names(modules), function(mn) {
  gi <- idx_list[[mn]]
  subm <- norm_l2[gi, , drop = FALSE]
  zm <- t(scale(t(subm)))
  colMeans(zm, na.rm = TRUE)
})

comp_rows <- list()
for (cn in rownames(contrasts_mat)) {
  cvec <- contrasts_mat[cn, ]
  res_d <- results(dds, contrast = cvec, independentFiltering = FALSE)
  stat_d <- res_d$stat
  stat_d[!is.finite(stat_d)] <- 0

  # (D) Standard edgeR-TMM + limma-voom CAMERA (empirical inter.gene.cor = NA)
  cam_std <- camera(vm, index = idx_list, design = X, contrast = cvec, inter.gene.cor = NA, sort = FALSE)

  # (B) DESeq2-stat cameraPR (fixed inter.gene.cor = 0.01)
  cam_pr01 <- cameraPR(stat_d, index = idx_list, inter.gene.cor = 0.01, sort = FALSE)

  # (A) DESeq2-stat Wilcoxon/MWU (ignores inter-gene correlation, r = 0)
  mwu_p <- numeric(length(modules)); names(mwu_p) <- names(modules)
  mwu_dir <- character(length(modules)); names(mwu_dir) <- names(modules)
  for (mn in names(modules)) {
    gi <- idx_list[[mn]]
    in_s <- stat_d[gi]
    out_s <- stat_d[-gi]
    wt <- wilcox.test(in_s, out_s, exact = FALSE)
    mwu_p[mn] <- wt$p.value
    mwu_dir[mn] <- ifelse(mean(in_s) >= mean(out_s), "Up", "Down")
  }
  mwu_q <- p.adjust(mwu_p, "BH")

  # (C) DESeq2-norm Animal-Level Module Z-score 2x2 OLS (df = 8; respects real inter-gene corr!)
  z_est <- numeric(length(modules)); z_p <- numeric(length(modules))
  names(z_est) <- names(modules); names(z_p) <- names(modules)
  for (mn in names(modules)) {
    fit <- lm(mod_z_mat[, mn] ~ ovx * alcohol, data = ta_m)
    b <- coef(fit); V <- vcov(fit); df_r <- df.residual(fit)
    est <- sum(cvec * b)
    se  <- sqrt(as.numeric(t(cvec) %*% V %*% cvec))
    z_est[mn] <- est
    z_p[mn] <- 2 * pt(-abs(est / se), df = df_r)
  }
  z_q <- p.adjust(z_p, "BH")

  # Also count DESeq2 BH q<0.05 genes & nominal p<0.05 genes inside each module
  for (mn in names(modules)) {
    gi <- idx_list[[mn]]
    dq <- res_d$padj[gi]; dp <- res_d$pvalue[gi]; dl <- res_d$log2FoldChange[gi]
    n_q05_up <- sum(!is.na(dq) & dq < 0.05 & dl > 0)
    n_q05_dn <- sum(!is.na(dq) & dq < 0.05 & dl < 0)
    n_p05_up <- sum(!is.na(dp) & dp < 0.05 & dl > 0)
    n_p05_dn <- sum(!is.na(dp) & dp < 0.05 & dl < 0)

    r_emp <- cam_std[mn, "Correlation"]
    ng    <- cam_std[mn, "NGenes"]
    vif   <- 1 + (ng - 1) * max(r_emp, 0)

    comp_rows[[paste(cn, mn)]] <- data.frame(
      Contrast = cn, Module = mn, NGenes = ng,
      Mean_DESeq2_log2FC = mean(dl, na.rm = TRUE),
      DESeq2_Genes_q05_Up = n_q05_up, DESeq2_Genes_q05_Dn = n_q05_dn,
      DESeq2_Genes_p05_Up = n_p05_up, DESeq2_Genes_p05_Dn = n_p05_dn,
      # Method A: DESeq2 stat MWU (r=0)
      DESeq2_MWU_Dir = mwu_dir[mn], DESeq2_MWU_p = mwu_p[mn], DESeq2_MWU_q_m8 = mwu_q[mn],
      # Method B: DESeq2 stat cameraPR (r=0.01)
      DESeq2_cameraPR01_Dir = cam_pr01[mn, "Direction"], DESeq2_cameraPR01_p = cam_pr01[mn, "PValue"], DESeq2_cameraPR01_q_m8 = cam_pr01[mn, "FDR"],
      # Method C: DESeq2 Animal-level Module Z OLS (df=8)
      DESeq2_AnimalZ_Delta = z_est[mn], DESeq2_AnimalZ_p = z_p[mn], DESeq2_AnimalZ_q_m8 = z_q[mn],
      # Method D: edgeR-TMM + limma-voom CAMERA (empirical r)
      Emp_InterGene_r = r_emp, Variance_Inflation_VIF = vif,
      edgeR_voom_CAMERA_Dir = cam_std[mn, "Direction"], edgeR_voom_CAMERA_p = cam_std[mn, "PValue"], edgeR_voom_CAMERA_q_m8 = cam_std[mn, "FDR"],
      stringsAsFactors = FALSE
    )
  }
}

comp_df <- do.call(rbind, comp_rows)
write.csv(comp_df, file.path(tab_dir, "09_TA_DESeq2Only_vs_edgeR_CAMERA_Comparison.csv"), row.names = FALSE)

cat("\n=== TA (n = 12) MODULE METHOD COMPARISON: OVXE_vs_SC & OVXE_vs_OVXC ===\n")
sub_c <- comp_df[comp_df$Contrast %in% c("OVXE_vs_SC", "OVXE_vs_OVXC"), ]
print(sub_c[, c("Contrast", "Module", "Mean_DESeq2_log2FC", "DESeq2_Genes_q05_Up", "DESeq2_Genes_q05_Dn",
                "DESeq2_MWU_p", "DESeq2_MWU_q_m8", "DESeq2_cameraPR01_p", "DESeq2_cameraPR01_q_m8",
                "DESeq2_AnimalZ_p", "DESeq2_AnimalZ_q_m8", "Emp_InterGene_r", "Variance_Inflation_VIF",
                "edgeR_voom_CAMERA_p", "edgeR_voom_CAMERA_q_m8")], row.names = FALSE)

cat("\n=== ALL FOCUS GENES PASSING DESeq2 BH q < 0.05 IN TA (OVXE_vs_SC) ===\n")
eff_all <- read.csv(file.path(tab_dir, "02_TA_FAP_Niche_DESeq2_edgeR_2x2.csv"))
es_sig <- eff_all[eff_all$Contrast == "OVXE_vs_SC" & !is.na(eff_all$DESeq2_q) & eff_all$DESeq2_q < 0.05, ]
print(es_sig[order(es_sig$DESeq2_q), c("Gene", "Category", "baseMean", "DESeq2_log2FC", "DESeq2_p", "DESeq2_q", "edgeR_log2FC", "edgeR_p", "edgeR_q")], row.names = FALSE)

cat("\n=== ALL FOCUS GENES PASSING DESeq2 NOMINAL p < 0.05 IN TA (OVXE_vs_SC) ===\n")
es_p <- eff_all[eff_all$Contrast == "OVXE_vs_SC" & !is.na(eff_all$DESeq2_p) & eff_all$DESeq2_p < 0.05, ]
print(es_p[order(es_p$DESeq2_p), c("Gene", "Category", "baseMean", "DESeq2_log2FC", "DESeq2_p", "DESeq2_q", "edgeR_p", "edgeR_q")], row.names = FALSE)
