suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
})

# ==============================================================================
# 01_ta_fap_tierA_camera_and_ratios.R
# Tier A Skeletal-Muscle FAP & Niche State Audit (Macrogen TA n = 12, 2x2 factorial)
# - Standard limma-voom + camera(inter.gene.cor = NA) across 8 pre-specified modules
# - DESeq2 (primary, independentFiltering = FALSE) + edgeR QL (sensitivity) + 95% Wald CIs
# - Denominator-free per-FAP state ratios:
#     (a) log2((Gene_norm + 1) / (Pdgfra_norm + 1)) ~ ovx * alcohol (df = 8, BH across m=20)
#     (b) Sensitivity normalized to 3-gene Pan-FAP geometric mean (Pdgfra, Cd34, Dcn)
# - Descriptive cross-muscle R21FNQ0722 (n = 1/grp) check across 5 hindlimb muscles
#   (zero-batch OVXE vs OVXC + OVXE vs SC; 0/0 reads strictly NA, never 0.0)
# ==============================================================================

root <- "D:/HN00222960"
out_dir <- file.path(root, "outputs", "TA_FAP_TierA_StateAudit_2026-12-10")
tab_dir <- file.path(out_dir, "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

mac_dir <- file.path(root, "outputs", "DryLab_Complete_2026-11-18", "de_qc")
r21_fp  <- file.path(root, "outputs", "R21FNQ0722_40Tissue_Alignment_Quant_SNP_2026-12-01",
                     "quantification", "R21FNQ0722_40samples_Raw_Counts.tsv")

annotation <- read.csv(file.path(mac_dir, "inputs", "gene_annotation.csv"), stringsAsFactors = FALSE)
rna48 <- read.csv(gzfile(file.path(mac_dir, "inputs", "raw_counts_all48.csv.gz")),
                  row.names = 1, check.names = FALSE)
m48 <- read.csv(file.path(mac_dir, "metadata", "all48_metadata.csv"), stringsAsFactors = FALSE)

ta_m <- m48[m48$Tissue == "TA", , drop = FALSE]
rownames(ta_m) <- ta_m$sample
ta_m$ovx <- factor(ta_m$ovx, levels = c("Sham", "OVX"))
ta_m$alcohol <- factor(ta_m$alcohol, levels = c("Control", "Alcohol"))

# Verify unique Genetic_Rat_ID in TA (confirm 12 unique biological rats!)
stopifnot(length(unique(ta_m$Genetic_Rat_ID)) == 12L)

ta_c <- as.matrix(rna48[, ta_m$sample, drop = FALSE])
ta_c <- ta_c[rowSums(ta_c) >= 10, , drop = FALSE]
sym <- annotation$Gene_Symbol[match(rownames(ta_c), annotation$Gene_ID)]

# 8 pre-specified TA cellular & FAP-substate modules (verified rat symbols)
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

extra_genes <- c("Il33", "Wisp1", "Gdf10", "Dkk3", "Fst", "Igf1", "Bmp4", "Cdkn1a", "Cdkn2a",
                 "Il6", "Ccl2", "Wnt5a", "Wnt5b", "Col15a1", "Pdgfrb", "Comp", "Timp1", "Fbn1",
                 "Myh4", "Myh1", "Myh2", "Myh7", "Acta1", "Des")
all_focus <- unique(c(unlist(modules), extra_genes))

gene_cat <- setNames(rep("09_Niche_Paracrine_Other", length(all_focus)), all_focus)
for (mn in rev(names(modules))) gene_cat[modules[[mn]]] <- mn

contrasts_mat <- rbind(
  OVXC_vs_SC    = c(0, 1, 0, 0),
  SE_vs_SC      = c(0, 0, 1, 0),
  OVXE_vs_OVXC  = c(0, 0, 1, 1),
  OVXE_vs_SC    = c(0, 1, 1, 1),
  Interaction   = c(0, 0, 0, 1)
)
groups_order <- c("SC", "SE", "OVXC", "OVXE")

X <- model.matrix(~ ovx * alcohol, data = ta_m)
dds <- DESeq(DESeqDataSetFromMatrix(countData = round(ta_c), colData = ta_m, design = ~ ovx * alcohol), quiet = TRUE)
dge <- calcNormFactors(DGEList(counts = ta_c))
dge <- estimateDisp(dge, X, robust = TRUE)
qlf <- glmQLFit(dge, X, robust = TRUE)
vm  <- voom(dge, X, plot = FALSE)

norm_cts <- counts(dds, normalized = TRUE)
sel <- !is.na(sym) & sym %in% all_focus

# 1. Global method sensitivity + focus gene effects
sens_list <- list()
eff_list <- list()
for (cn in rownames(contrasts_mat)) {
  cvec <- contrasts_mat[cn, ]
  res_d <- results(dds, contrast = cvec, independentFiltering = FALSE)
  res_e <- glmQLFTest(qlf, contrast = cvec)$table
  eq <- p.adjust(res_e$PValue, "BH")
  d_sig <- !is.na(res_d$padj) & res_d$padj < 0.05
  e_sig <- !is.na(eq) & eq < 0.05
  sens_list[[cn]] <- data.frame(
    Tissue = "TA_n12", Contrast = cn, n_SC = 3, n_SE = 3, n_OVXC = 3, n_OVXE = 3,
    Residual_df = nrow(X) - qr(X)$rank, Genes_Tested = nrow(ta_c),
    DESeq2_q05 = sum(d_sig), DESeq2_Up = sum(d_sig & res_d$log2FoldChange > 0),
    DESeq2_Down = sum(d_sig & res_d$log2FoldChange < 0),
    edgeR_q05 = sum(e_sig), Joint_q05 = sum(d_sig & e_sig),
    log2FC_Spearman = cor(res_d$log2FoldChange, res_e$logFC, method = "spearman", use = "complete.obs"),
    stringsAsFactors = FALSE
  )
  eff_list[[cn]] <- data.frame(
    Tissue = "TA_n12", Contrast = cn, Gene_ID = rownames(ta_c)[sel], Gene = sym[sel],
    Category = unname(gene_cat[sym[sel]]), baseMean = res_d$baseMean[sel],
    LowCount_Flag = res_d$baseMean[sel] < 20,
    DESeq2_log2FC = res_d$log2FoldChange[sel], DESeq2_lfcSE = res_d$lfcSE[sel],
    Wald_CI95_low = res_d$log2FoldChange[sel] - qnorm(0.975) * res_d$lfcSE[sel],
    Wald_CI95_high = res_d$log2FoldChange[sel] + qnorm(0.975) * res_d$lfcSE[sel],
    DESeq2_p = res_d$pvalue[sel], DESeq2_q = res_d$padj[sel],
    edgeR_log2FC = res_e$logFC[sel], edgeR_p = res_e$PValue[sel], edgeR_q = eq[sel],
    stringsAsFactors = FALSE
  )
}
sens_df <- do.call(rbind, sens_list)
eff_df  <- do.call(rbind, eff_list)

# 2. Standard limma-voom + camera(inter.gene.cor = NA) across 8 pre-specified modules x 5 contrasts
idx_list <- lapply(modules, function(gs) which(!is.na(sym) & sym %in% gs))
cam_list <- lapply(rownames(contrasts_mat), function(cn) {
  cvec <- contrasts_mat[cn, ]
  rc <- camera(vm, index = idx_list, design = X, contrast = cvec, inter.gene.cor = NA, sort = FALSE)
  rd <- results(dds, contrast = cvec, independentFiltering = FALSE)
  mlfc <- sapply(names(modules), function(mn) mean(rd$log2FoldChange[idx_list[[mn]]], na.rm = TRUE))
  medl <- sapply(names(modules), function(mn) median(rd$log2FoldChange[idx_list[[mn]]], na.rm = TRUE))
  data.frame(
    Tissue = "TA_n12", Contrast = cn, Module = rownames(rc), NGenes = rc$NGenes,
    Correlation = rc$Correlation, Direction = rc$Direction, PValue = rc$PValue,
    BH_q_WithinContrast_m8 = rc$FDR,
    Signed_NegLog10P = ifelse(rc$Direction == "Up", 1, -1) * (-log10(pmax(rc$PValue, 1e-300))),
    Mean_DESeq2_log2FC = unname(mlfc[rownames(rc)]),
    Median_DESeq2_log2FC = unname(medl[rownames(rc)]),
    stringsAsFactors = FALSE
  )
})
cam_df <- do.call(rbind, cam_list)
cam_df$BH_q_All5Contrasts_m40 <- p.adjust(cam_df$PValue, "BH")

# 3. Individual-animal normalized counts & module Z-scores
anim_df <- do.call(rbind, lapply(seq_len(ncol(ta_c)), function(j) {
  data.frame(
    Sample = colnames(ta_c)[j], Genetic_Rat_ID = ta_m$Genetic_Rat_ID[j], Group = ta_m$group[j],
    Gene_ID = rownames(ta_c)[sel], Gene = sym[sel], Category = unname(gene_cat[sym[sel]]),
    RawCount = as.numeric(ta_c[sel, j]), NormalizedCount = as.numeric(norm_cts[sel, j]),
    Log2Norm1 = log2(as.numeric(norm_cts[sel, j]) + 1.0),
    stringsAsFactors = FALSE
  )
}))

l2_all <- log2(norm_cts + 1.0)
modz_df <- do.call(rbind, lapply(names(modules), function(mn) {
  gi <- idx_list[[mn]]
  subm <- l2_all[gi, , drop = FALSE]
  rsd <- apply(subm, 1, sd)
  kv <- is.finite(rsd) & rsd > 1e-8
  zm <- t(scale(t(subm[kv, , drop = FALSE])))
  data.frame(
    Module = mn, N_Genes = sum(kv), Sample = colnames(ta_c),
    Genetic_Rat_ID = ta_m$Genetic_Rat_ID, Group = ta_m$group,
    Module_Z = as.numeric(colMeans(zm, na.rm = TRUE)),
    stringsAsFactors = FALSE
  )
}))

# 4. Denominator-free Per-FAP State-Ratio 2x2 Linear Models (df = 8)
#    Cancels out myofiber atrophy RNA denominator shift!
#    Primary denominator: log2(Pdgfra_norm + 1)
#    Sensitivity denominator: mean(log2(Pdgfra+1), log2(Cd34+1), log2(Dcn+1))
get_gene_vec <- function(g) {
  i <- which(sym == g)[1]
  as.numeric(l2_all[i, ])
}
denom_pdgfra <- get_gene_vec("Pdgfra")
denom_pan3   <- (get_gene_vec("Pdgfra") + get_gene_vec("Cd34") + get_gene_vec("Dcn")) / 3.0

ratio_genes <- c(
  "Sfrp2", "Sfrp4", "Fap", "Col6a6", "Col14a1", "Col3a1", "Col1a1", "Lox",
  "Dpp4", "Pi16", "Cxcl14", "Osr1",
  "Acta2", "Postn", "Cthrc1", "Tgfb1",
  "Pparg", "Plin1", "Adipoq",
  "Il33"
) # exactly m = 20 pre-specified FAP-state ratio genes

fit_ratio_family <- function(denom_vec, denom_label) {
  rows <- list()
  for (g in ratio_genes) {
    y_rat <- get_gene_vec(g) - denom_vec
    fit <- lm(y_rat ~ ovx * alcohol, data = ta_m)
    b <- coef(fit)
    V <- vcov(fit)
    df_res <- df.residual(fit)
    for (cn in rownames(contrasts_mat)) {
      cvec <- contrasts_mat[cn, ]
      est <- sum(cvec * b)
      se  <- sqrt(as.numeric(t(cvec) %*% V %*% cvec))
      tval <- est / se
      pval <- 2 * pt(-abs(tval), df = df_res)
      ci_lo <- est - qt(0.975, df = df_res) * se
      ci_hi <- est + qt(0.975, df = df_res) * se
      rows[[paste(g, cn)]] <- data.frame(
        Denominator = denom_label, Contrast = cn, Gene = g, Category = unname(gene_cat[g]),
        Delta_Log2Ratio = est, SE = se, CI95_low = ci_lo, CI95_high = ci_hi,
        t_stat = tval, df = df_res, PValue = pval, stringsAsFactors = FALSE
      )
    }
  }
  df <- do.call(rbind, rows)
  df$BH_q_WithinContrast_m20 <- NA_real_
  for (cn in rownames(contrasts_mat)) {
    w <- df$Contrast == cn
    df$BH_q_WithinContrast_m20[w] <- p.adjust(df$PValue[w], "BH")
  }
  df$BH_q_All5Contrasts_m100 <- p.adjust(df$PValue, "BH")
  df
}

rat_pdgfra <- fit_ratio_family(denom_pdgfra, "Pdgfra")
rat_pan3   <- fit_ratio_family(denom_pan3, "PanFAP3_Pdgfra_Cd34_Dcn")
ratios_all <- rbind(rat_pdgfra, rat_pan3)

# Export individual-animal per-FAP ratios for plotting
rat_anim_df <- do.call(rbind, lapply(c("Sfrp2", "Sfrp4", "Fap", "Col6a6", "Col14a1", "Dpp4", "Postn", "Pparg"), function(g) {
  data.frame(
    Gene = g, Sample = colnames(ta_c), Group = ta_m$group,
    Log2_Gene_over_Pdgfra = get_gene_vec(g) - denom_pdgfra,
    Log2_Gene_over_Pan3   = get_gene_vec(g) - denom_pan3,
    stringsAsFactors = FALSE
  )
}))

# 5. Descriptive Cross-Muscle R21FNQ0722 (n = 1/grp; 0/0 -> NA)
r21 <- read.delim(r21_fp, check.names = FALSE, stringsAsFactors = FALSE)
r21_nuc <- r21[r21$GTF_Chrom != "chrM" & r21$gene_biotype == "protein_coding", , drop = FALSE]
muscles <- c("Soleus", "EDL", "TA", "Femoral", "Gastroc")
r21_keys <- c("Pdgfra", "Cd34", "Dcn", "Osr1", "Dpp4", "Pi16", "Sfrp2", "Sfrp4", "Fap",
              "Col6a6", "Col14a1", "Col3a1", "Col1a1", "Postn", "Acta2", "Pparg", "Plin1",
              "Pax7", "Myod1", "Sdc4", "Notch3", "Il33")

deseq_norm_mat <- function(mat) {
  mat <- as.matrix(mat)
  pos <- apply(mat, 1, function(r) all(r > 0))
  gm <- exp(rowMeans(log(mat[pos, , drop = FALSE])))
  sf <- apply(mat[pos, , drop = FALSE] / gm, 2, median)
  sweep(mat, 2, sf, "/")
}

r21_rows <- list()
for (m in muscles) {
  cols <- c(paste0("SC_390_", m), paste0("OVXC_401_", m), paste0("OVXE_399_", m))
  rmat <- as.matrix(r21_nuc[, cols, drop = FALSE])
  rownames(rmat) <- as.character(r21_nuc$Gene_ID)
  l2m <- log2(deseq_norm_mat(rmat) + 1.0)
  sel_r <- which(r21_nuc$Gene_Symbol %in% r21_keys)
  for (i in sel_r) {
    gid <- as.character(r21_nuc$Gene_ID[i])
    gs  <- r21_nuc$Gene_Symbol[i]
    rc_sc <- rmat[gid, cols[1]]; rc_oc <- rmat[gid, cols[2]]; rc_oe <- rmat[gid, cols[3]]
    lfc_eo <- if (rc_oe == 0 && rc_oc == 0) NA_real_ else as.numeric(l2m[gid, cols[3]] - l2m[gid, cols[2]])
    lfc_es <- if (rc_oe == 0 && rc_sc == 0) NA_real_ else as.numeric(l2m[gid, cols[3]] - l2m[gid, cols[1]])
    r21_rows[[paste(m, gid)]] <- data.frame(
      Muscle = m, Gene = gs, Category = unname(gene_cat[gs]),
      SC_raw = rc_sc, OVXC_raw = rc_oc, OVXE_raw = rc_oe,
      OVXE_vs_OVXC_ZeroBatch_log2FC = lfc_eo,
      OVXE_vs_SC_log2FC = lfc_es,
      Note = ifelse(m == "Gastroc", "SC_Gastroc extraction block flag; prefer ZeroBatch OVXE/OVXC", "n=1/grp descriptive"),
      stringsAsFactors = FALSE
    )
  }
}
r21_df <- do.call(rbind, r21_rows)

# Save all tables
write.csv(cam_df,      file.path(tab_dir, "01_TA_8Modules_limma_CAMERA_2x2.csv"), row.names = FALSE, na = "")
write.csv(eff_df,      file.path(tab_dir, "02_TA_FAP_Niche_DESeq2_edgeR_2x2.csv"), row.names = FALSE, na = "")
write.csv(ratios_all,  file.path(tab_dir, "03_TA_PerFAP_DenominatorFree_StateRatios_2x2.csv"), row.names = FALSE, na = "")
write.csv(anim_df,     file.path(tab_dir, "04_TA_IndividualAnimal_NormCounts.csv"), row.names = FALSE, na = "")
write.csv(modz_df,     file.path(tab_dir, "05_TA_IndividualAnimal_ModuleZScores.csv"), row.names = FALSE, na = "")
write.csv(rat_anim_df, file.path(tab_dir, "06_TA_IndividualAnimal_PerFAP_Ratios.csv"), row.names = FALSE, na = "")
write.csv(sens_df,     file.path(tab_dir, "07_TA_Global_MethodSensitivity.csv"), row.names = FALSE, na = "")
write.csv(r21_df,      file.path(tab_dir, "08_R21_FiveMuscles_FAP_Descriptive_n1.csv"), row.names = FALSE, na = "")

cat("\n=== TA (n = 12) METHOD SENSITIVITY ===\n")
print(sens_df, row.names = FALSE)

cat("\n=== TA (n = 12) 8-MODULE limma-voom CAMERA (ALL 5 CONTRASTS) ===\n")
print(cam_df[, c("Contrast", "Module", "NGenes", "Correlation", "Direction", "PValue", "BH_q_WithinContrast_m8", "BH_q_All5Contrasts_m40", "Mean_DESeq2_log2FC")], row.names = FALSE)

cat("\n=== TA (n = 12) PER-FAP STATE RATIOS (log2[Gene / Pdgfra], BH m=20) ===\n")
r_show <- rat_pdgfra[rat_pdgfra$Contrast %in% c("OVXC_vs_SC", "SE_vs_SC", "OVXE_vs_OVXC", "OVXE_vs_SC", "Interaction") &
                     rat_pdgfra$PValue < 0.05, ]
print(r_show[order(r_show$Contrast, r_show$PValue), c("Contrast", "Gene", "Delta_Log2Ratio", "CI95_low", "CI95_high", "PValue", "BH_q_WithinContrast_m20")], row.names = FALSE)

cat("\n=== TA (n = 12) KEY FAP/MuSC GENES (DESeq2 BH q < 0.05 in any contrast) ===\n")
sig_g <- unique(eff_df$Gene[!is.na(eff_df$DESeq2_q) & eff_df$DESeq2_q < 0.05])
print(eff_df[eff_df$Gene %in% sig_g & eff_df$Contrast %in% c("OVXC_vs_SC", "SE_vs_SC", "OVXE_vs_OVXC", "OVXE_vs_SC", "Interaction"),
             c("Gene", "Category", "Contrast", "baseMean", "DESeq2_log2FC", "DESeq2_p", "DESeq2_q", "edgeR_p", "edgeR_q")], row.names = FALSE)
