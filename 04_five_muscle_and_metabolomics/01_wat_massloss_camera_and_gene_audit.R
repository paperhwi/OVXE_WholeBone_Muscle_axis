suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
})

# ==============================================================================
# 01_wat_massloss_camera_and_gene_audit.R
# Forensic-audited 2x2 factorial mechanism analysis of OVXE WAT mass loss
# - Primary replicated cohort: clean Macrogen vWAT n = 8 (SC=3, SE=1, OVXC=2, OVXE=2)
# - Sensitivity cohort: vWAT n = 9 retaining SNP-mismatched 5F2-27 (sensitivity only)
# - Lipid-redistribution companion: Macrogen Liver n = 12 libraries & n = 11 unique rats
#   (summing technical duplicate pair Liver-7 + Liver-8 from Rat_OVXC_01)
# - Descriptive multi-depot context: R21FNQ0722 clean iWAT (n=1), BAT (n=1), Fat (n=1)
# - Statistical engines: DESeq2 (primary, independentFiltering=FALSE) + edgeR QL (sensitivity)
#   + standard limma-voom camera(inter.gene.cor = NA) across 8 pre-specified modules
# ==============================================================================

root <- "D:/HN00222960"
out_dir <- file.path(root, "outputs", "WAT_MassLoss_Mechanism_Analysis_2026-12-09")
tab_dir <- file.path(out_dir, "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

mac_dir <- file.path(root, "outputs", "DryLab_Complete_2026-11-18", "de_qc")
fat_dir <- file.path(root, "outputs", "Fat_Rerun_and_Marrow_PC1_Model_2026-10-28")
r21_fp  <- file.path(root, "outputs", "R21FNQ0722_40Tissue_Alignment_Quant_SNP_2026-12-01",
                     "quantification", "R21FNQ0722_40samples_Raw_Counts.tsv")

annotation <- read.csv(file.path(mac_dir, "inputs", "gene_annotation.csv"), stringsAsFactors = FALSE)
rna48 <- read.csv(gzfile(file.path(mac_dir, "inputs", "raw_counts_all48.csv.gz")),
                  row.names = 1, check.names = FALSE)
m48 <- read.csv(file.path(mac_dir, "metadata", "all48_metadata.csv"), stringsAsFactors = FALSE)
fat <- as.matrix(read.csv(file.path(fat_dir, "counts_fat.csv"), row.names = 1, check.names = FALSE))
fat_m <- read.csv(file.path(fat_dir, "meta_fat.csv"), row.names = 1, stringsAsFactors = FALSE)

# 8 pre-specified WAT mass-regulation modules (exact verified rat symbols)
modules <- list(
  `01_DeNovo_Lipogenesis`       = c("Fasn", "Acaca", "Acly", "Scd", "Scd2", "Elovl6", "Me1", "G6pd",
                                    "Pgd", "Srebf1", "Mlxipl", "Thrsp", "Gpat3", "Dgat1", "Dgat2", "Lpin1"),
  `02_Lipolysis_LPL_Blockade`   = c("Pnpla2", "Lipe", "Mgll", "Abhd5", "Adrb3", "Adrb2", "Prkaca",
                                    "Prkacb", "Fabp4", "Aqp7", "Angptl4", "Pdk4"),
  `03_Glucocorticoid_Catabolic` = c("Fkbp5", "Tsc22d3", "Zbtb16", "Klf15", "Ddit4", "Foxo1", "Foxo3",
                                    "Sgk1", "Per1", "Hsd11b1", "Agt", "Cebpd", "Pck1", "Gpd1"),
  `04_Adipocyte_Identity`       = c("Pparg", "Cebpa", "Cebpb", "Adipoq", "Lep", "Plin1", "Fabp4",
                                    "Lpl", "Cd36", "Slc2a4", "Cfd", "Plin4"),
  `05_Insulin_Signaling`        = c("Insr", "Irs1", "Irs2", "Pik3ca", "Pik3r1", "Akt1", "Akt2",
                                    "Pde3b", "Slc2a4", "Tbc1d4"),
  `06_ECM_Expansion_Constraint` = c("Mfap4", "Serpine2", "Ctgf", "Col1a1", "Col1a2", "Col3a1", "Col6a1",
                                    "Col6a2", "Col6a3", "Lox", "Loxl1", "Lama3", "Aebp1", "Mmp2",
                                    "Mmp14", "Timp1", "Fn1", "Serpine1"),
  `07_Apoptosis_CellDeath`      = c("Casp3", "Casp8", "Casp9", "Bax", "Bak1", "Bid", "Bbc3", "Pmaip1",
                                    "Bcl2", "Bcl2l1", "Mcl1", "Fas", "Tnfrsf1a", "Tp53"),
  `08_Lipid_Uptake_and_FAO`     = c("Lpl", "Cd36", "Vldlr", "Slc27a1", "Lipg", "Slc22a5", "Cpt1a",
                                    "Cpt1b", "Cpt2", "Acadvl", "Acadl", "Hadha", "Hadhb", "Ppara")
)

extra_genes <- c("G0s2", "Hilpda", "Nr3c1", "Retn", "Postn", "Tgfb1", "Ucp1", "Dio2", "Cidea",
                 "Prdm16", "Ppargc1a", "Acox1", "Esr1", "Fgf21", "Gdf15", "Il6", "Tnf", "Ccl2",
                 "Adgre1", "Cd68", "Mrc1", "Mki67", "Top2a", "Mttp", "Apob", "Acacb", "Agpat2",
                 "Pdgfra", "Sfrp2", "Gpt", "Alb")

all_focus_genes <- unique(c(unlist(modules), extra_genes))

# Map each gene to its primary biological category for clean tables & plots
gene_cat_map <- setNames(rep("Other_Context", length(all_focus_genes)), all_focus_genes)
for (m_name in rev(names(modules))) {
  gene_cat_map[modules[[m_name]]] <- m_name
}
gene_cat_map[c("G0s2", "Hilpda")] <- "02_Lipolysis_LPL_Blockade"
gene_cat_map[c("Nr3c1")] <- "03_Glucocorticoid_Catabolic"
gene_cat_map[c("Retn")] <- "04_Adipocyte_Identity"
gene_cat_map[c("Postn", "Tgfb1")] <- "06_ECM_Expansion_Constraint"
gene_cat_map[c("Ucp1", "Dio2", "Cidea", "Prdm16", "Ppargc1a", "Acox1")] <- "09_Thermogenesis_Browning"
gene_cat_map[c("Esr1", "Fgf21", "Gdf15", "Il6", "Tnf", "Ccl2", "Adgre1", "Cd68", "Mrc1", "Mki67", "Top2a")] <- "10_Hormone_Inflam_Prolif"
gene_cat_map[c("Mttp", "Apob", "Gpt", "Alb")] <- "11_Liver_Secretion_Injury"

# 2x2 factorial contrasts (matching redo_rna_and_camera.R parameterization: ~ovx * alcohol)
# Model matrix columns: (Intercept), ovxOVX, alcoholAlcohol, ovxOVX:alcoholAlcohol
contrasts_mat <- rbind(
  OVXC_vs_SC    = c(0, 1, 0, 0),
  SE_vs_SC      = c(0, 0, 1, 0),
  OVXE_vs_OVXC  = c(0, 0, 1, 1),
  OVXE_vs_SC    = c(0, 1, 1, 1),
  Interaction   = c(0, 0, 0, 1)
)
groups_order <- c("SC", "SE", "OVXC", "OVXE")

fit_cohort <- function(label, counts_mat, meta_df, focus_genes, run_camera = FALSE) {
  stopifnot(identical(colnames(counts_mat), rownames(meta_df)))
  meta_df$ovx <- factor(meta_df$ovx, levels = c("Sham", "OVX"))
  meta_df$alcohol <- factor(meta_df$alcohol, levels = c("Control", "Alcohol"))

  # Filter low-count genes identically to canonical Statistical_Revision_2026-12-09
  counts_mat <- counts_mat[rowSums(counts_mat) >= 10, , drop = FALSE]
  design_mat <- model.matrix(~ ovx * alcohol, data = meta_df)

  dds <- DESeq(DESeqDataSetFromMatrix(countData = round(counts_mat),
                                      colData = meta_df,
                                      design = ~ ovx * alcohol), quiet = TRUE)
  dge <- calcNormFactors(DGEList(counts = counts_mat))
  dge <- estimateDisp(dge, design_mat, robust = TRUE)
  qlf <- glmQLFit(dge, design_mat, robust = TRUE)

  sym <- annotation$Gene_Symbol[match(rownames(counts_mat), annotation$Gene_ID)]
  sel <- !is.na(sym) & sym %in% focus_genes
  norm_cts <- counts(dds, normalized = TRUE)
  totals <- tabulate(match(meta_df$group, groups_order), nbins = 4)

  # Individual-animal normalized counts for focus genes
  animal_df <- do.call(rbind, lapply(seq_len(ncol(counts_mat)), function(j) {
    data.frame(
      Cohort = label,
      Sample = colnames(counts_mat)[j],
      Group = meta_df$group[j],
      Gene_ID = rownames(counts_mat)[sel],
      Gene = sym[sel],
      Category = unname(gene_cat_map[sym[sel]]),
      RawCount = as.numeric(counts_mat[sel, j]),
      NormalizedCount = as.numeric(norm_cts[sel, j]),
      Log2Norm1 = log2(as.numeric(norm_cts[sel, j]) + 1.0),
      stringsAsFactors = FALSE
    )
  }))

  # Individual-animal module Z-scores (mean standardized log2(norm+1) across expressed module genes)
  l2_all <- log2(norm_cts + 1.0)
  mod_score_rows <- list()
  for (m_name in names(modules)) {
    g_idx <- which(!is.na(sym) & sym %in% modules[[m_name]])
    if (length(g_idx) > 0) {
      sub_mat <- l2_all[g_idx, , drop = FALSE]
      row_sd <- apply(sub_mat, 1, sd)
      keep_v <- is.finite(row_sd) & row_sd > 1e-8
      if (sum(keep_v) > 0) {
        z_mat <- t(scale(t(sub_mat[keep_v, , drop = FALSE])))
        sc_vec <- colMeans(z_mat, na.rm = TRUE)
        mod_score_rows[[m_name]] <- data.frame(
          Cohort = label,
          Module = m_name,
          N_Genes_Used = sum(keep_v),
          Sample = colnames(counts_mat),
          Group = meta_df$group,
          Module_Z = as.numeric(sc_vec),
          stringsAsFactors = FALSE
        )
      }
    }
  }
  mod_scores_df <- do.call(rbind, mod_score_rows)

  # Run DESeq2 + edgeR QL across all 5 contrasts
  sens_list <- list()
  eff_list <- list()
  for (cn in rownames(contrasts_mat)) {
    cvec <- contrasts_mat[cn, ]
    res_d <- results(dds, contrast = cvec, independentFiltering = FALSE)
    res_e <- glmQLFTest(qlf, contrast = cvec)$table
    eq <- p.adjust(res_e$PValue, method = "BH")

    d_sig <- !is.na(res_d$padj) & res_d$padj < 0.05
    e_sig <- !is.na(eq) & eq < 0.05

    sens_list[[cn]] <- data.frame(
      Cohort = label,
      Contrast = cn,
      n_SC = totals[1], n_SE = totals[2], n_OVXC = totals[3], n_OVXE = totals[4],
      Residual_df = nrow(design_mat) - qr(design_mat)$rank,
      Genes_Tested = nrow(counts_mat),
      DESeq2_q05 = sum(d_sig),
      DESeq2_Up = sum(d_sig & res_d$log2FoldChange > 0),
      DESeq2_Down = sum(d_sig & res_d$log2FoldChange < 0),
      edgeR_q05 = sum(e_sig),
      Joint_q05 = sum(d_sig & e_sig),
      log2FC_Spearman = cor(res_d$log2FoldChange, res_e$logFC, method = "spearman", use = "complete.obs"),
      stringsAsFactors = FALSE
    )

    eff_list[[cn]] <- data.frame(
      Cohort = label,
      Contrast = cn,
      Gene_ID = rownames(counts_mat)[sel],
      Gene = sym[sel],
      Category = unname(gene_cat_map[sym[sel]]),
      baseMean = res_d$baseMean[sel],
      LowCount_Flag = res_d$baseMean[sel] < 20,
      DESeq2_log2FC = res_d$log2FoldChange[sel],
      DESeq2_lfcSE = res_d$lfcSE[sel],
      Wald_CI95_low = res_d$log2FoldChange[sel] - qnorm(0.975) * res_d$lfcSE[sel],
      Wald_CI95_high = res_d$log2FoldChange[sel] + qnorm(0.975) * res_d$lfcSE[sel],
      DESeq2_p = res_d$pvalue[sel],
      DESeq2_q = res_d$padj[sel],
      edgeR_log2FC = res_e$logFC[sel],
      edgeR_p = res_e$PValue[sel],
      edgeR_q = eq[sel],
      stringsAsFactors = FALSE
    )
  }

  # Run standard limma-voom + camera(inter.gene.cor = NA) across 8 pre-specified modules
  cam_df <- NULL
  if (run_camera) {
    vm <- voom(dge, design_mat, plot = FALSE)
    idx_list <- lapply(modules, function(gs) which(!is.na(sym) & sym %in% gs))
    cam_list <- lapply(rownames(contrasts_mat), function(cn) {
      cvec <- contrasts_mat[cn, ]
      res_c <- camera(vm, index = idx_list, design = design_mat, contrast = cvec,
                      inter.gene.cor = NA, sort = FALSE)
      # Also extract mean log2FC of module genes from DESeq2 for clear effect-size context
      res_d <- results(dds, contrast = cvec, independentFiltering = FALSE)
      mean_lfc <- sapply(names(modules), function(m_name) {
        gi <- idx_list[[m_name]]
        mean(res_d$log2FoldChange[gi], na.rm = TRUE)
      })
      median_lfc <- sapply(names(modules), function(m_name) {
        gi <- idx_list[[m_name]]
        median(res_d$log2FoldChange[gi], na.rm = TRUE)
      })
      data.frame(
        Cohort = label,
        Contrast = cn,
        Module = rownames(res_c),
        NGenes = res_c$NGenes,
        Correlation = res_c$Correlation,
        Direction = res_c$Direction,
        PValue = res_c$PValue,
        BH_q_WithinContrast_m8 = res_c$FDR,
        Signed_NegLog10P = ifelse(res_c$Direction == "Up", 1, -1) * (-log10(pmax(res_c$PValue, 1e-300))),
        Mean_DESeq2_log2FC = unname(mean_lfc[rownames(res_c)]),
        Median_DESeq2_log2FC = unname(median_lfc[rownames(res_c)]),
        stringsAsFactors = FALSE
      )
    })
    cam_df <- do.call(rbind, cam_list)
    cam_df$BH_q_All5Contrasts_m40 <- p.adjust(cam_df$PValue, method = "BH")
  }

  list(
    sensitivity = do.call(rbind, sens_list),
    effects = do.call(rbind, eff_list),
    animals = animal_df,
    module_scores = mod_scores_df,
    camera = cam_df
  )
}

# 1. Clean vWAT n = 8 (Primary) & vWAT n = 9 (SNP-mismatch sensitivity only)
exclude_qc <- c("5F2-24", "5F2-211", "5F2-26")
mask_n8 <- !rownames(fat_m) %in% c(exclude_qc, "5F2-27")
mask_n9 <- !rownames(fat_m) %in% exclude_qc

fit_v8 <- fit_cohort("vWAT_n8", fat[, mask_n8, drop = FALSE], fat_m[mask_n8, , drop = FALSE],
                     all_focus_genes, run_camera = TRUE)
fit_v9 <- fit_cohort("vWAT_n9_ID_sensitivity", fat[, mask_n9, drop = FALSE], fat_m[mask_n9, , drop = FALSE],
                     all_focus_genes, run_camera = TRUE)

# 2. Macrogen Liver companion: n = 12 libraries & n = 11 unique rats (summing Liver-7 + Liver-8 = Rat_OVXC_01)
liv_m12 <- m48[m48$Tissue == "Liver", , drop = FALSE]
rownames(liv_m12) <- liv_m12$sample
liv_c12 <- as.matrix(rna48[, liv_m12$sample, drop = FALSE])
fit_liv12 <- fit_cohort("Liver_n12_libs", liv_c12, liv_m12[, c("group", "ovx", "alcohol")],
                        all_focus_genes, run_camera = TRUE)

# Deduplicate Rat_OVXC_01 (Liver-7 + Liver-8) by summing raw counts into one biological animal unit
liv_c11_list <- list()
liv_m11_rows <- list()
for (rid in unique(liv_m12$Genetic_Rat_ID)) {
  sub_m <- liv_m12[liv_m12$Genetic_Rat_ID == rid, , drop = FALSE]
  if (nrow(sub_m) == 1) {
    liv_c11_list[[rid]] <- liv_c12[, sub_m$sample[1]]
  } else {
    liv_c11_list[[rid]] <- rowSums(liv_c12[, sub_m$sample, drop = FALSE])
  }
  liv_m11_rows[[rid]] <- data.frame(
    group = sub_m$group[1],
    ovx = sub_m$ovx[1],
    alcohol = sub_m$alcohol[1],
    row.names = rid,
    stringsAsFactors = FALSE
  )
}
liv_c11 <- do.call(cbind, liv_c11_list)
liv_m11 <- do.call(rbind, liv_m11_rows)
fit_liv11 <- fit_cohort("Liver_n11_unique_rats", liv_c11, liv_m11, all_focus_genes, run_camera = TRUE)

# 3. Descriptive R21FNQ0722 clean adipose depots (n = 1/grp; strictly descriptive, 0/0 -> NA / ND!)
r21 <- read.delim(r21_fp, check.names = FALSE, stringsAsFactors = FALSE)
r21_nuc <- r21[r21$GTF_Chrom != "chrM" & r21$gene_biotype == "protein_coding", , drop = FALSE]

deseq_norm_mat <- function(mat) {
  mat <- as.matrix(mat)
  pos <- apply(mat, 1, function(r) all(r > 0))
  gm <- exp(rowMeans(log(mat[pos, , drop = FALSE])))
  sf <- apply(mat[pos, , drop = FALSE] / gm, 2, median)
  sweep(mat, 2, sf, "/")
}

r21_depots <- list(
  iWAT = c("SC_390_iWAT", "OVXC_401_iWAT", "OVXE_399_iWAT"),
  BAT  = c("SC_390_BAT", "OVXE_399_BAT"),
  Fat  = c("SC_390_Fat", "OVXC_401_Fat")
)

r21_norm_l2 <- list()
r21_raw <- list()
for (dp in names(r21_depots)) {
  cols <- r21_depots[[dp]]
  rmat <- as.matrix(r21_nuc[, cols, drop = FALSE])
  rownames(rmat) <- as.character(r21_nuc$Gene_ID)
  r21_raw[[dp]] <- rmat
  r21_norm_l2[[dp]] <- log2(deseq_norm_mat(rmat) + 1.0)
}

safe_pair_lfc <- function(dp, col_num, col_den, gid) {
  gid <- as.character(gid)
  r_num <- r21_raw[[dp]][gid, col_num]
  r_den <- r21_raw[[dp]][gid, col_den]
  # Rule 5: Never replace 0/0 undetected reads with 0.0 -> strictly NA!
  if (r_num == 0 && r_den == 0) return(NA_real_)
  as.numeric(r21_norm_l2[[dp]][gid, col_num] - r21_norm_l2[[dp]][gid, col_den])
}

r21_sel_idx <- which(r21_nuc$Gene_Symbol %in% all_focus_genes)
r21_rows <- lapply(r21_sel_idx, function(i) {
  gid <- as.character(r21_nuc$Gene_ID[i])
  gsym <- r21_nuc$Gene_Symbol[i]
  data.frame(
    Gene_ID = gid,
    Gene = gsym,
    Category = unname(gene_cat_map[gsym]),
    R21_iWAT_SC_raw = r21_raw$iWAT[gid, "SC_390_iWAT"],
    R21_iWAT_OVXC_raw = r21_raw$iWAT[gid, "OVXC_401_iWAT"],
    R21_iWAT_OVXE_raw = r21_raw$iWAT[gid, "OVXE_399_iWAT"],
    R21_iWAT_OVXC_vs_SC_log2FC = safe_pair_lfc("iWAT", "OVXC_401_iWAT", "SC_390_iWAT", gid),
    R21_iWAT_OVXE_vs_OVXC_log2FC = safe_pair_lfc("iWAT", "OVXE_399_iWAT", "OVXC_401_iWAT", gid),
    R21_iWAT_OVXE_vs_SC_log2FC = safe_pair_lfc("iWAT", "OVXE_399_iWAT", "SC_390_iWAT", gid),
    R21_BAT_SC_raw = r21_raw$BAT[gid, "SC_390_BAT"],
    R21_BAT_OVXE_raw = r21_raw$BAT[gid, "OVXE_399_BAT"],
    R21_BAT_OVXE_vs_SC_log2FC = safe_pair_lfc("BAT", "OVXE_399_BAT", "SC_390_BAT", gid),
    R21_Fat_SC_raw = r21_raw$Fat[gid, "SC_390_Fat"],
    R21_Fat_OVXC_raw = r21_raw$Fat[gid, "OVXC_401_Fat"],
    R21_Fat_OVXC_vs_SC_log2FC = safe_pair_lfc("Fat", "OVXC_401_Fat", "SC_390_Fat", gid),
    Scope_Note = "Descriptive n=1/group only (SE iWAT, OVXC BAT, OVXE Fat excluded for purity)",
    stringsAsFactors = FALSE
  )
})
r21_df <- do.call(rbind, r21_rows)

# Export all audited CSV tables
camera_all <- rbind(fit_v8$camera, fit_v9$camera, fit_liv12$camera, fit_liv11$camera)
sens_all   <- rbind(fit_v8$sensitivity, fit_v9$sensitivity, fit_liv12$sensitivity, fit_liv11$sensitivity)
vwat_eff   <- rbind(fit_v8$effects, fit_v9$effects)
liv_eff    <- rbind(fit_liv12$effects, fit_liv11$effects)
vwat_anim  <- rbind(fit_v8$animals, fit_v9$animals)
vwat_modz  <- rbind(fit_v8$module_scores, fit_v9$module_scores)

write.csv(camera_all, file.path(tab_dir, "01_vWAT_and_Liver_8Modules_limma_CAMERA_2x2.csv"), row.names = FALSE, na = "")
write.csv(vwat_eff,   file.path(tab_dir, "02_vWAT_KeyGenes_DESeq2_edgeR_2x2.csv"), row.names = FALSE, na = "")
write.csv(vwat_anim,  file.path(tab_dir, "03_vWAT_IndividualAnimal_NormCounts.csv"), row.names = FALSE, na = "")
write.csv(liv_eff,    file.path(tab_dir, "04_Liver_LipidRedistribution_DESeq2_edgeR.csv"), row.names = FALSE, na = "")
write.csv(vwat_modz,  file.path(tab_dir, "05_vWAT_IndividualAnimal_ModuleScores.csv"), row.names = FALSE, na = "")
write.csv(sens_all,   file.path(tab_dir, "06_Global_DESeq2_edgeR_MethodSensitivity.csv"), row.names = FALSE, na = "")
write.csv(r21_df,     file.path(tab_dir, "07_R21_iWAT_BAT_Fat_Descriptive_n1.csv"), row.names = FALSE, na = "")

# Print audit summary to stdout
cat("\n=== METHOD SENSITIVITY SUMMARY ===\n")
print(sens_all, row.names = FALSE)

cat("\n=== PRIMARY vWAT (n = 8) limma-voom CAMERA (8 PRE-SPECIFIED MODULES) ===\n")
v8_cam <- fit_v8$camera
print(v8_cam[, c("Contrast", "Module", "NGenes", "Correlation", "Direction", "PValue", "BH_q_WithinContrast_m8", "BH_q_All5Contrasts_m40", "Mean_DESeq2_log2FC")], row.names = FALSE)

cat("\n=== SENSITIVITY vWAT (n = 9) limma-voom CAMERA (OVXE/OVXC & OVXE/SC & OVXC/SC) ===\n")
v9_cam <- fit_v9$camera[fit_v9$camera$Contrast %in% c("OVXC_vs_SC", "OVXE_vs_OVXC", "OVXE_vs_SC", "Interaction"), ]
print(v9_cam[, c("Contrast", "Module", "Direction", "PValue", "BH_q_WithinContrast_m8", "Mean_DESeq2_log2FC")], row.names = FALSE)

cat("\n=== KEY vWAT (n = 8) GENES (OVXC_vs_SC, OVXE_vs_OVXC, OVXE_vs_SC, Interaction) ===\n")
key_show <- c("Fasn", "Acaca", "Elovl6", "Scd", "Scd2", "Srebf1", "Dgat1", "Dgat2",
              "Angptl4", "Pdk4", "Pnpla2", "Lipe", "Abhd5", "G0s2", "Adrb3",
              "Agt", "Fkbp5", "Tsc22d3", "Zbtb16", "Klf15", "Ddit4", "Foxo1", "Hsd11b1", "Pck1",
              "Pparg", "Cebpa", "Adipoq", "Lep", "Plin1", "Retn",
              "Mfap4", "Serpine2", "Ctgf", "Col1a1", "Col3a1", "Lox",
              "Casp3", "Bax", "Tp53", "Ucp1", "Dio2", "Esr1", "Insr", "Pde3b", "Slc2a4")
sub_e <- fit_v8$effects[fit_v8$effects$Gene %in% key_show &
                        fit_v8$effects$Contrast %in% c("OVXC_vs_SC", "OVXE_vs_OVXC", "OVXE_vs_SC", "Interaction"), ]
sub_e <- sub_e[order(sub_e$Category, sub_e$Gene, sub_e$Contrast), ]
print(sub_e[, c("Gene", "Contrast", "baseMean", "DESeq2_log2FC", "DESeq2_p", "DESeq2_q", "edgeR_log2FC", "edgeR_p", "edgeR_q")], row.names = FALSE)

cat("\n=== COMPANION LIVER (n = 12 libs vs n = 11 unique rats) KEY LIPID GENES (OVXE_vs_SC & OVXE_vs_OVXC) ===\n")
liv_show <- c("Srebf1", "Fasn", "Acaca", "Scd", "Elovl6", "Vldlr", "Cd36", "Mttp", "Apob", "Fgf21", "Ppara", "Cpt1a", "Angptl4", "Pdk4", "Fkbp5", "Agt", "Col1a1", "Col3a1", "Mmp2", "Gpt", "Alb")
sub_l <- liv_eff[liv_eff$Gene %in% liv_show & liv_eff$Contrast %in% c("OVXE_vs_SC", "OVXE_vs_OVXC"), ]
sub_l <- sub_l[order(sub_l$Gene, sub_l$Contrast, sub_l$Cohort), ]
print(sub_l[, c("Cohort", "Gene", "Contrast", "baseMean", "DESeq2_log2FC", "DESeq2_p", "DESeq2_q", "edgeR_p", "edgeR_q")], row.names = FALSE)
