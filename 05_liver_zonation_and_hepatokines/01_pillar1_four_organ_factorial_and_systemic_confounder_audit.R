suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
})

# ==============================================================================
# 01_pillar1_four_organ_factorial_and_systemic_confounder_audit.R
# Unified 4-Organ Replicated Audit (Whole Bone n=12 muscle-adj, TA n=12,
# Clean vWAT n=8, Liver unique n=11):
#   1. Unified 2x2 Factorial Variance Decomposition (Type III exact drop1 SS
#      on logCPM across ALL expressed genes, OVXE/SC DEGs, and PCA) +
#      Gene-level 2x2 factorial pattern classification across all 4 organs.
#   2. Pan-Organ Systemic Confounder / Master Endocrine Axis CAMERA Audit
#      (7 pre-specified systemic axes x 4 organs x 5 contrasts, BH within organ/contrast
#       and global across 7x4=28 family).
#   3. Cellular-Compartment Completeness Audits (limma-voom CAMERA):
#      - vWAT n=8: Adiponectin ER-Multimerization, SVF Macrophage M1/M2/LAM,
#                  ASC Progenitors, Endothelial/Angiogenesis, Sympathetic/Adrenergic
#      - TA n=12:  NMJ/Denervation, Capillary/Endothelial, Muscle Macrophage/Immune,
#                  Tenocyte/MTJ, AdipoR-AMPK-PPARa downstream
#      - Liver n=11: AdipoR-AMPK-PPARa downstream, Serine/Transsulfuration/GSH,
#                    Carnitine Biosynthesis/Transport, Urea/Cahill/BCAA
#   4. Export full harmonized 4-organ 2x2 DESeq2 + edgeR QL tables for Pillars 2-5.
# ==============================================================================

root    <- "D:/HN00222960"
out_dir <- file.path(root, "outputs", "MultiOrgan_LogicBridge_DeepAnalysis_2026-12-14")
tab_dir <- file.path(out_dir, "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

mac_dir <- file.path(root, "outputs", "DryLab_Complete_2026-11-18", "de_qc")
fat_dir <- file.path(root, "outputs", "Fat_Rerun_and_Marrow_PC1_Model_2026-10-28")

annot <- read.csv(file.path(mac_dir, "inputs", "gene_annotation.csv"), stringsAsFactors = FALSE)
rna48 <- read.csv(gzfile(file.path(mac_dir, "inputs", "raw_counts_all48.csv.gz")),
                  row.names = 1, check.names = FALSE)
m48   <- read.csv(file.path(mac_dir, "metadata", "all48_metadata.csv"), stringsAsFactors = FALSE)
fat   <- as.matrix(read.csv(file.path(fat_dir, "counts_fat.csv"), row.names = 1, check.names = FALSE))
fat_m <- read.csv(file.path(fat_dir, "meta_fat.csv"), row.names = 1, stringsAsFactors = FALSE)

# Build clean per-organ raw count matrices & metadata
# 1) Whole Bone (n = 12, with muscle133_z covariate)
bm_meta <- m48[m48$Tissue == "Bone", ]
rownames(bm_meta) <- bm_meta$sample
bm_cnt  <- as.matrix(rna48[, rownames(bm_meta)])
bm_meta$ovx     <- factor(ifelse(grepl("^OVX", bm_meta$Group), "OVX", "Sham"), levels = c("Sham", "OVX"))
bm_meta$alcohol <- factor(ifelse(grepl("E$", bm_meta$Group), "Alcohol", "Control"), levels = c("Control", "Alcohol"))

# 2) TA Muscle (n = 12)
ta_meta <- m48[m48$Tissue == "TA", ]
rownames(ta_meta) <- ta_meta$sample
ta_cnt  <- as.matrix(rna48[, rownames(ta_meta)])
ta_meta$ovx     <- factor(ifelse(grepl("^OVX", ta_meta$Group), "OVX", "Sham"), levels = c("Sham", "OVX"))
ta_meta$alcohol <- factor(ifelse(grepl("E$", ta_meta$Group), "Alcohol", "Control"), levels = c("Control", "Alcohol"))

# 3) Clean vWAT (n = 8: exclude muscle-contaminated 5F2-24/26/211 & SNP-mismatched 5F2-27)
excl_fat <- c("5F2-24", "5F2-26", "5F2-211", "5F2-27")
vwat_keep <- setdiff(colnames(fat), excl_fat)
vwat_cnt  <- fat[, vwat_keep, drop = FALSE]
vwat_meta <- fat_m[vwat_keep, , drop = FALSE]
vwat_meta$Group <- ifelse(vwat_meta$ovx == "OVX" & vwat_meta$alcohol == "Alcohol", "OVXE",
                   ifelse(vwat_meta$ovx == "OVX" & vwat_meta$alcohol == "Control", "OVXC",
                   ifelse(vwat_meta$ovx == "Sham" & vwat_meta$alcohol == "Alcohol", "SE", "SC")))
vwat_meta$ovx     <- factor(vwat_meta$ovx, levels = c("Sham", "OVX"))
vwat_meta$alcohol <- factor(vwat_meta$alcohol, levels = c("Control", "Alcohol"))

# 4) Liver unique rats (n = 11: collapse technical duplicate pair Liver-7 + Liver-8 = Rat_OVXC_01)
liv_meta_raw <- m48[m48$Tissue == "Liver", ]
rownames(liv_meta_raw) <- liv_meta_raw$sample
liv_cnt_raw  <- as.matrix(rna48[, rownames(liv_meta_raw)])
liv_other <- setdiff(colnames(liv_cnt_raw), c("Liver-7", "Liver-8"))
liv_cnt   <- cbind(liv_cnt_raw[, liv_other, drop = FALSE],
                   "Liver-7_8_merged" = liv_cnt_raw[, "Liver-7"] + liv_cnt_raw[, "Liver-8"])
liv_meta  <- rbind(
  liv_meta_raw[liv_other, c("sample", "Tissue", "Group", "Genetic_Rat_ID", "Clock_Phase_Z")],
  data.frame(sample = "Liver-7_8_merged", Tissue = "Liver", Group = "OVXC",
             Genetic_Rat_ID = "Rat_OVXC_01",
             Clock_Phase_Z = mean(liv_meta_raw[c("Liver-7", "Liver-8"), "Clock_Phase_Z"]),
             stringsAsFactors = FALSE)
)
rownames(liv_meta) <- liv_meta$sample
liv_meta$ovx     <- factor(ifelse(grepl("^OVX", liv_meta$Group), "OVX", "Sham"), levels = c("Sham", "OVX"))
liv_meta$alcohol <- factor(ifelse(grepl("E$", liv_meta$Group), "Alcohol", "Control"), levels = c("Control", "Alcohol"))

# Helper: symbol mapping to Gene_IDs present in matrix (pick highest mean count if duplicate symbol)
map_syms_to_ids <- function(syms, expr_mat) {
  sub_a <- annot[annot$Gene_Symbol %in% syms & as.character(annot$Gene_ID) %in% rownames(expr_mat), ]
  if (nrow(sub_a) == 0) return(character(0))
  means <- rowMeans(expr_mat[as.character(sub_a$Gene_ID), , drop = FALSE])
  sub_a$m <- means
  sub_a <- sub_a[order(-sub_a$m), ]
  sub_a <- sub_a[!duplicated(sub_a$Gene_Symbol), ]
  as.character(sub_a$Gene_ID)
}

# Pre-specified 7 Systemic Confounder / Master Endocrine Axes (tested across ALL 4 organs)
systemic_axes <- list(
  `01_Glucocorticoid_GR_HPA`   = c("Fkbp5", "Tsc22d3", "Zbtb16", "Klf15", "Ddit4", "Sgk1", "Per1",
                                   "Agt", "Hsd11b1", "Nr3c1", "Foxo1", "Foxo3", "Cebpd", "Pck1", "Gpd1"),
  `02_ERa_Estrogen_Targets`    = c("Esr1", "Esr2", "Greb1", "Pgr", "Tff1", "Igf1", "Padi2",
                                   "Scd", "Srebf1", "Gper1", "Nrip1", "Ctsd", "Brca1", "Ncoa1", "Ncoa3"),
  `03_GH_STAT5_Somatotropic`   = c("Ghr", "Lifr", "Prlr", "Stat5a", "Stat5b", "Socs2", "Cish",
                                   "Igf1", "Igfals", "Lepr", "Klb", "Onecut1", "Igfbp3", "Socs3"),
  `04_ISR_Starvation_AAStress` = c("Atf4", "Ddit3", "Asns", "Trib3", "Sesn2", "Fgf21", "Gdf15",
                                   "Chac1", "Slc7a11", "Psat1", "Phgdh", "Eif4ebp1", "Lars", "Wars"),
  `05_Insulin_PI3K_Akt`        = c("Insr", "Irs1", "Irs2", "Pik3ca", "Pik3r1", "Akt1", "Akt2",
                                   "Pdk4", "Slc2a4", "Tbc1d4", "Foxo1", "Gsk3b", "Pde3b", "Mtor"),
  `06_PPARa_Carnitine_FAO`     = c("Ppara", "Slc22a5", "Slc25a20", "Cpt1a", "Cpt1b", "Cpt2", "Crat",
                                   "Acadm", "Acadl", "Acadvl", "Hadha", "Hadhb", "Acox1", "Hmgcs2", "Ehhadh"),
  `07_ER_Redox_UPR_Folding`    = c("Hspa5", "Xbp1", "Atf6", "Pdia3", "Pdia4", "Ero1a", "Ero1l", "Erp44",
                                   "Gstk1", "Calr", "Canx", "Hsp90b1", "Manf", "Creld2", "Herpud1", "Edem1")
)

# Organ-specific cellular & mechanistic completeness modules
extra_organ_modules <- list(
  vWAT = list(
    `vWAT_AdipoQ_Multimerization_ER` = c("Adipoq", "Erp44", "Ero1a", "Ero1l", "Gstk1", "Pdia3", "Pdia4",
                                         "P4hb", "Txndc5", "Hspa5", "Xbp1", "Sirt1", "Foxo1", "Ddit3"),
    `vWAT_Macrophage_M1_ProInflam`   = c("Adgre1", "Cd68", "Itgax", "Tnf", "Il1b", "Il6", "Ccl2", "Nos2",
                                         "Cd86", "Tlr4", "Nfkb1", "Nlrp3"),
    `vWAT_Macrophage_M2_LAM_Remodel` = c("Mrc1", "Cd163", "Arg1", "Retnla", "Trem2", "Cd9", "Lpl", "Gpnmb",
                                         "Lgals3", "C1qa", "C1qb", "C1qc", "Ms4a7"),
    `vWAT_ASC_Progenitor_Dpp4_Pi16`  = c("Pdgfra", "Dpp4", "Pi16", "Cd34", "Ly6a", "Dcn", "Col1a1", "Cd55",
                                         "Icam1", "Pparg", "Zfp423", "Pref1", "Dlk1"),
    `vWAT_Endothelial_Angiogenesis`  = c("Pecam1", "Cdh5", "Kdr", "Flt1", "Vegfa", "Vwf", "Tek", "Tie1",
                                         "Nos3", "Emcn", "Cd36", "Fabp4"),
    `vWAT_Sympathetic_Adrenergic`    = c("Adrb3", "Adrb2", "Adrb1", "Adra2a", "Prkaca", "Prkacb", "Prkar2b",
                                         "Pde3b", "Pnpla2", "Lipe", "Mgll", "Ucp1")
  ),
  TA = list(
    `TA_NMJ_Denervation_Stress`      = c("Chrna1", "Chrnb1", "Chrnd", "Chrng", "Chrne", "Musk", "Lrp4",
                                         "Dok7", "Ncam1", "Runx1", "Gadd45a", "Hdac4", "Myog", "Ache"),
    `TA_Capillary_Endothelial`       = c("Pecam1", "Cdh5", "Kdr", "Flt1", "Vegfa", "Vwf", "Tek", "Emcn",
                                         "Nos3", "Esam", "Plvap", "Angpt1"),
    `TA_Macrophage_Immune_Infiltr`   = c("Adgre1", "Cd68", "C1qa", "C1qb", "C1qc", "Mrc1", "Cd163", "Csf1r",
                                         "Ptprc", "Itgam", "Ccl2", "Tnf", "Il1b"),
    `TA_Tenocyte_MTJ_ECM`            = c("Scx", "Mkx", "Tnmd", "Col1a1", "Col1a2", "Col12a1", "Col22a1",
                                         "Thbs4", "Fmod", "Bgn", "Comp", "Postn"),
    `TA_AdipoR_AMPK_PPARa_Ceramidase`= c("Adipor1", "Adipor2", "Appl1", "Prkaa1", "Prkaa2", "Stk11", "Acacb",
                                         "Ppara", "Ppargc1a", "Cpt1b", "Asah1", "Acer2", "Acer3", "Sirt1")
  ),
  Liver = list(
    `Liv_AdipoR_AMPK_PPARa_Ceramidase` = c("Adipor1", "Adipor2", "Appl1", "Prkaa1", "Prkaa2", "Stk11", "Acaca",
                                           "Acacb", "Ppara", "Ppargc1a", "Cpt1a", "Acox1", "Asah1", "Sirt1"),
    `Liv_Serine_Transsulfuration_GSH`  = c("Sds", "Phgdh", "Psat1", "Psph", "Shmt1", "Shmt2", "Mat1a", "Ahcy",
                                           "Bhmt", "Cbs", "Cth", "Cdo1", "Csad", "Gclc", "Gclm", "Gss", "Gsr", "Slc7a11"),
    `Liv_Carnitine_Biosynth_Transport` = c("Tmlhe", "Aldh9a1", "Bbox1", "Slc22a5", "Slc25a20", "Cpt1a", "Cpt2",
                                           "Crat", "Crot", "Ppara"),
    `Liv_Cahill_BCAA_Urea_Nitrogen`    = c("Gpt", "Gpt2", "Got1", "Got2", "Gls2", "Glul", "Ass1", "Asl",
                                           "Cps1", "Arg1", "Otc", "Slc38a3", "Bcat2", "Bckdha", "Bckdhb", "Bckdk", "Ppm1k")
  ),
  Bone = list(
    `Bone_AdipoR_AMPK_PPARa`           = c("Adipor1", "Adipor2", "Appl1", "Prkaa1", "Prkaa2", "Ppara", "Cpt1a", "Sirt1"),
    `Bone_Serine_Transsulfuration_GSH` = c("Sds", "Phgdh", "Psat1", "Psph", "Shmt1", "Shmt2", "Cbs", "Cth",
                                           "Gclc", "Gclm", "Gss", "Gsr", "Slc7a11")
  )
)

# Function to run DESeq2, edgeR QL, limma-voom CAMERA, and Type-III Variance Decomposition
run_organ_full <- function(organ_name, cnt_mat, meta_df, has_muscle_cov = FALSE) {
  message(sprintf("\n=== Running Full Audit for %s (n = %d) ===", organ_name, ncol(cnt_mat)))
  stopifnot(identical(colnames(cnt_mat), rownames(meta_df)))
  storage.mode(cnt_mat) <- "integer"

  # Filter low-count genes consistently (filterByExpr on Group)
  keep <- filterByExpr(cnt_mat, group = meta_df$Group)
  cnt_f <- cnt_mat[keep, , drop = FALSE]

  # Build design matrix
  if (has_muscle_cov) {
    design <- model.matrix(~ muscle133_z + ovx * alcohol, data = meta_df)
    contrasts_mat <- rbind(
      OVXC_vs_SC   = c(0, 0, 1, 0, 0),
      SE_vs_SC     = c(0, 0, 0, 1, 0),
      OVXE_vs_OVXC = c(0, 0, 0, 1, 1),
      OVXE_vs_SC   = c(0, 0, 1, 1, 1),
      Interaction  = c(0, 0, 0, 0, 1)
    )
    dds_formula <- ~ muscle133_z + ovx * alcohol
  } else {
    design <- model.matrix(~ ovx * alcohol, data = meta_df)
    contrasts_mat <- rbind(
      OVXC_vs_SC   = c(0, 1, 0, 0),
      SE_vs_SC     = c(0, 0, 1, 0),
      OVXE_vs_OVXC = c(0, 0, 1, 1),
      OVXE_vs_SC   = c(0, 1, 1, 1),
      Interaction  = c(0, 0, 0, 1)
    )
    dds_formula <- ~ ovx * alcohol
  }

  # 1. DESeq2 (primary, independentFiltering = FALSE)
  dds <- DESeqDataSetFromMatrix(countData = cnt_f, colData = meta_df, design = dds_formula)
  dds <- suppressMessages(DESeq(dds, quiet = TRUE))

  # 2. edgeR QL (sensitivity)
  dge <- DGEList(counts = cnt_f)
  dge <- calcNormFactors(dge, method = "TMM")
  dge <- estimateDisp(dge, design)
  fit_ql <- glmQLFit(dge, design, robust = TRUE)

  # 3. limma-voom + camera(inter.gene.cor = NA)
  v <- voom(dge, design, plot = FALSE)

  # Collect DE tables across all 5 contrasts
  de_wide <- data.frame(Gene_ID = as.integer(rownames(cnt_f)), stringsAsFactors = FALSE)
  de_wide <- merge(de_wide, annot[, c("Gene_ID", "Gene_Symbol", "Description")], by = "Gene_ID", all.x = TRUE, sort = FALSE)
  # Restore exact row order of cnt_f
  de_wide <- de_wide[match(as.integer(rownames(cnt_f)), de_wide$Gene_ID), ]

  cam_sys_list <- list()
  cam_ext_list <- list()

  # Prepare index lists for CAMERA
  sys_idx <- lapply(systemic_axes, map_syms_to_ids, expr_mat = cnt_f)
  sys_idx <- sys_idx[sapply(sys_idx, length) >= 5]
  ext_mods <- extra_organ_modules[[organ_name]]
  ext_idx <- lapply(ext_mods, map_syms_to_ids, expr_mat = cnt_f)
  ext_idx <- ext_idx[sapply(ext_idx, length) >= 5]

  for (cname in rownames(contrasts_mat)) {
    cvec <- as.numeric(contrasts_mat[cname, ])
    res_d <- results(dds, contrast = cvec, independentFiltering = FALSE)
    qlf   <- glmQLFTest(fit_ql, contrast = cvec)
    tab_e <- qlf$table
    tab_e$FDR <- p.adjust(tab_e$PValue, method = "BH")

    if (cname == "OVXE_vs_SC") {
      de_wide$baseMean <- round(res_d$baseMean, 2)
    }
    de_wide[[paste0(cname, "_lfc")]]   <- round(res_d$log2FoldChange, 4)
    de_wide[[paste0(cname, "_se")]]    <- round(res_d$lfcSE, 4)
    de_wide[[paste0(cname, "_p")]]     <- signif(res_d$pvalue, 4)
    de_wide[[paste0(cname, "_q")]]     <- signif(res_d$padj, 4)
    de_wide[[paste0(cname, "_ql_lfc")]]<- round(tab_e$logFC, 4)
    de_wide[[paste0(cname, "_ql_q")]]  <- signif(tab_e$FDR, 4)

    # CAMERA on 7 systemic axes
    cs <- camera(v, index = sys_idx, design = design, contrast = cvec, inter.gene.cor = NA, sort = FALSE)
    cs$Organ    <- organ_name
    cs$Contrast <- cname
    cs$Module   <- rownames(cs)
    # Also compute mean log2FC of module genes
    cs$Mean_LFC <- sapply(rownames(cs), function(m) {
      ids <- sys_idx[[m]]
      mean(res_d[ids, "log2FoldChange"], na.rm = TRUE)
    })
    cam_sys_list[[cname]] <- cs

    # CAMERA on organ-specific completeness modules
    if (length(ext_idx) > 0) {
      ce <- camera(v, index = ext_idx, design = design, contrast = cvec, inter.gene.cor = NA, sort = FALSE)
      ce$Organ    <- organ_name
      ce$Contrast <- cname
      ce$Module   <- rownames(ce)
      ce$Mean_LFC <- sapply(rownames(ce), function(m) {
        ids <- ext_idx[[m]]
        mean(res_d[ids, "log2FoldChange"], na.rm = TRUE)
      })
      cam_ext_list[[cname]] <- ce
    }
  }

  # Save full DE table (compressed)
  gz_fp <- gzfile(file.path(tab_dir, sprintf("01_Full4Organ_DESeq2_edgeR_%s.csv.gz", organ_name)), "wt")
  write.csv(de_wide, gz_fp, row.names = FALSE)
  close(gz_fp)

  # 4. Exact Type-III 2x2 Factorial Variance Decomposition on logCPM
  # Using sum-to-zero (+/-0.5) centered coding so main-effect Type III SS is balanced across unbalanced cells!
  lcpm <- cpm(dge, log = TRUE, prior.count = 1)
  ovx_c <- ifelse(meta_df$ovx == "OVX", 0.5, -0.5)
  alc_c <- ifelse(meta_df$alcohol == "Alcohol", 0.5, -0.5)
  int_c <- ovx_c * alc_c

  if (has_muscle_cov) {
    # First residualize muscle133_z within group (preserving group differences) so muscle carryover is removed cleanly
    X_m <- cbind(model.matrix(~ 0 + Group, data = meta_df), m = meta_df$muscle133_z)
    beta_m <- t(solve(crossprod(X_m), crossprod(X_m, t(lcpm))))
    lcpm_clean <- lcpm - outer(beta_m[, ncol(beta_m)], meta_df$muscle133_z)
  } else {
    lcpm_clean <- lcpm
  }

  # Exact Type-III partial SS for each of ovx_c, alc_c, int_c:
  # For full model Y ~ 1 + ovx_c + alc_c + int_c, Type III SS for col j = (beta_j)^2 / ((X'X)^{-1})_{jj}
  X_full <- cbind(Intercept = 1, OVX = ovx_c, EtOH = alc_c, Int = int_c)
  XtX_inv <- solve(crossprod(X_full))
  B <- t(XtX_inv %*% crossprod(X_full, t(lcpm_clean))) # genes x 4
  Y_hat <- B %*% t(X_full)
  SS_res  <- rowSums((lcpm_clean - Y_hat)^2)
  SS_tot  <- rowSums((lcpm_clean - rowMeans(lcpm_clean))^2)
  SS_ovx  <- (B[, "OVX"]^2)  / XtX_inv["OVX", "OVX"]
  SS_etoh <- (B[, "EtOH"]^2) / XtX_inv["EtOH", "EtOH"]
  SS_int  <- (B[, "Int"]^2)  / XtX_inv["Int", "Int"]
  SS_trt_sum <- SS_ovx + SS_etoh + SS_int

  # Evaluate on 3 gene universes:
  # (a) All expressed genes (top 5000 most variable or all expressed)
  # (b) OVXE_vs_SC DESeq2 DEGs (q < 0.05)
  # (c) Any-contrast union DESeq2 DEGs (q < 0.05 in OVXC/SC, SE/SC, OVXE/OVXC, OVXE/SC, or Interaction)
  any_deg <- (de_wide$OVXE_vs_SC_q < 0.05) | (de_wide$OVXC_vs_SC_q < 0.05) |
             (de_wide$SE_vs_SC_q < 0.05)   | (de_wide$OVXE_vs_OVXC_q < 0.05) |
             (de_wide$Interaction_q < 0.05)
  any_deg[is.na(any_deg)] <- FALSE
  oe_deg <- !is.na(de_wide$OVXE_vs_SC_q) & (de_wide$OVXE_vs_SC_q < 0.05)
  top2000 <- order(SS_tot, decreasing = TRUE)[seq_len(min(2000, length(SS_tot)))]

  summarize_var <- function(idx, set_label) {
    s_ovx  <- sum(SS_ovx[idx], na.rm = TRUE)
    s_etoh <- sum(SS_etoh[idx], na.rm = TRUE)
    s_int  <- sum(SS_int[idx], na.rm = TRUE)
    s_res  <- sum(SS_res[idx], na.rm = TRUE)
    s_tot  <- sum(SS_tot[idx], na.rm = TRUE)
    s_trt  <- s_ovx + s_etoh + s_int
    data.frame(
      Organ = organ_name, n_Samples = ncol(cnt_f), Gene_Universe = set_label, n_Genes = length(idx),
      Pct_Trt_OVX  = round(100 * s_ovx  / max(s_trt, 1e-12), 2),
      Pct_Trt_EtOH = round(100 * s_etoh / max(s_trt, 1e-12), 2),
      Pct_Trt_Int  = round(100 * s_int  / max(s_trt, 1e-12), 2),
      Pct_Tot_OVX  = round(100 * s_ovx  / max(s_tot, 1e-12), 2),
      Pct_Tot_EtOH = round(100 * s_etoh / max(s_tot, 1e-12), 2),
      Pct_Tot_Int  = round(100 * s_int  / max(s_tot, 1e-12), 2),
      Pct_Tot_Res  = round(100 * s_res  / max(s_tot, 1e-12), 2),
      Median_Gene_Pct_OVX  = round(100 * median(SS_ovx[idx]  / pmax(SS_trt_sum[idx], 1e-12), na.rm = TRUE), 2),
      Median_Gene_Pct_EtOH = round(100 * median(SS_etoh[idx] / pmax(SS_trt_sum[idx], 1e-12), na.rm = TRUE), 2),
      Median_Gene_Pct_Int  = round(100 * median(SS_int[idx]  / pmax(SS_trt_sum[idx], 1e-12), na.rm = TRUE), 2),
      stringsAsFactors = FALSE
    )
  }

  v_rows <- rbind(
    summarize_var(seq_len(nrow(lcpm_clean)), "All_Expressed"),
    summarize_var(top2000, "Top2000_Variable"),
    summarize_var(which(oe_deg), "OVXE_vs_SC_DEGs_q05"),
    summarize_var(which(any_deg), "AnyContrast_Union_DEGs_q05")
  )

  # Gene-level factorial taxonomy among AnyContrast_Union DEGs:
  # Classify each DEG into:
  #  - Interaction_Synergy_or_Flip (Interaction_q < 0.05)
  #  - Pure_OVX_Driven (OVXC/SC q<0.05, |SE/SC|<0.5, |OVXE/OVXC|<0.5, Int NS)
  #  - Pure_EtOH_Driven (SE/SC q<0.05 or OVXE/OVXC q<0.05, |OVXC/SC|<0.5, Int NS)
  #  - Additive_TwoHit (OVXE/SC q<0.05, Int NS, both OVX & EtOH contribute same sign or cumulative)
  #  - Other_Subthreshold
  sub_d <- de_wide[any_deg, ]
  cls_vec <- rep("Other_Contrast", nrow(sub_d))
  is_int  <- !is.na(sub_d$Interaction_q) & sub_d$Interaction_q < 0.05
  is_oc   <- !is.na(sub_d$OVXC_vs_SC_q)  & sub_d$OVXC_vs_SC_q < 0.05
  is_se   <- !is.na(sub_d$SE_vs_SC_q)    & sub_d$SE_vs_SC_q < 0.05
  is_oeoc <- !is.na(sub_d$OVXE_vs_OVXC_q)& sub_d$OVXE_vs_OVXC_q < 0.05
  is_oe   <- !is.na(sub_d$OVXE_vs_SC_q)  & sub_d$OVXE_vs_SC_q < 0.05

  same_sign <- (sign(sub_d$OVXC_vs_SC_lfc) == sign(sub_d$SE_vs_SC_lfc)) &
               (abs(sub_d$OVXC_vs_SC_lfc) >= 0.3) & (abs(sub_d$SE_vs_SC_lfc) >= 0.3)

  cls_vec[is_oe & !is_int & same_sign] <- "Additive_TwoHit_SameSign"
  cls_vec[is_oc & !is_int & !same_sign & (abs(sub_d$OVXC_vs_SC_lfc) > 1.5 * abs(sub_d$OVXE_vs_OVXC_lfc))] <- "OVX_Dominant"
  cls_vec[(is_se | is_oeoc) & !is_int & !same_sign & (abs(sub_d$OVXE_vs_OVXC_lfc) > 1.5 * abs(sub_d$OVXC_vs_SC_lfc))] <- "EtOH_Dominant"
  cls_vec[is_oe & !is_int & cls_vec == "Other_Contrast"] <- "Cumulative_TwoHit_Additive"
  cls_vec[is_int] <- "Interaction_TwoHit_Flip_or_Synergy"

  deg_summary <- data.frame(
    Organ = organ_name, n_Samples = ncol(cnt_f), n_Expressed = nrow(cnt_f),
    DESeq2_OVXE_vs_SC   = sum(de_wide$OVXE_vs_SC_q < 0.05, na.rm = TRUE),
    edgeRQL_OVXE_vs_SC  = sum(de_wide$OVXE_vs_SC_ql_q < 0.05, na.rm = TRUE),
    Spearman_LFC_Concord= round(cor(de_wide$OVXE_vs_SC_lfc, de_wide$OVXE_vs_SC_ql_lfc, method = "spearman", use = "complete.obs"), 4),
    DESeq2_OVXC_vs_SC   = sum(de_wide$OVXC_vs_SC_q < 0.05, na.rm = TRUE),
    DESeq2_SE_vs_SC     = sum(de_wide$SE_vs_SC_q < 0.05, na.rm = TRUE),
    DESeq2_OVXE_vs_OVXC = sum(de_wide$OVXE_vs_OVXC_q < 0.05, na.rm = TRUE),
    DESeq2_Interaction  = sum(de_wide$Interaction_q < 0.05, na.rm = TRUE),
    Union_AnyContrast   = sum(any_deg),
    Class_Interaction   = sum(cls_vec == "Interaction_TwoHit_Flip_or_Synergy"),
    Class_Additive_Same = sum(cls_vec == "Additive_TwoHit_SameSign"),
    Class_Cumul_Addit   = sum(cls_vec == "Cumulative_TwoHit_Additive"),
    Class_OVX_Dominant  = sum(cls_vec == "OVX_Dominant"),
    Class_EtOH_Dominant = sum(cls_vec == "EtOH_Dominant"),
    Pct_Union_Interaction = round(100 * sum(cls_vec == "Interaction_TwoHit_Flip_or_Synergy") / max(sum(any_deg), 1), 2),
    stringsAsFactors = FALSE
  )

  list(
    var_df   = v_rows,
    deg_sum  = deg_summary,
    cam_sys  = do.call(rbind, cam_sys_list),
    cam_ext  = if (length(cam_ext_list) > 0) do.call(rbind, cam_ext_list) else NULL
  )
}

res_bone <- run_organ_full("Bone",  bm_cnt,   bm_meta,   has_muscle_cov = TRUE)
res_ta   <- run_organ_full("TA",    ta_cnt,   ta_meta,   has_muscle_cov = FALSE)
res_vwat <- run_organ_full("vWAT",  vwat_cnt, vwat_meta, has_muscle_cov = FALSE)
res_liv  <- run_organ_full("Liver", liv_cnt,  liv_meta,  has_muscle_cov = FALSE)

var_all <- rbind(res_bone$var_df, res_ta$var_df, res_vwat$var_df, res_liv$var_df)
deg_all <- rbind(res_bone$deg_sum, res_ta$deg_sum, res_vwat$deg_sum, res_liv$deg_sum)
cam_sys_all <- rbind(res_bone$cam_sys, res_ta$cam_sys, res_vwat$cam_sys, res_liv$cam_sys)
cam_ext_all <- rbind(res_bone$cam_ext, res_ta$cam_ext, res_vwat$cam_ext, res_liv$cam_ext)

# Add strict global BH q across the 4-organ x 7-axis (m=28 per contrast) AND per-organ (m=7)
cam_sys_all$FDR_WithinOrgan_m7 <- cam_sys_all$FDR
cam_sys_all$FDR_Across4Organs_m28 <- NA_real_
for (cn in unique(cam_sys_all$Contrast)) {
  idx <- cam_sys_all$Contrast == cn
  cam_sys_all$FDR_Across4Organs_m28[idx] <- p.adjust(cam_sys_all$PValue[idx], method = "BH")
}
cam_sys_all$Mean_LFC <- round(cam_sys_all$Mean_LFC, 4)

# Format nicely and export
write.csv(var_all,     file.path(tab_dir, "01a_FourOrgan_2x2_VarianceDecomposition_TypeIII.csv"), row.names = FALSE)
write.csv(deg_all,     file.path(tab_dir, "01b_FourOrgan_2x2_DEG_Factorial_Taxonomy.csv"), row.names = FALSE)
write.csv(cam_sys_all, file.path(tab_dir, "01c_FourOrgan_7SystemicAxes_limma_CAMERA_ConfounderAudit.csv"), row.names = FALSE)
write.csv(cam_ext_all, file.path(tab_dir, "01d_FourOrgan_CellularCompartment_Completeness_CAMERA.csv"), row.names = FALSE)

cat("\n=== SUMMARY 01a: 4-ORGAN 2x2 VARIANCE DECOMPOSITION (OVXE_vs_SC DEGs & AnyContrast) ===\n")
print(var_all[var_all$Gene_Universe %in% c("Top2000_Variable", "OVXE_vs_SC_DEGs_q05", "AnyContrast_Union_DEGs_q05"),
              c("Organ", "Gene_Universe", "n_Genes", "Pct_Trt_OVX", "Pct_Trt_EtOH", "Pct_Trt_Int", "Pct_Tot_Res")])

cat("\n=== SUMMARY 01b: 4-ORGAN DEG FACTORIAL TAXONOMY ===\n")
print(deg_all[, c("Organ", "n_Samples", "DESeq2_OVXE_vs_SC", "edgeRQL_OVXE_vs_SC", "DESeq2_OVXC_vs_SC",
                  "DESeq2_OVXE_vs_OVXC", "DESeq2_Interaction", "Union_AnyContrast", "Pct_Union_Interaction")])

cat("\n=== SUMMARY 01c: SYSTEMIC CONFOUNDER AXES (OVXE_vs_SC & OVXE_vs_OVXC & Interaction, P < 0.10) ===\n")
sub_c <- cam_sys_all[cam_sys_all$Contrast %in% c("OVXE_vs_SC", "OVXE_vs_OVXC", "OVXC_vs_SC", "Interaction") &
                     cam_sys_all$PValue < 0.10,
                     c("Organ", "Contrast", "Module", "NGenes", "Direction", "Mean_LFC", "PValue", "FDR_WithinOrgan_m7", "FDR_Across4Organs_m28")]
print(sub_c[order(sub_c$Contrast, sub_c$PValue), ])

cat("\n=== SUMMARY 01d: ORGAN CELLULAR/MECHANISTIC COMPLETENESS CAMERA (P < 0.10) ===\n")
sub_e <- cam_ext_all[cam_ext_all$Contrast %in% c("OVXE_vs_SC", "OVXE_vs_OVXC", "OVXC_vs_SC", "Interaction") &
                     cam_ext_all$PValue < 0.10,
                     c("Organ", "Contrast", "Module", "NGenes", "Direction", "Mean_LFC", "PValue", "FDR")]
print(sub_e[order(sub_e$Organ, sub_e$Contrast, sub_e$PValue), ])
