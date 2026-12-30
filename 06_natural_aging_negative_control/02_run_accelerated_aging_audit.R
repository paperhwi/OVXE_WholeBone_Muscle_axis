# -*- coding: utf-8 -*-
# 02_run_accelerated_aging_audit.R
# Rigorous Dry-Lab Feasibility Audit:
# Does OVX + Chronic Ethanol (OVXE) in female SD rats truly model "Accelerated Aging"?
#
# Tests across ALL 4 replicated Macrogen organs (WholeBone_n12, TA_n12, Liver_n12, vWAT_n8):
#   1. Exact 2026-12-09 DESeq2 & limma-voom models across OVXE/SC, OVXC/SC, SE/SC, OVXE/OVXC, Interaction
#   2. Real Multi-Organ Natural Aging Benchmarks from GSE132040 (Tabula Muris Senis Bulk, adult 3-27 mo):
#      Bone, Limb_Muscle, Liver, GAT (plus SCAT & BAT exported for exploratory R21 comparison)
#      - Primary: All-sex adult lifespan (~ sex + age_yr, 3-27 mo, n~48-50/organ)
#      - Sensitivity: Female-only adult lifespan (~ age_yr, 3-21 mo, n~13-14/organ)
#   3. Standard limma-voom + camera(inter.gene.cor = NA) on 14 pre-specified Senescence & Aging-Hallmark
#      gene sets (8 official MSigDB sets incl. SAUL_SEN_MAYO + 6 mechanistic deconvolution modules),
#      run identically on BOTH OVXE and GSE132040 Natural Aging (positive control!)
#   4. Direct External Natural-Aging Projection:
#      - Transcriptome-wide Spearman rho across all shared expressed orthologs
#      - Directional sign concordance on natural-aging DEGs (q < 0.05) & OVXE DEGs (q < 0.05)
#      - limma-voom + camera() enrichment of Top-200 external natural-aging UP and DOWN gene sets in OVXE
#   5. Canonical 25 senescence / aging-hallmark marker comparison (OVXE vs Natural Aging)

suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
  library(jsonlite)
})

root   <- "D:/HN00222960"
mac    <- file.path(root, "outputs", "DryLab_Complete_2026-11-18", "de_qc")
oldfit <- file.path(root, "outputs", "Fat_Rerun_and_Marrow_PC1_Model_2026-10-28")
out_base <- file.path(root, "outputs", "OVXE_Accelerated_Aging_Audit_2026-12-09")
data_pub <- file.path(out_base, "data_public")
out_tbl  <- file.path(out_base, "tables")
dir.create(out_tbl, recursive = TRUE, showWarnings = FALSE)

cat("=== [1/5] Loading Macrogen 4-Organ Count Matrices & MSigDB Senescence Sets ===\n")
annotation <- read.csv(file.path(mac, "inputs", "gene_annotation.csv"), stringsAsFactors = FALSE)
rna48 <- read.csv(gzfile(file.path(mac, "inputs", "raw_counts_all48.csv.gz")), row.names = 1, check.names = FALSE)
m48   <- read.csv(file.path(mac, "metadata", "all48_metadata.csv"), stringsAsFactors = FALSE)

bone   <- as.matrix(read.csv(file.path(oldfit, "counts_bm.csv"), row.names = 1, check.names = FALSE))
bone_m <- read.csv(file.path(oldfit, "meta_bm.csv"), row.names = 1, stringsAsFactors = FALSE)
fat    <- as.matrix(read.csv(file.path(oldfit, "counts_fat.csv"), row.names = 1, check.names = FALSE))
fat_m  <- read.csv(file.path(oldfit, "meta_fat.csv"), row.names = 1, stringsAsFactors = FALSE)

exclude_qc <- c("5F2-24", "5F2-211", "5F2-26")
n8 <- !rownames(fat_m) %in% c(exclude_qc, "5F2-27")

ta_m <- m48[m48$Tissue == "TA", ]; rownames(ta_m) <- ta_m$sample
liv_m <- m48[m48$Tissue == "Liver", ]; rownames(liv_m) <- liv_m$sample

# Load official MSigDB senescence sets (human uppercase symbols)
msig <- fromJSON(file.path(data_pub, "msigdb_senescence_sets.json"))

# 14 Pre-Specified Senescence & Hallmarks-of-Aging Modules (all uppercase for species-agnostic matching)
sen_sets <- list(
  "01_SAUL_SEN_MAYO"             = toupper(msig$SAUL_SEN_MAYO),
  "02_FRIDMAN_SENESCENCE_UP"     = toupper(msig$FRIDMAN_SENESCENCE_UP),
  "03_FRIDMAN_SENESCENCE_DN"     = toupper(msig$FRIDMAN_SENESCENCE_DN),
  "04_REACTOME_CELL_SENESCENCE"  = toupper(msig$REACTOME_CELLULAR_SENESCENCE),
  "05_REACTOME_SASP"             = toupper(msig$REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP),
  "06_REACTOME_OXSTRESS_SEN"     = toupper(msig$REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE),
  "07_REACTOME_DDR_TELOMERE_SEN" = toupper(msig$REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE),
  "08_GOBP_CELLULAR_SENESCENCE"  = toupper(msig$GOBP_CELLULAR_SENESCENCE),
  "09_Core_CellCycle_Arrest"     = toupper(c("Cdkn2a","Cdkn1a","Cdkn2b","Cdkn2d","Trp53","Rb1","Rbl1","Rbl2","Btg2","Gadd45a","Gadd45b","Glb1","Tp53")),
  "10_SASP_ProInflammatory"      = toupper(c("Il6","Il1a","Il1b","Tnf","Ccl2","Ccl3","Ccl5","Cxcl1","Cxcl2","Cxcl10","Nfkb1","Rela","Ptgs2","Icam1","Ifng")),
  "11_SASP_ECM_Remodeling"       = toupper(c("Mmp2","Mmp3","Mmp9","Mmp12","Mmp13","Mmp14","Timp1","Timp2","Serpine1","Serpine2","Postn","Ctgf","Ccn2","Igfbp3","Igfbp7","Tgfb1")),
  "12_Mito_OXPHOS_Sirtuin"       = toupper(c("Sirt1","Sirt3","Sirt6","Ppargc1a","Ppargc1b","Tfam","Nampt","Ndufs1","Ndufb8","Sdhb","Uqcrc2","Cox4i1","Atp5f1a","Atp5f1b","Cs")),
  "13_DNA_Damage_Telomere_DDR"   = toupper(c("Atm","Atr","Chek1","Chek2","H2ax","H2afx","Tp53bp1","Brca1","Rad51","Parp1","Xrcc5","Xrcc6","Tert","Terf1","Terf2")),
  "14_Nutrient_IGF_Insulin"      = toupper(c("Igf1","Igf1r","Igfbp2","Pappa2","Insr","Irs1","Irs2","Pik3ca","Akt1","Akt2","Mtor","Rptor","Foxo1","Foxo3"))
)

contrasts_w <- rbind(
  OVXE_vs_SC   = c(1, 1, 1),
  OVXC_vs_SC   = c(1, 0, 0),
  SE_vs_SC     = c(0, 1, 0),
  OVXE_vs_OVXC = c(0, 1, 1),
  Interaction  = c(0, 0, 1)
)

fit_ovxe_organ <- function(label, counts_mat, meta_df, design_form) {
  stopifnot(identical(colnames(counts_mat), rownames(meta_df)))
  meta_df$ovx <- factor(meta_df$ovx, levels = c("Sham", "OVX"))
  meta_df$alcohol <- factor(meta_df$alcohol, levels = c("Control", "Alcohol"))
  counts_mat <- counts_mat[rowSums(counts_mat) >= 10, , drop = FALSE]
  X <- model.matrix(design_form, meta_df)
  dds <- DESeq(DESeqDataSetFromMatrix(counts_mat, meta_df, design_form), quiet = TRUE)
  y <- calcNormFactors(DGEList(counts_mat))
  vm <- voom(y, X, plot = FALSE)

  sym <- annotation$Gene_Symbol[match(rownames(counts_mat), annotation$Gene_ID)]
  sym_up <- toupper(sym)

  # Map 14 senescence sets to row indices
  idx_sen <- lapply(sen_sets, function(gs) which(!is.na(sym_up) & sym_up %in% gs))

  de_list <- list()
  cam_list <- list()
  for (cn in rownames(contrasts_w)) {
    cw <- c(rep(0, ncol(X) - 3L), contrasts_w[cn, ])
    res <- results(dds, contrast = cw, independentFiltering = FALSE)
    de_df <- data.frame(
      Gene_ID = rownames(counts_mat),
      Gene_Symbol = sym,
      Gene_Upper = sym_up,
      baseMean = res$baseMean,
      log2FC = res$log2FoldChange,
      lfcSE = res$lfcSE,
      stat = res$stat,
      pvalue = res$pvalue,
      padj = res$padj,
      stringsAsFactors = FALSE
    )
    de_list[[cn]] <- de_df

    cam <- camera(vm, idx_sen, X, contrast = cw, inter.gene.cor = NA, sort = FALSE)
    cam_list[[cn]] <- data.frame(
      Cohort = "OVXE_Rat",
      Organ = label,
      Contrast = cn,
      Module = rownames(cam),
      NGenes = cam$NGenes,
      Correlation = cam$Correlation,
      Direction = cam$Direction,
      PValue = cam$PValue,
      FDR = cam$FDR,
      stringsAsFactors = FALSE
    )
  }
  list(label = label, vm = vm, X = X, sym = sym, sym_up = sym_up,
       de = de_list, cam_sen = do.call(rbind, cam_list))
}

cat("=== [2/5] Fitting Exact 2026-12-09 OVXE Models (4 Replicated Organs) ===\n")
ovxe_fits <- list(
  Bone   = fit_ovxe_organ("WholeBone_n12", bone, bone_m, ~ muscle133_z + ovx * alcohol),
  Muscle = fit_ovxe_organ("TA_n12", as.matrix(rna48[, ta_m$sample]), ta_m, ~ ovx * alcohol),
  Liver  = fit_ovxe_organ("Liver_n12", as.matrix(rna48[, liv_m$sample]), liv_m, ~ ovx * alcohol),
  vWAT   = fit_ovxe_organ("vWAT_n8", fat[, n8], fat_m[n8, ], ~ ovx * alcohol)
)
for (nm in names(ovxe_fits)) {
  d0 <- ovxe_fits[[nm]]$de$OVXE_vs_SC
  cat(sprintf("  %s OVXE/SC DESeq2 BH q<0.05: %d genes\n", ovxe_fits[[nm]]$label, sum(!is.na(d0$padj) & d0$padj < 0.05)))
}

cat("=== [3/5] Loading GSE132040 (Tabula Muris Senis Bulk Lifespan Atlas) ===\n")
tms_meta <- read.csv(gzfile(file.path(data_pub, "GSE132040_MACA_Bulk_metadata.csv.gz")), stringsAsFactors = FALSE, check.names = FALSE)
tms_meta$organ <- sub("_[0-9]+$", "", tms_meta$`source name`)
tms_meta$age_m <- suppressWarnings(as.numeric(tms_meta$`characteristics: age`))
tms_meta$sex   <- tms_meta$`characteristics: sex`
rownames(tms_meta) <- tms_meta$`Sample name`

# Read full GSE132040 count matrix once
tms_raw <- read.csv(gzfile(file.path(data_pub, "GSE132040_counts.csv.gz")), row.names = 1, check.names = FALSE)
colnames(tms_raw) <- sub("\\.gencode\\.vM19$", "", colnames(tms_raw))
# Keep standard gene rows (exclude __no_feature etc.)
tms_raw <- tms_raw[!grepl("^__", rownames(tms_raw)), , drop = FALSE]
cat(sprintf("  Loaded GSE132040: %d genes x %d samples\n", nrow(tms_raw), ncol(tms_raw)))

fit_tms_organ <- function(tms_organ, ovxe_key, mode = c("AllSex_3to27m", "Female_3to21m", "Female_Old18_21_vs_Young3_6")) {
  mode <- match.arg(mode)
  sub_m <- tms_meta[tms_meta$organ == tms_organ & !is.na(tms_meta$age_m) & tms_meta$age_m >= 3 & tms_meta$sex %in% c("f", "m"), , drop = FALSE]
  if (mode == "Female_3to21m") {
    sub_m <- sub_m[sub_m$sex == "f", , drop = FALSE]
  } else if (mode == "Female_Old18_21_vs_Young3_6") {
    sub_m <- sub_m[sub_m$sex == "f" & sub_m$age_m %in% c(3, 6, 18, 21), , drop = FALSE]
    sub_m$age_grp <- factor(ifelse(sub_m$age_m >= 18, "Aged", "Young"), levels = c("Young", "Aged"))
  }
  sub_m$age_yr <- (sub_m$age_m - 3) / 12.0  # per +12 months adult aging
  sub_m$sex <- factor(sub_m$sex, levels = c("f", "m"))
  mat <- as.matrix(tms_raw[, rownames(sub_m), drop = FALSE])
  storage.mode(mat) <- "integer"
  # Filter reliably expressed genes in aged/young organ
  mat <- mat[rowSums(mat >= 10) >= 3, , drop = FALSE]

  if (mode == "AllSex_3to27m") {
    design_form <- ~ sex + age_yr
    coef_name <- "age_yr"
  } else if (mode == "Female_3to21m") {
    design_form <- ~ age_yr
    coef_name <- "age_yr"
  } else {
    design_form <- ~ age_grp
    coef_name <- "age_grp_Aged_vs_Young"
  }
  X <- model.matrix(design_form, sub_m)
  dds <- DESeq(DESeqDataSetFromMatrix(mat, sub_m, design_form), quiet = TRUE)
  res <- results(dds, name = coef_name, independentFiltering = FALSE)
  de_df <- data.frame(
    Gene_Symbol = rownames(mat),
    Gene_Upper = toupper(rownames(mat)),
    baseMean = res$baseMean,
    log2FC = res$log2FoldChange,
    lfcSE = res$lfcSE,
    stat = res$stat,
    pvalue = res$pvalue,
    padj = res$padj,
    stringsAsFactors = FALSE
  )

  # Positive-control limma-voom CAMERA on the exact same 14 senescence/hallmark modules!
  y <- calcNormFactors(DGEList(mat))
  vm <- voom(y, X, plot = FALSE)
  idx_sen <- lapply(sen_sets, function(gs) which(de_df$Gene_Upper %in% gs))
  cam <- camera(vm, idx_sen, X, contrast = ncol(X), inter.gene.cor = NA, sort = FALSE)
  cam_df <- data.frame(
    Cohort = paste0("GSE132040_", mode),
    Organ = paste0(ovxe_key, " (", tms_organ, ")"),
    Contrast = mode,
    Module = rownames(cam),
    NGenes = cam$NGenes,
    Correlation = cam$Correlation,
    Direction = cam$Direction,
    PValue = cam$PValue,
    FDR = cam$FDR,
    stringsAsFactors = FALSE
  )
  cat(sprintf("  TMS %-11s %-27s n=%2d (age %.0f-%.0fm): BH q<0.05 aging DEGs = %d (Up=%d, Dn=%d)\n",
              tms_organ, mode, nrow(sub_m), min(sub_m$age_m), max(sub_m$age_m),
              sum(!is.na(de_df$padj) & de_df$padj < 0.05),
              sum(!is.na(de_df$padj) & de_df$padj < 0.05 & de_df$log2FC > 0),
              sum(!is.na(de_df$padj) & de_df$padj < 0.05 & de_df$log2FC < 0)))
  list(de = de_df, cam = cam_df, n = nrow(sub_m), tms_organ = tms_organ, ovxe_key = ovxe_key, mode = mode)
}

organ_map <- list(
  Bone   = "Bone",
  Muscle = "Limb_Muscle",
  Liver  = "Liver",
  vWAT   = "GAT"
)

tms_all <- list()
tms_fem <- list()
tms_fdisc <- list()
for (ok in names(organ_map)) {
  tms_all[[ok]]   <- fit_tms_organ(organ_map[[ok]], ok, "AllSex_3to27m")
  tms_fem[[ok]]   <- fit_tms_organ(organ_map[[ok]], ok, "Female_3to21m")
  tms_fdisc[[ok]] <- fit_tms_organ(organ_map[[ok]], ok, "Female_Old18_21_vs_Young3_6")
}
# Also fit SCAT & BAT (AllSex & Female) for exploratory R21 iWAT/BAT descriptive comparison
tms_scat_all <- fit_tms_organ("SCAT", "iWAT_exploratory", "AllSex_3to27m")
tms_bat_all  <- fit_tms_organ("BAT",  "BAT_exploratory",  "AllSex_3to27m")
write.csv(tms_scat_all$de, file.path(out_tbl, "TMS_SCAT_AllSex_3to27m_DE.csv"), row.names = FALSE)
write.csv(tms_bat_all$de,  file.path(out_tbl, "TMS_BAT_AllSex_3to27m_DE.csv"),  row.names = FALSE)

cat("=== [4/5] Projecting External Natural-Aging Signatures onto OVXE 4 Organs ===\n")
proj_rows <- list()
cam_aging_rows <- list()

run_projection <- function(tms_list, bench_name) {
  for (ok in names(organ_map)) {
    ov <- ovxe_fits[[ok]]
    tm <- tms_list[[ok]]$de
    # Deduplicate uppercase symbols keeping highest baseMean
    tm_dedup <- tm[order(-tm$baseMean), ]
    tm_dedup <- tm_dedup[!duplicated(tm_dedup$Gene_Upper) & nzchar(tm_dedup$Gene_Upper), ]

    # External top 200 UP & top 200 DOWN natural-aging sets (strictly from GSE132040, zero circularity)
    tm_fin <- tm_dedup[is.finite(tm_dedup$stat) & is.finite(tm_dedup$log2FC), ]
    top_up <- head(tm_fin[order(-tm_fin$stat), "Gene_Upper"], 200)
    top_dn <- head(tm_fin[order( tm_fin$stat), "Gene_Upper"], 200)
    # Also all significant aging DEGs (q < 0.05) if >= 15 genes
    sig_up <- tm_fin$Gene_Upper[!is.na(tm_fin$padj) & tm_fin$padj < 0.05 & tm_fin$log2FC > 0]
    sig_dn <- tm_fin$Gene_Upper[!is.na(tm_fin$padj) & tm_fin$padj < 0.05 & tm_fin$log2FC < 0]

    aging_sets <- list(NaturalAging_Top200_UP = top_up, NaturalAging_Top200_DN = top_dn)
    if (length(sig_up) >= 15) aging_sets$NaturalAging_SigQ05_UP <- sig_up
    if (length(sig_dn) >= 15) aging_sets$NaturalAging_SigQ05_DN <- sig_dn

    idx_ag <- lapply(aging_sets, function(gs) which(!is.na(ov$sym_up) & ov$sym_up %in% gs))

    for (cn in c("OVXE_vs_SC", "OVXC_vs_SC", "SE_vs_SC", "OVXE_vs_OVXC")) {
      de_ov <- ov$de[[cn]]
      de_ov_d <- de_ov[order(-de_ov$baseMean), ]
      de_ov_d <- de_ov_d[!duplicated(de_ov_d$Gene_Upper) & !is.na(de_ov_d$Gene_Upper) & nzchar(de_ov_d$Gene_Upper), ]

      m <- merge(de_ov_d, tm_dedup, by = "Gene_Upper", suffixes = c("_OVXE", "_Aging"))
      m_ok <- m[is.finite(m$log2FC_OVXE) & is.finite(m$log2FC_Aging) & m$baseMean_OVXE >= 10, ]
      rho_all <- suppressWarnings(cor(m_ok$log2FC_OVXE, m_ok$log2FC_Aging, method = "spearman"))
      rho_stat <- suppressWarnings(cor(m_ok$stat_OVXE, m_ok$stat_Aging, method = "spearman"))

      # Concordance on external natural-aging DEGs (q < 0.05)
      m_ag <- m_ok[!is.na(m_ok$padj_Aging) & m_ok$padj_Aging < 0.05, ]
      n_ag <- nrow(m_ag)
      conc_ag <- if (n_ag >= 5) mean(sign(m_ag$log2FC_OVXE) == sign(m_ag$log2FC_Aging)) else NA_real_
      rho_ag  <- if (n_ag >= 5) suppressWarnings(cor(m_ag$log2FC_OVXE, m_ag$log2FC_Aging, method = "spearman")) else NA_real_

      # Concordance on OVXE DEGs (q < 0.05)
      m_ov <- m_ok[!is.na(m_ok$padj_OVXE) & m_ok$padj_OVXE < 0.05, ]
      n_ov <- nrow(m_ov)
      conc_ov <- if (n_ov >= 5) mean(sign(m_ov$log2FC_OVXE) == sign(m_ov$log2FC_Aging)) else NA_real_
      rho_ov  <- if (n_ov >= 5) suppressWarnings(cor(m_ov$log2FC_OVXE, m_ov$log2FC_Aging, method = "spearman")) else NA_real_

      # limma-voom CAMERA on external natural-aging sets inside OVXE
      cw <- c(rep(0, ncol(ov$X) - 3L), contrasts_w[cn, ])
      cam <- camera(ov$vm, idx_ag, ov$X, contrast = cw, inter.gene.cor = NA, sort = FALSE)
      for (sn in rownames(cam)) {
        cam_aging_rows[[length(cam_aging_rows) + 1]] <<- data.frame(
          Benchmark = bench_name,
          Organ = ov$label,
          TMS_Organ = organ_map[[ok]],
          Contrast = cn,
          Aging_Set = sn,
          NGenes = cam[sn, "NGenes"],
          Correlation = cam[sn, "Correlation"],
          Direction = cam[sn, "Direction"],
          Expected_If_Aging = ifelse(grepl("_UP$", sn), "Up", "Down"),
          Matches_Aging_Direction = (cam[sn, "Direction"] == ifelse(grepl("_UP$", sn), "Up", "Down")),
          PValue = cam[sn, "PValue"],
          stringsAsFactors = FALSE
        )
      }

      # Grab Top200 UP & DN camera summary right onto projection table
      up_dir <- cam["NaturalAging_Top200_UP", "Direction"]
      up_p   <- cam["NaturalAging_Top200_UP", "PValue"]
      dn_dir <- cam["NaturalAging_Top200_DN", "Direction"]
      dn_p   <- cam["NaturalAging_Top200_DN", "PValue"]

      proj_rows[[length(proj_rows) + 1]] <<- data.frame(
        Benchmark = bench_name,
        Organ = ov$label,
        TMS_Organ = organ_map[[ok]],
        TMS_n = tms_list[[ok]]$n,
        Contrast = cn,
        N_Shared_Genes = nrow(m_ok),
        Transcriptome_Spearman_LFC = rho_all,
        Transcriptome_Spearman_Stat = rho_stat,
        N_Aging_DEGs_q05 = n_ag,
        Aging_DEGs_SignConc = conc_ag,
        Aging_DEGs_Spearman = rho_ag,
        N_OVXE_DEGs_q05 = n_ov,
        OVXE_DEGs_SignConc = conc_ov,
        OVXE_DEGs_Spearman = rho_ov,
        CAMERA_Top200UP_Dir = up_dir,
        CAMERA_Top200UP_P = up_p,
        CAMERA_Top200DN_Dir = dn_dir,
        CAMERA_Top200DN_P = dn_p,
        stringsAsFactors = FALSE
      )
    }
  }
}

run_projection(tms_all, "GSE132040_AllSex_3to27m")
run_projection(tms_fem, "GSE132040_Female_3to21m")
run_projection(tms_fdisc, "GSE132040_Female_18_21m_vs_3_6m")

proj_df <- do.call(rbind, proj_rows)
cam_ag_df <- do.call(rbind, cam_aging_rows)
# Apply BH across all Top200 tests within each Benchmark x Contrast (8 tests) and across all 32 tests per Benchmark
cam_ag_df$BH_within_Bench_Contrast <- NA_real_
cam_ag_df$BH_within_Bench_AllContrasts <- NA_real_
for (bn in unique(cam_ag_df$Benchmark)) {
  sub_top <- cam_ag_df$Benchmark == bn & grepl("^NaturalAging_Top200", cam_ag_df$Aging_Set)
  cam_ag_df$BH_within_Bench_AllContrasts[sub_top] <- p.adjust(cam_ag_df$PValue[sub_top], method = "BH")
  for (cn in unique(cam_ag_df$Contrast)) {
    sub_bc <- sub_top & cam_ag_df$Contrast == cn
    cam_ag_df$BH_within_Bench_Contrast[sub_bc] <- p.adjust(cam_ag_df$PValue[sub_bc], method = "BH")
  }
}

# Attach BH q-values to proj_df for OVXE/SC etc.
top_up_q <- cam_ag_df[cam_ag_df$Aging_Set == "NaturalAging_Top200_UP", c("Benchmark","Organ","Contrast","BH_within_Bench_Contrast","BH_within_Bench_AllContrasts")]
names(top_up_q)[4:5] <- c("CAMERA_Top200UP_BH8", "CAMERA_Top200UP_BH32")
top_dn_q <- cam_ag_df[cam_ag_df$Aging_Set == "NaturalAging_Top200_DN", c("Benchmark","Organ","Contrast","BH_within_Bench_Contrast","BH_within_Bench_AllContrasts")]
names(top_dn_q)[4:5] <- c("CAMERA_Top200DN_BH8", "CAMERA_Top200DN_BH32")
proj_df <- merge(proj_df, top_up_q, by = c("Benchmark","Organ","Contrast"), sort = FALSE)
proj_df <- merge(proj_df, top_dn_q, by = c("Benchmark","Organ","Contrast"), sort = FALSE)

write.csv(proj_df, file.path(out_tbl, "01_NaturalAging_Projection_Summary.csv"), row.names = FALSE)
write.csv(cam_ag_df, file.path(out_tbl, "02_NaturalAging_CAMERA_Detail.csv"), row.names = FALSE)

# Combine 14-module Senescence CAMERA across OVXE AND GSE132040 Positive Control!
cam_sen_ovxe <- do.call(rbind, lapply(ovxe_fits, function(f) f$cam_sen))
cam_sen_tms_all <- do.call(rbind, lapply(tms_all, function(f) f$cam))
cam_sen_tms_fem <- do.call(rbind, lapply(tms_fem, function(f) f$cam))
cam_sen_all <- rbind(cam_sen_ovxe, cam_sen_tms_all, cam_sen_tms_fem)
write.csv(cam_sen_all, file.path(out_tbl, "03_Senescence_Hallmarks_CAMERA_OVXE_vs_NaturalAging.csv"), row.names = FALSE)

cat("=== [5/5] Extracting Canonical 25 Senescence & Aging-Hallmark Genes ===\n")
canon_genes <- toupper(c(
  "Cdkn2a","Cdkn1a","Cdkn2b","Trp53","Lmnb1","Mki67","Glb1",
  "Il6","Il1b","Tnf","Ccl2","Cxcl1","Gdf15","Fgf21",
  "Serpine1","Mmp3","Mmp2","Postn","Igfbp2","Pappa2",
  "Sirt1","Sirt3","Sirt6","Ppargc1a","Kl"
))
canon_rows <- list()
for (ok in names(organ_map)) {
  ov_de <- ovxe_fits[[ok]]$de$OVXE_vs_SC
  ov_d <- ov_de[order(-ov_de$baseMean), ]; ov_d <- ov_d[!duplicated(ov_d$Gene_Upper), ]
  tm_a <- tms_all[[ok]]$de; tm_a <- tm_a[order(-tm_a$baseMean), ]; tm_a <- tm_a[!duplicated(tm_a$Gene_Upper), ]
  tm_f <- tms_fem[[ok]]$de; tm_f <- tm_f[order(-tm_f$baseMean), ]; tm_f <- tm_f[!duplicated(tm_f$Gene_Upper), ]
  for (g in canon_genes) {
    ro <- ov_d[ov_d$Gene_Upper == g, ]
    ra <- tm_a[tm_a$Gene_Upper == g, ]
    rf <- tm_f[tm_f$Gene_Upper == g, ]
    canon_rows[[length(canon_rows) + 1]] <- data.frame(
      Organ = ovxe_fits[[ok]]$label,
      TMS_Organ = organ_map[[ok]],
      Gene = g,
      OVXE_baseMean = if (nrow(ro)) ro$baseMean[1] else NA_real_,
      OVXE_log2FC   = if (nrow(ro)) ro$log2FC[1] else NA_real_,
      OVXE_p        = if (nrow(ro)) ro$pvalue[1] else NA_real_,
      OVXE_q        = if (nrow(ro)) ro$padj[1] else NA_real_,
      TMS_AllSex_log2FC_perYr = if (nrow(ra)) ra$log2FC[1] else NA_real_,
      TMS_AllSex_q            = if (nrow(ra)) ra$padj[1] else NA_real_,
      TMS_Female_log2FC_perYr = if (nrow(rf)) rf$log2FC[1] else NA_real_,
      TMS_Female_q            = if (nrow(rf)) rf$padj[1] else NA_real_,
      stringsAsFactors = FALSE
    )
  }
}
canon_df <- do.call(rbind, canon_rows)
write.csv(canon_df, file.path(out_tbl, "04_Canonical_25_Senescence_Markers_OVXE_vs_TMS.csv"), row.names = FALSE)

cat("\n================ QUICK CONSOLE SUMMARY ================\n")
cat("\n--- 1. OVXE/SC Projection vs GSE132040 AllSex_3to27m & Female_3to21m ---\n")
p_show <- proj_df[proj_df$Contrast == "OVXE_vs_SC" & proj_df$Benchmark %in% c("GSE132040_AllSex_3to27m", "GSE132040_Female_3to21m"),
                  c("Benchmark","Organ","N_Shared_Genes","Transcriptome_Spearman_LFC","Aging_DEGs_SignConc","OVXE_DEGs_SignConc",
                    "CAMERA_Top200UP_Dir","CAMERA_Top200UP_BH8","CAMERA_Top200DN_Dir","CAMERA_Top200DN_BH8")]
print(p_show, row.names = FALSE)

cat("\n--- 2. Senescence & Aging-Hallmark CAMERA (BH q < 0.10) in OVXE_vs_SC vs TMS AllSex ---\n")
s_show <- cam_sen_all[(cam_sen_all$Cohort == "OVXE_Rat" & cam_sen_all$Contrast == "OVXE_vs_SC") |
                       cam_sen_all$Cohort == "GSE132040_AllSex_3to27m", ]
print(s_show[s_show$FDR < 0.15, c("Cohort","Organ","Module","NGenes","Direction","PValue","FDR")], row.names = FALSE)
cat("\nALL DONE.\n")
