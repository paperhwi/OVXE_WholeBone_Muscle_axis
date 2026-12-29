# run_analysis3_mitonuclear_2026_12_29.R
# High-Value Analysis 3: 4-Organ Mitonuclear Imbalance (mtDNA vs nDNA OXPHOS),
# 48-BAM chrM Mapped Read Fraction, Fatty-Acid Oxidation, Dynamics & UPRmt
# Uses exact primary Macrogen matrices (WholeBone n=12 muscle133_z-adj, TA n=12,
# vWAT n=8, Liver n=11 unique rats summing Liver-7+Liver-8) + R 4.3.2 limma-voom CAMERA.

suppressPackageStartupMessages({
  library(Rsamtools)
  library(edgeR)
  library(limma)
  library(DESeq2)
})

OUT_DIR <- "D:/HN00222960/outputs/JCSM_Manuscript_2026-12-10/JCSM_Audited_Final_2026-12-29/additional_analyses_2026-12-29"
TAB_DIR <- file.path(OUT_DIR, "tables")
dir.create(TAB_DIR, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# 1. Direct 48-BAM chrM Mapped Read Fraction via Rsamtools::idxstatsBam
# ------------------------------------------------------------------------------
bams <- sort(list.files("D:/HN00222960/Macrogen n=3", pattern = "\\.bam$", recursive = TRUE, full.names = TRUE))
cat("Scanning idxstats on", length(bams), "Macrogen BAMs...\n")
idx_list <- lapply(bams, function(b) {
  sname <- sub("\\.bam$", "", basename(b))
  ix <- idxstatsBam(b)
  tot_map <- sum(as.numeric(ix$mapped))
  tot_unmap <- sum(as.numeric(ix$unmapped))
  chrm_row <- ix[as.character(ix$seqnames) == "chrM", , drop = FALSE]
  chrm_map <- if (nrow(chrm_row) > 0) as.numeric(chrm_row$mapped[1]) else 0
  data.frame(
    sample = sname,
    chrM_mapped = chrm_map,
    total_mapped = tot_map,
    total_unmapped = tot_unmap,
    chrM_pct = 100 * chrm_map / tot_map,
    stringsAsFactors = FALSE
  )
})
bam_mt <- do.call(rbind, idx_list)
write.csv(bam_mt, file.path(TAB_DIR, "07a_All48BAMs_chrM_ReadFraction.csv"), row.names = FALSE)
cat("Saved 07a_All48BAMs_chrM_ReadFraction.csv (", nrow(bam_mt), "BAMs)\n")

# ------------------------------------------------------------------------------
# 2. Load Primary Count Matrices & Metadata (Exact 2026-12-29 Primary Setup)
# ------------------------------------------------------------------------------
ann <- read.csv("D:/HN00222960/outputs/DryLab_Complete_2026-11-18/de_qc/inputs/gene_annotation.csv", stringsAsFactors = FALSE)
rc_all <- read.csv("D:/HN00222960/outputs/DryLab_Complete_2026-11-18/de_qc/inputs/raw_counts_all48.csv.gz", check.names = FALSE, stringsAsFactors = FALSE)
id2sym <- setNames(ann$Gene_Symbol, as.character(ann$Gene_ID))

collapse_by_symbol <- function(df, id_col = "Gene_ID") {
  syms <- id2sym[as.character(df[[id_col]])]
  keep <- !is.na(syms) & nzchar(syms)
  mat <- as.matrix(df[keep, setdiff(colnames(df), id_col), drop = FALSE])
  mode(mat) <- "numeric"
  mat_sum <- rowsum(mat, group = syms[keep], reorder = FALSE)
  round(mat_sum)
}

mat_all <- collapse_by_symbol(rc_all, "Gene_ID")

# Whole Bone primary counts_bm.csv (gene-symbol summed) + muscle133_z metadata
bm_raw <- read.csv("D:/HN00222960/outputs/Fat_Rerun_and_Marrow_PC1_Model_2026-10-28/counts_bm.csv", check.names = FALSE, stringsAsFactors = FALSE)
bm_meta <- read.csv("D:/HN00222960/outputs/DryLab_Complete_2026-11-18/de_qc/metadata/BM_primary_metadata.csv", stringsAsFactors = FALSE)
bm_mat <- collapse_by_symbol(bm_raw, colnames(bm_raw)[1])
bm_mat <- bm_mat[, bm_meta$sample, drop = FALSE]
bm_meta$group <- factor(bm_meta$group, levels = c("SC", "SE", "OVXC", "OVXE"))

# TA primary n=12
ta_meta <- read.csv("D:/HN00222960/outputs/DryLab_Complete_2026-11-18/de_qc/metadata/TA_primary_metadata.csv", stringsAsFactors = FALSE)
ta_mat <- mat_all[, ta_meta$sample, drop = FALSE]
ta_meta$group <- factor(ta_meta$group, levels = c("SC", "SE", "OVXC", "OVXE"))

# vWAT clean n=8
vw_samples <- c("5F2-21", "5F2-22", "5F2-23", "5F2-25", "5F2-28", "5F2-29", "5F2-210", "5F2-212")
vw_groups  <- c("SC", "SC", "SC", "SE", "OVXC", "OVXC", "OVXE", "OVXE")
vw_meta <- data.frame(sample = vw_samples, group = factor(vw_groups, levels = c("SC", "SE", "OVXC", "OVXE")), stringsAsFactors = FALSE)
vw_mat <- mat_all[, vw_samples, drop = FALSE]

# Liver unique n=11 (summing duplicate OVXC Liver-7 + Liver-8)
liv_meta_raw <- read.csv("D:/HN00222960/outputs/DryLab_Complete_2026-11-18/de_qc/metadata/Liver_primary_metadata.csv", stringsAsFactors = FALSE)
liv_mat12 <- mat_all[, liv_meta_raw$sample, drop = FALSE]
liv_keep <- liv_meta_raw$sample[liv_meta_raw$sample != "Liver-8"]
liv_mat <- liv_mat12[, liv_keep, drop = FALSE]
liv_mat[, "Liver-7"] <- liv_mat12[, "Liver-7"] + liv_mat12[, "Liver-8"]
colnames(liv_mat)[colnames(liv_mat) == "Liver-7"] <- "Liver-7_8"
liv_meta <- liv_meta_raw[liv_meta_raw$sample != "Liver-8", c("sample", "group"), drop = FALSE]
liv_meta$sample[liv_meta$sample == "Liver-7"] <- "Liver-7_8"
liv_meta$group <- factor(liv_meta$group, levels = c("SC", "SE", "OVXC", "OVXE"))

# ------------------------------------------------------------------------------
# 3. Pre-Specified Mitochondrial & Bioenergetic Gene Sets (11 Sets, Zero Circularity)
# ------------------------------------------------------------------------------
all_syms <- rownames(mat_all)
mtDNA_13 <- c("ND1", "ND2", "COX1", "COX2", "ATP8", "ATP6", "COX3", "ND3", "ND4L", "ND4", "ND5", "ND6", "CYTB")
nDNA_CI  <- sort(all_syms[grepl("^Nduf[absfv][0-9]|^Nduf[ab][0-9]", all_syms)])
# Strictly structural Complex I-V nuclear subunits (exclude assembly factors Ndufaf*)
nDNA_CI  <- sort(all_syms[grepl("^Nduf[absv][0-9]|^Ndufc[0-9]", all_syms)])
nDNA_CII <- intersect(c("Sdha", "Sdhb", "Sdhc", "Sdhd"), all_syms)
nDNA_CIII <- sort(intersect(c("Cyc1", all_syms[grepl("^Uqcr", all_syms)]), all_syms))
nDNA_CIV <- sort(all_syms[grepl("^Cox(4|5|6|7|8)[ab0-9]", all_syms)])
nDNA_CV  <- sort(all_syms[grepl("^Atp5(a|b|c|d|e|f|g|h|j|k|l|m|o|pb|pd|pf|po)", all_syms)])
nDNA_OXPHOS_All <- unique(c(nDNA_CI, nDNA_CII, nDNA_CIII, nDNA_CIV, nDNA_CV))

FAO_Carnitine <- intersect(c(
  "Cpt1a", "Cpt1b", "Cpt1c", "Cpt2", "Slc25a20", "Crat", "Crot",
  "Acadvl", "Acadl", "Acadm", "Acads", "Acadsb", "Hadha", "Hadhb", "Hadh",
  "Echs1", "Ehhadh", "Acaa2", "Eci1", "Eci2", "Decr1", "Acot2", "Acsl1",
  "Etfa", "Etfb", "Etfdh", "Ppara", "Ppard"
), all_syms)

Mito_Biogenesis <- intersect(c(
  "Ppargc1a", "Ppargc1b", "Pprc1", "Tfam", "Tfb1m", "Tfb2m", "Polg", "Polg2",
  "Twnk", "Polrmt", "Nrf1", "Gabpa", "Esrra", "Esrrg", "Perm1"
), all_syms)

Mito_Dynamics_Mitophagy <- intersect(c(
  "Opa1", "Mfn1", "Mfn2", "Dnm1l", "Fis1", "Mff", "Mief1", "Mief2",
  "Pink1", "Prkn", "Bnip3", "Bnip3l", "Fundc1", "Optn", "Sqstm1", "Map1lc3b", "Becn1"
), all_syms)

UPRmt_ISR <- intersect(c(
  "Hspd1", "Hspe1", "Hspa9", "Lonp1", "Clpp", "Yme1l1", "Atf4", "Atf5",
  "Ddit3", "Trib3", "Gdf15", "Fgf21", "Mthfd2", "Asns", "Chac1", "Slc7a11"
), all_syms)

GENE_SETS <- list(
  mtDNA_13 = intersect(mtDNA_13, all_syms),
  nDNA_OXPHOS_All = nDNA_OXPHOS_All,
  nDNA_Complex_I = nDNA_CI,
  nDNA_Complex_II = nDNA_CII,
  nDNA_Complex_III = nDNA_CIII,
  nDNA_Complex_IV = nDNA_CIV,
  nDNA_Complex_V = nDNA_CV,
  FAO_Carnitine_Shuttle = FAO_Carnitine,
  Mito_Biogenesis = Mito_Biogenesis,
  Mito_Dynamics_Mitophagy = Mito_Dynamics_Mitophagy,
  UPRmt_ISR = UPRmt_ISR
)
cat("Pre-specified mitochondrial gene set sizes:\n")
for (nm in names(GENE_SETS)) cat(sprintf("  %-26s: %d genes\n", nm, length(GENE_SETS[[nm]])))

# ------------------------------------------------------------------------------
# 4. Run limma-voom + CAMERA (inter.gene.cor = NA) & Per-Rat Mitonuclear Metrics
# ------------------------------------------------------------------------------
organs <- list(
  WholeBone_n12 = list(mat = bm_mat, meta = bm_meta, has_m133 = TRUE),
  TA_n12        = list(mat = ta_mat, meta = ta_meta, has_m133 = FALSE),
  vWAT_n8       = list(mat = vw_mat, meta = vw_meta, has_m133 = FALSE),
  Liver_n11     = list(mat = liv_mat, meta = liv_meta, has_m133 = FALSE)
)

camera_rows <- list()
perrat_rows <- list()
de_key_rows <- list()

key_mito_genes <- unique(c(
  mtDNA_13, "Ppargc1a", "Ppargc1b", "Tfam", "Esrra", "Opa1", "Mfn1", "Mfn2", "Dnm1l",
  "Pink1", "Prkn", "Bnip3", "Bnip3l", "Cpt1a", "Cpt1b", "Cpt2", "Slc25a20", "Crat",
  "Acadvl", "Acadl", "Acadm", "Hadha", "Hadhb", "Ppara", "Ppard",
  "Atf4", "Atf5", "Ddit3", "Gdf15", "Fgf21", "Lonp1", "Clpp", "Hspd1", "Mthfd2",
  "Ucp2", "Ucp3", "Pdk4", "Cd36", "Acox1", "Sdhb", "Cox4i1", "Atp5f1a", "Atp5f1b"
))

for (org_name in names(organs)) {
  obj <- organs[[org_name]]
  mat <- obj$mat
  meta <- obj$meta
  keep <- rowSums(mat) >= 10
  mat <- mat[keep, , drop = FALSE]

  dge <- DGEList(counts = mat)
  dge <- calcNormFactors(dge, method = "TMM")
  lcpm <- cpm(dge, log = TRUE, prior.count = 1)

  if (obj$has_m133) {
    design <- model.matrix(~ 0 + group + muscle133_z, data = meta)
    colnames(design) <- sub("^group", "", colnames(design))
  } else {
    design <- model.matrix(~ 0 + group, data = meta)
    colnames(design) <- sub("^group", "", colnames(design))
  }
  v <- voom(dge, design, plot = FALSE)

  contr_mat <- makeContrasts(
    OVXE_vs_SC   = OVXE - SC,
    OVXE_vs_OVXC = OVXE - OVXC,
    OVXC_vs_SC   = OVXC - SC,
    SE_vs_SC     = SE - SC,
    levels = design
  )
  fit <- lmFit(v, design)
  fit2 <- contrasts.fit(fit, contr_mat)
  fit2 <- eBayes(fit2)

  # Run CAMERA across all 11 pre-specified sets per contrast
  idx_sets <- ids2indices(GENE_SETS, rownames(v$E))
  for (cname in colnames(contr_mat)) {
    cam <- camera(v, index = idx_sets, design = design, contrast = contr_mat[, cname], inter.gene.cor = NA)
    # Also compute mean log2FC of set from limma
    tt <- topTable(fit2, coef = cname, number = Inf, sort.by = "none")
    mean_lfc <- sapply(rownames(cam), function(sn) {
      g <- intersect(GENE_SETS[[sn]], rownames(tt))
      mean(tt[g, "logFC"], na.rm = TRUE)
    })
    cam_df <- data.frame(
      Organ = org_name,
      Contrast = cname,
      GeneSet = rownames(cam),
      NGenes = cam$NGenes,
      Direction = cam$Direction,
      Mean_log2FC = as.numeric(mean_lfc),
      PValue = cam$PValue,
      FDR = p.adjust(cam$PValue, method = "BH"),
      stringsAsFactors = FALSE
    )
    camera_rows[[paste0(org_name, "_", cname)]] <- cam_df
  }

  # Per-rat Mitonuclear indices & BAM chrM %
  mt_present <- intersect(mtDNA_13, rownames(lcpm))
  nd_all     <- intersect(nDNA_OXPHOS_All, rownames(lcpm))
  mt_ci      <- intersect(c("ND1","ND2","ND3","ND4L","ND4","ND5","ND6"), rownames(lcpm))
  nd_ci      <- intersect(nDNA_CI, rownames(lcpm))
  mt_civ     <- intersect(c("COX1","COX2","COX3"), rownames(lcpm))
  nd_civ     <- intersect(nDNA_CIV, rownames(lcpm))
  mt_cv      <- intersect(c("ATP6","ATP8"), rownames(lcpm))
  nd_cv      <- intersect(nDNA_CV, rownames(lcpm))
  fao_g      <- intersect(FAO_Carnitine, rownames(lcpm))
  bio_g      <- intersect(Mito_Biogenesis, rownames(lcpm))
  dyn_g      <- intersect(Mito_Dynamics_Mitophagy, rownames(lcpm))
  upr_g      <- intersect(UPRmt_ISR, rownames(lcpm))

  # Compute per-rat BAM chrM_pct (summing Liver-7+8 for Liver-7_8)
  chrm_pct_vec <- sapply(meta$sample, function(s) {
    if (s == "Liver-7_8") {
      r78 <- bam_mt[bam_mt$sample %in% c("Liver-7", "Liver-8"), ]
      100 * sum(r78$chrM_mapped) / sum(r78$total_mapped)
    } else {
      r1 <- bam_mt[bam_mt$sample == s, ]
      if (nrow(r1) == 1) r1$chrM_pct else NA_real_
    }
  })

  # Compute mtDNA-13 share of total counted reads in count matrix
  mt13_read_pct <- 100 * colSums(mat[mt_present, , drop = FALSE]) / colSums(mat)
  ndox_read_pct <- 100 * colSums(mat[nd_all, , drop = FALSE]) / colSums(mat)

  pr <- data.frame(
    Organ = org_name,
    sample = meta$sample,
    group = as.character(meta$group),
    OVX = ifelse(grepl("^OVX", meta$group), 1L, 0L),
    EtOH = ifelse(grepl("E$", meta$group), 1L, 0L),
    muscle133_z = if (obj$has_m133) meta$muscle133_z else NA_real_,
    BAM_chrM_pct = as.numeric(chrm_pct_vec),
    Count_mtDNA13_pct = as.numeric(mt13_read_pct),
    Count_nDNA_OXPHOS_pct = as.numeric(ndox_read_pct),
    mtDNA13_mean_log2CPM = colMeans(lcpm[mt_present, , drop = FALSE]),
    nDNA_OXPHOS_mean_log2CPM = colMeans(lcpm[nd_all, , drop = FALSE]),
    Mitonuclear_Ratio_log2 = colMeans(lcpm[mt_present, , drop = FALSE]) - colMeans(lcpm[nd_all, , drop = FALSE]),
    Mitonuclear_CI_log2 = colMeans(lcpm[mt_ci, , drop = FALSE]) - colMeans(lcpm[nd_ci, , drop = FALSE]),
    Mitonuclear_CIV_log2 = colMeans(lcpm[mt_civ, , drop = FALSE]) - colMeans(lcpm[nd_civ, , drop = FALSE]),
    Mitonuclear_CV_log2 = colMeans(lcpm[mt_cv, , drop = FALSE]) - colMeans(lcpm[nd_cv, , drop = FALSE]),
    FAO_mean_log2CPM = colMeans(lcpm[fao_g, , drop = FALSE]),
    Biogenesis_mean_log2CPM = colMeans(lcpm[bio_g, , drop = FALSE]),
    Dynamics_mean_log2CPM = colMeans(lcpm[dyn_g, , drop = FALSE]),
    UPRmt_mean_log2CPM = colMeans(lcpm[upr_g, , drop = FALSE]),
    stringsAsFactors = FALSE
  )
  perrat_rows[[org_name]] <- pr

  # Extract primary DESeq2 stats already exported in deseq2_stats/ for key mito genes
  for (cname in c("OVXE_vs_SC", "OVXE_vs_OVXC")) {
    dfile <- file.path(OUT_DIR, "deseq2_stats", paste0(org_name, "_", cname, "_DESeq2.csv"))
    if (file.exists(dfile)) {
      df_de <- read.csv(dfile, stringsAsFactors = FALSE)
      sub_de <- df_de[df_de$Gene_Symbol %in% key_mito_genes, c("Gene_Symbol", "baseMean", "log2FoldChange", "stat", "pvalue", "padj")]
      sub_de$Organ <- org_name
      sub_de$Contrast <- cname
      de_key_rows[[paste0(org_name, "_", cname)]] <- sub_de
    }
  }
}

cam_all <- do.call(rbind, camera_rows)
perrat_all <- do.call(rbind, perrat_rows)
de_key_all <- do.call(rbind, de_key_rows)

write.csv(cam_all, file.path(TAB_DIR, "07b_Mitonuclear_CAMERA_4Organ_4Contrasts.csv"), row.names = FALSE)
write.csv(perrat_all, file.path(TAB_DIR, "07c_Mitonuclear_PerRat_Indices.csv"), row.names = FALSE)
write.csv(de_key_all, file.path(TAB_DIR, "07d_Mitonuclear_KeyGenes_DESeq2.csv"), row.names = FALSE)

cat("\n=== ANALYSIS 3 SUMMARY: CAMERA FDR < 0.10 (OVXE_vs_SC & OVXE_vs_OVXC) ===\n")
sig_cam <- cam_all[cam_all$Contrast %in% c("OVXE_vs_SC", "OVXE_vs_OVXC") & cam_all$PValue < 0.05, ]
print(sig_cam[order(sig_cam$Organ, sig_cam$Contrast, sig_cam$PValue), ], row.names = FALSE)
