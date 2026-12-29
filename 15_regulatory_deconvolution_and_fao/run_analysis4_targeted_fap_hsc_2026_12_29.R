suppressPackageStartupMessages(library(DESeq2))
OUT_DIR <- "D:/HN00222960/outputs/JCSM_Manuscript_2026-12-10/JCSM_Audited_Final_2026-12-29/additional_analyses_2026-12-29"
TAB_DIR <- file.path(OUT_DIR, "tables")

ann <- read.csv("D:/HN00222960/outputs/DryLab_Complete_2026-11-18/de_qc/inputs/gene_annotation.csv", stringsAsFactors = FALSE)
rc_all <- read.csv("D:/HN00222960/outputs/DryLab_Complete_2026-11-18/de_qc/inputs/raw_counts_all48.csv.gz", check.names = FALSE, stringsAsFactors = FALSE)
id2sym <- setNames(ann$Gene_Symbol, as.character(ann$Gene_ID))
syms <- id2sym[as.character(rc_all$Gene_ID)]
keep_s <- !is.na(syms) & nzchar(syms)
mat_all <- round(rowsum(as.matrix(rc_all[keep_s, -1]), group = syms[keep_s], reorder = FALSE))

frac <- read.csv(file.path(TAB_DIR, "08a_4Organ_BulkDeconv_PerRat_Fractions.csv"), stringsAsFactors = FALSE)

# 1. TA adjusted for Mouse-TA FAP % (where FAP is cleanly nonzero 2.8-4.3%)
ta_meta <- read.csv("D:/HN00222960/outputs/DryLab_Complete_2026-11-18/de_qc/metadata/TA_primary_metadata.csv", stringsAsFactors = FALSE)
f_ta <- frac[frac$Organ == "TA_n12_MouseSens" & frac$CellType == "FAP", c("sample", "Pct_DWLS")]
ta_meta <- merge(ta_meta, f_ta, by = "sample", sort = FALSE)
ta_meta$FAP_z <- as.numeric(scale(ta_meta$Pct_DWLS))
ta_meta$group <- factor(ta_meta$group, levels = c("SC", "SE", "OVXC", "OVXE"))
ta_mat <- mat_all[, ta_meta$sample]
ta_mat <- ta_mat[rowSums(ta_mat) >= 10, ]
dds_ta <- DESeq(DESeqDataSetFromMatrix(ta_mat, ta_meta, ~ FAP_z + group), quiet = TRUE)
res_ta <- as.data.frame(results(dds_ta, contrast = c("group", "OVXE", "SC"), independentFiltering = FALSE))
ta_genes <- c("Sfrp2","Col6a6","Fap","Dgat2","Myod1","Sdc4","Fndc5","Wnt16","Nppc","Pla2g2c","Cpt1b","Ppara","Bnip3")
cat("=== TA adjusted for Mouse-snRNA FAP % (OVXE vs SC; n_DEGs =", sum(res_ta$padj < 0.05, na.rm=TRUE), ") ===\n")
print(round(res_ta[ta_genes, c("log2FoldChange", "pvalue", "padj")], 5))

# 2. Liver adjusted for HSC_Stellate % ONLY (non-collinear stromal check for Col1a1/Spp1/zonation)
liv_meta_raw <- read.csv("D:/HN00222960/outputs/DryLab_Complete_2026-11-18/de_qc/metadata/Liver_primary_metadata.csv", stringsAsFactors = FALSE)
liv_mat12 <- mat_all[, liv_meta_raw$sample]
liv_mat <- liv_mat12[, liv_meta_raw$sample != "Liver-8"]
liv_mat[, "Liver-7"] <- liv_mat12[, "Liver-7"] + liv_mat12[, "Liver-8"]
colnames(liv_mat)[colnames(liv_mat) == "Liver-7"] <- "Liver-7_8"
liv_meta <- liv_meta_raw[liv_meta_raw$sample != "Liver-8", c("sample", "group")]
liv_meta$sample[liv_meta$sample == "Liver-7"] <- "Liver-7_8"
f_hsc <- frac[frac$Organ == "Liver_n11" & frac$CellType == "HSC_Stellate", c("sample", "Pct_DWLS")]
liv_meta <- merge(liv_meta, f_hsc, by = "sample", sort = FALSE)
liv_meta <- liv_meta[match(colnames(liv_mat), liv_meta$sample), ]
liv_meta$HSC_z <- as.numeric(scale(liv_meta$Pct_DWLS))
liv_meta$group <- factor(liv_meta$group, levels = c("SC", "SE", "OVXC", "OVXE"))
liv_mat <- liv_mat[rowSums(liv_mat) >= 10, ]
dds_liv <- DESeq(DESeqDataSetFromMatrix(liv_mat, liv_meta, ~ HSC_z + group), quiet = TRUE)
res_liv <- as.data.frame(results(dds_liv, contrast = c("group", "OVXE", "SC"), independentFiltering = FALSE))
liv_genes <- c("Sds","Gpt","Gls2","Ass1","Asl","Rhbg","Col1a1","Srebf1","Fasn","Lifr","Ghr","Spp1","Ahsg","Nucb2","A1bg","Crat","Cpt2")
cat("\n=== Liver adjusted for HSC_Stellate % (OVXE vs SC; n_DEGs =", sum(res_liv$padj < 0.05, na.rm=TRUE), ") ===\n")
print(round(res_liv[liv_genes, c("log2FoldChange", "pvalue", "padj")], 5))

out_t <- rbind(
  data.frame(Organ="TA_n12", Covariate="Mouse_FAP_z", Gene_Symbol=ta_genes, res_ta[ta_genes, c("log2FoldChange","pvalue","padj")], row.names=NULL),
  data.frame(Organ="Liver_n11", Covariate="HSC_Stellate_z", Gene_Symbol=liv_genes, res_liv[liv_genes, c("log2FoldChange","pvalue","padj")], row.names=NULL)
)
write.csv(out_t, file.path(TAB_DIR, "08g_Targeted_TA_FAP_and_Liver_HSC_DESeq2.csv"), row.names = FALSE)
