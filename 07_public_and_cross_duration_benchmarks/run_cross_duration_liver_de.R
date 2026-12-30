suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(readxl)
})

base_dir <- "D:/HN00222960/outputs/JCSM_Manuscript_2026-12-10/JCSM_Audited_Final_2026-12-29/additional_analyses_2026-12-29/public_liver_timecourse"
out_dir  <- file.path(base_dir, "de_results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 1) GSE346368: 10d+binge NIAAA (IgG1_EtOH n=3 vs IgG1_PF n=3) -> DESeq2
cat("=== 1. GSE346368 (10d+binge NIAAA, full RNA-seq DESeq2) ===\n")
d346 <- read.csv(gzfile(file.path(base_dir, "GSE346368_105_24_NIAAA_Bimagrumab_READS.csv.gz")), check.names = FALSE)
d346 <- d346[!is.na(d346$SYMBOL) & nzchar(d346$SYMBOL), ]
cols346 <- c("Igg1_PF_1", "Igg1_PF_2", "Igg1_PF_3", "Igg1_EtOH_1", "Igg1_EtOH_2", "Igg1_EtOH_3")
mat346 <- rowsum(as.matrix(d346[, cols346]), group = d346$SYMBOL)
mat346 <- round(mat346)
mat346 <- mat346[rowSums(mat346) >= 10, ]
cd346 <- data.frame(cond = factor(c(rep("Ctrl", 3), rep("EtOH", 3)), levels = c("Ctrl", "EtOH")), row.names = cols346)
dds346 <- DESeq(DESeqDataSetFromMatrix(mat346, cd346, ~ cond), quiet = TRUE)
res346 <- as.data.frame(results(dds346, contrast = c("cond", "EtOH", "Ctrl"), independentFiltering = FALSE))
res346$Gene <- rownames(res346)
write.csv(res346[, c("Gene", "baseMean", "log2FoldChange", "stat", "pvalue", "padj")],
          file.path(out_dir, "DE_10d_NIAAA_GSE346368.csv"), row.names = FALSE)
cat(sprintf("  Saved %d genes (FDR<0.05: %d)\n", nrow(res346), sum(res346$padj < 0.05, na.rm = TRUE)))

# 2) GSE280478: 10d+binge NIAAA Female WT (n=4 vs 4, Affy microarray limma)
cat("=== 2. GSE280478 (10d+binge Female WT, limma) ===\n")
e280 <- read.delim(file.path(base_dir, "GSE280478_10d_FemaleWT_expr.tsv"), row.names = 1, check.names = FALSE)
m280 <- read.delim(file.path(base_dir, "GSE280478_10d_FemaleWT_meta.tsv"))
grp280 <- factor(ifelse(grepl("EtOH", m280$title, ignore.case = TRUE), "EtOH", "Ctrl"), levels = c("Ctrl", "EtOH"))
fit280 <- eBayes(lmFit(as.matrix(e280[, m280$gsm]), model.matrix(~ grp280)))
tt280 <- topTable(fit280, coef = 2, number = Inf, sort.by = "none")
tt280$Gene <- rownames(tt280)
write.csv(data.frame(Gene = tt280$Gene, AveExpr = tt280$AveExpr, log2FoldChange = tt280$logFC,
                     stat = tt280$t, pvalue = tt280$P.Value, padj = tt280$adj.P.Val),
          file.path(out_dir, "DE_10d_FemaleWT_GSE280478.csv"), row.names = FALSE)
cat(sprintf("  Saved %d genes (FDR<0.05: %d)\n", nrow(tt280), sum(tt280$adj.P.Val < 0.05, na.rm = TRUE)))

# 3) GSE221713: 3-week Female C57BL/6 EtOH (C1M1-3) vs Pair-fed (C3M1-3) -> log2(FPKM+0.1) limma
cat("=== 3. GSE221713 (3-wk Female C57BL/6 EtOH, limma on log2(FPKM+0.1)) ===\n")
d221 <- as.data.frame(readxl::read_excel(file.path(base_dir, "GSE221713_RNA_Seq.xls"), sheet = 1))
d221 <- d221[!is.na(d221$Gene_name) & nzchar(d221$Gene_name), ]
cols221 <- c("C3M1", "C3M2", "C3M3", "C1M1", "C1M2", "C1M3") # C3M=Pair_fed, C1M=ethanol_fed (verified from GSM!)
mat221 <- rowsum(as.matrix(d221[, cols221]), group = d221$Gene_name)
mat221 <- mat221[rowSums(mat221 > 0.1) >= 2, ]
lmat221 <- log2(mat221 + 0.1)
grp221 <- factor(c(rep("Ctrl", 3), rep("EtOH", 3)), levels = c("Ctrl", "EtOH"))
fit221 <- eBayes(lmFit(lmat221, model.matrix(~ grp221)), trend = TRUE)
tt221 <- topTable(fit221, coef = 2, number = Inf, sort.by = "none")
tt221$Gene <- rownames(tt221)
write.csv(data.frame(Gene = tt221$Gene, AveExpr = tt221$AveExpr, log2FoldChange = tt221$logFC,
                     stat = tt221$t, pvalue = tt221$P.Value, padj = tt221$adj.P.Val),
          file.path(out_dir, "DE_3wk_Female_GSE221713.csv"), row.names = FALSE)
cat(sprintf("  Saved %d genes (FDR<0.05: %d)\n", nrow(tt221), sum(tt221$adj.P.Val < 0.05, na.rm = TRUE)))

# 4) GSE33785: 5-week Male SD Rat Lieber-DeCarli EtOH (n=12) vs CHO (n=12) at t=0 -> limma
cat("=== 4. GSE33785 (5-wk SD Rat Lieber-DeCarli, limma) ===\n")
e337 <- read.delim(file.path(base_dir, "GSE33785_5wk_Rat_expr.tsv"), row.names = 1, check.names = FALSE)
m337 <- read.delim(file.path(base_dir, "GSE33785_5wk_Rat_meta.tsv"))
grp337 <- factor(m337$group, levels = c("Control", "EtOH"))
fit337 <- eBayes(lmFit(as.matrix(e337[, m337$gsm]), model.matrix(~ grp337)))
tt337 <- topTable(fit337, coef = 2, number = Inf, sort.by = "none")
tt337$Gene <- rownames(tt337)
write.csv(data.frame(Gene = tt337$Gene, AveExpr = tt337$AveExpr, log2FoldChange = tt337$logFC,
                     stat = tt337$t, pvalue = tt337$P.Value, padj = tt337$adj.P.Val),
          file.path(out_dir, "DE_5wk_Rat_GSE33785.csv"), row.names = FALSE)
cat(sprintf("  Saved %d genes (FDR<0.05: %d)\n", nrow(tt337), sum(tt337$adj.P.Val < 0.05, na.rm = TRUE)))

# 5) GSE239714: 8-week Female WT 5% EtOH liquid diet (n=4 vs 4) -> limma
cat("=== 5. GSE239714 (8-wk Female WT 5% EtOH, limma) ===\n")
e239 <- read.delim(file.path(base_dir, "GSE239714_8wk_FemaleWT_expr.tsv"), row.names = 1, check.names = FALSE)
m239 <- read.delim(file.path(base_dir, "GSE239714_8wk_FemaleWT_meta.tsv"))
grp239 <- factor(ifelse(grepl("EtOH", m239$title, ignore.case = TRUE), "EtOH", "Ctrl"), levels = c("Ctrl", "EtOH"))
fit239 <- eBayes(lmFit(as.matrix(e239[, m239$gsm]), model.matrix(~ grp239)))
tt239 <- topTable(fit239, coef = 2, number = Inf, sort.by = "none")
tt239$Gene <- rownames(tt239)
write.csv(data.frame(Gene = tt239$Gene, AveExpr = tt239$AveExpr, log2FoldChange = tt239$logFC,
                     stat = tt239$t, pvalue = tt239$P.Value, padj = tt239$adj.P.Val),
          file.path(out_dir, "DE_8wk_FemaleWT_GSE239714.csv"), row.names = FALSE)
cat(sprintf("  Saved %d genes (FDR<0.05: %d)\n", nrow(tt239), sum(tt239$adj.P.Val < 0.05, na.rm = TRUE)))

# 6) GSE269058: 16-week WDA+Saline (n=4) vs Chow (n=3), Tikhanovich lab -> DESeq2
cat("=== 6. GSE269058 (16-wk WDA vs Chow, Tikhanovich lab DESeq2) ===\n")
c269 <- read.delim(file.path(base_dir, "GSE269058_16wk_WDA_counts.tsv"), row.names = 1, check.names = FALSE)
mat269 <- round(as.matrix(c269))
mat269 <- mat269[rowSums(mat269) >= 10, ]
cd269 <- data.frame(cond = factor(c(rep("Ctrl", 3), rep("WDA", 4)), levels = c("Ctrl", "WDA")), row.names = colnames(mat269))
dds269 <- DESeq(DESeqDataSetFromMatrix(mat269, cd269, ~ cond), quiet = TRUE)
res269 <- as.data.frame(results(dds269, contrast = c("cond", "WDA", "Ctrl"), independentFiltering = FALSE))
res269$Gene <- rownames(res269)
write.csv(res269[, c("Gene", "baseMean", "log2FoldChange", "stat", "pvalue", "padj")],
          file.path(out_dir, "DE_16wk_WDA_GSE269058.csv"), row.names = FALSE)
cat(sprintf("  Saved %d genes (FDR<0.05: %d)\n", nrow(res269), sum(res269$padj < 0.05, na.rm = TRUE)))
cat("=== ALL 6 EXTERNAL COHORTS COMPUTED SUCCESSFULLY ===\n")
