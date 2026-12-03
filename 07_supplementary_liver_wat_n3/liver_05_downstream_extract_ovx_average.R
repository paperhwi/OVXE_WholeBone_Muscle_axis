suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(edgeR))
root <- 'D:/HN00222960'
src <- file.path(root, 'outputs/OVX_Aging_Senescence_2026-10-21/models')
out <- file.path(root, 'outputs/BM_Liver_TA_Downstream_Heatmaps_2026-10-28')
raw <- read.delim(file.path(root, 'Macrogen n=3/result_RNAseq/DEG_result/DataSet5/Raw_data/data.txt'), check.names=FALSE)
for (tissue in c('Liver', 'TA_muscle')) {
  dds <- readRDS(file.path(src, paste0(tissue, '_dds.rds')))
  stopifnot(identical(resultsNames(dds), c('Intercept', 'ovx_OVX_vs_Sham',
      'alcohol_Alcohol_vs_Control', 'ovxOVX.alcoholAlcohol')))
  # Equal-stratum average: 0.5*(OVXC - SC) + 0.5*(OVXE - SE).
  r <- as.data.frame(results(dds, contrast=c(0,1,0,0.5),
      alpha=0.05, independentFiltering=FALSE))
  names(r)[names(r)=='padj'] <- 'DESeq2_BH_q'
  r <- cbind(Gene_ID=rownames(r), r)
  sample_names <- colnames(dds)
  x <- as.matrix(raw[, paste0(sample_names, '_Read_Count')])
  rownames(x) <- as.character(raw$Gene_ID)
  colnames(x) <- sample_names
  storage.mode(x) <- 'integer'
  x <- x[rowSums(x)>=10,,drop=FALSE]
  stopifnot(identical(rownames(x), rownames(dds)))
  X <- model.matrix(~ovx*alcohol, as.data.frame(colData(dds)))
  y <- DGEList(x)
  y <- calcNormFactors(y)
  y <- estimateDisp(y, X, robust=TRUE)
  fit <- glmQLFit(y, X, robust=TRUE)
  eq <- topTags(glmQLFTest(fit, contrast=c(0,1,0,0.5)),
      n=Inf, sort.by='none')$table
  r$edgeR_log2FC <- eq[r$Gene_ID, 'logFC']
  r$edgeR_pvalue <- eq[r$Gene_ID, 'PValue']
  r$edgeR_BH_q <- eq[r$Gene_ID, 'FDR']
  write.csv(r, file.path(out, paste0(tissue, '_OVX_average_all_genes.csv')),
      row.names=FALSE, na='')
  cat(tissue, nrow(r), 'eligible genes;', sum(is.finite(r$pvalue)),
      'finite tests\n')
}
