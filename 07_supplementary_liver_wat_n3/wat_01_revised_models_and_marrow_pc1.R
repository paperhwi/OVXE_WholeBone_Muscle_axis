# Revised fat and marrow models (DESeq2 1.42 + edgeR 4.0 robust QL), eight contrasts each.
# Inputs written by the notebook: counts_fat.csv, counts_bm.csv (raw counts, 12 libraries each), meta_fat.csv, meta_bm.csv
# Output: one gz table per fit: fit_<name>.csv.gz  (Gene_ID, contrast, DESeq2 baseMean/lfc/lfcSE/stat/p/q, edgeR lfc/F/p/q)
suppressMessages({library(DESeq2); library(edgeR)})
args <- commandArgs(trailingOnly = TRUE); wd <- if (length(args)) args[1] else "."
setwd(wd)
GMT <- if (length(args) > 1) args[2] else "rat_GO_gene_sets_10_1000.gmt"
CW <- list(SE_vs_SC = c(0, 1, 0), OVXE_vs_OVXC = c(0, 1, 1), OVXC_vs_SC = c(1, 0, 0), OVXE_vs_SE = c(1, 0, 1),
           OVXE_vs_SC = c(1, 1, 1), OVX_average = c(1, 0, .5), Alcohol_average = c(0, 1, .5), Interaction = c(0, 0, 1))
cvec <- function(cn, w) {
  v <- setNames(numeric(length(cn)), cn)
  io <- grep("^ovx_?OVX(_vs_Sham)?$", cn); ia <- grep("^alcohol_?Alcohol(_vs_Control)?$", cn); ii <- grep("^ovxOVX[.:]alcoholAlcohol$", cn)
  stopifnot(length(io) == 1, length(ia) == 1, length(ii) == 1)
  v[io] <- w[1]; v[ia] <- w[2]; v[ii] <- w[3]; v }
load_set <- function(tissue) {
  cnt <- as.matrix(read.csv(sprintf("counts_%s.csv", tissue), row.names = 1, check.names = FALSE))
  meta <- read.csv(sprintf("meta_%s.csv", tissue), row.names = 1)
  meta$ovx <- factor(meta$ovx, levels = c("Sham", "OVX")); meta$alcohol <- factor(meta$alcohol, levels = c("Control", "Alcohol"))
  stopifnot(all(colnames(cnt) == rownames(meta))); list(cnt = cnt, meta = meta) }
FITS <- list(
  fat_all12   = list(tissue = "fat", drop = character(0),                        form = ~ ovx * alcohol),
  fat_minus24 = list(tissue = "fat", drop = c("5F2-24"),                        form = ~ ovx * alcohol),
  fat_minus3  = list(tissue = "fat", drop = c("5F2-24", "5F2-211", "5F2-26"),   form = ~ ovx * alcohol),
  bm_base     = list(tissue = "bm",  drop = character(0),                        form = ~ ovx * alcohol),
  bm_muscle   = list(tissue = "bm",  drop = character(0),                        form = ~ muscle133_z + ovx * alcohol),
  bm_pc1      = list(tissue = "bm",  drop = character(0),                        form = ~ pc1_z + ovx * alcohol))
for (nm in names(FITS)) {
  f <- FITS[[nm]]; d <- load_set(f$tissue)
  keep <- !(colnames(d$cnt) %in% f$drop); cnt <- d$cnt[, keep]; meta <- d$meta[keep, , drop = FALSE]
  cnt <- cnt[rowSums(cnt) >= 10, ]                       # same filter as the earlier audit (row sum >= 10 over the libraries used)
  cat(nm, ":", ncol(cnt), "libraries,", nrow(cnt), "genes; per group:", paste(table(meta$group)[c("SC","SE","OVXC","OVXE")], collapse = "/"), "\n")
  dds <- DESeq(DESeqDataSetFromMatrix(cnt, meta, f$form), quiet = TRUE); cn <- resultsNames(dds)
  y <- calcNormFactors(DGEList(cnt)); X <- model.matrix(f$form, meta)
  qf <- glmQLFit(estimateDisp(y, X, robust = TRUE), X, robust = TRUE)
  out <- list()
  for (k in names(CW)) {
    r <- results(dds, contrast = cvec(cn, CW[[k]]), independentFiltering = FALSE)
    t <- glmQLFTest(qf, contrast = cvec(colnames(X), CW[[k]]))$table
    out[[k]] <- data.frame(Gene_ID = rownames(r), contrast = k, baseMean = signif(r$baseMean, 4),
      DESeq2_lfc = signif(r$log2FoldChange, 6), DESeq2_lfcSE = signif(r$lfcSE, 4), DESeq2_stat = signif(r$stat, 7),
      DESeq2_p = signif(r$pvalue, 4), DESeq2_q = signif(p.adjust(r$pvalue, "BH"), 4),
      edgeR_lfc = signif(t$logFC, 6), edgeR_F = signif(t$F, 4), edgeR_p = signif(t$PValue, 4), edgeR_q = signif(p.adjust(t$PValue, "BH"), 4))
  }
  gz <- gzfile(sprintf("fit_%s.csv.gz", nm), "w"); write.csv(do.call(rbind, out), gz, row.names = FALSE); close(gz)
}

# ---- pre-ranked GSEA (fgsea multilevel) on the DESeq2 Wald statistic, same GO library and size limits as the 2026-10-19 GSEA ----
suppressMessages(library(fgsea)); set.seed(20261028)
gl <- strsplit(readLines(GMT, warn = FALSE), "\t"); sets <- setNames(lapply(gl, function(x) x[-(1:2)]), sapply(gl, `[`, 1))
GS_CONTRASTS <- c("SE_vs_SC", "OVXE_vs_OVXC", "OVXC_vs_SC", "OVX_average", "Alcohol_average")
for (nm in names(FITS)) {
  d <- read.csv(sprintf("fit_%s.csv.gz", nm), colClasses = c(Gene_ID = "character")); res <- list()
  for (k in GS_CONTRASTS) {
    x <- d[d$contrast == k & is.finite(d$DESeq2_stat) & d$baseMean >= 10, ]
    st <- setNames(x$DESeq2_stat, x$Gene_ID); st <- st[order(-st, names(st))]
    fg <- suppressWarnings(fgsea(sets, st, minSize = 15, maxSize = 500, eps = 0))
    fg$leadingEdge <- vapply(fg$leadingEdge, function(v) paste(head(v, 25), collapse = ";"), "")
    fg$contrast <- k; fg$n_ranked <- length(st); res[[k]] <- as.data.frame(fg)
  }
  gz <- gzfile(sprintf("gsea_%s.csv.gz", nm), "w"); write.csv(do.call(rbind, res), gz, row.names = FALSE); close(gz); cat("GSEA", nm, "done\n")
}
writeLines(capture.output(sessionInfo()), "R_sessionInfo.txt")
cat("done\n")
