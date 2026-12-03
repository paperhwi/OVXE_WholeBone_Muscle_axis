#!/usr/bin/env Rscript
# Unified Liver GO (BP/CC/MF), KEGG, and Reactome ORA & GSEA Pipeline
# Uses DESeq2 Wald statistic (Liver_primary, n=12) across all 9 Liver contrasts
# (all 6 pairwise group contrasts + OVX_average + Alcohol_average + Interaction).

suppressPackageStartupMessages({
  library(DESeq2)
  library(fgsea)
  library(GO.db)
  library(AnnotationDbi)
})

base_dir <- "d:/HN00222960"
pkg_dir  <- file.path(base_dir, "outputs/Liver_Complete_Data_and_Analysis_Package_2026-11-26")
d04_full <- file.path(pkg_dir, "04_Differential_Expression_AllGenes/Liver_primary_n12/full_all37991")
d04_deg  <- file.path(pkg_dir, "04_Differential_Expression_AllGenes/Liver_primary_n12/DEG_padj05_only")
d05      <- file.path(pkg_dir, "05_Pathway_Enrichment_GO_KEGG_Reactome_GSEA")
gs_dir   <- file.path(d05, "gene_sets")
rnk_dir  <- file.path(d05, "ranked_gene_lists")
gsea_dir <- file.path(d05, "GSEA")
ora_dir  <- file.path(d05, "ORA")

for (db in c("GO", "KEGG", "Reactome")) {
  dir.create(file.path(gsea_dir, db), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(ora_dir, db),  recursive = TRUE, showWarnings = FALSE)
}

# 1. Load gene annotation (37,991 genes, NCBI Entrez Gene_ID -> Gene_Symbol)
anno <- read.csv(file.path(pkg_dir, "02_Gene_Annotation_and_Reference/Liver_Gene_Annotation_rn6_NCBI106_all37991.csv"),
                 stringsAsFactors = FALSE, colClasses = c(Gene_ID = "character"))
id2sym <- setNames(ifelse(is.na(anno$Gene_Symbol) | anno$Gene_Symbol == "", anno$Gene_ID, anno$Gene_Symbol),
                   anno$Gene_ID)

# 2. Compute 6th pairwise contrast OVXC_vs_SE from saved Liver_primary_dds.rds
dds_path <- file.path(base_dir, "outputs/DryLab_Complete_2026-11-18/de_qc/models/Liver_primary_dds.rds")
if (file.exists(dds_path)) {
  cat("Computing 6th pairwise contrast OVXC_vs_SE from Liver_primary_dds.rds ...\n")
  dds <- readRDS(dds_path)
  res <- results(dds, contrast = c("group", "OVXC", "SE"), independentFiltering = FALSE, pAdjustMethod = "BH")
  res_df <- as.data.frame(res)
  res_df$Gene_ID <- rownames(res_df)
  res_df$CI95_low  <- res_df$log2FoldChange - qnorm(0.975) * res_df$lfcSE
  res_df$CI95_high <- res_df$log2FoldChange + qnorm(0.975) * res_df$lfcSE

  full_df <- merge(anno[, c("Gene_ID", "Gene_Symbol", "Description", "gene_biotype")],
                   res_df[, c("Gene_ID", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "CI95_low", "CI95_high")],
                   by = "Gene_ID", all.x = TRUE, sort = FALSE)
  # Preserve original gene order
  full_df <- full_df[match(anno$Gene_ID, full_df$Gene_ID), ]
  full_df$eligible      <- full_df$Gene_ID %in% rownames(dds)
  full_df$rank_eligible <- is.finite(full_df$stat)
  full_df$model         <- "Liver_primary"
  full_df$contrast      <- "OVXC_vs_SE"
  full_df <- full_df[, c("Gene_ID", "Gene_Symbol", "Description", "gene_biotype", "eligible",
                         "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj",
                         "CI95_low", "CI95_high", "rank_eligible", "model", "contrast")]
  write.csv(full_df, file.path(d04_full, "Liver_primary__OVXC_vs_SE_all37991.csv"), row.names = FALSE)

  deg_df <- full_df[!is.na(full_df$padj) & full_df$padj < 0.05, ]
  deg_df <- deg_df[order(deg_df$padj, deg_df$pvalue), ]
  write.csv(deg_df, file.path(d04_deg, "Liver_primary__OVXC_vs_SE_DEG_padj05.csv"), row.names = FALSE)

  rk <- full_df[is.finite(full_df$stat), ]
  rk <- rk[order(-rk$stat), ]
  write.table(rk[, c("Gene_ID", "stat")],
              file.path(rnk_dir, "Liver_primary__OVXC_vs_SE__EntrezID_WaldStat.rnk"),
              sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
  rk_s <- rk[!is.na(rk$Gene_Symbol) & nzchar(trimws(rk$Gene_Symbol)), ]
  rk_s <- rk_s[order(-abs(rk_s$stat)), ]
  rk_s <- rk_s[!duplicated(rk_s$Gene_Symbol), ]
  rk_s <- rk_s[order(-rk_s$stat), ]
  write.table(rk_s[, c("Gene_Symbol", "stat")],
              file.path(rnk_dir, "Liver_primary__OVXC_vs_SE__GeneSymbol_WaldStat.rnk"),
              sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
  cat(sprintf("  OVXC_vs_SE: %d DEGs (padj < 0.05)\n", nrow(deg_df)))
}

# 3. Helper to read GMT file (returns list of pathways + term name lookup)
read_gmt_with_names <- function(path) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  pathways <- list()
  names_map <- character()
  for (ln in lines) {
    parts <- strsplit(ln, "\t", fixed = TRUE)[[1]]
    if (length(parts) >= 3) {
      tid <- parts[1]
      tname <- parts[2]
      genes <- unique(parts[3:length(parts)])
      genes <- genes[nzchar(genes)]
      if (length(genes) > 0) {
        pathways[[tid]] <- genes
        names_map[tid] <- tname
      }
    }
  }
  list(pathways = pathways, names = names_map)
}

cat("Loading GMT gene sets ...\n")
go_gmt   <- read_gmt_with_names(file.path(gs_dir, "rat_GO_gene_sets_10_1000.gmt"))
kegg_gmt <- read_gmt_with_names(file.path(gs_dir, "rat_KEGG.gmt"))
reac_gmt <- read_gmt_with_names(file.path(gs_dir, "rat_Reactome.gmt"))

# Map GO IDs to BP / CC / MF ontology via GO.db
go_ids <- names(go_gmt$pathways)
go_ont <- tryCatch({
  m <- AnnotationDbi::select(GO.db, keys = go_ids, columns = "ONTOLOGY", keytype = "GOID")
  setNames(m$ONTOLOGY, m$GOID)
}, error = function(e) setNames(rep(NA_character_, length(go_ids)), go_ids))

cat(sprintf("Loaded GMTs -> GO: %d, KEGG: %d, Reactome: %d\n",
            length(go_gmt$pathways), length(kegg_gmt$pathways), length(reac_gmt$pathways)))

# 4. ORA helper (Hypergeometric / one-sided Fisher test + BH FDR)
run_ora <- function(query_ids, universe_ids, gmt_obj, db_name, contrast_name, direction,
                    min_size = 5, max_size = 1000, ont_map = NULL) {
  query_ids <- intersect(unique(query_ids), universe_ids)
  N <- length(universe_ids)
  n <- length(query_ids)
  if (n < 3) return(data.frame())

  pws <- gmt_obj$pathways
  tids <- names(pws)
  res_list <- vector("list", length(tids))
  idx <- 0L
  for (tid in tids) {
    gs <- intersect(pws[[tid]], universe_ids)
    K <- length(gs)
    if (K < min_size || K > max_size) next
    ov <- intersect(gs, query_ids)
    k <- length(ov)
    if (k == 0L) next
    pval <- phyper(k - 1L, K, N - K, n, lower.tail = FALSE)
    fe <- (k / n) / (K / N)
    idx <- idx + 1L
    res_list[[idx]] <- data.frame(
      Database = db_name,
      Sub_Ontology = if (!is.null(ont_map)) unname(ont_map[tid]) else db_name,
      contrast = contrast_name,
      direction = direction,
      Term_ID = tid,
      Term_Name = unname(gmt_obj$names[tid]),
      overlap_count = k,
      term_size_in_universe = K,
      query_size = n,
      universe_size = N,
      gene_ratio = round(k / n, 6),
      bg_ratio = round(K / N, 6),
      fold_enrichment = round(fe, 4),
      pvalue = pval,
      overlap_GeneIDs = paste(ov, collapse = ";"),
      overlap_GeneSymbols = paste(unname(id2sym[ov]), collapse = ";"),
      stringsAsFactors = FALSE
    )
  }
  if (idx == 0L) return(data.frame())
  df <- do.call(rbind, res_list[seq_len(idx)])
  df$padj <- p.adjust(df$pvalue, method = "BH")
  df <- df[order(df$padj, df$pvalue), ]
  df
}

# 5. Run GSEA + ORA across all 9 Liver_primary contrasts
contrasts <- c("SE_vs_SC", "OVXC_vs_SC", "OVXE_vs_SC",
               "OVXE_vs_OVXC", "OVXE_vs_SE", "OVXC_vs_SE",
               "OVX_average", "Alcohol_average", "Interaction")

dbs <- list(
  GO       = list(gmt = go_gmt,   ont = go_ont),
  KEGG     = list(gmt = kegg_gmt, ont = NULL),
  Reactome = list(gmt = reac_gmt, ont = NULL)
)

all_gsea <- list(GO = list(), KEGG = list(), Reactome = list())
all_ora  <- list(GO = list(), KEGG = list(), Reactome = list())
summary_rows <- list()

set.seed(20261126)
for (ctr in contrasts) {
  cat(sprintf("\n=== Processing contrast: %s ===\n", ctr))
  de_file <- file.path(d04_full, sprintf("Liver_primary__%s_all37991.csv", ctr))
  de <- read.csv(de_file, stringsAsFactors = FALSE, colClasses = c(Gene_ID = "character"))

  # Ranked gene list (DESeq2 Wald stat)
  rk_df <- de[is.finite(de$stat), ]
  stats <- setNames(rk_df$stat, rk_df$Gene_ID)
  stats <- sort(stats, decreasing = TRUE)

  # ORA universe & DEG sets (padj < 0.05)
  univ <- de$Gene_ID[!is.na(de$padj)]
  deg_all  <- de$Gene_ID[!is.na(de$padj) & de$padj < 0.05]
  deg_up   <- de$Gene_ID[!is.na(de$padj) & de$padj < 0.05 & de$log2FoldChange > 0]
  deg_down <- de$Gene_ID[!is.na(de$padj) & de$padj < 0.05 & de$log2FoldChange < 0]

  for (db_name in names(dbs)) {
    gmt_obj <- dbs[[db_name]]$gmt
    ont_map <- dbs[[db_name]]$ont

    # --- GSEA (fgseaMultilevel) ---
    set.seed(20261126)
    fg <- suppressWarnings(
      fgseaMultilevel(pathways = gmt_obj$pathways, stats = stats,
                      minSize = 10, maxSize = 1000, eps = 0.0, nPermSimple = 10000)
    )
    fg_df <- as.data.frame(fg)
    fg_df$Term_ID <- fg_df$pathway
    fg_df$Term_Name <- unname(gmt_obj$names[fg_df$Term_ID])
    fg_df$Database <- db_name
    fg_df$Sub_Ontology <- if (!is.null(ont_map)) unname(ont_map[fg_df$Term_ID]) else db_name
    fg_df$contrast <- ctr
    fg_df$leadingEdge_count <- vapply(fg_df$leadingEdge, length, integer(1))
    fg_df$leadingEdge_GeneIDs <- vapply(fg_df$leadingEdge, function(v) paste(v, collapse = ";"), character(1))
    fg_df$leadingEdge_GeneSymbols <- vapply(fg_df$leadingEdge, function(v) paste(unname(id2sym[v]), collapse = ";"), character(1))

    out_gsea <- fg_df[, c("Database", "Sub_Ontology", "contrast", "Term_ID", "Term_Name",
                          "size", "ES", "NES", "pval", "padj", "log2err",
                          "leadingEdge_count", "leadingEdge_GeneIDs", "leadingEdge_GeneSymbols")]
    out_gsea <- out_gsea[order(out_gsea$padj, out_gsea$pval), ]
    write.csv(out_gsea, file.path(gsea_dir, db_name, sprintf("Liver_primary__%s__%s_GSEA_all.csv", ctr, db_name)), row.names = FALSE)
    sig_gsea <- out_gsea[!is.na(out_gsea$padj) & out_gsea$padj < 0.05, ]
    write.csv(sig_gsea, file.path(gsea_dir, db_name, sprintf("Liver_primary__%s__%s_GSEA_FDR05.csv", ctr, db_name)), row.names = FALSE)
    all_gsea[[db_name]][[ctr]] <- out_gsea

    # --- ORA (All / Up / Down DEGs at padj < 0.05) ---
    ora_parts <- list(
      run_ora(deg_all,  univ, gmt_obj, db_name, ctr, "All_DEG_padj05",  ont_map = ont_map),
      run_ora(deg_up,   univ, gmt_obj, db_name, ctr, "Up_DEG_padj05",   ont_map = ont_map),
      run_ora(deg_down, univ, gmt_obj, db_name, ctr, "Down_DEG_padj05", ont_map = ont_map)
    )
    ora_parts <- ora_parts[vapply(ora_parts, nrow, integer(1)) > 0]
    out_ora <- if (length(ora_parts) > 0) do.call(rbind, ora_parts) else data.frame()
    if (nrow(out_ora) > 0) {
      write.csv(out_ora, file.path(ora_dir, db_name, sprintf("Liver_primary__%s__%s_ORA_all.csv", ctr, db_name)), row.names = FALSE)
      sig_ora <- out_ora[!is.na(out_ora$padj) & out_ora$padj < 0.05, ]
      write.csv(sig_ora, file.path(ora_dir, db_name, sprintf("Liver_primary__%s__%s_ORA_FDR05.csv", ctr, db_name)), row.names = FALSE)
      all_ora[[db_name]][[ctr]] <- out_ora
      n_ora_sig <- nrow(sig_ora)
    } else {
      n_ora_sig <- 0L
    }

    summary_rows[[length(summary_rows) + 1L]] <- data.frame(
      contrast = ctr,
      Database = db_name,
      n_ranked_genes = length(stats),
      n_DEGs_padj05 = length(deg_all),
      n_Up_DEGs = length(deg_up),
      n_Down_DEGs = length(deg_down),
      GSEA_tested_sets = nrow(out_gsea),
      GSEA_FDR05 = nrow(sig_gsea),
      GSEA_FDR05_posNES = sum(sig_gsea$NES > 0, na.rm = TRUE),
      GSEA_FDR05_negNES = sum(sig_gsea$NES < 0, na.rm = TRUE),
      ORA_FDR05_total_rows = n_ora_sig,
      stringsAsFactors = FALSE
    )
    cat(sprintf("  %-8s | GSEA FDR<0.05: %4d (+%d / -%d) | ORA FDR<0.05: %4d\n",
                db_name, nrow(sig_gsea),
                sum(sig_gsea$NES > 0, na.rm = TRUE),
                sum(sig_gsea$NES < 0, na.rm = TRUE),
                n_ora_sig))
  }
}

# 6. Write combined master tables & summary
for (db_name in names(dbs)) {
  g_all <- do.call(rbind, all_gsea[[db_name]])
  write.csv(g_all, file.path(gsea_dir, sprintf("Liver_primary_ALL9contrasts_%s_GSEA_all.csv", db_name)), row.names = FALSE)
  write.csv(g_all[!is.na(g_all$padj) & g_all$padj < 0.05, ],
            file.path(gsea_dir, sprintf("Liver_primary_ALL9contrasts_%s_GSEA_FDR05.csv", db_name)), row.names = FALSE)

  o_list <- all_ora[[db_name]]
  o_list <- o_list[vapply(o_list, function(x) is.data.frame(x) && nrow(x) > 0, logical(1))]
  if (length(o_list) > 0) {
    o_all <- do.call(rbind, o_list)
    write.csv(o_all, file.path(ora_dir, sprintf("Liver_primary_ALL9contrasts_%s_ORA_all.csv", db_name)), row.names = FALSE)
    write.csv(o_all[!is.na(o_all$padj) & o_all$padj < 0.05, ],
              file.path(ora_dir, sprintf("Liver_primary_ALL9contrasts_%s_ORA_FDR05.csv", db_name)), row.names = FALSE)
  }
}

sum_df <- do.call(rbind, summary_rows)
write.csv(sum_df, file.path(d05, "Liver_Enrichment_Summary_GO_KEGG_Reactome.csv"), row.names = FALSE)

# Save R sessionInfo for full reproducibility
writeLines(capture.output(sessionInfo()), file.path(d05, "scripts/R_enrichment_sessionInfo.txt"))
cat("\nUnified Liver GO/KEGG/Reactome ORA & GSEA pipeline finished successfully!\n")
