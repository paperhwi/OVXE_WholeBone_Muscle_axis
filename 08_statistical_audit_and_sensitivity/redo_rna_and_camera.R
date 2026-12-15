
suppressPackageStartupMessages({library(DESeq2); library(edgeR); library(limma)})
out <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))), "..", "supplementary"))
root <- normalizePath(file.path(out, "..", "..", "..", ".."))
outputs <- file.path(root, "outputs")
mac <- file.path(outputs, "DryLab_Complete_2026-11-18", "de_qc")
oldfit <- file.path(outputs, "Fat_Rerun_and_Marrow_PC1_Model_2026-10-28")
axis <- file.path(outputs, "Muscle_Serum_Adipose_Axis_DeepAnalysis_2026-12-09")
annotation <- read.csv(file.path(mac, "inputs", "gene_annotation.csv"))
groups <- c("SC","SE","OVXC","OVXE")
w <- rbind(SE_vs_SC=c(0,1,0), OVXE_vs_OVXC=c(0,1,1), OVXC_vs_SC=c(1,0,0),
           OVXE_vs_SE=c(1,0,1), OVXE_vs_SC=c(1,1,1), OVX_average=c(1,0,.5),
           Alcohol_average=c(0,1,.5), Interaction=c(0,0,1))
rna48 <- read.csv(gzfile(file.path(mac,"inputs","raw_counts_all48.csv.gz")), row.names=1, check.names=FALSE)
m48 <- read.csv(file.path(mac,"metadata","all48_metadata.csv"))
keys <- c("Igfbp2","Pappa2","Postn","Dlk1","Wnt16","Gdf10","Cthrc1","Igf1","Tgfb1","Cxcl12","Bmp7",
          "Fndc5","Nppc","Fgf13","Hspb6","Pla2g2c","C1qtnf3","Ucn","Adam11","Hmgb1","Ppargc1a",
          "Insr","Rbpj","Bmpr1a","Slc22a5","Esr1","Retn","Mfap4","Serpine2","Zbtb16","Ctgf","Klf15",
          "Col1a1","Gpr132","Gatm","Bcat2","Bckdha","Kyat1","Kyat3","Got2","Aadat")
quoted <- function(x) gsub('"', '', regmatches(x, gregexpr('"[^"]+"', x))[[1]], fixed=TRUE)
a <- readLines(file.path(axis,"scripts","03_adipose_stress_sensors_and_muscle_secretome_benchmark.py"), warn=FALSE)
module_lines <- a[283:296]
gene_sets <- setNames(lapply(module_lines,function(x)quoted(x)[-1]),sapply(module_lines,function(x)quoted(x)[1]))
stopifnot(length(gene_sets)==14L)

fit_tissue <- function(label, x, m, design, camera=FALSE) {
  stopifnot(identical(colnames(x),rownames(m)))
  m$ovx <- factor(m$ovx,levels=c("Sham","OVX"))
  m$alcohol <- factor(m$alcohol,levels=c("Control","Alcohol"))
  x <- x[rowSums(x)>=10,,drop=FALSE]
  X <- model.matrix(design,m)
  dds <- DESeq(DESeqDataSetFromMatrix(x,m,design),quiet=TRUE)
  y <- calcNormFactors(DGEList(x))
  qlf <- glmQLFit(estimateDisp(y,X,robust=TRUE),X,robust=TRUE)
  sym <- annotation$Gene_Symbol[match(rownames(x),annotation$Gene_ID)]
  selected <- !is.na(sym) & sym %in% keys
  totals <- tabulate(match(m$group,groups), nbins=4)
  norm <- counts(dds,normalized=TRUE)
  long <- do.call(rbind,lapply(seq_len(ncol(x)),function(j)
    data.frame(Tissue=label, Sample=colnames(x)[j], Group=m$group[j],
               Gene_ID=rownames(x)[selected], Gene=sym[selected], RawCount=x[selected,j],
               NormalizedCount=norm[selected,j], row.names=NULL)))
  vs <- list()
  de <- list()
  sig <- list()
  if(camera) {
    vm <- voom(y,X,plot=FALSE)
    idx <- lapply(gene_sets,function(x)which(sym %in% x))
  }
  for(k in rownames(w)) {
    contrast <- c(rep(0,ncol(X)-3L), w[k,])
    d <- results(dds,contrast=contrast,independentFiltering=FALSE)
    e <- glmQLFTest(qlf,contrast=contrast)$table
    eq <- p.adjust(e$PValue,"BH")
    ds_sig <- !is.na(d$padj) & d$padj<.05
    er_sig <- !is.na(eq) & eq<.05
    sig[[k]] <- rownames(x)[ds_sig]
    de[[k]] <- data.frame(Tissue=label, Contrast=k, n_SC=totals[1], n_SE=totals[2], n_OVXC=totals[3],
      n_OVXE=totals[4], Residual_df=nrow(X)-qr(X)$rank, DESeq2_tested=sum(is.finite(d$pvalue)),
      edgeR_tested=sum(is.finite(e$PValue)), DESeq2_q05=sum(ds_sig), DESeq2_up=sum(ds_sig & d$log2FoldChange>0),
      DESeq2_down=sum(ds_sig & d$log2FoldChange<0), edgeR_q05=sum(er_sig), Joint_q05=sum(ds_sig&er_sig),
      log2FC_Spearman=cor(d$log2FoldChange,e$logFC,method="spearman",use="complete.obs"))
    vs[[k]] <- data.frame(Tissue=label,Contrast=k,Gene_ID=rownames(x)[selected],Gene=sym[selected],
      DESeq2_log2FC=d$log2FoldChange[selected],SE=d$lfcSE[selected],
      Wald_CI95_low=d$log2FoldChange[selected]-qnorm(.975)*d$lfcSE[selected],
      Wald_CI95_high=d$log2FoldChange[selected]+qnorm(.975)*d$lfcSE[selected],
      DESeq2_p=d$pvalue[selected],DESeq2_q=d$padj[selected],
      edgeR_log2FC=e$logFC[selected],edgeR_p=e$PValue[selected],edgeR_q=eq[selected])
  }
  pathway <- NULL
  if (camera) {
    pathway <- do.call(rbind,lapply(c("OVXE_vs_SC","OVXE_vs_OVXC"),function(k){
      x <- camera(vm,idx,X,contrast=c(0,w[k,]),inter.gene.cor=NA,sort=FALSE)
      data.frame(Contrast=k,Module=rownames(x),x,row.names=NULL)
    }))
  }
  list(de=do.call(rbind,de),effects=do.call(rbind,vs),animals=long,primary=sig[["OVXE_vs_SC"]],
       primary_effect=vs[["OVXE_vs_SC"]],pathway=pathway)
}

bone <- as.matrix(read.csv(file.path(oldfit,"counts_bm.csv"),row.names=1,check.names=FALSE))
bone_m <- read.csv(file.path(oldfit,"meta_bm.csv"),row.names=1)
fat <- as.matrix(read.csv(file.path(oldfit,"counts_fat.csv"),row.names=1,check.names=FALSE))
fat_m <- read.csv(file.path(oldfit,"meta_fat.csv"),row.names=1)
ta_m <- m48[m48$Tissue=="TA",]
rownames(ta_m) <- ta_m$sample
exclude_qc <- c("5F2-24","5F2-211","5F2-26")
n8 <- !rownames(fat_m)%in%c(exclude_qc,"5F2-27")
n9 <- !rownames(fat_m)%in%exclude_qc
v8 <- fit_tissue("vWAT_n8",fat[,n8],fat_m[n8,],~ovx*alcohol,camera=TRUE)
v9 <- fit_tissue("vWAT_n9_ID_sensitivity",fat[,n9],fat_m[n9,],~ovx*alcohol)
ta <- fit_tissue("TA_n12",as.matrix(rna48[,ta_m$sample]),ta_m,~ovx*alcohol)
wb <- fit_tissue("WholeBone_n12",bone,bone_m,~muscle133_z+ovx*alcohol)
fits <- list(wb,ta,v8,v9)
all_counts <- do.call(rbind,lapply(fits,function(f)f$de))
print(all_counts[all_counts$Contrast %in% c("OVXE_vs_SC","OVXE_vs_OVXC","Interaction"),],row.names=FALSE)
write.csv(all_counts,file.path(out,"RNA_method_sensitivity.csv"),row.names=FALSE)
write.csv(do.call(rbind,lapply(fits,function(f)f$effects)),file.path(out,"RNA_selected_effects.csv"),row.names=FALSE,na="")
write.csv(do.call(rbind,lapply(fits,function(f)f$animals)),file.path(out,"RNA_selected_animal_counts.csv"),row.names=FALSE,na="")
write.csv(v8$pathway,file.path(out,"vWAT_camera_limma.csv"),row.names=FALSE)
stopifnot(length(intersect(v8$primary,v9$primary)) == 124)

