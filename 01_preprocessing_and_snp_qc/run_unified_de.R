options(stringsAsFactors=FALSE, warn=1)
suppressPackageStartupMessages({library(DESeq2);library(edgeR);library(jsonlite)})
out <- 'D:/HN00222960/outputs/DryLab_Complete_2026-11-18/de_qc'
args <- commandArgs(trailingOnly=TRUE)
stage <- if(length(args))args[1]else'all'
raw <- as.matrix(read.csv(gzfile(file.path(out,'inputs/raw_counts_all48.csv.gz')),row.names=1,check.names=FALSE))
storage.mode(raw)<-'integer'
ann <- read.csv(file.path(out,'inputs/gene_annotation.csv'),colClasses=c(Gene_ID='character'))
meta <- read.csv(file.path(out,'metadata/all48_metadata.csv'),check.names=FALSE)
rownames(meta)<-meta$sample
candidates<-read.csv(file.path(out,'inputs/candidate_genes.csv'),colClasses=c(Gene_ID='character'))
stopifnot(identical(rownames(raw),ann$Gene_ID),setequal(colnames(raw),meta$sample))
writeLines(capture.output(sessionInfo()),file.path(out,'R_sessionInfo.txt'))
allfits <- list(
 BM_primary=list(tissue='Bone',drop=character(),cov='muscle133_z'),
 Liver_primary=list(tissue='Liver',drop=character(),cov=character()),
 TA_primary=list(tissue='TA',drop=character(),cov=character()),
 Fat_all12_primary=list(tissue='Fat',drop=character(),cov=character()),
 Fat_n11_primary=list(tissue='Fat',drop='5F2-24',cov=character()),
 Fat_n9_primary=list(tissue='Fat',drop=c('5F2-24','5F2-26','5F2-211'),cov=character()),
 BM_clock=list(tissue='Bone',drop=character(),cov=c('muscle133_z','clock_z')),
 Liver_clock=list(tissue='Liver',drop=character(),cov='clock_z'),
 TA_clock=list(tissue='TA',drop=character(),cov='clock_z'),
 Fat_all12_clock=list(tissue='Fat',drop=character(),cov='clock_z'),
 Fat_n11_clock=list(tissue='Fat',drop='5F2-24',cov='clock_z'),
 Fat_n9_clock=list(tissue='Fat',drop=c('5F2-24','5F2-26','5F2-211'),cov='clock_z'),
 Liver_clean10_primary=list(tissue='Liver',drop=c('Liver-7','Liver-8'),cov=character()),
 Liver_clean10_clock=list(tissue='Liver',drop=c('Liver-7','Liver-8'),cov='clock_z'),
 BM_unadjusted=list(tissue='Bone',drop=character(),cov=character()),
 BM_pc1=list(tissue='Bone',drop=character(),cov='pc1_z'),
 BM_muscle_Bcell=list(tissue='Bone',drop=character(),cov=c('muscle133_z','Bcell_z')),
 BM_muscle_cartilage=list(tissue='Bone',drop=character(),cov=c('muscle133_z','cartilage_z'))
)
for(nm in c('BM','Liver','TA','Fat_all12','Fat_n11','Fat_n9')) {
 f<-allfits[[paste0(nm,'_primary')]];f$strict<-TRUE;allfits[[paste0(nm,'_strictfilter')]]<-f
}
if(stage=='primary') allfits<-allfits[grepl('_primary$',names(allfits))&!grepl('clean10',names(allfits))]
if(stage=='sensitivity') allfits<-allfits[!grepl('_primary$',names(allfits))|grepl('clean10',names(allfits))]
if(stage=='clock') allfits<-allfits[grepl('_clock$',names(allfits))]
if(stage=='extra') allfits<-allfits[c('Liver_clean10_primary','BM_unadjusted','BM_pc1','BM_muscle_Bcell','BM_muscle_cartilage')]
if(stage=='strict') allfits<-allfits[grepl('_strictfilter$',names(allfits))]
if(stage=='one' && length(args)>1)allfits<-allfits[args[2]]
gzwrite<-function(x,path){con<-gzfile(path,'wt');write.csv(x,con,row.names=FALSE,na='');close(con)}
zscore<-function(x){if(sd(x)==0)return(rep(0,length(x)));(x-mean(x))/sd(x)}
summary_list<-list();cand_list<-list();design_list<-list()
for(nm in names(allfits)) {
 if(file.exists(file.path(out,'models',paste0(nm,'.done')))){cat(nm,'already complete\n');next}
 f<-allfits[[nm]]; cat(format(Sys.time()),nm,'START\n');flush.console()
 tryCatch({
 m<-meta[meta$Tissue==f$tissue & !meta$sample%in%f$drop,,drop=FALSE]
 m$group<-factor(m$group,levels=c('SC','SE','OVXC','OVXE'))
 m<-m[order(m$group,m$sample),,drop=FALSE]
 form<-reformulate(c(f$cov,'group'))
 x<-raw[,m$sample,drop=FALSE]
 keep<-if(isTRUE(f$strict))rowSums(x>=10)>=3 else rowSums(x)>=10
 X<-model.matrix(form,m);rk<-qr(X)$rank
 stopifnot(nrow(m)>rk,rk==ncol(X),!anyNA(X),all(table(m$group)>0))
 write.csv(m,file.path(out,'metadata',paste0(nm,'_metadata.csv')),row.names=FALSE,na='')
 write.csv(data.frame(sample=m$sample,X,check.names=FALSE),file.path(out,'qc',paste0(nm,'_design_matrix.csv')),row.names=FALSE)
 dg<-data.frame(model=nm,formula=deparse(form),n=nrow(m),p=ncol(X),rank=rk,residual_df=nrow(m)-rk,condition_number=kappa(X,exact=TRUE),fit_genes=sum(keep),filter=if(isTRUE(f$strict))'count>=10_in>=3_samples'else'countsum>=10')
 write.csv(dg,file.path(out,'qc',paste0(nm,'_design_diagnostics.csv')),row.names=FALSE)
 if(length(f$cov)){
  cv<-do.call(rbind,lapply(f$cov,function(cn){other<-setdiff(c(f$cov,'group'),cn);r2<-summary(lm(reformulate(other,response=cn),data=m))$r.squared;data.frame(model=nm,covariate=cn,R2_explained_by_other_design_terms=r2,VIF=1/(1-r2))}))
  write.csv(cv,file.path(out,'qc',paste0(nm,'_covariate_VIF.csv')),row.names=FALSE)
 }
 dds<-DESeqDataSetFromMatrix(x[keep,,drop=FALSE],m,design=form)
 dds<-DESeq(dds,quiet=TRUE,parallel=FALSE,minReplicatesForReplace=7)
 sf<-sizeFactors(dds);stopifnot(all(is.finite(sf)),all(sf>0))
 normall<-sweep(x,2,sf,'/'); lognorm<-log2(normall+1)
 gzwrite(data.frame(Gene_ID=rownames(x),normall,check.names=FALSE),file.path(out,'models',paste0(nm,'_normalized_counts.csv.gz')))
 # TMM logCPM is a separate descriptive normalization, not a replacement for DESeq2 offsets.
 y<-calcNormFactors(DGEList(x[keep,,drop=FALSE]))
 logcpm<-cpm(x,lib.size=y$samples$lib.size*y$samples$norm.factors,log=TRUE,prior.count=1)
 gzwrite(data.frame(Gene_ID=rownames(x),logcpm,check.names=FALSE),file.path(out,'models',paste0(nm,'_TMM_logCPM.csv.gz')))
 write.csv(data.frame(sample=m$sample,group=m$group,size_factor=sf,raw_library_size=colSums(x),TMM_factor=y$samples$norm.factors),file.path(out,'qc',paste0(nm,'_normalization.csv')),row.names=FALSE)
 # PCA/RLE are exploratory sample diagnostics; no automatic sample deletion.
 lmfit<-lognorm[keep,,drop=FALSE]; vv<-apply(lmfit,1,var); top<-order(vv,decreasing=TRUE)[seq_len(min(500,sum(vv>0)))]; pc<-prcomp(t(lmfit[top,,drop=FALSE]),center=TRUE,scale.=FALSE)
 pcs<-data.frame(sample=m$sample,group=m$group,pc$x[,seq_len(min(5,ncol(pc$x))),drop=FALSE]);pcs$PC12_distance<-sqrt(rowSums(scale(pc$x[,1:2,drop=FALSE])^2));pcs$PC12_robust_z<-(pcs$PC12_distance-median(pcs$PC12_distance))/max(mad(pcs$PC12_distance),1e-9)
 write.csv(pcs,file.path(out,'qc',paste0(nm,'_PCA_top500.csv')),row.names=FALSE)
 write.csv(data.frame(PC=seq_along(pc$sdev),variance_fraction=pc$sdev^2/sum(pc$sdev^2)),file.path(out,'qc',paste0(nm,'_PCA_variance.csv')),row.names=FALSE)
 rle<-sweep(lmfit,1,apply(lmfit,1,median),'-')
 cooks<-assays(dds)[['cooks']];cth<-qf(.99,ncol(X),nrow(X)-ncol(X))
 qc<-data.frame(sample=m$sample,group=m$group,library_size=colSums(x),genes_detected=colSums(x>0),RLE_median=apply(rle,2,median),RLE_IQR=apply(rle,2,IQR),max_Cooks=apply(cooks,2,max,na.rm=TRUE),genes_Cooks_above99=colSums(cooks>cth,na.rm=TRUE),Cooks_threshold=cth)
 write.csv(qc,file.path(out,'qc',paste0(nm,'_sample_QC.csv')),row.names=FALSE)
 corx<-cor(lmfit,method='pearson');write.csv(data.frame(sample=rownames(corx),corx,check.names=FALSE),file.path(out,'qc',paste0(nm,'_sample_correlation.csv')),row.names=FALSE)
 pdf(file.path(out,'qc',paste0(nm,'_diagnostic_plots.pdf')),width=10,height=7)
 par(mfrow=c(2,2),mar=c(5,4,3,1));plot(pcs$PC1,pcs$PC2,pch=19,col=as.integer(m$group),xlab='PC1',ylab='PC2',main=paste(nm,'log2(normalized+1), top500'));text(pcs$PC1,pcs$PC2,labels=m$sample,pos=3,cex=.55);legend('topright',legend=levels(m$group),col=1:4,pch=19,cex=.65)
 barplot(qc$library_size/1e6,names.arg=m$sample,las=2,cex.names=.6,ylab='Read count (million)',main='Raw library size')
 boxplot(as.data.frame(rle),outline=FALSE,las=2,cex.axis=.6,main='Relative log expression');abline(h=0,col='red')
 plotDispEsts(dds,main='DESeq2 dispersion');dev.off()
 # Independent robust edgeR QL is a sensitivity check on identical samples/filter.
 y<-estimateDisp(y,X,robust=TRUE);ql<-glmQLFit(y,X,robust=TRUE)
 proto<-m[rep(1,4),,drop=FALSE];proto$group<-factor(c('SC','SE','OVXC','OVXE'),levels=levels(m$group));for(cn in f$cov)proto[[cn]]<-0
 Z<-model.matrix(form,proto);rownames(Z)<-c('SC','SE','OVXC','OVXE')
 cv<-list(OVXE_vs_SC=Z[4,]-Z[1,],SE_vs_SC=Z[2,]-Z[1,],OVXC_vs_SC=Z[3,]-Z[1,],OVXE_vs_OVXC=Z[4,]-Z[3,],OVXE_vs_SE=Z[4,]-Z[2,],Interaction=Z[4,]-Z[3,]-Z[2,]+Z[1,],OVX_average=.5*(Z[3,]-Z[1,]+Z[4,]-Z[2,]),Alcohol_average=.5*(Z[2,]-Z[1,]+Z[4,]-Z[3,]))
 stopifnot(ncol(Z)==length(resultsNames(dds)))
 sr<-list();cr<-list()
 for(cn in names(cv)){
  r<-as.data.frame(results(dds,contrast=unname(cv[[cn]]),alpha=.05,independentFiltering=FALSE,cooksCutoff=TRUE))
  r$padj<-p.adjust(r$pvalue,'BH');r$CI95_low<-r$log2FoldChange-qnorm(.975)*r$lfcSE;r$CI95_high<-r$log2FoldChange+qnorm(.975)*r$lfcSE
  er<-glmQLFTest(ql,contrast=unname(cv[[cn]]))$table
  r$edgeR_log2FC<-er[rownames(r),'logFC'];r$edgeR_QL_F<-er[rownames(r),'F'];r$edgeR_pvalue<-er[rownames(r),'PValue'];r$edgeR_padj<-p.adjust(r$edgeR_pvalue,'BH')
  r$Gene_ID<-rownames(r);r$rank_eligible<-is.finite(r$stat)&is.finite(r$pvalue)
  all<-ann;all$eligible<-keep;idx<-match(all$Gene_ID,r$Gene_ID)
  for(cc in setdiff(names(r),'Gene_ID'))all[[cc]]<-r[[cc]][idx]
  all$model<-nm;all$contrast<-cn
  gzwrite(all,file.path(out,'results',paste0(nm,'__',cn,'.csv.gz')))
  cr[[cn]]<-all[all$Gene_ID%in%candidates$Gene_ID,,drop=FALSE]
  sr[[cn]]<-data.frame(model=nm,contrast=cn,n=nrow(m),n_SC=sum(m$group=='SC'),n_SE=sum(m$group=='SE'),n_OVXC=sum(m$group=='OVXC'),n_OVXE=sum(m$group=='OVXE'),eligible_genes=sum(keep),finite_tests=sum(is.finite(r$pvalue)),Cook_or_other_NA_p=sum(!is.finite(r$pvalue)),DESeq2_q05=sum(r$padj<.05,na.rm=TRUE),DESeq2_up=sum(r$padj<.05&r$log2FoldChange>0,na.rm=TRUE),DESeq2_down=sum(r$padj<.05&r$log2FoldChange<0,na.rm=TRUE),edgeR_q05=sum(r$edgeR_padj<.05,na.rm=TRUE),concordant_both_q05=sum(r$padj<.05&r$edgeR_padj<.05&r$log2FoldChange*r$edgeR_log2FC>0,na.rm=TRUE))
 }
 write.csv(do.call(rbind,sr),file.path(out,'qc',paste0(nm,'_DE_summary.csv')),row.names=FALSE)
 gzwrite(do.call(rbind,cr),file.path(out,'results',paste0(nm,'_candidate_all_contrasts.csv.gz')))
 # Save all-gene candidate raw counts separately from model coefficients.
 gzwrite(data.frame(ann[ann$Gene_ID%in%candidates$Gene_ID,c('Gene_ID','Gene_Symbol')],x[ann$Gene_ID%in%candidates$Gene_ID,,drop=FALSE],check.names=FALSE),file.path(out,'models',paste0(nm,'_candidate_raw_counts.csv.gz')))
 if(grepl('_primary$',nm))saveRDS(dds,file.path(out,'models',paste0(nm,'_dds.rds')),compress='gzip')
 writeLines(c(paste('completed',Sys.time()),paste('design',deparse(form)),paste('samples',paste(m$sample,collapse=';'))),file.path(out,'models',paste0(nm,'.done')))
 cat(format(Sys.time()),nm,'DONE; q05 OVXE=',sr[['OVXE_vs_SC']]$DESeq2_q05,'\n');flush.console()
 rm(dds,y,ql,x,normall,lognorm,logcpm,lmfit,cooks);gc()
 },error=function(e){writeLines(conditionMessage(e),file.path(out,'logs',paste0(nm,'.error.txt')));cat(nm,'ERROR:',conditionMessage(e),'\n');flush.console()})
}
cat('STAGE COMPLETE',stage,format(Sys.time()),'\n')
