options(stringsAsFactors=FALSE)
suppressPackageStartupMessages(library(DESeq2))
out<-'D:/HN00222960/outputs/DryLab_Complete_2026-11-18/de_qc'
fs<-list.files(file.path(out,'models'),pattern='_dds.rds$',full.names=TRUE)
summaries<-list()
for(fp in fs){
 nm<-sub('_dds.rds$','',basename(fp));if(!file.exists(file.path(out,'models',paste0(nm,'.done'))))next
 dds<-readRDS(fp);mm<-as.data.frame(mcols(dds));cc<-grep('Conv|Iter|Cook|replace|allZero|dispOutlier',names(mm),value=TRUE)
 write.csv(data.frame(Gene_ID=rownames(dds),mm[,cc,drop=FALSE]),file.path(out,'qc',paste0(nm,'_gene_fit_diagnostics.csv')),row.names=FALSE,na='')
 summaries[[nm]]<-data.frame(model=nm,n_genes=nrow(dds),beta_nonconverged=if('betaConv'%in%names(mm))sum(!mm$betaConv,na.rm=TRUE)else NA,dispersion_nonconverged=if('dispConv'%in%names(mm))sum(!mm$dispConv,na.rm=TRUE)else NA,Cook_filtered_genes=if('maxCooks'%in%names(mm))sum(mm$maxCooks>qf(.99,ncol(model.matrix(design(dds),as.data.frame(colData(dds)))),ncol(dds)-ncol(model.matrix(design(dds),as.data.frame(colData(dds))))),na.rm=TRUE)else NA)
}
if(length(summaries))write.csv(do.call(rbind,summaries),file.path(out,'qc/primary_fit_convergence_summary.csv'),row.names=FALSE)
