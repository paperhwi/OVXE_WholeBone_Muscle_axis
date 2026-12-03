options(stringsAsFactors=FALSE)
suppressPackageStartupMessages(library(DESeq2))
out<-'D:/HN00222960/outputs/DryLab_Complete_2026-11-18/de_qc'
rows<-list();zmat<-list()
for(nm in c('BM_primary','Liver_primary','TA_primary')){
 dds<-readRDS(file.path(out,'models',paste0(nm,'_dds.rds')));m<-as.data.frame(colData(dds));form<-design(dds);X<-model.matrix(form,m)
 proto<-m[rep(1,4),,drop=FALSE];proto$group<-factor(c('SC','SE','OVXC','OVXE'),levels=levels(m$group));if('muscle133_z'%in%names(proto))proto$muscle133_z<-0
 Z<-model.matrix(form,proto);rownames(Z)<-c('SC','SE','OVXC','OVXE');cv<-Z[4,]-Z[3,]-Z[2,]+Z[1,]
 zz<-data.frame(model=nm,group=rownames(Z),Z,check.names=FALSE);zz<-rbind(zz,data.frame(model=nm,group='Interaction_Z4-Z3-Z2+Z1',t(cv),check.names=FALSE));write.csv(zz,file.path(out,'qc',paste0(nm,'_manual_interaction_Z.csv')),row.names=FALSE)
 r<-read.csv(gzfile(file.path(out,'results',paste0(nm,'__Interaction.csv.gz'))),check.names=FALSE);b<-coef(dds)
 manualall<-as.numeric(b%*%cv);i<-match(rownames(dds),as.character(r$Gene_ID));maxerr<-max(abs(manualall-r$log2FoldChange[i]),na.rm=TRUE)
 manual_simple<-(Z[4,]-Z[3,])-(Z[2,]-Z[1,]);stopifnot(max(abs(cv-manual_simple))<1e-12)
 delta<-abs(manualall-r$log2FoldChange[i]);ix<-which(is.finite(delta)&delta>1e-8)
 exc<-data.frame(Gene_ID=rownames(dds)[ix],Gene_Symbol=r$Gene_Symbol[i[ix]],coefficient_linear_combination=manualall[ix],saved_result=r$log2FoldChange[i[ix]],absolute_error=delta[ix])
 for(gr in levels(m$group))exc[[paste0(gr,'_sum_raw')]]<-rowSums(counts(dds)[ix,m$group==gr,drop=FALSE])
 exc$all_nonreference_group_counts_zero<-exc$SE_sum_raw+exc$OVXC_sum_raw+exc$OVXE_sum_raw==0
 write.csv(exc,file.path(out,'qc',paste0(nm,'_interaction_coefficient_identity_exceptions.csv')),row.names=FALSE)
 # Manual expected-information covariance from fitted mu and NB dispersion.
 wanted<-if(nm=='BM_primary')c('Krt77','Igfbp2','Pappa2','Gdf10','Dlk1')else if(nm=='Liver_primary')c('Acsf2','Nfil3','Timp3')else c('Pck1','Retnlg','Ticrr')
 for(sym in wanted){j<-which(r$Gene_Symbol==sym)[1];if(is.na(j))next;g<-match(as.character(r$Gene_ID[j]),rownames(dds));if(is.na(g))next
   mu<-pmax(assays(dds)[['mu']][g,],.5);alpha<-dispersions(dds)[g];w<-mu/(1+alpha*mu);W<-crossprod(X,X*w)
   lambda<-1/(log(2)^2*attr(dds,'betaPriorVar'));H<-solve(W+diag(lambda,ncol(W)));cov<-H%*%W%*%H;se<-sqrt(as.numeric(t(cv)%*%cov%*%cv))/log(2)
   manual<-manualall[g];stat<-manual/se
   rows[[length(rows)+1]]<-data.frame(model=nm,Gene_ID=rownames(dds)[g],Gene_Symbol=sym,Z_contrast=paste(cv,collapse=';'),manual_from_MLE_lfc=manual,saved_lfc=r$log2FoldChange[j],lfc_abs_error=abs(manual-r$log2FoldChange[j]),manual_information_SE=se,saved_SE=r$lfcSE[j],SE_relative_error=abs(se-r$lfcSE[j])/r$lfcSE[j],manual_Wald_stat=stat,saved_Wald_stat=r$stat[j],max_allgene_LFC_identity_error=maxerr)
 }
}
write.csv(do.call(rbind,rows),file.path(out,'qc/manual_interaction_MLE_SE_Wald_verification.csv'),row.names=FALSE)
writeLines(capture.output(DESeq2:::getContrast),file.path(out,'qc/DESeq2_1.42_getContrast_source.txt'))
