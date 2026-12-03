from pathlib import Path
import numpy as np
import pandas as pd
B=Path(r'D:\HN00222960');O=B/'outputs/DryLab_Complete_2026-11-18/de_qc'
rows=[];examples=[]
for model,pref,oldfp in [('BM_primary','BM',B/'outputs/Fat_Rerun_and_Marrow_PC1_Model_2026-10-28/fit_bm_muscle.csv.gz'),('Liver_primary','Liver',B/'outputs/OVX_Aging_Senescence_2026-10-21/ranks/Liver__Interaction__all_genes.csv'),('TA_primary','TA',B/'outputs/OVX_Aging_Senescence_2026-10-21/ranks/TA_muscle__Interaction__all_genes.csv'),('Fat_all12_primary','Fat_all12',B/'outputs/Fat_Rerun_and_Marrow_PC1_Model_2026-10-28/fit_fat_all12.csv.gz'),('Fat_n11_primary','Fat_n11',B/'outputs/Fat_Rerun_and_Marrow_PC1_Model_2026-10-28/fit_fat_minus24.csv.gz'),('Fat_n9_primary','Fat_n9',B/'outputs/Fat_Rerun_and_Marrow_PC1_Model_2026-10-28/fit_fat_minus3.csv.gz')]:
    old=pd.read_csv(oldfp)
    if 'contrast'in old:
        old=old[old.contrast=='Interaction'].rename(columns={'DESeq2_lfc':'log2FoldChange','DESeq2_lfcSE':'lfcSE','DESeq2_stat':'stat','DESeq2_p':'pvalue','DESeq2_q':'padj','edgeR_lfc':'edgeR_log2FC','edgeR_q':'edgeR_padj'})
    else:old=old.rename(columns={'BH_q_all_finite_tests':'padj','edgeR_BH_q':'edgeR_padj'})
    new=pd.read_csv(O/f'results/{model}__Interaction.csv.gz')
    for label,d in [('legacy_R',old),('new_unified_R',new)]:
        sig=d.padj.lt(.05);esig=d.edgeR_padj.lt(.05);same=d.log2FoldChange*d.edgeR_log2FC>0
        rows.append(dict(tissue=pref,analysis=label,source=str(oldfp)if label=='legacy_R'else str(O/f'results/{model}__Interaction.csv.gz'),DESeq2_q05=int(sig.sum()),DESeq2_q05_absLFC_ge1=int((sig&d.log2FoldChange.abs().ge(1)).sum()),edgeR_q05=int(esig.sum()),both_methods_q05_same_direction=int((sig&esig&same).sum())))
    merge=new.merge(old,on='Gene_ID',suffixes=('_new','_old'))
    # Full paired numbers distinguish unchanged examples from sparse boundary exceptions.
    select=['Gene_ID','Gene_Symbol_new']+ [c+'_'+v for c in ['baseMean','log2FoldChange','lfcSE','stat','pvalue','padj']for v in ['new','old'] if c+'_'+v in merge]+['edgeR_padj_new','edgeR_padj_old']
    if 'Gene_Symbol_new'not in merge:merge['Gene_Symbol_new']=new.set_index('Gene_ID').loc[merge.Gene_ID,'Gene_Symbol'].to_numpy()
    sel=merge[(merge.padj_new<.05)|(merge.padj_old<.05)].copy();sel['tissue']=pref
    sel[['tissue']+select].to_csv(O/f'qc/{pref}_Interaction_legacy_new_hit_comparison.csv',index=False)
    wanted={'BM':['Krt77','Igfbp2','Pappa2','Gdf10','Dlk1'],'Liver':['Acsf2','Nfil3','Timp3'],'TA':['Pck1','Retnlg','Ticrr']}.get(pref,[])
    examples.append(merge[merge.Gene_Symbol_new.isin(wanted)].assign(tissue=pref)[['tissue']+select])
pd.DataFrame(rows).to_csv(O/'qc/Interaction_original_zero_scope_audit.csv',index=False)
pd.concat(examples,ignore_index=True).to_csv(O/'qc/Interaction_selected_gene_legacy_new_numbers.csv',index=False)
print(pd.DataFrame(rows).drop(columns='source').to_string(index=False))
