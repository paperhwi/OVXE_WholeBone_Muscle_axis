from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
O=Path(r'D:\HN00222960\outputs\DryLab_Complete_2026-11-18\de_qc')
rows=[]
for fp in(O/'models').glob('*_normalized_counts.csv.gz'):
    nm=fp.name.removesuffix('_normalized_counts.csv.gz')
    if not(O/'models'/f'{nm}.done').exists():continue
    d=pd.read_csv(fp,index_col=0);m=pd.read_csv(O/'metadata'/f'{nm}_metadata.csv').set_index('sample').loc[d.columns]
    z=np.log2(d.loc[d.mean(axis=1)>=10]+1);rle=z.sub(z.median(axis=1),axis=0)
    for s in d.columns:
        rows.append(dict(model=nm,sample=s,group=m.loc[s,'group'],RLE_gene_filter='mean_normalized_count>=10',n_RLE_genes=len(z),RLE_median=rle[s].median(),RLE_IQR=rle[s].quantile(.75)-rle[s].quantile(.25),fraction_highly_expressed_top10=d[s].nlargest(10).sum()/d[s].sum()))
pd.DataFrame(rows).to_csv(O/'qc/ALL_high_expression_RLE.csv',index=False)
# Compare model coefficients with legacy fits and attach sparse separation diagnostics.
raw=pd.read_csv(O/'inputs/raw_counts_all48.csv.gz').set_index('Gene_ID')
for nm,oldname in [('BM_primary','fit_bm_muscle.csv.gz')]:
    if not(O/'models'/f'{nm}.done').exists():continue
    old=pd.read_csv(O.parent.parent/'Fat_Rerun_and_Marrow_PC1_Model_2026-10-28'/oldname)
    a=pd.read_csv(O/'results'/f'{nm}__OVXE_vs_SC.csv.gz');old=old[old.contrast=='OVXE_vs_SC']
    j=a.merge(old[['Gene_ID','DESeq2_lfc','DESeq2_q']],on='Gene_ID');j['abs_LFC_difference']=(j.log2FoldChange-j.DESeq2_lfc).abs()
    m=pd.read_csv(O/'metadata'/f'{nm}_metadata.csv')
    for group in['SC','SE','OVXC','OVXE']:
        ss=m.loc[m.group==group,'sample'];j[f'{group}_sum_raw']=raw.loc[j.Gene_ID,ss].sum(axis=1).to_numpy();j[f'{group}_n_nonzero']=raw.loc[j.Gene_ID,ss].gt(0).sum(axis=1).to_numpy()
    j[j.abs_LFC_difference>.01].sort_values('abs_LFC_difference',ascending=False).to_csv(O/'qc/BM_group_vs_legacy_factorial_sparse_boundary_cases.csv',index=False)
print('postfit QC complete',len(rows),'sample-model rows')
