from pathlib import Path
import sys
sys.path[:0] = [
    'D:/HN00222960/outputs/OVX_GO_GSEA_2026-10-19/.analysis_packages',
    'D:/HN00222960/outputs/OVX_Macrogen_Comparison_2026-10-13/.analysis_packages',
]
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import Rectangle

ROOT = Path('D:/HN00222960')
OUT = ROOT/'outputs/BM_Liver_TA_Downstream_Heatmaps_2026-10-28'
FIG = OUT/'figures'
FIG.mkdir(exist_ok=True)
BASE = ROOT/'outputs/OVX_Aging_Senescence_2026-10-21'
BM = ROOT/'outputs/BM_Secretome_Reanalysis_2026-10-28'
panel = pd.read_csv(OUT/'marker_panel.csv')
ann = pd.read_csv(BM/'inputs/Gene_annotation.csv', dtype={'Gene_ID':str})
meta = pd.read_csv(ROOT/'outputs/OVX_Interaction_2026-10-19/sample_metadata.csv')
tpm = pd.read_csv(BM/'inputs/All48_TPM.csv.gz', dtype={'Gene_ID':str})
subann = ann[ann.Gene_Symbol.isin(panel.gene)]
assert not subann.Gene_Symbol.duplicated().any()
panel = panel.merge(subann[['Gene_ID','Gene_Symbol']], left_on='gene', right_on='Gene_Symbol', how='left').drop(columns='Gene_Symbol')

contrasts = ['OVXC_vs_SC','OVXE_vs_SE','OVX_average']
records = []
groups = ['SC','SE','OVXC','OVXE']
for tissue in ['Liver','TA_muscle']:
    m = meta[meta.tissue.eq(tissue)].copy()
    assert all(m.condition.value_counts().reindex(groups).eq(3))
    for con in contrasts:
        path = OUT/f'{tissue}_OVX_average_all_genes.csv' if con=='OVX_average' else BASE/'ranks'/f'{tissue}__{con}__all_genes.csv'
        dat = pd.read_csv(path, dtype={'Gene_ID':str})
        if con!='OVX_average':
            dat = dat.rename(columns={'BH_q_all_finite_tests':'DESeq2_BH_q','edgeR_log2FC':'edgeR_log2FC','edgeR_BH_q':'edgeR_BH_q'})
        cols = ['Gene_ID','baseMean','log2FoldChange','lfcSE','pvalue','DESeq2_BH_q','edgeR_log2FC','edgeR_pvalue','edgeR_BH_q']
        merged = panel.merge(dat[cols], on='Gene_ID', how='left')
        merged['tissue'] = tissue
        merged['contrast'] = con
        records.append(merged)
res = pd.concat(records, ignore_index=True)
res['both_BH05'] = (res.DESeq2_BH_q<0.05)&(res.edgeR_BH_q<0.05)
res['DESeq2_only_BH05'] = (res.DESeq2_BH_q<0.05)&~(res.edgeR_BH_q<0.05)
res.to_csv(OUT/'all_marker_contrast_results.csv',index=False)

expr = []
for tissue in ['Liver','TA_muscle']:
    m=meta[meta.tissue.eq(tissue)]
    for _,g in panel.iterrows():
        row={'tissue':tissue,'module':g.module,'gene':g.gene,'Gene_ID':g.Gene_ID}
        t=tpm[tpm.Gene_ID.eq(g.Gene_ID)] if pd.notna(g.Gene_ID) else tpm.iloc[0:0]
        for group in groups:
            sam=m.loc[m.condition.eq(group),'sample'].tolist()
            vals=t[sam].iloc[0].to_numpy(dtype=float) if len(t) else np.full(3,np.nan)
            row[f'{group}_mean_TPM']=np.nanmean(vals) if np.isfinite(vals).any() else np.nan
            for k,v in enumerate(vals,1):row[f'{group}_rep{k}_TPM']=v
        expr.append(row)
pd.DataFrame(expr).to_csv(OUT/'all_marker_TPM_by_group_and_sample.csv',index=False)

sets = [
    ('Fig1_IGF_axis', ['IGF availability','IGF response'],
     'IGF availability and response markers'),
    ('Fig2_DLK1_axis', ['DLK1 ACVR2B','DLK1 liver progenitor','DLK1 Notch context'],
     'DLK1-associated ACVR2B and cell-state markers'),
    ('Fig3_chemokine_axis', ['Chemokine receptors','Immune-cell context','Inflammatory response','Local factors'],
     'Chemokine and immune-cell context markers'),
]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':13,'svg.fonttype':'none',
                     'axes.edgecolor':'#D7DCD9','savefig.facecolor':'white'})
cmap = LinearSegmentedColormap.from_list('signed', ['#A24A3D','#FFFFFF','#1F6F5F'])
cmap.set_bad('#E8E9E6')
norm=TwoSlopeNorm(vmin=-2.5,vcenter=0,vmax=2.5)
cols=[('Liver','OVXC_vs_SC'),('Liver','OVXE_vs_SE'),('Liver','OVX_average'),
      ('TA_muscle','OVXC_vs_SC'),('TA_muscle','OVXE_vs_SE'),('TA_muscle','OVX_average')]
xlabels=['No alcohol','Alcohol','Average','No alcohol','Alcohol','Average']

for basename,modules,title in sets:
    subset=panel[panel.module.isin(modules)].reset_index(drop=True)
    genes=subset.gene.tolist(); n=len(genes)
    mat=np.full((n,6),np.nan); stars=np.full((n,6),False)
    for j,(t,c) in enumerate(cols):
        x=res[(res.tissue==t)&(res.contrast==c)].set_index('gene')
        mat[:,j]=pd.to_numeric(x.reindex(genes).log2FoldChange,errors='coerce').to_numpy()
        stars[:,j]=x.reindex(genes).both_BH05.fillna(False).to_numpy(dtype=bool)
    height=max(6.0, 0.48*n+2.2)
    fig,ax=plt.subplots(figsize=(13.5,height),dpi=180)
    fig.subplots_adjust(left=0.23,right=0.91,bottom=0.19 if n<14 else 0.14,top=0.82)
    ax.set_facecolor('#E8E9E6')
    im=ax.pcolormesh(np.arange(-0.5,6.5,1),np.arange(-0.5,n+0.5,1),
                     np.ma.masked_invalid(mat),cmap=cmap,norm=norm,
                     edgecolors='white',linewidth=0.9)
    for i in range(n):
        for j in range(6):
            if np.isfinite(mat[i,j]):
                val=mat[i,j]
                label='0.0' if abs(val)<0.05 else f'{val:+.1f}'
                if stars[i,j]: label+='*'
                ax.text(j,i,label,ha='center',va='center',fontsize=11.5,
                        fontweight='bold' if stars[i,j] else 'normal',
                        color='white' if abs(val)>1.5 else '#171717')
            else:
                ax.text(j,i,'×',ha='center',va='center',fontsize=15,color='#777777')
    ax.set_xticks(range(6),xlabels,rotation=0)
    ax.set_yticks(range(n),genes)
    ax.tick_params(length=0,pad=9,labelsize=12.5)
    ax.set_xlim(-0.5,5.5);ax.set_ylim(n-0.5,-0.5)
    ax.axvline(2.5,color='#777F7B',linewidth=2)
    ax.spines[:].set_visible(False)
    for b in range(1,n):
        if subset.module.iloc[b]!=subset.module.iloc[b-1]:
            ax.axhline(b-0.5,color='#929996',linewidth=2.2)
    ax.text(1,1.06,'LIVER',transform=ax.get_xaxis_transform(),ha='center',va='bottom',fontweight='bold',fontsize=14,color='#171717')
    ax.text(4,1.06,'TA MUSCLE',transform=ax.get_xaxis_transform(),ha='center',va='bottom',fontweight='bold',fontsize=14,color='#171717')
    fig.text(0.23,0.965,title,ha='left',va='top',fontsize=19,fontweight='bold',color='#171717')
    fig.text(0.23,0.919,'OVX minus sham · DESeq2 log₂ fold-change · n=3/group/tissue',ha='left',va='top',fontsize=12.5,color='#5E6462')
    cb=fig.colorbar(im,ax=ax,fraction=0.032,pad=0.045)
    if cb.solids is not None:
        cb.solids.set_rasterized(False)
    cb.set_label('log₂FC',fontsize=12)
    cb.set_ticks([-2.5,0,2.5])
    cb.set_ticklabels(['≤−2.5','0','≥+2.5'])
    cb.ax.tick_params(labelsize=11,length=0)
    fig.text(0.23,0.078,'* genome-wide BH q<0.05 in DESeq2 and edgeR; × not quantifiable. Color capped at ±2.5.',ha='left',fontsize=11.5,color='#5E6462')
    fig.text(0.23,0.043,'Transcript associations only; receptor or kinase RNA does not measure protein activity. Conditions are not animal-matched across tissues.',ha='left',fontsize=10.8,color='#5E6462')
    for ext in ['png','svg','pdf']:
        fig.savefig(FIG/f'{basename}.{ext}',dpi=220,facecolor='white')
    plt.close(fig)

summary=res[(res.contrast=='OVX_average')&res.both_BH05]
summary[['tissue','module','gene','log2FoldChange','DESeq2_BH_q','edgeR_log2FC','edgeR_BH_q']].to_csv(OUT/'OVX_average_both_methods_BH05.csv',index=False)
print('Panel genes:',len(panel),'mapped:',panel.Gene_ID.notna().sum())
print('Robust average markers by tissue:',summary.groupby('tissue').gene.apply(list).to_dict())
print('Output:',OUT)
