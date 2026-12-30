from pathlib import Path
import hashlib, json, sys
import numpy as np
import pandas as pd

BASE=Path(r'D:\HN00222960')
OUT=BASE/'outputs/DryLab_Complete_2026-11-18/de_qc'
for d in ['inputs','metadata','results','models','qc','logs']:
    (OUT/d).mkdir(parents=True,exist_ok=True)
paths=[BASE/'Macrogen n=3/result_RNAseq/DEG_result/DataSet5/Raw_data/data.txt',BASE/'Macrogen n=3/result_RNAseq/Expression_profile/StringTie/Expression_Profile.rn6.gene.txt']
hashes=[hashlib.sha256(p.read_bytes()).hexdigest() for p in paths]
assert hashes[0]==hashes[1]
raw=pd.read_csv(paths[0],sep='\t',dtype={'Gene_ID':str})
assert raw.Gene_ID.is_unique
cols=[c for c in raw if c.endswith('_Read_Count')]
cts=raw[cols].copy(); cts.columns=[c.removesuffix('_Read_Count') for c in cols];cts.index=raw.Gene_ID
assert np.isfinite(cts.to_numpy()).all() and (cts.to_numpy()>=0).all() and (cts.to_numpy()==np.floor(cts.to_numpy())).all()
cts.astype('int64').to_csv(OUT/'inputs/raw_counts_all48.csv.gz',index_label='Gene_ID')
raw[['Gene_ID','Gene_Symbol','Description','gene_biotype']].to_csv(OUT/'inputs/gene_annotation.csv',index=False)
cw=pd.read_csv(BASE/'outputs/BM_First_Cumulative_Hypothesis_2026-11-13/tables/Genetic_Animal_Crosswalk_48libs.csv').set_index('Sample_ID')
assert set(cw.index)==set(cts.columns)
meta=cw.loc[cts.columns].copy(); meta['sample']=meta.index;meta['group']=meta.Group
meta['ovx']=np.where(meta.group.str.startswith('OVX'),'OVX','Sham')
meta['alcohol']=np.where(meta.group.isin(['SE','OVXE']),'Alcohol','Control')
meta['clock_z']=meta.Clock_Phase_Z
bmm=pd.read_csv(BASE/'outputs/Fat_Rerun_and_Marrow_PC1_Model_2026-10-28/meta_bm.csv',index_col=0)
comp=pd.read_csv(BASE/'outputs/BM_Secretory_Factors_Link_2026-10-28/BM_composition_scores.csv',index_col=0)
for c in ['muscle133_z','pc1_z']:
    meta[c]=bmm[c]
for c in ['B_cell','cartilage','osteocyte','osteoblast','neutrophil','erythroid','adipocyte','stromal_CAR','osteoclast_mac','megakaryocyte']:
    meta[c]=comp[c]
meta['Bcell_z']=(meta.B_cell-meta.B_cell.mean())/meta.B_cell.std(ddof=0)
meta['cartilage_z']=(meta.cartilage-meta.cartilage.mean())/meta.cartilage.std(ddof=0)
meta.to_csv(OUT/'metadata/all48_metadata.csv',index=False)
master=pd.read_csv(BASE/'outputs/BM_Peripheral_Interactome_Analysis_2026-11-16/tables/BM_Secreted_Factors_Master_134.csv')
cdb=pd.read_csv(BASE/'outputs/BM_Peripheral_Interactome_Analysis_2026-11-16/tables/BM_TargetOrgan_LR_Interactome_AllEdges.csv')
syms=set(master.Ligand_Symbol)|set(cdb.Receptor)|{'Igf1','Igf2','Arntl','Dbp','Clock','Per1','Per2','Cry1','Nr1d1','Retn','Gpt','Sds','Gls2','Ctgf','Mfap4','Serpine2','Errfi1','Fkbp5','Zbtb16','Klf15','Ctsk','Acp5','Nfatc1','Rag1','Pax5','Cd79a','Col2a1'}
raw[raw.Gene_Symbol.isin(syms)][['Gene_ID','Gene_Symbol']].to_csv(OUT/'inputs/candidate_genes.csv',index=False)
# Compare legacy extracted count matrices with the identical vendor source.
comparisons=[]
for label,fp in [('legacy_BM',BASE/'outputs/Fat_Rerun_and_Marrow_PC1_Model_2026-10-28/counts_bm.csv'),('legacy_Fat',BASE/'outputs/Fat_Rerun_and_Marrow_PC1_Model_2026-10-28/counts_fat.csv'),('legacy_BM_secretome',BASE/'outputs/BM_Secretome_Reanalysis_2026-10-28/inputs/BM_raw_counts.csv')]:
    old=pd.read_csv(fp,index_col=0);old.index=old.index.astype(str)
    gs=cts.index.intersection(old.index); ss=cts.columns.intersection(old.columns)
    diff=np.asarray(old.loc[gs,ss],float)-cts.loc[gs,ss].to_numpy()
    comparisons.append(dict(input=label,path=str(fp),genes=len(gs),samples=len(ss),unequal_cells=int((diff!=0).sum()),max_abs_diff=float(np.max(abs(diff))) if diff.size else None))
pd.DataFrame(comparisons).to_csv(OUT/'qc/count_input_agreement.csv',index=False)
manifest={'raw_sources':[{'path':str(p),'sha256':h}for p,h in zip(paths,hashes)],'byte_identical':True,'input_genes':len(raw),'input_samples':len(cols),'count_type':'vendor Read_Count nonnegative integer; no TPM modeling','filter_prespecified':'sum raw counts >=10 within each intentional tissue/sample set; same eligible genes for primary and sensitivity using same samples','FDR':'independentFiltering=FALSE; BH across finite p-values separately per model and contrast, no effect-size hit filter','alpha':0.05,'effects':'unshrunk log2FC and Wald 95% CI; no inferred protein fold change','normalization':'DESeq2 median of ratios; also TMM logCPM exported; all genes normalized using each fit size factor','clock':'expression-derived Clock_Phase_Z from prior crosswalk, not directly measured necropsy time; sensitivity adjustment may remove biology','composition':'prior muscle133_z, PC1 and marker modules reused with provenance; alternatives are sensitivity, not guaranteed confounding removal','excluded_samples':{'Fat_n11':['5F2-24'],'Fat_n9':['5F2-24','5F2-26','5F2-211'],'Liver_clean10':['Liver-7','Liver-8']},'contrast_definitions':{'SE_vs_SC':'SE-SC','OVXC_vs_SC':'OVXC-SC','OVXE_vs_SC':'OVXE-SC','OVXE_vs_OVXC':'OVXE-OVXC','OVXE_vs_SE':'OVXE-SE','Interaction':'(OVXE-OVXC)-(SE-SC)','OVX_average':'0.5*((OVXC-SC)+(OVXE-SE))','Alcohol_average':'0.5*((SE-SC)+(OVXE-OVXC))'},'original_files_modified':False}
(OUT/'analysis_prespecified.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
(OUT/'INPUT_DECISION.md').write_text('# Unified count input decision\n\nThe vendor DataSet5 raw-data table and StringTie expression profile are byte-identical (SHA256 '+hashes[0]+'). They are the same data source, not independent measurements. Read_Count fields alone enter the model. Existing extracted BM/Fat matrices were compared cell-by-cell; see qc/count_input_agreement.csv. Filtering, sample exclusions, contrast and FDR policy were frozen in analysis_prespecified.json before new fits.\n\nClock_Phase_Z is expression-derived and will only be a sensitivity covariate, never described as observed dissection time. Group-independent biological effects and composition-adjusted direct effects differ; sensitivity does not establish causal independence.\n',encoding='utf-8')
print(json.dumps(manifest,indent=2));print(comparisons)
