from __future__ import annotations
import argparse, hashlib, itertools, json, time, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats, sparse

warnings.filterwarnings('ignore', category=RuntimeWarning)
BASE=Path(r'D:\HN00222960')
OUT=Path(__file__).resolve().parent
OLD=BASE/'outputs/BM_Peripheral_Interactome_Analysis_2026-11-16'
RES=BASE/'outputs/BM_Secretory_Factors_Link_2026-10-28/resources'
N_DRAW=5000
SEED=20261118
SAMPLES={
 'BM':{'SC':['Bone-31','Bone-32','Bone-33'],'SE':['Bone-34','Bone-35','Bone-36'],'OVXC':['Bone-47','Bone-48','Bone-39'],'OVXE':['Bone-410','Bone-411','Bone-312']},
 'Liver':{g:[f'Liver-{i}' for i in ix] for g,ix in zip(['SC','SE','OVXC','OVXE'],[range(1,4),range(4,7),range(7,10),range(10,13)])},
 'Muscle_TA':{g:[f'TA-4{i}' for i in ix] for g,ix in zip(['SC','SE','OVXC','OVXE'],[range(1,4),range(4,7),range(7,10),range(10,13)])},
 'Adipose_Fat_n9':{'SC':['5F2-21','5F2-22','5F2-23'],'SE':['5F2-25'],'OVXC':['5F2-27','5F2-28','5F2-29'],'OVXE':['5F2-210','5F2-212']},
 'Adipose_Fat_n11':{'SC':['5F2-21','5F2-22','5F2-23'],'SE':['5F2-25','5F2-26'],'OVXC':['5F2-27','5F2-28','5F2-29'],'OVXE':['5F2-210','5F2-211','5F2-212']},
}
SAMPLES['Liver_clean10']={g:[s for s in ss if s not in ['Liver-7','Liver-8']] for g,ss in SAMPLES['Liver'].items()}

def stable_seed(*items):
    return (SEED+int(hashlib.sha256('|'.join(map(str,items)).encode()).hexdigest()[:8],16))%(2**32-1)

def bh(vals):
    x=np.asarray(vals,float);q=np.full_like(x,np.nan);m=np.isfinite(x);p=x[m]
    if not len(p):return q
    ix=np.argsort(p);z=np.minimum.accumulate((p[ix]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]
    zz=np.empty_like(z);zz[ix]=np.clip(z,0,1);q[m]=zz;return q

def fisher(a,b,c,d):
    if min(a+b,c+d)==0:return np.nan,np.nan
    r=stats.fisher_exact([[a,b],[c,d]],alternative='greater')
    return float(r.statistic),float(r.pvalue)

def norm_de(d):
    names={
        'log2FoldChange':'lfc','DESeq2_lfc':'lfc','DESeq2_log2FoldChange':'lfc',
        'DESeq2_stat':'stat','DESeq2_p':'p','pvalue':'p','DESeq2_q':'q','padj':'q',
        'BH_q_all_finite_tests':'q','GeneID':'Gene_ID','gene_id':'Gene_ID','gene':'Gene_ID'}
    # Explicit priority prevents duplicate q columns when primary tables contain both.
    out=d.copy()
    for old,new in names.items():
        if old in out and new not in out:out[new]=out[old]
    out.Gene_ID=pd.to_numeric(out.Gene_ID,errors='coerce')
    out=out[out.Gene_ID.notna()].copy();out.Gene_ID=out.Gene_ID.astype(int)
    return out.set_index('Gene_ID',drop=False)

def load_des(manifest=None):
    if manifest:
        tab=pd.read_csv(manifest);des={}
        for row in tab.to_dict('records'):
            p=Path(row['path']);d=pd.read_csv(p)
            if 'contrast' in d:d=d[d.contrast==row.get('contrast','OVXE_vs_SC')]
            des[row['organ']]=norm_de(d)
            des[row['organ']].attrs['finite_p_background']=True
        return des
    des={}
    for org,prefix in [('Liver','Liver'),('Muscle_TA','TA_muscle')]:
        des[org]=norm_de(pd.read_csv(BASE/'outputs/OVX_Aging_Senescence_2026-10-21/ranks'/f'{prefix}__OVXE_vs_SC__all_genes.csv'))
    for org,fn in [('Adipose_Fat_n9','fit_fat_minus3.csv.gz'),('Adipose_Fat_n11','fit_fat_minus24.csv.gz')]:
        d=pd.read_csv(BASE/'outputs/Fat_Rerun_and_Marrow_PC1_Model_2026-10-28'/fn)
        des[org]=norm_de(d[d.contrast=='OVXE_vs_SC'])
    return des

def tested_mask(de):
    mask=np.isfinite(de.stat)&np.isfinite(de.lfc)
    if de.attrs.get('finite_p_background',False):
        mask &= np.isfinite(de.p)&np.isfinite(de.q)
    return mask

def init_inputs():
    master=pd.read_csv(OLD/'tables/BM_Secreted_Factors_Master_134.csv')
    edges=pd.read_csv(OLD/'tables/BM_TargetOrgan_LR_Interactome_AllEdges.csv')
    expr=pd.read_csv(BASE/'Macrogen n=3/result_RNAseq/Expression_profile/StringTie/Expression_Profile.rn6.gene.txt',sep='\t')
    nn=pd.read_csv(RES/'NicheNet_v2_mouse_top250_targets_rat.csv.gz')
    cdb=pd.read_csv(BASE/'outputs/OVX_Macrogen_Comparison_2026-10-13/ConnectomeDB2025_rat.csv')
    cdb['Ligand']=cdb['Ligand Symbols'].str.split().str[0].str.rstrip(',')
    cdb['Receptor']=cdb['Receptor Symbols'].str.split().str[0].str.rstrip(',')
    return master,edges,expr,nn,cdb

def add_primary_bm_candidates(master,edges,expr,cdb,primary_bm_path,folder):
    """Keep legacy candidate sets fixed; add a separate newly fitted BM sensitivity set."""
    bm=pd.read_csv(primary_bm_path)
    uni=pd.read_csv(RES/'uniprot_rat_secreted_KW0964.tsv',sep='\t')
    syms=set(uni['Gene Names (primary)'].dropna().astype(str))|set(cdb.loc[cdb['Ligand Location'].fillna('').str.contains('secreted'),'Ligand'])
    gids={int(a.strip()) for v in uni.GeneID.dropna() for a in str(v).split(';') if a.strip().isdigit()}
    sec=bm[(bm.padj<.05)&(bm.Gene_Symbol.isin(syms)|bm.Gene_ID.isin(gids))].copy()
    sec.to_csv(folder/'New_Primary_BM_Secreted_Candidates.csv',index=False)
    m=master.copy();m['Original_Master']=True
    bmidx=bm.set_index('Gene_ID')
    m['Primary_BM_OVXE_q']=m.Gene_ID.map(bmidx.padj)
    m['Primary_BM_OVXE_lfc']=m.Gene_ID.map(bmidx.log2FoldChange)
    xi=expr.set_index('Gene_ID');symids=expr.sort_values('Gene_ID').drop_duplicates('Gene_Symbol').set_index('Gene_Symbol').Gene_ID.to_dict()
    def tpm(gid,org):
        if gid not in xi.index:return {'Mean':0.,'Peak':0.,'SC':0.,'OVXE':0.}
        vals={g:float(xi.loc[gid,[s+'_TPM' for s in ss]].mean()) for g,ss in SAMPLES[org].items()}
        vals['Mean']=float(xi.loc[gid,[s+'_TPM' for ss in SAMPLES[org].values() for s in ss]].mean());vals['Peak']=max(vals[g] for g in SAMPLES[org]);return vals
    adds=[];newedges=[]
    for a in sec[~sec.Gene_ID.isin(m.Gene_ID)].itertuples(index=False):
        bt=tpm(a.Gene_ID,'BM');dr='Decreased_in_BM' if a.log2FoldChange<0 else 'Increased_in_BM'
        adds.append(dict(Gene_ID=a.Gene_ID,Ligand_Symbol=a.Gene_Symbol,Evidence_Class='New_primary_R_DESeq2_OVXE_secreted',BM_Direction=dr,BM_OVXE_vs_SC_q=np.nan,Original_Master=False,Primary_BM_OVXE_q=a.padj,Primary_BM_OVXE_lfc=a.log2FoldChange))
        if bt['Peak']<1.5:continue
        sub=cdb[cdb.Ligand==a.Gene_Symbol].copy();sub['Receptor']=sub['Receptor Symbols'].str.split().str[0].str.rstrip(',')
        for r in sub.drop_duplicates('Receptor').itertuples(index=False):
          rid=symids.get(r.Receptor)
          if rid is None:continue
          for org in list(SAMPLES)[1:]:
            rt=tpm(rid,org);lt=tpm(a.Gene_ID,org)
            if rt['Mean']<1:continue
            newedges.append(dict(Target_Organ=org,Ligand=a.Gene_Symbol,Ligand_GeneID=a.Gene_ID,Ligand_Evidence='New_primary_R_DESeq2_OVXE_secreted',BM_Direction=dr,Receptor=r.Receptor,Receptor_GeneID=rid,LR_Source='ConnectomeDB2025',BM_SC_TPM=bt['SC'],BM_OVXE_TPM=bt['OVXE'],BM_Export_Share_w=bt['Peak']/(bt['Peak']+lt['Mean']+1e-15),Local_Organ_Ligand_TPM=lt['Mean'],Receptor_SC_TPM=rt['SC'],Receptor_OVXE_TPM=rt['OVXE'],Receptor_Mean_TPM=rt['Mean'],BM_Ligand_OVXE_lfc=a.log2FoldChange))
    m=pd.concat([m,pd.DataFrame(adds)],ignore_index=True)
    e=pd.concat([edges,pd.DataFrame(newedges)],ignore_index=True)
    m.to_csv(folder/'Candidate_Master_With_New_Primary_BM.csv',index=False)
    pd.DataFrame(newedges).to_csv(folder/'New_Primary_BM_Candidate_Edges.csv',index=False)
    return m,e

def annotate_edges(edges,cdb,expr):
    ev=cdb[['Ligand','Receptor','Evidence','AI summary','Receptor Location']].drop_duplicates(['Ligand','Receptor'])
    e=edges.merge(ev,on=['Ligand','Receptor'],how='left',validate='many_to_one')
    indirect={'Igfbp2','Pappa2','Igfbp5'}
    e['Relation_Class']=np.where(e.Ligand.isin(indirect)&e.Receptor.isin(['Igf1r','Insr']),'Indirect_IGF_bioavailability',
        np.where((e.Ligand=='Mmp2')&(e.Receptor=='Fgfr1'),'Proteolytic_substrate_shedding',
        np.where(e.LR_Source!='ConnectomeDB2025','Manual_unverified',
        np.where(e.Evidence=='Direct','DB_label_Direct_not_study_validated','DB_label_Inferred'))))
    e['IGF1_regulon_proxy']=e.Ligand.isin(indirect)
    # Complex coexpression is a necessary-expression screen, not proof of assembly.
    tx=expr.set_index('Gene_Symbol')
    bysym=expr.groupby('Gene_Symbol').sum(numeric_only=True)
    def mean_tpm(sym,org):
        if sym not in bysym.index:return 0.
        cols=[s+'_TPM' for sl in SAMPLES[org].values() for s in sl]
        return float(bysym.loc[sym,cols].mean())
    def cscore(row):
        l,r,org=row.Ligand,row.Receptor,row.Target_Organ
        vals=lambda ss:max([mean_tpm(s,org) for s in ss],default=0.)
        requirement='not_curated';score=row.Receptor_Mean_TPM
        if l in ['Tgfb1','Tgfb2','Tgfb3']:
            requirement='Tgfbr1 AND Tgfbr2';score=min(vals(['Tgfbr1']),vals(['Tgfbr2']))
        elif l in ['Bmp2','Bmp4','Bmp7']:
            requirement='(Bmpr1a|Bmpr1b|Acvr1) AND (Bmpr2|Acvr2a|Acvr2b)';score=min(vals(['Bmpr1a','Bmpr1b','Acvr1']),vals(['Bmpr2','Acvr2a','Acvr2b']))
        elif l in ['Mstn','Gdf11']:
            requirement='(Acvr1b|Tgfbr1) AND (Acvr2a|Acvr2b)';score=min(vals(['Acvr1b','Tgfbr1']),vals(['Acvr2a','Acvr2b']))
        elif l=='Postn' and r in ['Itgav','Itgb3','Itgb5']:
            requirement='Itgav AND (Itgb3|Itgb5)';score=min(vals(['Itgav']),vals(['Itgb3','Itgb5']))
        elif l=='Igfbp2' and r in ['Itga5','Itgb1']:
            requirement='Itga5 AND Itgb1';score=min(vals(['Itga5']),vals(['Itgb1']))
        return pd.Series([requirement,min(score,row.Receptor_Mean_TPM)])
    e[['Complex_Coexpression_Requirement','Complex_Limiting_TPM']]=e.apply(cscore,axis=1)
    e['Complex_Status']=np.where(e.Complex_Coexpression_Requirement=='not_curated','not_assessed','screened_not_binding_validated')
    return e

def add_clean_liver_edges(edges,expr):
    clean=edges[edges.Target_Organ=='Liver'].copy();clean['Target_Organ']='Liver_clean10'
    xi=expr.set_index('Gene_ID')
    cols=[s+'_TPM' for ss in SAMPLES['Liver_clean10'].values() for s in ss]
    rmean=xi[cols].mean(axis=1)
    clean['Receptor_Mean_TPM']=clean.Receptor_GeneID.map(rmean)
    clean['Local_Organ_Ligand_TPM']=clean.Ligand_GeneID.map(rmean)
    bmpeaks=pd.concat([xi[[s+'_TPM' for s in ss]].mean(axis=1) for ss in SAMPLES['BM'].values()],axis=1).max(axis=1)
    bm=clean.Ligand_GeneID.map(bmpeaks)
    clean['BM_Export_Share_w']=bm/(bm+clean.Local_Organ_Ligand_TPM+1e-15)
    return pd.concat([edges,clean],ignore_index=True)

def source_tables(master,expr,folder):
    byid=expr.set_index('Gene_ID');rows=[]
    for m in master.itertuples(index=False):
        for organ,groups in SAMPLES.items():
            vals=[]
            for g,ss in groups.items():
                v=float(byid.loc[m.Gene_ID,[s+'_TPM' for s in ss]].mean()) if m.Gene_ID in byid.index else np.nan
                vals.append(v);rows.append(dict(Ligand=m.Ligand_Symbol,Organ=organ,Group=g,N_libraries=len(ss),Mean_TPM=v,Measurement='bulk_relative_RNA_not_secreted_protein'))
    pd.DataFrame(rows).to_csv(folder/'Ligand_LocalSource_Group_TPM.csv',index=False)
    means=pd.DataFrame(rows).groupby(['Ligand','Organ']).Mean_TPM.agg(['mean','max']).unstack('Organ')
    ss=[]
    for lig in master.Ligand_Symbol:
        for org in list(SAMPLES)[1:]:
            bmmean=means.loc[lig,('mean','BM')];bmmax=means.loc[lig,('max','BM')]
            localmean=means.loc[lig,('mean',org)];localmax=means.loc[lig,('max',org)]
            ss.append(dict(Ligand=lig,Organ=org,BM_group_balanced_mean_TPM=bmmean,BM_peak_TPM=bmmax,Local_group_balanced_mean_TPM=localmean,Local_peak_TPM=localmax,w_peak_vs_mean=bmmax/(bmmax+localmean+1e-15),w_mean_vs_mean=bmmean/(bmmean+localmean+1e-15),w_peak_vs_peak=bmmax/(bmmax+localmax+1e-15),Interpretation='relative_RNA_ratio_not_source_fraction'))
    pd.DataFrame(ss).to_csv(folder/'Ligand_Source_Ratio_Sensitivity.csv',index=False)

def candidate_sets(master):
    original=master[master.Original_Master.fillna(False)] if 'Original_Master' in master else master
    bulk=original[original.BM_OVXE_vs_SC_q.notna()]
    sets={'strict36_OVXE_bulk':set(bulk.loc[bulk.BM_OVXE_vs_SC_q<.05,'Ligand_Symbol']),
        'union132_bulk':set(bulk.Ligand_Symbol),'union134_qPCR_added':set(original.Ligand_Symbol)}
    if 'Primary_BM_OVXE_q' in master:sets['new_primary_BM_OVXE_secreted']=set(master.loc[master.Primary_BM_OVXE_q<.05,'Ligand_Symbol'])
    return sets

def prior_targets(nn,top,proxy):
    x=nn.sort_values(['ligand_mouse','reg_potential','target_rat_GeneID'],ascending=[True,False,True]).groupby('ligand_mouse',sort=False).head(top)
    d={l:dict(zip(a.target_rat_GeneID.astype(int),a.reg_potential)) for l,a in x.groupby('ligand_mouse')}
    if proxy:
        for l in ['Igfbp2','Pappa2','Igfbp5']:d[l]=d.get('Igf1',{}).copy()
    return d

def strata_for(bg,de,degree):
    ids=np.array(sorted(bg),int)
    mean=de.reindex(ids)['baseMean'].fillna(0).to_numpy() if 'baseMean' in de else np.zeros(len(ids))
    deg=np.array([degree.get(g,0) for g in ids])
    # Rank-tied quintiles: fixed edges do not split tied values.
    def bins(a):
        cut=np.unique(np.quantile(a,[.2,.4,.6,.8]));return np.searchsorted(cut,a,side='right')
    label=bins(np.log1p(mean))*5+bins(np.log1p(deg))
    return ids,label

def matched_null(targets,bg,degset,de,degree,cache,context):
    ts=tuple(sorted(targets&bg));key=(context,ts)
    if key in cache:return cache[key]
    if not ts:
        return dict(MatchedNull_p=np.nan,MatchedNull_expected_DEGs=np.nan,MatchedNull_enrichment=np.nan,MatchedNull_status='no_targets')
    ids,labels=strata_for(bg,de,degree)
    mask=np.isin(ids,ts);isdeg=np.isin(ids,list(degset))
    draws=np.zeros(N_DRAW,int);rng=np.random.default_rng(stable_seed(context,ts))
    for lab in np.unique(labels):
        ix=labels==lab;n=int(mask[ix].sum());k=int(isdeg[ix].sum());N=int(ix.sum())
        if n:draws+=rng.hypergeometric(k,N-k,n,size=N_DRAW)
    obs=len(set(ts)&degset);mean=float(draws.mean());p=(1+np.sum(draws>=obs))/(N_DRAW+1)
    res=dict(MatchedNull_p=float(p),MatchedNull_expected_DEGs=mean,MatchedNull_enrichment=obs/mean if mean>0 else np.nan,MatchedNull_status='expression_degree_stratified_5000')
    cache[key]=res;return res

def run_grid(des,master,e,nn,folder):
    cand=candidate_sets(master);direction=master.set_index('Ligand_Symbol').BM_Direction.to_dict()
    degree=nn.groupby('target_rat_GeneID').ligand_mouse.nunique().to_dict();network=set(degree)
    targets={(top,proxy):prior_targets(nn,top,proxy) for top in [100,250] for proxy in [False,True]}
    allrows=[];ligrows=[];cache={};coverage=[]
    for org,de0 in des.items():
        if org not in SAMPLES:continue
        de=de0[tested_mask(de0)].copy()
        allbg=set(de.index);degset=set(de.index[de.q<.05])
        for cn,cs in cand.items():
          for prior in ['all_with_IGFproxy','all_no_IGFproxy','DB_Direct_no_IGFproxy']:
           for complex_gate in [False,True]:
            for top in [100,250]:
             td=targets[(top,prior=='all_with_IGFproxy')]
             for rtpm in [1.,2.,5.]:
              for wcut in [0.,.25,.5]:
               ee=e[(e.Target_Organ==org)&e.Ligand.isin(cs)&(e.Receptor_Mean_TPM>=rtpm)&(e.BM_Export_Share_w>=wcut)]
               if prior=='DB_Direct_no_IGFproxy':ee=ee[(ee.Evidence=='Direct')&(ee.LR_Source=='ConnectomeDB2025')&~ee.Relation_Class.isin(['Indirect_IGF_bioavailability','Proteolytic_substrate_shedding'])]
               if complex_gate:ee=ee[ee.Complex_Limiting_TPM>=rtpm]
               ligs=set(ee.Ligand);mapped=ligs&set(td);dn={l for l in mapped if direction[l]=='Decreased_in_BM'};up=mapped-dn
               for bgn,bg in [('all_tested',allbg),('NicheNet_covered',allbg&network)]:
                dt=set().union(*(set(td[l]) for l in dn))&bg if dn else set()
                ut=set().union(*(set(td[l]) for l in up))&bg if up else set()
                dual=dt&ut;single=(dt|ut)-dual;unt=bg-dt-ut
                a,b=len(dual&degset),len(dual-degset);c,d=len(unt&degset),len(unt-degset);s,t=len(single&degset),len(single-degset)
                odds,p=fisher(a,b,c,d);os,ps=fisher(a,b,s,t)
                row=dict(Organ=org,Candidate_Set=cn,Prior=prior,Complex_Gate=complex_gate,TopN=top,Receptor_TPM=rtpm,w_cut=wcut,Background=bgn,N_background=len(bg),N_background_DEG=len(bg&degset),N_eligible_ligands=len(ligs),N_NicheNet_ligands=len(mapped),N_missing_prior_ligands=len(ligs-mapped),N_down=len(dn),N_up=len(up),N_dual=len(dual),N_single=len(single),N_untargeted=len(unt),N_dual_DEG=a,N_single_DEG=s,N_untargeted_DEG=c,OR_dual_vs_unt=odds,Fisher_p_dual_vs_unt=p,OR_dual_vs_single=os,Fisher_p_dual_vs_single=ps,Status='ok' if len(dual) and len(unt) else 'unavailable_empty_dual_or_untargeted')
                row.update(matched_null(dual,bg,degset,de,degree,cache,(org,bgn)))
                reference=(cn=='strict36_OVXE_bulk' and prior=='all_no_IGFproxy' and not complex_gate and top==250 and rtpm==2 and wcut==.25 and bgn=='NicheNet_covered')
                row['Original_Comparison_Condition']=reference and org!='Liver_clean10'
                row['Primary_Condition']=reference and not (org=='Liver' and 'Liver_clean10' in des)
                allrows.append(row)
                # Per-ligand empirical tests in primary/union reference condition only.
                if cn in ['strict36_OVXE_bulk','union132_bulk'] and prior in ['all_with_IGFproxy','all_no_IGFproxy'] and not complex_gate and top==250 and rtpm==2 and wcut==.25:
                    for l in sorted(mapped):
                        tt=set(td[l])&bg;aa,bb=len(tt&degset),len(tt-degset);cc,dd=len((bg-tt)&degset),len(bg-tt-degset);o,fp=fisher(aa,bb,cc,dd)
                        lr=dict(Organ=org,Candidate_Set=cn,Prior=prior,Background=bgn,Ligand=l,BM_Direction=direction[l],N_targets=len(tt),N_target_DEG=aa,Fisher_OR=o,Fisher_p=fp,IGF1_Proxy=l in ['Igfbp2','Pappa2','Igfbp5'])
                        lr.update(matched_null(tt,bg,degset,de,degree,cache,(org,bgn)));ligrows.append(lr)
               if top==250 and rtpm==2 and wcut==.25 and not complex_gate:
                   coverage.append(dict(Organ=org,Candidate_Set=cn,Prior=prior,N_eligible=len(ligs),N_prior_mapped=len(mapped),Mapped=';'.join(sorted(mapped)),Missing_prior=';'.join(sorted(ligs-mapped))))
        print(f'grid complete {org}: {len(allrows)} rows',flush=True)
    out=pd.DataFrame(allrows)
    for p in ['Fisher_p_dual_vs_unt','Fisher_p_dual_vs_single','MatchedNull_p']:
        out[p+'_BH_all_grid']=bh(out[p]);out[p+'_BH_primary_family']=np.nan
        ix=out.Primary_Condition;out.loc[ix,p+'_BH_primary_family']=bh(out.loc[ix,p])
    out.to_csv(folder/'Convergence_Full_Parameter_Grid.csv',index=False)
    out[out.Primary_Condition].to_csv(folder/'Convergence_Primary_Condition.csv',index=False)
    lr=pd.DataFrame(ligrows)
    for p in ['Fisher_p','MatchedNull_p']:
        lr[p+'_BH_all_tests']=bh(lr[p])
        lr[p+'_BH_organ_candidate_prior_background']=lr.groupby(['Organ','Candidate_Set','Prior','Background'])[p].transform(bh)
        lr[p+'_BH_primary_family']=np.nan
        ix=(lr.Candidate_Set=='strict36_OVXE_bulk')&(lr.Prior=='all_no_IGFproxy')&(lr.Background=='NicheNet_covered')
        if 'Liver_clean10' in des:ix&=lr.Organ!='Liver'
        lr.loc[ix,p+'_BH_primary_family']=bh(lr.loc[ix,p])
    lr.to_csv(folder/'Individual_Ligand_Enrichment_Empirical.csv',index=False)
    pd.DataFrame(coverage).drop_duplicates().to_csv(folder/'NicheNet_Prior_Coverage.csv',index=False)
    return out,lr,targets

def sign_permutations(des,master,e,nn,folder):
    cands=candidate_sets(master);direc=master.set_index('Ligand_Symbol').BM_Direction.to_dict();network=set(nn.target_rat_GeneID);rows=[]
    for org,de in des.items():
      if org not in SAMPLES:continue
      bg=set(de.index[tested_mask(de)])&network;deg=set(de.index[de.q<.05])&bg
      for cn,cs in cands.items():
       for prior in ['all_with_IGFproxy','all_no_IGFproxy','DB_Direct_no_IGFproxy']:
        td=prior_targets(nn,250,prior=='all_with_IGFproxy')
        ee=e[(e.Target_Organ==org)&e.Ligand.isin(cs)&(e.Receptor_Mean_TPM>=2)&(e.BM_Export_Share_w>=.25)]
        if prior=='DB_Direct_no_IGFproxy':ee=ee[(ee.Evidence=='Direct')&(ee.LR_Source=='ConnectomeDB2025')&~ee.Relation_Class.isin(['Indirect_IGF_bioavailability','Proteolytic_substrate_shedding'])]
        ligs=sorted(set(ee.Ligand)&set(td));k=sum(direc[l]=='Increased_in_BM' for l in ligs)
        if k==0 or k==len(ligs):
            rows.append(dict(Organ=org,Candidate_Set=cn,Prior=prior,N_ligands=len(ligs),N_up=k,Status='unavailable_one_direction_or_no_ligands'));continue
        gids=sorted(set().union(*(set(td[l]) for l in ligs))&bg);gmap={g:i for i,g in enumerate(gids)}
        ri=[];ci=[]
        for i,l in enumerate(ligs):
            for g in set(td[l])&bg:ri.append(i);ci.append(gmap[g])
        mat=sparse.csr_matrix((np.ones(len(ri),dtype=np.int16),(ri,ci)),shape=(len(ligs),len(gids)))
        isdeg=np.array([g in deg for g in gids]);total=np.array(mat.sum(axis=0)).ravel()
        obsup=np.array([direc[l]=='Increased_in_BM' for l in ligs],np.int16)
        upcount=np.asarray(obsup@mat).ravel();dual=(upcount>0)&(upcount<total)
        unt=bg-set(gids);c=len(unt&deg);d=len(unt-deg)
        def lor(duals):
            a=np.sum(duals[:,isdeg],axis=1);b=np.sum(duals,axis=1)-a
            s=isdeg.sum()-a;t=len(gids)-isdeg.sum()-b
            return np.log((a+.5)*(d+.5)/((b+.5)*(c+.5))),np.log((a+.5)*(t+.5)/((b+.5)*(s+.5)))
        o1,o2=lor(dual[None,:]);r1=[];r2=[];rng=np.random.default_rng(stable_seed(org,cn,prior,'sign'))
        for start in range(0,N_DRAW,250):
            n=min(250,N_DRAW-start);ass=np.zeros((n,len(ligs)),np.int16)
            picks=np.argsort(rng.random((n,len(ligs))),axis=1)[:,:k]
            ass[np.arange(n)[:,None],picks]=1
            uc=np.asarray(ass@mat);du=(uc>0)&(uc<total[None,:]);a1,a2=lor(du);r1.extend(a1);r2.extend(a2)
        rows.append(dict(Organ=org,Candidate_Set=cn,Prior=prior,N_ligands=len(ligs),N_up=k,N_down=len(ligs)-k,Observed_dual_DEG=int(np.sum(dual&isdeg)),Observed_dual_N=int(dual.sum()),Observed_logOR_vs_unt=float(o1[0]),Observed_logOR_vs_single=float(o2[0]),SignPermutation_p_vs_unt=(1+sum(np.array(r1)>=o1[0]))/(N_DRAW+1),SignPermutation_p_vs_single=(1+sum(np.array(r2)>=o2[0]))/(N_DRAW+1),Perm_N=N_DRAW,Status='ok'))
      print('sign permutations complete',org,flush=True)
    o=pd.DataFrame(rows)
    for p in ['SignPermutation_p_vs_unt','SignPermutation_p_vs_single']:
        o[p+'_BH_all']=bh(o[p]);o[p+'_BH_primary_family']=np.nan
        ix=(o.Candidate_Set=='strict36_OVXE_bulk')&(o.Prior=='all_no_IGFproxy')
        if 'Liver_clean10' in des:ix&=o.Organ!='Liver'
        o.loc[ix,p+'_BH_primary_family']=bh(o.loc[ix,p])
    o.to_csv(folder/'UpDown_Label_Permutation_5000.csv',index=False)
    return o

def target_score_permutations(des,master,e,expr,nn,folder,normalization_paths=None):
    # Whole expression vectors are kept intact; genes are never permuted independently.
    byid=expr.set_index('Gene_ID');rows=[];sample_rows=[];rng=np.random.default_rng(SEED)
    cw=pd.read_csv(BASE/'outputs/BM_First_Cumulative_Hypothesis_2026-11-13/tables/Genetic_Animal_Crosswalk_48libs.csv').set_index('Sample_ID')
    td=prior_targets(nn,250,True);strict=candidate_sets(master)['strict36_OVXE_bulk']
    for org,de in des.items():
      if org not in SAMPLES:continue
      groups=SAMPLES[org];sids=[s for ss in groups.values() for s in ss];labels=np.array([g for g,ss in groups.items() for _ in ss])
      counts=byid[[s+'_Read_Count' for s in sids]].to_numpy(float)
      log=np.log2(counts/counts.sum(axis=0)*1e6+1)
      normalization='raw_library_log2CPM_plus1'
      if normalization_paths and org in normalization_paths:
        norm=pd.read_csv(normalization_paths[org],index_col=0)
        norm.index=norm.index.astype(int)
        log=np.log2(norm.reindex(byid.index)[sids].fillna(0).to_numpy(float)+1)
        normalization='DESeq2_sizefactor_log2normalized_plus1'
      z=(log-log.mean(axis=1,keepdims=True))/np.maximum(log.std(axis=1,keepdims=True),1e-9)
      gidmap={g:i for i,g in enumerate(byid.index)}
      ee=e[(e.Target_Organ==org)&(e.Receptor_Mean_TPM>=2)&(e.BM_Export_Share_w>=.25)]
      ligs=sorted(set(ee.Ligand)&set(td));Y=[];kept=[]
      tested=set(de.index[tested_mask(de)])
      for l in ligs:
        target={g:w for g,w in td[l].items() if g in gidmap and g in tested}
        if len(target)<15 or sum(target.values())<=0:continue
        ids=list(target);w=np.array([target[g] for g in ids]);w/=w.sum()
        Y.append(w@z[[gidmap[g] for g in ids],:]);kept.append((l,len(ids)))
      Y=np.array(Y).T
      if not Y.size:continue
      for j,(l,nt) in enumerate(kept):
        for i,s in enumerate(sids):
          sample_rows.append(dict(Organ=org,Ligand=l,Sample=s,Group=labels[i],N_targets=nt,Score=Y[i,j],Normalization=normalization,IGF1_Proxy=l in ['Igfbp2','Pappa2','Igfbp5']))
      # Exact SC/OVXE randomization, nuisance groups left unchanged.
      pair=np.where(np.isin(labels,['SC','OVXE']))[0];nE=np.sum(labels[pair]=='OVXE')
      combos=list(itertools.combinations(range(len(pair)),nE));obs=Y[labels=='OVXE'].mean(axis=0)-Y[labels=='SC'].mean(axis=0)
      exact=[]
      for cmb in combos:
        a=pair[list(cmb)];bb=np.array([i for i in pair if i not in a]);exact.append(Y[a].mean(axis=0)-Y[bb].mean(axis=0))
      exact=np.array(exact);ep=np.mean(np.abs(exact)>=np.abs(obs)[None,:]-1e-12,axis=0)
      for clock_adjust in [False,True]:
        clock=cw.loc[sids,'Clock_Phase_Z'].to_numpy()
        X0=np.column_stack([np.ones(len(sids)),labels=='SE',labels=='OVXC']+([clock] if clock_adjust else []))
        X=np.column_stack([X0,labels=='OVXE']).astype(float);X0=X0.astype(float)
        pinv=np.linalg.pinv(X);fit=pinv@Y;df=len(sids)-np.linalg.matrix_rank(X)
        inv=np.linalg.pinv(X.T@X)[-1,-1]
        def tstat(yy):
            bb=pinv@yy;res=yy-X@bb;se=np.sqrt(np.sum(res*res,axis=0)/df*inv);return bb[-1]/np.maximum(se,1e-12)
        obs_t=tstat(Y);f0=X0@np.linalg.lstsq(X0,Y,rcond=None)[0];res0=Y-f0;cnt=np.zeros(Y.shape[1],int)
        for k in range(N_DRAW):
            ystar=f0+res0[rng.permutation(len(sids))];cnt+=np.abs(tstat(ystar))>=np.abs(obs_t)-1e-12
        pp=(1+cnt)/(N_DRAW+1)
        for j,(l,nt) in enumerate(kept):
            rows.append(dict(Organ=org,Ligand=l,N_libraries=len(sids),N_targets=nt,Strict36=l in strict,IGF1_Proxy=l in ['Igfbp2','Pappa2','Igfbp5'],Clock_Adjusted=clock_adjust,Normalization=normalization,Weighted_TargetScore_OVXE_minus_SC=float(obs[j]),Exact_SC_OVXE_label_p=float(ep[j]),Exact_label_arrangements=len(combos),FreedmanLane_t=float(obs_t[j]),FreedmanLane_p=float(pp[j]),Residual_df=df,Perm_N=N_DRAW,Score_semantics='unsigned_regpotential_weighted_RNA_score_not_activity'))
      print('sample target-score permutations complete',org,flush=True)
    o=pd.DataFrame(rows)
    for p in ['Exact_SC_OVXE_label_p','FreedmanLane_p']:
        o[p+'_BH_all']=bh(o[p]);o[p+'_BH_organ_model']=o.groupby(['Organ','Clock_Adjusted'])[p].transform(bh)
        o[p+'_BH_strict_primary']=np.nan
        ix=o.Strict36&~o.IGF1_Proxy&~o.Clock_Adjusted
        if 'Liver_clean10' in des:ix&=o.Organ!='Liver'
        o.loc[ix,p+'_BH_strict_primary']=bh(o.loc[ix,p])
    o.to_csv(folder/'GeneCorrelated_TargetScore_Sample_Permutation.csv',index=False)
    pd.DataFrame(sample_rows).to_csv(folder/'Sample_Weighted_TargetScores.csv',index=False)
    return o

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--manifest');ap.add_argument('--label',default='legacy_DE');ap.add_argument('--bm-model',default='BM_primary');ap.add_argument('--skip-score',action='store_true');args=ap.parse_args()
    start=time.time();folder=OUT/args.label;folder.mkdir(parents=True,exist_ok=True)
    m,e,x,n,cdb=init_inputs()
    primary_bm=BASE/'outputs/DryLab_Complete_2026-11-18/de_qc/results'/f'{args.bm_model}__OVXE_vs_SC.csv.gz'
    if args.manifest and primary_bm.exists():m,e=add_primary_bm_candidates(m,e,x,cdb,primary_bm,folder)
    if args.manifest and 'Liver_clean10' in pd.read_csv(args.manifest).organ.tolist():
        # The expansion function can already create clean edges for new ligands.
        e=e[e.Target_Organ!='Liver_clean10'].copy()
        e=add_clean_liver_edges(e,x)
    ea=annotate_edges(e,cdb,x);ea.to_csv(folder/'LR_Prior_Evidence_and_Complex_Audit.csv',index=False)
    source_tables(m,x,folder);des=load_des(args.manifest)
    # Use the same organ-specific raw mean TPM expression strata for every DE source.
    # This avoids changing the matching metric when a model's baseMean is not exported.
    xi=x.set_index('Gene_ID')
    for org,de in des.items():
        if org not in SAMPLES:continue
        cols=[s+'_TPM' for ss in SAMPLES[org].values() for s in ss]
        de['baseMean']=xi[cols].mean(axis=1).reindex(de.index).fillna(0)
    ba=[];excluded=[]
    for org,de in des.items():
        oldmask=np.isfinite(de.stat)&np.isfinite(de.lfc);newmask=tested_mask(de)
        ba.append(dict(Organ=org,Total_DE_rows=len(de),Finite_stat_and_lfc=int(oldmask.sum()),Finite_p=int(np.isfinite(de.p).sum()),Finite_q=int(np.isfinite(de.q).sum()),Final_tested_background=int(newmask.sum()),Excluded_finite_stat_lfc_without_pq=int((oldmask&~newmask).sum()),Finite_p_required=de.attrs.get('finite_p_background',False)))
        ex=de.loc[oldmask&~newmask].copy();ex.insert(0,'Organ',org);excluded.append(ex)
    pd.DataFrame(ba).to_csv(folder/'Background_Eligibility_Audit.csv',index=False)
    pd.concat(excluded,ignore_index=True).to_csv(folder/'Background_Excluded_UnTested_Genes.csv',index=False)
    cov=m[['Ligand_Symbol','BM_Direction','BM_OVXE_vs_SC_q','Evidence_Class']].copy();cov['NicheNet_native']=cov.Ligand_Symbol.isin(n.ligand_mouse);cov['IGF1_proxy_available']=cov.Ligand_Symbol.isin(['Igfbp2','Pappa2','Igfbp5']);cov.to_csv(folder/'Ligand_Prior_Coverage_Master.csv',index=False)
    grid,lig,ts=run_grid(des,m,ea,n,folder);sg=sign_permutations(des,m,ea,n,folder)
    npaths={}
    if args.manifest:
        mm=pd.read_csv(args.manifest)
        if 'normalized_path' in mm:
            npaths={r.organ:r.normalized_path for r in mm.itertuples() if pd.notna(r.normalized_path)}
    score=target_score_permutations(des,m,ea,x,n,folder,npaths) if not args.skip_score else pd.DataFrame()
    summary={'seed':SEED,'N_empirical_draws':N_DRAW,'DE_source':args.manifest or 'legacy original DE outputs','new_BM_candidate_model':args.bm_model if args.manifest else 'not_added','grid_rows':len(grid),'primary_grid_rows':int(grid.Primary_Condition.sum()),'ligand_tests':len(lig),'sign_permutation_rows':len(sg),'score_permutation_rows':len(score),'runtime_seconds':round(time.time()-start,2),'limits':['top500/full prior not supplied','manual edges not independently binding-validated','complex coexpression partial curated families only','relative RNA is not circulating source fraction','exact SC/OVXE permutation resolution limited by biological sample size']}
    (folder/'analysis_log.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
    print(json.dumps(summary,indent=2),flush=True)

if __name__=='__main__':main()
