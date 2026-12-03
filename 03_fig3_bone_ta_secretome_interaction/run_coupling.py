"""Recompute the fixed original LR universe with non-overlapping module outcomes.

All analyses are retrospective/exploratory. No source files are modified.
Uses animal as the independent unit and rank-based residual degrees of freedom.
"""
from pathlib import Path
import itertools
import json
import sys
import time
import warnings
import numpy as np
import pandas as pd
from scipy import stats

sys.stdout.reconfigure(encoding='utf-8')
warnings.filterwarnings('ignore', category=RuntimeWarning)
BASE = Path(r'D:\HN00222960')
OUT = Path(__file__).resolve().parent
PRIOR = BASE/'outputs/BM_Peripheral_Interactome_Analysis_2026-11-16'
CW = BASE/'outputs/BM_First_Cumulative_Hypothesis_2026-11-13/tables/Genetic_Animal_Crosswalk_48libs.csv'
EXPR = BASE/'Macrogen n=3/result_RNAseq/Expression_profile/StringTie/Expression_Profile.rn6.gene.txt'
GMT = BASE/'outputs/OVX_GO_GSEA_2026-10-19/rat_GO_gene_sets_10_1000.gmt'
SEED = 20261118
N_PERM = 9999

def bh(p):
    a=np.asarray(p,float); o=np.full(a.shape,np.nan); m=np.isfinite(a)
    q=a[m]; order=np.argsort(q); n=len(q)
    if n:
        v=np.minimum.accumulate((q[order]*n/np.arange(1,n+1))[::-1])[::-1]
        vv=np.empty(n);vv[order]=np.minimum(v,1);o[m]=vv
    return o

def z(a,axis=None):
    a=np.asarray(a,float); mu=a.mean(axis=axis,keepdims=True);sd=a.std(axis=axis,keepdims=True)
    return (a-mu)/np.maximum(sd,1e-12)

def projection(c,n):
    c=np.asarray(c,float).reshape(n,-1)
    # Scaling leaves the nuisance column space unchanged and improves conditioning.
    if c.shape[1]: c=z(c,axis=0)
    X=np.column_stack([np.ones(n),c]);rank=np.linalg.matrix_rank(X)
    P=np.eye(n)-X@np.linalg.pinv(X)
    return X,P,rank

def corr(x,y,c):
    n=len(x);X,P,rank=projection(c,n);a=P@x;b=P@y
    den=np.linalg.norm(a)*np.linalg.norm(b);df=n-rank-1
    if den<1e-10:return dict(r=np.nan,p=np.nan,df=df,lo=np.nan,hi=np.nan,status='constant_or_fully_explained')
    r=float(np.clip(a@b/den,-1,1));status='ok' if df>=2 else 'insufficient_residual_df'
    p=float(2*stats.t.sf(abs(r)*np.sqrt(df/max(1-r*r,1e-15)),df)) if df>=2 else np.nan
    ci_se=1/np.sqrt(df-1) if df>1 else np.nan
    zz=np.arctanh(np.clip(r,-.999999999,.999999999))
    lo,hi=np.tanh(zz+np.array([-1,1])*stats.norm.ppf(.975)*ci_se) if df>1 else (np.nan,np.nan)
    return dict(r=r,p=p,df=df,lo=lo,hi=hi,status=status)

def all_within_permutations(group):
    n=len(group); ix=[np.flatnonzero(group==g) for g in pd.unique(group)]
    result=[]
    for choices in itertools.product(*[list(itertools.permutations(i)) for i in ix]):
        p=np.arange(n)
        for ii,pp in zip(ix,choices):p[ii]=pp
        result.append(p)
    return np.array(result,dtype=int)

def fl_p(x,y,c,perms):
    n=len(x);_,P,rank=projection(c,n)
    if n-rank-1<2:return np.nan
    a=P@x;b=P@y
    if np.linalg.norm(a)<1e-10 or np.linalg.norm(b)<1e-10:return np.nan
    obs=abs(a@b/(np.linalg.norm(a)*np.linalg.norm(b)))
    # Freedman-Lane residual permutation, reprojected onto nuisance complement.
    # An approximate conditional test with continuous nuisance regressors.
    yp=b[perms]@P.T
    rr=np.abs(yp@a)/(np.linalg.norm(yp,axis=1)*np.linalg.norm(a))
    return float((1+np.sum(rr>=obs-1e-12))/(len(rr)+1))

def exact_group_p(x,y,group,perms):
    g=pd.get_dummies(group,drop_first=True,dtype=float).to_numpy()
    _,P,rank=projection(g,len(x));a=P@x;b=P@y
    if np.linalg.norm(a)*np.linalg.norm(b)<1e-10:return np.nan,np.nan
    obs=float(a@b/(np.linalg.norm(a)*np.linalg.norm(b)))
    pp=b[perms]
    rr=np.abs(pp@a)/(np.linalg.norm(pp,axis=1)*np.linalg.norm(a))
    return obs,float(np.mean(rr>=abs(obs)-1e-12))

MANUAL={
 'Liver':{
 'Liver_GH_STAT5_Feminization':['Socs2','Cish','Cyp2c12','A1bg','Prlr','Lifr'],
 'Liver_AminoAcid_Catabolism_ALT':['Gpt','Gpt2','Gls2','Sds','Got1','Tat','Hal'],
 'Liver_Collagen_Fibrosis':['Col1a1','Col1a2','Col3a1','Col5a1','Loxl2','Timp1','Serpinh1'],
 'Liver_Pericentral_Wnt':['Glul','Oat','Lect2','Rhbg','Axin2','Lgr5']},
 'Muscle_TA':{
 'TA_Cytoplasmic_Translation':['Rpl3','Rpl4','Rpl7','Rpl11','Rps3','Rps6','Rps8','Eef2','Eif3a'],
 'TA_Mitochondrial_OXPHOS':['Ndufs1','Ndufv1','Sdha','Uqcrc2','Cox4i1','Cox5a','Atp5f1a','Atp5f1b'],
 'TA_Proteasome_26S':['Psma1','Psma3','Psmb5','Psmc2','Psmd1','Ubb'],
 'TA_Catabolic_FOXO_Atrogene':['Fbxo32','Trim63','Foxo1','Foxo3','Eif4ebp1','Bnip3','Gadd45a','Ddit4']}}
FAT={
 'Resistin_Inflamm_Switch':['Retn','Gdf10','Wnt5b','Metrnl'],
 'ECM_Fibrosis_Module':['Ctgf','Mfap4','Serpine2','Col1a1','Col6a1','Fn1','Nid2'],
 'Glucocorticoid_Stress':['Fkbp5','Errfi1','Klf15','Zbtb16'],
 'Insulin_Lipogenesis':['Irs1','Akt2','Slc2a4','Fasn','Acaca','Pparg','Adipoq']}
MANUAL['Adipose_Fat_n9']={'Fat9_'+k:v for k,v in FAT.items()}
MANUAL['Adipose_Fat_n11']={'Fat_'+k:v for k,v in FAT.items()}
ORGS={'Liver':('Liver',['Liver-7','Liver-8']), 'Muscle_TA':('TA',[]),
 'Adipose_Fat_n9':('Fat',['5F2-24','5F2-26','5F2-211']),
 'Adipose_Fat_n11':('Fat',['5F2-24'])}
GOS={'SMAD_Signaling':'GO:0060395','PI3K_Akt_Signaling':'GO:0043491',
 'Canonical_Wnt':'GO:0060070','IGF1R_Signaling':'GO:0048009'}

def load_data():
    cw=pd.read_csv(CW);sids=cw.Sample_ID.tolist()
    expr=pd.read_csv(EXPR,sep='\t');cols=[s+'_Read_Count' for s in sids]
    rc=expr[['Gene_Symbol']+cols].groupby('Gene_Symbol').sum();rc.columns=sids
    lc=np.log2(rc.div(rc.sum(axis=0),axis=1)*1e6+1)
    sym=dict(zip(expr.Gene_ID.astype(str),expr.Gene_Symbol.astype(str)))
    go={}
    for line in GMT.read_text(encoding='utf-8').splitlines():
        f=line.split('\t');go[f[0]]=sorted({sym[g] for g in f[2:] if g in sym})
    bmcw=cw[cw.Tissue=='Bone'].set_index('Genetic_Rat_ID')
    bmm=pd.read_csv(BASE/'outputs/Fat_Rerun_and_Marrow_PC1_Model_2026-10-28/meta_bm.csv',index_col=0)
    old=pd.read_csv(PRIOR/'tables/Matched_Rat_LR_Flux_Downstream_Coupling.csv')
    return cw,rc,lc,go,bmcw,bmm,old

def main():
    start=time.time();cw,rc,lc,go,bmcw,bmm,old=load_data()
    rng=np.random.default_rng(SEED); rows=[]; exact=[]; membership=[]; sample_rows=[]; dataset=[]
    for org,(tissue,excluded) in ORGS.items():
        ocw=cw[(cw.Tissue==tissue)&~cw.Sample_ID.isin(excluded)].set_index('Genetic_Rat_ID')
        rats=[r for r in ocw.index if r in bmcw.index]
        bs=bmcw.loc[rats,'Sample_ID'].tolist();ts=ocw.loc[rats,'Sample_ID'].tolist();n=len(rats)
        group=ocw.loc[rats,'Group'].to_numpy();dummies=pd.get_dummies(group,drop_first=True,dtype=float).to_numpy()
        muscle=bmm.loc[bs,'muscle133_z'].to_numpy()
        clock=(bmcw.loc[rats,'Clock_Phase_Z'].to_numpy()+ocw.loc[rats,'Clock_Phase_Z'].to_numpy())/2
        covs={'none':np.empty((n,0)),'muscle':muscle[:,None],
          'muscle_clock':np.column_stack([muscle,clock]),'muscle_group':np.column_stack([muscle,dummies]),
          'muscle_group_clock':np.column_stack([muscle,dummies,clock])}
        mods=MANUAL[org].copy()
        if org in ['Liver','Muscle_TA']: mods.update({org+'_'+k:go[v] for k,v in GOS.items()})
        allp=all_within_permutations(group)
        randomp=np.array([rng.permutation(n) for _ in range(N_PERM)])
        group_randomp=allp[rng.integers(0,len(allp),size=N_PERM)]
        for i,rat in enumerate(rats):sample_rows.append(dict(Organ=org,Rat=rat,Group=group[i],BM_Sample=bs[i],Target_Sample=ts[i],Muscle_Cov=muscle[i],Clock_Cov=clock[i],Exact_WithinGroup_Permutations=len(allp)))
        for a in old[old.Target_Organ==org].itertuples(index=False):
            genes0=mods[a.Downstream_Module]
            genes=[g for g in genes0 if g in lc.index and g not in {a.Ligand,a.Receptor} and rc.loc[g,ts].sum()>=10 and lc.loc[g,ts].std()>1e-9]
            removed=sorted(set(genes0)&{a.Ligand,a.Receptor})
            key=dict(Organ=org,Ligand=a.Ligand,Receptor=a.Receptor,Module=a.Downstream_Module,N=n,N_Genes=len(genes),Excluded_Overlapping_Genes=';'.join(removed))
            membership.append({**key,'Genes':';'.join(genes)})
            if len(genes)<3:
                rows.append({**key,'Model':'none','Metric':'LR_index','Status':'too_few_module_genes'});continue
            gene_mat=lc.loc[genes,ts].to_numpy();y=z(z(gene_mat,axis=1).mean(axis=0))
            l=lc.loc[a.Ligand,bs].to_numpy();r=lc.loc[a.Receptor,ts].to_numpy();lr=l+r
            exr,exp=exact_group_p(lr,y,group,allp)
            exact.append({**key,'GroupCentered_r':exr,'Exact_Group_p':exp,'N_Unique_Permutations':len(allp),'Minimum_Resolvable_p':1/len(allp)})
            for model,c in covs.items():
                for metric,x in [('L_only',l),('R_only',r),('LR_index',lr),('L_given_R',l)]:
                    cc=np.column_stack([c,r]) if metric=='L_given_R' else c
                    res=corr(x,y,cc)
                    row={**key,'Model':model,'Metric':metric,'r':res['r'],'p':res['p'],'Residual_df':res['df'],'CI95_Low':res['lo'],'CI95_High':res['hi'],'Status':res['status']}
                    if metric=='LR_index':
                        loo=[]
                        for j in range(n):
                            keep=np.arange(n)!=j
                            loo.append(corr(x[keep],y[keep],cc[keep])['r'])
                        row.update(LOO_r_min=np.nanmin(loo),LOO_r_max=np.nanmax(loo),LOO_sign_flips=int(np.sum(np.sign(loo)!=np.sign(res['r']))))
                        if model in ['muscle_clock','muscle_group_clock']:
                            row['FL_residual_permutation_p']=fl_p(x,y,cc,group_randomp if 'group' in model else randomp)
                            row['FL_Permutations']=N_PERM
                            row['FL_Type']='within_group_approximate' if 'group' in model else 'unrestricted_approximate'
                        X,P,rank=projection(np.column_stack([cc,x]),n)
                        resid=P@y;df_err=n-rank;h=np.diag(np.eye(n)-P)
                        row['Design_Rank']=rank;row['Design_Condition_Number']=np.linalg.cond(X)
                        row['Max_Leverage']=h.max()
                        if df_err>0 and np.sum(resid**2)>1e-12:
                            mse=np.sum(resid**2)/df_err
                            cook=resid**2*h/(rank*mse*np.maximum((1-h)**2,1e-12))
                            row['Max_Cooks_D']=cook.max();row['Most_Influential_Rat']=rats[int(np.argmax(cook))]
                            row['Residual_Shapiro_p']=stats.shapiro(resid).pvalue if n>=3 else np.nan
                    rows.append(row)
            dataset.append(dict(key=key,L=l,R=r,Y_Genes=gene_mat,Y_Counts=rc.loc[genes,ts].to_numpy(),Muscle=muscle,Clock=clock,Group=group,Rats=rats))
        print('Finished association',org,'seconds',round(time.time()-start,1),flush=True)
    d=pd.DataFrame(rows)
    for pcol,prefix in [('p',''),('FL_residual_permutation_p','FL_')]:
        d[prefix+'FDR_Global']=d.groupby(['Model','Metric'])[pcol].transform(bh)
        d[prefix+'FDR_Organ']=d.groupby(['Model','Metric','Organ'])[pcol].transform(bh)
        d[prefix+'FDR_Across_All_Specifications']=bh(d[pcol])
    d.to_csv(OUT/'Cleaned_Coupling_All_Models.csv.gz',index=False)
    e=pd.DataFrame(exact);e['Exact_Group_FDR_Global']=bh(e.Exact_Group_p)
    e['Exact_Group_FDR_Organ']=e.groupby('Organ').Exact_Group_p.transform(bh)
    e.to_csv(OUT/'Exact_WithinGroup_Permutation.csv',index=False,encoding='utf-8-sig')
    pd.DataFrame(membership).to_csv(OUT/'Module_Membership_And_Overlap.csv',index=False,encoding='utf-8-sig')
    pd.DataFrame(sample_rows).to_csv(OUT/'Matched_Animal_Manifest.csv',index=False,encoding='utf-8-sig')
    summary=d[d.Metric=='LR_index'].groupby(['Organ','Model']).agg(tests=('N','size'),n=('N','first'),valid=('p','count'),p05=('p',lambda x:int((x<.05).sum())),q05_global=('FDR_Global',lambda x:int((x<.05).sum())),q05_organ=('FDR_Organ',lambda x:int((x<.05).sum())),fl_q05_global=('FL_FDR_Global',lambda x:int((x<.05).sum())),sign_unstable=('LOO_sign_flips',lambda x:int((x>0).sum())))
    summary.to_csv(OUT/'Cleaned_Coupling_Summary.csv',encoding='utf-8-sig')
    print(summary.to_string(),flush=True)
    # CV is optional for resumability; it is run unless --associations-only is given.
    if '--associations-only' not in sys.argv:
        run_cv(dataset)
    (OUT/'association_completion.json').write_text(json.dumps(dict(seed=SEED,residual_permutations=N_PERM,n_fixed_combinations=len(dataset),runtime_seconds=time.time()-start,environment={'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__}),indent=2),encoding='utf-8')

def module_target(gmat,train,test,counts=None):
    tr=gmat[:,train];mu=tr.mean(axis=1,keepdims=True);sd=tr.std(axis=1,keepdims=True)
    ok=sd[:,0]>1e-8
    if counts is not None:ok &= counts[:,train].sum(axis=1)>=10
    if ok.sum()<3:return None
    tr=((tr[ok]-mu[ok])/sd[ok]).mean(axis=0)
    te=((gmat[ok][:,test]-mu[ok])/sd[ok]).mean(axis=0)
    mu_y=tr.mean();sd_y=tr.std()
    if sd_y<1e-8:return None
    return (tr-mu_y)/sd_y,(te-mu_y)/sd_y

def ridge_predict(features,ytrain,train,test,model,alpha):
    # Interaction is constructed from training-only ligand/receptor scaling.
    C,L,R=features
    musclk=C
    if model=='baseline':raw=musclk
    elif model=='L':raw=np.column_stack([musclk,L])
    elif model=='R':raw=np.column_stack([musclk,R])
    else:
        raw=np.column_stack([musclk,L,R])
        if model=='L_R_interaction':
            sl=max(L[train].std(),1e-8);sr=max(R[train].std(),1e-8)
            interaction=(L-L[train].mean())/sl*(R-R[train].mean())/sr
            raw=np.column_stack([raw,interaction])
    mu=raw[train].mean(axis=0);sd=np.maximum(raw[train].std(axis=0),1e-8)
    X=(raw[train]-mu)/sd;Xt=(raw[test]-mu)/sd
    ym=ytrain.mean();beta=np.linalg.solve(X.T@X+alpha*np.eye(X.shape[1]),X.T@(ytrain-ym))
    return Xt@beta+ym

def run_cv(data):
    # Fixed candidate universe; all regularization and target normalization in training.
    # Ridge choices are fixed a priori rather than chosen from final outer errors.
    alphas=np.array([.1,1.,10.,100.]);models=['baseline','L','R','L_R','L_R_interaction']
    rows=[];folds=[];start=time.time()
    for j,a in enumerate(data):
        key=a['key'];n=key['N'];inds=np.arange(n)
        C=np.column_stack([a['Muscle'],a['Clock']]);features=(C,a['L'],a['R'])
        # Training-only target normalization and nuisance scaling in every inner fold.
        outer={m:[] for m in models}; actual=[]
        for i in inds:
            tr=inds[inds!=i];te=np.array([i]);target=module_target(a['Y_Genes'],tr,te,a['Y_Counts'])
            if target is None:continue
            yt,ytest=target;actual.append(float(ytest[0]))
            inner_cache=[]
            for ii in tr:
                it=tr[tr!=ii];iv=np.array([ii]);tt=module_target(a['Y_Genes'],it,iv,a['Y_Counts'])
                if tt is not None:inner_cache.append((it,iv,tt))
            for model in models:
                errors=[]
                for alpha in alphas:
                    loss=[]
                    for it,iv,(iy,iyt) in inner_cache:
                        pred=ridge_predict(features,iy,it,iv,model,alpha)
                        loss.append(float((pred[0]-iyt[0])**2))
                    errors.append(np.mean(loss) if loss else np.inf)
                best=float(alphas[int(np.argmin(errors))])
                pred=float(ridge_predict(features,yt,tr,te,model,best)[0]);err=(pred-ytest[0])**2
                outer[model].append(float(err))
                folds.append({**key,'Heldout_Rat':a['Rats'][i],'Model':model,'Ridge_Alpha':best,'Observed_TrainStandardized_Target':float(ytest[0]),'Predicted':pred,'Squared_Error':float(err)})
        base=np.mean(outer['baseline']) if outer['baseline'] else np.nan
        for model in models:
            er=np.asarray(outer[model]);be=np.asarray(outer['baseline'])
            if not len(er):continue
            rows.append({**key,'Model':model,'N_Outer_Folds':len(er),'MSE_TrainStandardized_Target':er.mean(),'RMSE':np.sqrt(er.mean()),'Baseline_MSE':base,'MSE_Improvement_vs_Baseline':base-er.mean(),'Relative_MSE_Reduction':1-er.mean()/base if base>0 else np.nan,'Folds_Better_Than_Baseline':int((er<be).sum()),'BestFold_Influence_On_MeanImprovement':float(np.max(be-er)/len(er))})
        if (j+1)%80==0:print('CV completed',j+1,'/',len(data),'seconds',round(time.time()-start,1),flush=True)
    r=pd.DataFrame(rows);r.to_csv(OUT/'Nested_LOOCV_Model_Comparison.csv',index=False,encoding='utf-8-sig')
    pd.DataFrame(folds).to_csv(OUT/'Nested_LOOCV_Heldout_Predictions.csv.gz',index=False)
    print('CV finished',len(data),'seconds',round(time.time()-start,1),flush=True)

if __name__=='__main__':main()
