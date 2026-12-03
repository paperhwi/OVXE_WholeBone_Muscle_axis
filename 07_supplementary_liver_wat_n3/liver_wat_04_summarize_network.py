from pathlib import Path
import json
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parent
BASE=Path(r'D:\HN00222960')
OLD=BASE/'outputs/BM_Peripheral_Interactome_Analysis_2026-11-16/tables'

def table_text(d,cols):
    return d[cols].to_string(index=False,float_format=lambda v:f'{v:.6g}')

def main():
    logs={};parts=[];sensitivity_rows=[];background_changes=[];narrow_signals=[]
    for label in ['legacy_DE','primary_DE','clock_DE']:
        p=OUT/label
        if not (p/'analysis_log.json').exists():continue
        log=json.loads((p/'analysis_log.json').read_text());logs[label]=log
        g=pd.read_csv(p/'Convergence_Full_Parameter_Grid.csv');pr=g[g.Primary_Condition]
        local=pd.read_csv(p/'Individual_Ligand_Enrichment_Empirical.csv')
        narrow=local[local.MatchedNull_p_BH_organ_candidate_prior_background<.05].copy()
        narrow.insert(0,'DE_Source',label);narrow_signals.append(narrow)
        for parameter in ['Organ','Candidate_Set','Prior','Complex_Gate','TopN','Receptor_TPM','w_cut','Background']:
            for val,a in g.groupby(parameter,dropna=False):
                sensitivity_rows.append(dict(DE_Source=label,Parameter=parameter,Value=val,N_conditions=len(a),N_valid=int(a.Fisher_p_dual_vs_unt.notna().sum()),N_Fisher_nominal05=int((a.Fisher_p_dual_vs_unt<.05).sum()),N_matched_nominal05=int((a.MatchedNull_p<.05).sum()),N_matched_globalq05=int((a.MatchedNull_p_BH_all_grid<.05).sum())))
        s=pd.read_csv(p/'UpDown_Label_Permutation_5000.csv')
        sp=s[(s.Candidate_Set=='strict36_OVXE_bulk')&(s.Prior=='all_no_IGFproxy')]
        if label!='legacy_DE':sp=sp[sp.Organ!='Liver']
        text=f'\n## {label}\n\n'
        logs[label]['valid_grid_empirical_tests']=int(g.MatchedNull_p.notna().sum())
        logs[label]['unavailable_grid_conditions']=int(g.MatchedNull_p.isna().sum())
        text+=f"- grid {len(g):,}조건 중 empirical 검정 유효 {int(g.MatchedNull_p.notna().sum()):,}조건; primary {len(pr)}조건. 이 DE 분석군의 유효 grid 전체 BH q<.05: {int((g.MatchedNull_p_BH_all_grid<.05).sum())}조건. 빈 집합 등 미가용 조건은 비유의로 세지 않고 p/q 결측으로 남겼다.\n"
        text+=f"- 개별 ligand의 좁은 organ×candidate×prior×background family에서는 {len(narrow)}행이 local q<.05였다(민감도 중복을 포함하므로 독립 후보 수가 아님). 지정한 4장기 strict primary 76건 family 및 각 DE 분석군의 전체 개별검정 family에서는 q<.05가 0건이다. 좁은 family 신호를 숨기지 않고 `Narrow_Family_Signals.csv`에 별도 저장했다.\n"
        text+='\n```text\n'+table_text(pr,['Organ','N_eligible_ligands','N_NicheNet_ligands','N_dual','N_dual_DEG','Fisher_p_dual_vs_unt','MatchedNull_p','MatchedNull_p_BH_primary_family'])+'\n```\n'
        ba=p/'Background_Eligibility_Audit.csv'
        if ba.exists() and label!='legacy_DE':
            audit=pd.read_csv(ba)
            text+='\n유한 p/q를 갖지 않는 유전자를 비DEG 배경으로 세지 않도록 제외한 수:\n\n```text\n'+table_text(audit,['Organ','Finite_stat_and_lfc','Final_tested_background','Excluded_finite_stat_lfc_without_pq'])+'\n```\n'
            backup=OUT/(label+'_pre_finite_p')/'Convergence_Primary_Condition.csv'
            if backup.exists():
                old=pd.read_csv(backup)
                bc=old[['Organ','N_background','N_dual','N_dual_DEG','MatchedNull_p','MatchedNull_p_BH_primary_family']].merge(pr[['Organ','N_background','N_dual','N_dual_DEG','MatchedNull_p','MatchedNull_p_BH_primary_family']],on='Organ',suffixes=('_pre','_finite_p'))
                bc.insert(0,'DE_source',label);background_changes.append(bc)
        text+='\n증가/감소 label 개수보존 검정:\n\n```text\n'+table_text(sp,['Organ','N_ligands','SignPermutation_p_vs_unt','SignPermutation_p_vs_single','SignPermutation_p_vs_unt_BH_primary_family'])+'\n```\n'
        sc=p/'GeneCorrelated_TargetScore_Sample_Permutation.csv'
        if sc.exists():
            d=pd.read_csv(sc)
            zz=d.groupby(['Organ','Clock_Adjusted']).agg(Tests=('Ligand','size'),Exact_q05=('Exact_SC_OVXE_label_p_BH_organ_model',lambda a:int((a<.05).sum())),FL_q05=('FreedmanLane_p_BH_organ_model',lambda a:int((a<.05).sum())))
            text+='\nGene-correlated 표본단위 target-score permutation:\n\n```text\n'+zz.to_string()+'\n```\n'
        nf=p/'NewFit_BM_Individual_Ligand_Enrichment.csv'
        if nf.exists():
            nd=pd.read_csv(nf)
            text+=f'\n신규 BM-fit 후보의 별도 개별-ligand family: {len(nd)}검정, 전체 family empirical BH q<.05 {int((nd.MatchedNull_p_BH_all_newfit_tests<.05).sum())}건. native prior/IGF1-proxy 구분은 `NewFit_BM_Individual_Ligand_Enrichment.csv`를 참조한다.\n'
        parts.append(text)
    if 'primary_DE' not in logs:raise RuntimeError('primary_DE is not complete')
    p=OUT/'primary_DE';raw=pd.read_csv(OLD/'BM_Ligand_NicheNet_Downstream_Enrichment.csv')
    lig=pd.read_csv(p/'Individual_Ligand_Enrichment_Empirical.csv')
    x=lig[(lig.Candidate_Set=='union132_bulk')&(lig.Prior=='all_no_IGFproxy')&(lig.Background=='NicheNet_covered')].copy()
    x['Original_Organ']=x.Organ.replace({'Liver_clean10':'Liver'})
    x=x.merge(raw[['Target_Organ','Ligand','DEG_Fisher_FDR_q','Weighted_Directional_FDR_q']],left_on=['Original_Organ','Ligand'],right_on=['Target_Organ','Ligand'],how='left')
    x=x.rename(columns={'DEG_Fisher_FDR_q':'Original_Fisher_q','Weighted_Directional_FDR_q':'Original_Custom_Z_q','MatchedNull_p_BH_all_tests':'Current_Empirical_q_all_individual_tests'})
    master=pd.read_csv(p/'Candidate_Master_With_New_Primary_BM.csv')
    x=x.merge(master[['Ligand_Symbol','BM_OVXE_vs_SC_q','Primary_BM_OVXE_q','Evidence_Class']],left_on='Ligand',right_on='Ligand_Symbol',how='left')
    clock_bm=BASE/'outputs/DryLab_Complete_2026-11-18/de_qc/results/BM_clock__OVXE_vs_SC.csv.gz'
    if clock_bm.exists():
        cb=pd.read_csv(clock_bm)[['Gene_Symbol','padj']].rename(columns={'padj':'Clock_BM_OVXE_q'})
        x=x.merge(cb,left_on='Ligand',right_on='Gene_Symbol',how='left')
    x['Strict_Original_OVXE36']=x.BM_OVXE_vs_SC_q<.05
    x['Primary_BM_OVXE_Secreted']=x.Primary_BM_OVXE_q<.05
    x['Robust_Empirical_FDR05']=x.Current_Empirical_q_all_individual_tests<.05
    x['Interpretation']=np.where(x.Robust_Empirical_FDR05,'empirical_enrichment_candidate_not_causal','no_empirical_FDR_support_in_this_family')
    scores=pd.read_csv(p/'GeneCorrelated_TargetScore_Sample_Permutation.csv')
    z=scores[~scores.Clock_Adjusted][['Organ','Ligand','FreedmanLane_p','FreedmanLane_p_BH_organ_model','Exact_SC_OVXE_label_p']]
    x=x.merge(z,on=['Organ','Ligand'],how='left')
    x.sort_values(['Current_Empirical_q_all_individual_tests','MatchedNull_p','Organ','Ligand']).to_csv(OUT/'Final_Candidate_Evidence_Comparison.csv',index=False)
    done=[
        ('legacy claim reproduction','complete','Original DE resources; 2592 grid conditions'),
        ('unified primary DE including clean liver','complete',f"{logs['primary_DE']['grid_rows']} grid conditions"),
        ('clock-adjusted DE sensitivity','complete' if 'clock_DE' in logs else 'not_yet_complete','Separate DE and BM candidate-fit sensitivity'),
        ('direct/indirect/manual evidence and complex coexpression','complete','DB Direct is a database label; partial family coexpression is not binding proof'),
        ('expression/network-degree null','complete','5000 stratified draws; expression=organ mean TPM, degree=all native NicheNet target coverage'),
        ('up/down sign partition null','complete','5000 permutations retaining mapped-ligand sign counts'),
        ('gene-correlated target tests','complete','Exact SC/OVXE and 5000 Freedman-Lane residual permutations; with/without expression-clock covariate'),
        ('source/local ligand expression','complete','Group TPM and peak/mean ratio sensitivity; no secretion fraction inferred'),
        ('finite-p/q background eligibility correction','complete','Cook-filtered genes excluded from new-DE backgrounds; preliminary outputs preserved separately'),
        ('independent exact stratified-null check','complete','Four primary conditions checked by exact convolution of hypergeometric distributions'),
        ('full NicheNet ligand activity or top500 targets','unavailable','Only precomputed top250 mapped-to-rat prior supplied'),
        ('all-edge independent biochemical literature validation','not_claimed','DB/manual evidence labels exported; known caveats cited separately'),
        ('cell-specific receptor-complex stoichiometry','unavailable','Bulk RNA cannot establish surface complexes or cell co-localization'),
        ('protein/flux/origin/causal/time-first validation','unavailable_from_current_data','Requires measurements or intervention/time series beyond these dry-lab data'),
    ]
    pd.DataFrame(done,columns=['Analysis','Status','Reason_or_output']).to_csv(OUT/'Completion_and_Limitations.csv',index=False)
    pd.DataFrame(sensitivity_rows).to_csv(OUT/'Parameter_Sensitivity_Counts.csv',index=False)
    if background_changes:pd.concat(background_changes,ignore_index=True).to_csv(OUT/'FiniteP_Background_Result_Changes.csv',index=False)
    if narrow_signals:pd.concat(narrow_signals,ignore_index=True).to_csv(OUT/'Narrow_Family_Signals.csv',index=False)
    (OUT/'combined_analysis_log.json').write_text(json.dumps(logs,indent=2),encoding='utf-8')
    intro='''# 골수–말초 네트워크 dry-lab 재분석 결과

사전 정의 및 QC 변경 근거는 `analysis_protocol.md`에 기록했다. 원본은 변경하지 않았다. legacy DE, 동일 count/통일 R DESeq2 primary DE, clock DE를 각각 분리하였다. 유전혼합 의심 Liver-7/8 제외는 유의성과 독립적인 QC 근거이며 clean10을 생물학적 해석에서 우선한다. clean10의 OVXC n=1과 Fat9의 SE n=1은 남는 제약이다.

아래 primary 조건은 원래 OVXE 유의 bulk 36종 중 수용체 mean TPM≥2, w≥.25, native NicheNet top250, IGF1-regulon proxy 제외, NicheNet-covered tested-gene 배경이다. 신규 primary BM 유의 분비후보와 union132/qPCR134는 별도 grid 민감도다. primary-family BH와 전체 grid BH를 구분했다. Fat9/n11은 겹치는 표본의 민감도이며 독립 복제가 아니다.

발현·degree 층화 null은 organ mean TPM quintile×전체 NicheNet target-degree quintile별 유전자 수를 유지한 무복원 표적 추출과 동등한 hypergeometric 표본 5,000회다. 유전자 간 상관을 보존하는 표본단위 score 검정과 서로 다른 질문에 답한다. empirical p 최소 해상도는 1/5001이다. 정확 SC/OVXE randomization은 표본 수 때문에 가능한 배치 수가 10 또는 20개이고, 대부분 양측 최소 p=.1로 제한된다. Freedman–Lane 결과는 잔차 교환가능성을 가정한 보조 분석이다. 비유의 결과는 효과 없음의 동등성 증명이 아니다.

NicheNet regulatory potential은 작용 부호를 제공하지 않는다. 여기서 up/down은 골수 RNA 변화방향이고 기능적 활성/억제 방향이 아니다. DB Direct는 이 연구에서 직접 결합을 검증했다는 뜻이 아니다. qPCR 추가군은 교차실험 animal-label 미해결 충돌로 특히 탐색적으로만 해석한다.

최종 primary/clock 배경은 stat·lfc와 p·q가 모두 유한한 유전자다. Cook-filtered p/q 결측 유전자를 비DEG로 세던 예비 결과는 `_pre_finite_p` 폴더에 보존했으며 최종 결론에 사용하지 않는다. 원래 legacy 재현은 역사적 정의를 유지한다. 수정 전후는 `FiniteP_Background_Result_Changes.csv`, 제거 유전자는 각 분석 폴더의 `Background_Excluded_UnTested_Genes.csv`에 보관했다. 독립 구현의 정확 hypergeometric-convolution p와 5,000회 MC 결과도 `Independent_Exact_Background_Check.csv`에서 대조했다.
'''
    end='''
## 결과를 읽는 순서

Primary DE의 strict36/no-proxy/covered 배경에서 지방 n9 Prg4와 Sost는 단일 장기 family q=.028794였다. 그러나 사전 지정 4장기 76건 family에서는 q=.121576, 이 DE 분석군 전체 1,486개별검정 family에서는 q=.099047로 유지되지 않았다. 따라서 ‘어떤 검정군에서도 유의하지 않다’고 해석하면 안 된다.

1. `primary_DE/Convergence_Primary_Condition.csv`: QC 우선 4조건의 일반 Fisher와 발현/degree empirical 검정.
2. `Final_Candidate_Evidence_Comparison.csv`: 원래 union132 범위에서 Fisher/custom-Z q와 현재 empirical q 및 표본순열 q를 나란히 제시. 새 BM-fit 후보 전체의 개별 검정은 `primary_DE/NewFit_BM_Individual_Ligand_Enrichment.csv`에 별도 보관했다. `Robust_Empirical_FDR05`는 인과·단백질 검증 판정이 아니다.
3. `primary_DE/Convergence_Full_Parameter_Grid.csv`: top100/250, TPM1/2/5, w0/.25/.5, native/proxy/DB-Direct, 복합체 coexpression, 배경 및 후보 정의 전체 조합.
4. `primary_DE/UpDown_Label_Permutation_5000.csv`: 증가/감소 구분 자체가 특별한 shared-target 패턴을 갖는지 평가.
5. `primary_DE/GeneCorrelated_TargetScore_Sample_Permutation.csv`: DESeq2 정규화 발현에서 gene correlation을 유지한 별도 target-score 검사. 이 점수는 unsigned RNA target score이며 ligand activity/신호량이 아니다.
6. `primary_DE/LR_Prior_Evidence_and_Complex_Audit.csv`, `Ligand_LocalSource_Group_TPM.csv`, `Ligand_Source_Ratio_Sensitivity.csv`: 근거형태, 미검증 부분, 다른 조직의 ligand 발현 확인.

소수 후보에서 Fisher 또는 원래 custom Z가 작다는 이유만으로 실제 골수 공급·기능적 push–pull·질량작용 flux·시간적 BM-first가 확립되는 것은 아니다. 단백질 비례 가정을 받아들여도 네트워크 prior/표본 수/공급원/인과성 제약은 남는다. 완료 및 현재 자료로 불가능한 항목은 `Completion_and_Limitations.csv`에 분리했다.
'''
    (OUT/'Network_Robustness_Summary_KR.md').write_text(intro+''.join(parts)+end,encoding='utf-8')
    print('Summary and candidate comparison written.')

if __name__=='__main__':main()
