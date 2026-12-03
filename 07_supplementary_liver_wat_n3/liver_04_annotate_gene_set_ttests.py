from pathlib import Path
import sys,json,hashlib,datetime,itertools,textwrap,platform
W=Path(__file__).resolve().parent;ROOT=W.parent
sys.path[:0]=[str(ROOT/'OVX_GO_GSEA_2026-10-19/.analysis_packages'),str(ROOT/'OVX_Macrogen_Comparison_2026-10-13/.analysis_packages')]
import numpy as np,pandas as pd,scipy
from scipy import stats
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager
from matplotlib.text import Text
from PIL import Image,ImageOps
from assumption_checks import check_normality,check_homogeneity_of_variance,detect_outliers
S=ROOT/'OVX_Aging_Inflammation_PPT_2026-10-22/Descriptive_Sample_Scores_All_Sets.csv'
source=pd.read_csv(S);sets=['SenMayo_rat_1to1','rno04211','rno04621','rno04610'];groups=['SC','SE','OVXC','OVXE']
names=['SenMayo / SASP','Longevity regulation','NOD-like receptor\nsignaling','Complement /\ncoagulation']
d=source[source.tissue.eq('Liver')&source.set_id.isin(sets)].copy()
assert len(d)==48 and d.mean_gene_z_score.notna().all() and not d.duplicated(['set_id','sample']).any()
assert d.groupby(['set_id','condition']).size().eq(3).all()
d.to_csv(W/'Liver_Actual_Sample_Scores.csv',index=False)
plan=dict(frozen_UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='User-requested post hoc exploratory tests of the four displayed liver sample-score panels',test='Independent two-sided Welch t-test, unequal variances, no paired matching',outcome='Mean within-tissue gene z-score of log2(DESeq2 normalized count+1), not GSEA NES or individual-gene counts',pairs=list(itertools.combinations(groups,2)),sets=sets,n_per_group=3,multiplicity='BH over all 24 tests in this four-panel figure; no selection by p value',annotations='all six pairs per panel; nominal-p and BH-q versions clearly separated',missing_or_outlier_exclusions='none',independence='Different experimental groups treated as independent; no additional pairing supplied',limitations='Scores estimated using all 12 specimens and sets chosen previously. Exploratory sample-score inference does not revalidate GSEA, senescent-cell burden, or causality. n=3/group cannot establish distributional assumptions.',source=str(S),source_sha256=hashlib.sha256(S.read_bytes()).hexdigest())
(W/'analysis_plan.json').write_text(json.dumps(plan,ensure_ascii=False,indent=2),encoding='utf8')
def stars(p):return '****' if p<1e-4 else '***' if p<1e-3 else '**' if p<1e-2 else '*' if p<.05 else 'ns'
rows=[];diag=[];desc=[]
for sid,name in zip(sets,names):
 dd=d[d.set_id.eq(sid)]
 lv=check_homogeneity_of_variance(dd,'mean_gene_z_score','condition',plot=False)
 for c in groups:
  a=dd[dd.condition.eq(c)].mean_gene_z_score.to_numpy();normal=check_normality(a,name=c,plot=False);out=detect_outliers(a,plot=False)
  desc.append(dict(set_id=sid,panel=name.replace('\n',' '),condition=c,n=len(a),mean=a.mean(),SD=a.std(ddof=1),median=np.median(a),min=a.min(),max=a.max()))
  diag.append(dict(set_id=sid,condition=c,n=3,Shapiro_W=normal['statistic'],Shapiro_p=normal['p_value'],Levene_p_4groups=lv['p_value'],variance_ratio_4groups=lv['variance_ratio'],outlier_flag_count=len(out['outlier_indices']),exclusions=0,note='Diagnostic screen only. Normality/equal variance not established; Welch choice not changed.'))
 for ca,cb in itertools.combinations(groups,2):
  a=dd[dd.condition.eq(ca)].mean_gene_z_score.to_numpy();b=dd[dd.condition.eq(cb)].mean_gene_z_score.to_numpy()
  tt=stats.ttest_ind(b,a,equal_var=False,alternative='two-sided');ci=tt.confidence_interval(confidence_level=.95)
  se=np.sqrt(a.var(ddof=1)/3+b.var(ddof=1)/3);manual_t=(b.mean()-a.mean())/se
  assert np.isclose(tt.statistic,manual_t,rtol=1e-12)
  rows.append(dict(set_id=sid,panel=name.replace('\n',' '),group_A=ca,group_B=cb,n_A=3,n_B=3,mean_A=a.mean(),SD_A=a.std(ddof=1),mean_B=b.mean(),SD_B=b.std(ddof=1),mean_difference_B_minus_A=b.mean()-a.mean(),difference_CI95_low=ci.low,difference_CI95_high=ci.high,Welch_t_B_minus_A=tt.statistic,Welch_df=tt.df,p_value=tt.pvalue,nominal_p_stars=stars(tt.pvalue)))
r=pd.DataFrame(rows);r['BH_q_24_tests']=stats.false_discovery_control(r.p_value.to_numpy(),method='bh');r['BH_q_stars']=r.BH_q_24_tests.map(stars)
r.to_csv(W/'Welch_Ttest_All_24_Comparisons.csv',index=False)
pd.DataFrame(desc).to_csv(W/'Group_Descriptive_Statistics.csv',index=False);pd.DataFrame(diag).to_csv(W/'Assumption_Diagnostics.csv',index=False)
fontManager.addfont('C:/Windows/Fonts/arial.ttf');fontManager.addfont('C:/Windows/Fonts/arialbd.ttf')
plt.rcParams.update({'font.family':'Arial','font.size':17,'text.color':'black','axes.labelcolor':'black','xtick.color':'black','ytick.color':'black','axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','axes.linewidth':.9})
qa=[];pair_indices=[(0,1),(1,2),(2,3),(0,2),(1,3),(0,3)]
for corrected in [False,True]:
 fig,axs=plt.subplots(1,4,figsize=(15.5,7.4));fig.subplots_adjust(left=.075,right=.99,bottom=.25,top=.80,wspace=.45)
 for ax,sid,name in zip(axs,sets,names):
  dd=d[d.set_id.eq(sid)];block=r[r.set_id.eq(sid)].set_index(['group_A','group_B'])
  for j,c in enumerate(groups):
   a=dd[dd.condition.eq(c)].mean_gene_z_score.to_numpy()
   ax.scatter(j+np.array([-.12,0,.12]),a,c=['#888888','#222222','#A8C3BD','#1F6F5F'][j],s=58,zorder=3)
   ax.errorbar(j,a.mean(),yerr=a.std(ddof=1),fmt='_',color='black',capsize=4,ms=23,lw=1.25,zorder=4)
  ax.axhline(0,c='#AAAAAA',lw=.8);ax.set_xticks(range(4),groups,rotation=45,ha='right',fontsize=18);ax.set_ylim(-2,2.5);ax.set_yticks([-2,-1,0,1,2]);ax.set_xlim(-.45,3.45);ax.set_title(name,fontsize=20,pad=18)
  for k,(ia,ib) in enumerate(pair_indices):
   row=block.loc[(groups[ia],groups[ib])];val=row.BH_q_24_tests if corrected else row.p_value;y=.50+k*.29
   ax.plot([ia,ia,ib,ib],[y-.045,y,y,y-.045],c='black',lw=.85,clip_on=False)
   ax.text((ia+ib)/2,y+.018,stars(val),ha='center',va='bottom',fontsize=15,color='black')
  if ax==axs[0]:ax.set_ylabel('Mean gene z-score',fontsize=20)
 label='BH-adjusted q across 24 tests' if corrected else 'Unadjusted p-values'
 fig.text(.075,.106,'Two-sided Welch t-test; n = 3/group; mean +/- SD. '+label+'.',fontsize=15,color='black')
 letter='q' if corrected else 'p'
 fig.text(.075,.062,f'ns: {letter} >= 0.05; * < 0.05; ** < 0.01; *** < 0.001; **** < 0.0001.',fontsize=15,color='black')
 fig.text(.075,.018,'Liver sample-score comparisons; exploratory. These are not GSEA significance tests.',fontsize=15,color='black')
 fig.canvas.draw();ren=fig.canvas.get_renderer();outside=[]
 for t in fig.findobj(Text):
  if not t.get_visible() or not t.get_text():continue
  assert t.get_color()=='black'
  b=t.get_window_extent(ren)
  if b.x0<-.5 or b.y0<-.5 or b.x1>fig.bbox.width+.5 or b.y1>fig.bbox.height+.5:outside.append(t.get_text())
 assert not outside,outside
 name='Liver_Four_Panels_Welch_'+('BH_adjusted' if corrected else 'Unadjusted_p')
 for ext in ['png','svg']:fig.savefig(W/(name+'.'+ext),dpi=300,facecolor='white')
 im=Image.open(W/(name+'.png'));ImageOps.grayscale(im).save(W/(name+'_grayscale_QA.png'));plt.close(fig)
 qa.append(dict(figure=name,font='Arial',text_color='black',size=list(im.size),all_six_comparisons=True,no_text_clipping=True))

note = '''# 간 네 패널의 Welch t-test 및 별표

사용자가 첨부한 그림은 Liver_Four_Group_Profiles.png와 일치합니다. 실제 간 시료의 mean gene z-score를 사용했으며 이미지에서 값을 추정하지 않았습니다. 골수 자료를 재사용하지 않았습니다.

독립표본 양측 Welch t-test(등분산 가정 없음)로 패널별 6쌍, 총 24개를 검사했습니다. BH 보정은 이번 간 그림의 24개 검정에 적용했으며 이전 골수 그림과는 별도 family입니다. 명목 p 및 BH q 기준의 그림을 구분해 제공했습니다. ns >=0.05, * <0.05, ** <0.01, *** <0.001, **** <0.0001입니다.

원본 점, 평균±표본 SD, 군 순서, 공통 y축을 보존했으며 비교선 표시를 위해 y축 상단을 2.5로 확장했습니다. 모든 글자는 Arial·검정입니다. 기존 PPT는 이번 요청에서 수정하지 않았습니다.

정확한 p/q, 자유도, 평균 차이(B−A), 보정 전 95% CI는 Welch_Ttest_All_24_Comparisons.csv에 있습니다. n=3/군이며 누락·이상치 제외는 없습니다. 정규성 및 분산 진단은 보존했지만 n=3에서 가정을 확증할 수 없으므로 진단 p값으로 검정을 변경하지 않았습니다.

검정 대상은 사후에 선택한 4개 gene set의 시료별 평균 z-score입니다. 전체 12개 시료를 이용해 추정한 정규화와 z-score의 불확실성을 별도로 전파하지 않았습니다. 이는 탐색적 검정이며 GSEA NES, 개별 유전자 DEG 또는 실제 노화세포 비율의 검정이 아닙니다. 기존 GSEA/CAMERA p/q와 직접 비교하거나 인과 증거로 해석하지 않습니다.

## 보정 전 p<0.05인 비교

'''
for _,a in r[r.p_value.lt(.05)].iterrows():
 note += f"- {a['panel']}, {a.group_A}–{a.group_B}: p={a.p_value:.7g}, BH q={a.BH_q_24_tests:.7g}, {a.nominal_p_stars}\n"
if not r.p_value.lt(.05).any():note += '- 없음\n'
note += '\n## BH q<0.05인 비교\n\n'
for _,a in r[r.BH_q_24_tests.lt(.05)].iterrows():
 note += f"- {a['panel']}, {a.group_A}–{a.group_B}: q={a.BH_q_24_tests:.7g}, {a.BH_q_stars}\n"
if not r.BH_q_24_tests.lt(.05).any():note += '- 없음\n'
note += '\n수술과 Alcohol 조건이 동시에 다른 SC–OVXE, SE–OVXC는 단일 요인 효과로 해석하지 않습니다.\n\n워크플로 참고문헌: Kassis T, Agarwal V, He Y, Patel D, Brueckner AM. Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents (2026). https://doi.org/10.48550/arXiv.2609.00065\n'
(W/'README_ko.md').write_text(note,encoding='utf8')
(W/'QA.json').write_text(json.dumps(dict(figures=qa,nominal_p05_count=int((r.p_value<.05).sum()),BH_q05_count=int((r.BH_q_24_tests<.05).sum()),source_n=48,exclusions=0,python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,pandas=pd.__version__,matplotlib=matplotlib.__version__),indent=2),encoding='utf8')
print(r[['panel','group_A','group_B','p_value','BH_q_24_tests','nominal_p_stars','BH_q_stars']].to_string(index=False),flush=True)
