from pathlib import Path
W=Path(__file__).resolve().parent
s=(W.parent/'BM_Gene_Set_Scores_Ttest_2026-10-23/annotate_ttests.py').read_text(encoding='utf8')
s=s.replace("source.tissue.eq('Bone_marrow')","source.tissue.eq('Liver')").replace('Bone_Marrow_','Liver_').replace('Bone marrow sample-score','Liver sample-score').replace('displayed marrow sample-score','displayed liver sample-score')
prefix=s[:s.index("note='''")]
suffix=s[s.index("(W/'QA.json').write_text"):]
report="""
note = '''# 간 네 패널의 Welch t-test 및 별표

사용자가 첨부한 그림은 Liver_Four_Group_Profiles.png와 일치합니다. 실제 간 시료의 mean gene z-score를 사용했으며 이미지에서 값을 추정하지 않았습니다. 골수 자료를 재사용하지 않았습니다.

독립표본 양측 Welch t-test(등분산 가정 없음)로 패널별 6쌍, 총 24개를 검사했습니다. BH 보정은 이번 간 그림의 24개 검정에 적용했으며 이전 골수 그림과는 별도 family입니다. 명목 p 및 BH q 기준의 그림을 구분해 제공했습니다. ns >=0.05, * <0.05, ** <0.01, *** <0.001, **** <0.0001입니다.

원본 점, 평균±표본 SD, 군 순서, 공통 y축을 보존했으며 비교선 표시를 위해 y축 상단을 2.5로 확장했습니다. 모든 글자는 Arial·검정입니다. 기존 PPT는 이번 요청에서 수정하지 않았습니다.

정확한 p/q, 자유도, 평균 차이(B−A), 보정 전 95% CI는 Welch_Ttest_All_24_Comparisons.csv에 있습니다. n=3/군이며 누락·이상치 제외는 없습니다. 정규성 및 분산 진단은 보존했지만 n=3에서 가정을 확증할 수 없으므로 진단 p값으로 검정을 변경하지 않았습니다.

검정 대상은 사후에 선택한 4개 gene set의 시료별 평균 z-score입니다. 전체 12개 시료를 이용해 추정한 정규화와 z-score의 불확실성을 별도로 전파하지 않았습니다. 이는 탐색적 검정이며 GSEA NES, 개별 유전자 DEG 또는 실제 노화세포 비율의 검정이 아닙니다. 기존 GSEA/CAMERA p/q와 직접 비교하거나 인과 증거로 해석하지 않습니다.

## 보정 전 p<0.05인 비교

'''
for _,a in r[r.p_value.lt(.05)].iterrows():
 note += f"- {a['panel']}, {a.group_A}–{a.group_B}: p={a.p_value:.7g}, BH q={a.BH_q_24_tests:.7g}, {a.nominal_p_stars}\\n"
if not r.p_value.lt(.05).any():note += '- 없음\\n'
note += '\\n## BH q<0.05인 비교\\n\\n'
for _,a in r[r.BH_q_24_tests.lt(.05)].iterrows():
 note += f"- {a['panel']}, {a.group_A}–{a.group_B}: q={a.BH_q_24_tests:.7g}, {a.BH_q_stars}\\n"
if not r.BH_q_24_tests.lt(.05).any():note += '- 없음\\n'
note += '\\n수술과 Alcohol 조건이 동시에 다른 SC–OVXE, SE–OVXC는 단일 요인 효과로 해석하지 않습니다.\\n\\n워크플로 참고문헌: Kassis T, Agarwal V, He Y, Patel D, Brueckner AM. Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents (2026). https://doi.org/10.48550/arXiv.2609.00065\\n'
(W/'README_ko.md').write_text(note,encoding='utf8')
"""
(W/'annotate_ttests.py').write_text(prefix+report+suffix,encoding='utf8')
print(W/'annotate_ttests.py')
