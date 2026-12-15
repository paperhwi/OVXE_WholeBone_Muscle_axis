
from pathlib import Path
import pandas as pd

REV=Path(__file__).resolve().parents[1]
ROOT=REV.parents[1]
OUT=REV/"supplementary"
FILES={
    "WB":ROOT/"PPTX_3Paragraph_Final_Unified_2026-11-19/tables/WholeBone_Tier1_Canonical33_Secretome.csv",
    "SC":ROOT/"WholeBone_scRNAseq_CellOrigin_2026-11-19/tables/Canonical33_Consensus_CellOrigin_Master.csv",
    "OC_COUNT":ROOT/"Rat_BM_Osteo_OVXE_Reproducibility_2026-11-20/tables/02_Contrast_Candidate_Summary.csv",
    "OC_MODULE":ROOT/"Rat_Osteoclast_Public_Pseudobulk_vs_Real_2026-11-20/tables/06_Osteoclast_7Modules_Public_vs_Real_Bootstrap.csv",
    "OC_HEAT":ROOT/"Rat_Osteoclast_Public_Pseudobulk_vs_Real_2026-11-20/tables/07_Key29_Mechanistic_Genes_Public_vs_Real.csv",
    "TA_ORIGIN":ROOT/"TA_Muscle_Bone_Secretome_Reaudit_2026-11-20/tables/01a_Canonical33_Bone_vs_TA_TPM_Origin.csv",
    "TA_NN":ROOT/"TA_Muscle_Bone_Secretome_Reaudit_2026-11-20/tables/01b_Why_Global_NicheNet_Missed_TA_Diagnosis.csv",
    "TA_PAIRS":ROOT/"TA_Muscle_Bone_Secretome_Reaudit_2026-11-20/tables/02_TA_OVXE_DEGs_BoneSecretome_Candidates_Ranked.csv",
    "TA_RANK":ROOT/"OVX_Aging_Senescence_2026-10-21/ranks/TA_muscle__OVXE_vs_SC__all_genes.csv",
    "FIVE":ROOT/"FiveMuscle_BoneSecretome_Axis_Analysis_2026-12-01/tables",
    "META":ROOT/"MultiOmics_Metabolome_MultiOrgan_3Cohort_Meta_2026-12-01/tables",
    "AXIS":ROOT/"Muscle_Serum_Adipose_Axis_DeepAnalysis_2026-12-09/tables",
}
for key, path in FILES.items():
    assert path.exists(), (key, path)

def fn(code, suffix=""):
    return str((FILES[code]/suffix if suffix else FILES[code]).as_posix())

def supp(stem):
    return str((OUT/(stem+".csv")).as_posix())

def combine(*sources):
    return " | ".join(sources)

rows=[
    ("1a–e","Planned phenotyping","", "Assay outcome, specimen counts and design records pending."),
    ("2a","Whole-bone RNA",combine(fn("WB"),supp("RNA_method_sensitivity"),supp("RNA_selected_effects")),"3 animals/group. DESeq2 plus edgeR sensitivity"),
    ("2b","Lineage assignments",fn("SC"),"33 genes; predominant expression in the reference atlases."),
    ("2c","Culture RNA count",fn("OC_COUNT"),"1 animal/group. Candidate count at twofold threshold."),
    ("2d","Culture module summary",fn("OC_MODULE"),"52-gene concordance in M1–M5."),
    ("2e","Culture marker expression",fn("OC_HEAT"),"Individual culture RNA profiles."),
    ("2f","Planned serum proteins","","Quantitative ELISA pending."),
    ("3a","Bone vs TA TPM",fn("TA_ORIGIN"),"Across-condition gene-mean TPM."),
    ("3b","TA target-set screen",fn("TA_NN"),"Signed Mann–Whitney ranks. BH across 24 sets."),
    ("3c","TA GO enrichment",supp("TA_GO_7305_terms"),"BH across 7,305 eligible terms in each candidate family."),
    ("3d","Selected TA expression",fn("TA_RANK"),"OVXE/SC DESeq2 estimates; symbols distinguish nominal p and BH q."),
    ("3e–f","Bone–TA paired expression",fn("TA_PAIRS"),"Separate models and exploratory tiering. Genetic matches n=10."),
    ("3g","Candidate link diagram",combine(fn("TA_RANK"),fn("TA_PAIRS"),supp("TA_GO_7305_terms")),"Arrowheads indicate hypothesized links."),
    ("4a–f","Muscle types and traits",fn("FIVE"),"Tables 01, 11–16. One animal per group per muscle; estimated reference mass."),
    ("5a","LCAC sums and ratios",fn("META","04c_FiveMuscle_and_Blood_MetabIndicators_log2FC_OVXE_vs_OVXC.csv"),"OVXE/OVXC; C2-containing serum ratios withheld."),
    ("5b","Tissue/serum heatmap",combine(fn("META","04a_FiveMuscle_and_Blood_MetabIndicators_log2FC_OVXE_vs_SC.csv"),supp("Blood630_analytical_limits")),
     "OVXE/SC; analytical flags mask selected values."),
    ("5c","Muscle ceramide/BCAA",fn("META"),"Pooled-PQN OVXE/OVXC in original tables; 1 animal/group."),
    ("5d","RNA–metabolite ranks",fn("META","05_SameRat_Enzyme_Metabolite_Coupling_5Muscles.csv"),"Five muscle types from the same animals."),
    ("6a","Adipose depot RNA",combine(supp("Fig6a_adipose_profiles_n8"),supp("Fig6a_gene_rank_source_n8")),"SNP-filtered vWAT fit and gene set for matching RNA contrasts."),
    ("6b/c","Adipose metabolite patterns",combine(fn("META","13a_MultiOrgan_Metabolome_Classes_OVXE_vs_SC.csv"),
      fn("META","13b_MultiOrgan_Metabolome_Classes_OVXE_vs_OVXC.csv")),"1 animal/group. 18-indicator ranks exclude three analytically flagged ratios."),
    ("6d","Cross-compartment selected genes",supp("Fig6d_cross_compartment_profiles_n8"),"Eight profiles with partly overlapping animals and different replication."),
    ("6e/f","Planned validation and interpretation","","Fig. 6f summarizes Results and associated evidence limits."),
    ("7a/b","Serum assay status and metabolite contrasts",supp("Blood630_analytical_limits"),"Four animals across groups. BAT/iWAT contrasts plotted separately."),
    ("7c","Kynurenine",combine(supp("Selected_metabolite_range_flags"),supp("RNA_selected_effects")),"Serum in range; BAT screening estimates below applied LLOQ."),
    ("7d","Matched analyte ranks",supp("Matched_analyte_profile_ranks"),"Analytes as pattern units; 1 animal/group."),
    ("7e","Serum conjugated bile acids",combine(supp("Blood630_analytical_limits"),fn("META","13a_MultiOrgan_Metabolome_Classes_OVXE_vs_SC.csv")),"Five serum analytes within range; BAT total from tissue profile."),
    ("7f","vWAT CAMERA",supp("vWAT_camera_limma"),"Standard limma-voom CAMERA. 14 tests per contrast."),
    ("8a/b","TA candidate breadth",supp("TA_ligand_candidate_screen"),"TA = 3 animals/group; R21 four muscles 1 animal/group each."),
    ("8c","Adipose gene-rank enrichment",supp("Adipose_ligand_target_screen"),"BH families by source, target, contrast and method."),
    ("8d","TA–vWAT local pairing",combine(supp("TA_stress_partial_correlations"),supp("TA_ligand_partial_correlations")),"Eight animals; 96 per family; raw fallbacks marked."),
    ("8e/f","Organ-score correlations and evidence limits",supp("Organ_score_partial_correlations"),"Conditional tests over two different n=7 sets. 20 test BH."),
]
pd.DataFrame(rows,columns=["Panel","Data","Source_path","Experimental_unit_and_scope"]).to_csv(OUT/"Panel_source_index.csv",index=False)

