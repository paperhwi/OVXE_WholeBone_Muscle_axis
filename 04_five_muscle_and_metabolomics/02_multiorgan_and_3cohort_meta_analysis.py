# -*- coding: utf-8 -*-
"""
02_multiorgan_and_3cohort_meta_analysis.py
Pillars 2 & 3:
- Pillar 2: Multi-Organ Clean-Tissue OVX/E Pathway Comparison across ALL forensic-clean R21FNQ0722 organs
  (Liver OVXC, Fat OVXC, iWAT OVXC & OVXE, BAT OVXE, Soleus, EDL, TA, Femoral, Gastroc_BAdj)
  paired with Multi-Organ Targeted Metabolomics (Liver, iWAT, BAT, 5 Muscles, Blood/Serum).
- Pillar 3: Unified 3-Cohort Cross-Platform Meta-Analysis integrating:
  (1) Macrogen n=3 (Whole-Bone [muscle-adj], Liver, Clean WAT [n=9], TA Muscle)
  (2) Rat-BM-Osteo (Cultured Osteoclast 4 QuantSeq)
  (3) R21FNQ0722 (Forensic-Clean Multi-Organ QuantSeq + 44-Sample Targeted Metabolome)
  Computing cross-cohort directional concordance, Signed NicheNet Whole-Bone secretome projection onto
  ALL peripheral compartments (Liver, WAT, iWAT, BAT, 5 Muscles), systemic pan-organ OVX/E meta-genes,
  and organ-to-Blood/Serum metabolome bridging.
"""
from __future__ import annotations

import warnings
warnings.filterwarnings("ignore")

from pathlib import Path
import numpy as np
import pandas as pd
import openpyxl
from scipy import stats

BASE = Path(r"D:\HN00222960")
R21_DIR = BASE / "outputs" / "R21FNQ0722_40Tissue_Alignment_Quant_SNP_2026-12-01"
RANKS_DIR = BASE / "outputs" / "OVX_Aging_Senescence_2026-10-21" / "ranks"
FAT_DIR = BASE / "outputs" / "Fat_Rerun_and_Marrow_PC1_Model_2026-10-28"
OST_DIR = BASE / "outputs" / "Rat_BM_Osteo_OVXE_Reproducibility_2026-11-20" / "tables"
UNI_TAB = BASE / "outputs" / "PPTX_3Paragraph_Final_Unified_2026-11-19" / "tables"
NICHENET_PATH = BASE / "outputs" / "BM_Secretory_Factors_Link_2026-10-28" / "resources" / "NicheNet_v2_mouse_top250_targets_rat.csv.gz"
METAB_XLSX = BASE / "대사체 분석결과_서울성모병원_44ea.xlsx"

OUT_DIR = BASE / "outputs" / "MultiOmics_Metabolome_MultiOrgan_3Cohort_Meta_2026-12-01"
TAB_DIR = OUT_DIR / "tables"

CLOCK_GENES = {
    "Arntl", "Clock", "Npas2", "Per1", "Per2", "Per3", "Cry1", "Cry2",
    "Nr1d1", "Nr1d2", "Dbp", "Tef", "Hlf", "Ciart", "Nfil3", "Rora", "Rorc", "Bhlhe40", "Bhlhe41"
}

def bh_fdr(pvals) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    mask = np.isfinite(p)
    if not mask.any():
        return out
    pv = p[mask]
    n = len(pv)
    order = np.argsort(pv)
    ranked = pv[order] * n / (np.arange(n) + 1.0)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    ranked = np.clip(ranked, 0.0, 1.0)
    inv = np.empty_like(order)
    inv[order] = np.arange(n)
    out[mask] = ranked[inv]
    return out

def deseq_norm_df(mat: pd.DataFrame) -> pd.DataFrame:
    M = mat.to_numpy(float)
    with np.errstate(divide="ignore"):
        geo = np.exp(np.nanmean(np.where(M > 0, np.log(M), np.nan), axis=1))
    valid = np.all(M > 0, axis=1) & (geo >= 10)
    if valid.sum() < 50:
        valid = np.all(M > 0, axis=1) & (geo >= 2)
    sf = np.median(M[valid] / geo[valid, None], axis=0)
    sf = sf / np.exp(np.mean(np.log(sf)))
    return pd.DataFrame(M / sf[None, :], index=mat.index, columns=mat.columns)

# ------------------------------------------------------------------------------
# 1. Load & Normalize Clean R21FNQ0722 Multi-Organ Nuclear-PC Profiles
# ------------------------------------------------------------------------------
rc_all = pd.read_csv(R21_DIR / "quantification" / "R21FNQ0722_40samples_Raw_Counts.tsv", sep="\t")
nuc = rc_all[(rc_all["GTF_Chrom"] != "chrM") & (rc_all["gene_biotype"] == "protein_coding")].set_index("Gene_ID")
gid_to_sym = nuc["Gene_Symbol"].astype(str).to_dict()

# Forensic-Clean tissue contrasts ONLY!
# - Liver: SC_390 vs OVXC_401 ONLY (OVXE_399_Liver is SWAP=#397 SE, SE_397_Liver is 50:50 mix!)
# - Fat:   SC_390 vs OVXC_401 ONLY (OVXE_399_Fat has major Liver carryover!)
# - iWAT:  SC_390, OVXC_401, OVXE_399 ALL 100% CLEAN! (SE_397_iWAT has Muscle carryover)
# - BAT:   SC_390 vs OVXE_399 CLEAN! (OVXC_401_BAT has massive Muscle carryover)
# - 5 Muscles: SC_390, OVXC_401, OVXE_399 (with 1-DOF Soleus batch-adj for SC_390_Gastroc)
CLEAN_R21_SETS = {
    "Liver":   ["SC_390_Liver", "OVXC_401_Liver"],
    "Fat":     ["SC_390_Fat", "OVXC_401_Fat"],
    "iWAT":    ["SC_390_iWAT", "OVXC_401_iWAT", "OVXE_399_iWAT"],
    "BAT":     ["SC_390_BAT", "OVXE_399_BAT"],
    "Soleus":  ["SC_390_Soleus", "OVXC_401_Soleus", "OVXE_399_Soleus"],
    "EDL":     ["SC_390_EDL", "OVXC_401_EDL", "OVXE_399_EDL"],
    "TA":      ["SC_390_TA", "OVXC_401_TA", "OVXE_399_TA"],
    "Femoral": ["SC_390_Femoral", "OVXC_401_Femoral", "OVXE_399_Femoral"],
    "Gastroc": ["SC_390_Gastroc", "OVXC_401_Gastroc", "OVXE_399_Gastroc"],
}

r21_norm = {}
for tis, cols in CLEAN_R21_SETS.items():
    r21_norm[tis] = np.log2(deseq_norm_df(nuc[cols]) + 1.0)

# Compute 1-DOF out-of-sample Soleus #25-#30 batch correction for SC_390_Gastroc
mus20 = [f"{g}_{r}_{m}" for m in ["Soleus","EDL","TA","Femoral","Gastroc"] for g, r in [("SC",390),("SE",397),("OVXC",401),("OVXE",399)]]
l2_m20 = np.log2(deseq_norm_df(nuc[mus20]) + 1.0)
b_sol = l2_m20["SE_397_Soleus"] - l2_m20["SC_390_Soleus"]
m_expr = nuc[mus20].mean(axis=1) >= 20
alpha_gas = float(np.dot(b_sol[m_expr], (l2_m20["SC_390_Gastroc"] - l2_m20["OVXC_401_Gastroc"])[m_expr]) / np.dot(b_sol[m_expr], b_sol[m_expr]))

# Build clean R21 contrast dictionary (Gene_ID indexed)
r21_lfc_gid = {
    "R21_Liver_OVXC":   r21_norm["Liver"]["OVXC_401_Liver"] - r21_norm["Liver"]["SC_390_Liver"],
    "R21_Fat_OVXC":     r21_norm["Fat"]["OVXC_401_Fat"]     - r21_norm["Fat"]["SC_390_Fat"],
    "R21_iWAT_OVXC":    r21_norm["iWAT"]["OVXC_401_iWAT"]   - r21_norm["iWAT"]["SC_390_iWAT"],
    "R21_iWAT_OVXE":    r21_norm["iWAT"]["OVXE_399_iWAT"]   - r21_norm["iWAT"]["SC_390_iWAT"],
    "R21_iWAT_OEOC":    r21_norm["iWAT"]["OVXE_399_iWAT"]   - r21_norm["iWAT"]["OVXC_401_iWAT"],
    "R21_BAT_OVXE":     r21_norm["BAT"]["OVXE_399_BAT"]     - r21_norm["BAT"]["SC_390_BAT"],
    "R21_Soleus_OVXE":  r21_norm["Soleus"]["OVXE_399_Soleus"]   - r21_norm["Soleus"]["SC_390_Soleus"],
    "R21_EDL_OVXE":     r21_norm["EDL"]["OVXE_399_EDL"]         - r21_norm["EDL"]["SC_390_EDL"],
    "R21_TA_OVXE":      r21_norm["TA"]["OVXE_399_TA"]           - r21_norm["TA"]["SC_390_TA"],
    "R21_Femoral_OVXE": r21_norm["Femoral"]["OVXE_399_Femoral"] - r21_norm["Femoral"]["SC_390_Femoral"],
    "R21_Gastroc_BAdj": (r21_norm["Gastroc"]["OVXE_399_Gastroc"] - r21_norm["Gastroc"]["SC_390_Gastroc"]) + alpha_gas * b_sol,
    # Zero-batch OVXE/OVXC muscles
    "R21_Soleus_OEOC":  r21_norm["Soleus"]["OVXE_399_Soleus"]   - r21_norm["Soleus"]["OVXC_401_Soleus"],
    "R21_EDL_OEOC":     r21_norm["EDL"]["OVXE_399_EDL"]         - r21_norm["EDL"]["OVXC_401_EDL"],
    "R21_TA_OEOC":      r21_norm["TA"]["OVXE_399_TA"]           - r21_norm["TA"]["OVXC_401_TA"],
    "R21_Femoral_OEOC": r21_norm["Femoral"]["OVXE_399_Femoral"] - r21_norm["Femoral"]["OVXC_401_Femoral"],
    "R21_Gastroc_OEOC": r21_norm["Gastroc"]["OVXE_399_Gastroc"] - r21_norm["Gastroc"]["OVXC_401_Gastroc"],
}
r21_lfc_df = pd.DataFrame(r21_lfc_gid)

# Track expressed gene masks per R21 organ (max raw count >= 10 in the contrasted pair)
r21_expr_mask = {
    "R21_Liver_OVXC":   nuc[["SC_390_Liver", "OVXC_401_Liver"]].max(axis=1) >= 10,
    "R21_Fat_OVXC":     nuc[["SC_390_Fat", "OVXC_401_Fat"]].max(axis=1) >= 10,
    "R21_iWAT_OVXC":    nuc[["SC_390_iWAT", "OVXC_401_iWAT"]].max(axis=1) >= 10,
    "R21_iWAT_OVXE":    nuc[["SC_390_iWAT", "OVXE_399_iWAT"]].max(axis=1) >= 10,
    "R21_iWAT_OEOC":    nuc[["OVXC_401_iWAT", "OVXE_399_iWAT"]].max(axis=1) >= 10,
    "R21_BAT_OVXE":     nuc[["SC_390_BAT", "OVXE_399_BAT"]].max(axis=1) >= 10,
    "R21_Soleus_OVXE":  nuc[["SC_390_Soleus", "OVXE_399_Soleus"]].max(axis=1) >= 10,
    "R21_EDL_OVXE":     nuc[["SC_390_EDL", "OVXE_399_EDL"]].max(axis=1) >= 10,
    "R21_TA_OVXE":      nuc[["SC_390_TA", "OVXE_399_TA"]].max(axis=1) >= 10,
    "R21_Femoral_OVXE": nuc[["SC_390_Femoral", "OVXE_399_Femoral"]].max(axis=1) >= 10,
    "R21_Gastroc_BAdj": nuc[["SC_390_Gastroc", "OVXE_399_Gastroc"]].max(axis=1) >= 10,
}

# ------------------------------------------------------------------------------
# 2. Load Cohort 1 (Macrogen n=3: Bone, Liver, Clean WAT, TA) & Cohort 2 (Rat-BM-Osteo)
# ------------------------------------------------------------------------------
mac_bm_all = pd.read_csv(FAT_DIR / "fit_bm_muscle.csv.gz")
mac_bm_oe  = mac_bm_all[mac_bm_all["contrast"] == "OVXE_vs_SC"].set_index("Gene_ID")
mac_bm_oc  = mac_bm_all[mac_bm_all["contrast"] == "OVXC_vs_SC"].set_index("Gene_ID")

mac_fat_all = pd.read_csv(FAT_DIR / "fit_fat_minus3.csv.gz")
mac_fat_oe  = mac_fat_all[mac_fat_all["contrast"] == "OVXE_vs_SC"].set_index("Gene_ID")
mac_fat_oc  = mac_fat_all[mac_fat_all["contrast"] == "OVXC_vs_SC"].set_index("Gene_ID")

mac_liv_oe = pd.read_csv(RANKS_DIR / "Liver__OVXE_vs_SC__all_genes.csv").set_index("Gene_ID")
mac_liv_oc = pd.read_csv(RANKS_DIR / "Liver__OVXC_vs_SC__all_genes.csv").set_index("Gene_ID")
mac_ta_oe  = pd.read_csv(RANKS_DIR / "TA_muscle__OVXE_vs_SC__all_genes.csv").set_index("Gene_ID")
mac_ta_oc  = pd.read_csv(RANKS_DIR / "TA_muscle__OVXC_vs_SC__all_genes.csv").set_index("Gene_ID")

ost_df = pd.read_csv(OST_DIR / "03_Rat_BM_Osteo_AllGenes_Quantified.csv")
ost_df["Entrez_ID"] = pd.to_numeric(ost_df["Entrez_ID"], errors="coerce")
ost_gid = ost_df.dropna(subset=["Entrez_ID"]).copy()
ost_gid["Gene_ID"] = ost_gid["Entrez_ID"].astype(int)
ost_gid = ost_gid.sort_values("Total_RC", ascending=False).drop_duplicates("Gene_ID").set_index("Gene_ID")

# Also load our own rn6_NCBI_106 Osteoclast4 quantification (perfect 1:1 Entrez match with Macrogen & R21!)
ost_rn6 = pd.read_csv(R21_DIR / "quantification" / "Osteoclast4_Hisat2_FeatureCounts_s1_Raw.tsv", sep="\t")
ost_rn6_nuc = ost_rn6[(ost_rn6["GTF_Chrom"] != "chrM") & (ost_rn6["gene_biotype"] == "protein_coding")].set_index("Gene_ID")
ost_cols = [c for c in ost_rn6_nuc.columns if c.startswith("Osteoclast_")]
print("Osteoclast4 rn6 columns:", ost_cols)
ost_rn6_l2 = np.log2(deseq_norm_df(ost_rn6_nuc[ost_cols]) + 1.0)
ost_oe_sc_rn6 = ost_rn6_l2["Osteoclast_OVXE"] - ost_rn6_l2["Osteoclast_SC"]
ost_oc_sc_rn6 = ost_rn6_l2["Osteoclast_OVXC"] - ost_rn6_l2["Osteoclast_SC"]
ost_expr_mask = ost_rn6_nuc[["Osteoclast_SC", "Osteoclast_OVXE"]].max(axis=1) >= 10

# Unified 3-Cohort Gene_ID Log2FC Table (All 14 Clean Organ/Cohort Compartments!)
ALL_COMPARTMENTS_LFC = pd.DataFrame({
    "Mac_WholeBone_OVXE": mac_bm_oe["DESeq2_lfc"],
    "Osteoclast_OVXE":    ost_oe_sc_rn6,
    "Mac_Liver_OVXE":     mac_liv_oe["log2FoldChange"],
    "Mac_Liver_OVXC":     mac_liv_oc["log2FoldChange"],
    "R21_Liver_OVXC":     r21_lfc_df["R21_Liver_OVXC"],
    "Mac_CleanWAT_OVXE":  mac_fat_oe["DESeq2_lfc"],
    "R21_Fat_OVXC":       r21_lfc_df["R21_Fat_OVXC"],
    "R21_iWAT_OVXE":      r21_lfc_df["R21_iWAT_OVXE"],
    "R21_BAT_OVXE":       r21_lfc_df["R21_BAT_OVXE"],
    "Mac_TA_OVXE":        mac_ta_oe["log2FoldChange"],
    "R21_Soleus_OVXE":    r21_lfc_df["R21_Soleus_OVXE"],
    "R21_TA_OVXE":        r21_lfc_df["R21_TA_OVXE"],
    "R21_EDL_OVXE":       r21_lfc_df["R21_EDL_OVXE"],
    "R21_Femoral_OVXE":   r21_lfc_df["R21_Femoral_OVXE"],
    "R21_Gastroc_BAdj":   r21_lfc_df["R21_Gastroc_BAdj"],
})
ALL_COMPARTMENTS_LFC["Gene_Symbol"] = pd.Series(gid_to_sym)

# ------------------------------------------------------------------------------
# 3. PILLAR 2A: 18 Cross-Organ Biological Pathways Across All 3 Cohorts & Clean R21 Organs!
# ------------------------------------------------------------------------------
# Collapse to unique Gene_Symbol via highest-count Gene_ID in R21
tot_rc_r21 = nuc[[c for c in nuc.columns if c.startswith(("SC_","OVXC_","OVXE_"))]].mean(axis=1)
best_gid_all = tot_rc_r21.groupby(nuc["Gene_Symbol"]).idxmax()
sym_comp = ALL_COMPARTMENTS_LFC.reindex(best_gid_all.values).set_index(best_gid_all.index).drop(columns=["Gene_Symbol"])

SYSTEMIC_PATHWAYS = {
    "01_Estrogen_Response_ERa": ["Esr1", "Padi2", "Lifr", "Prlr", "A1bg", "Greb1", "Pgr", "Stat5a", "Stat5b", "Socs2", "Igf1", "Ghr"],
    "02_Lipogenesis_DeNovo_FA": ["Scd", "Fasn", "Acaca", "Acly", "Elovl6", "Srebf1", "Me1", "G6pd", "Thrsp", "Mid1ip1", "Pnpla3", "Dgat2"],
    "03_FA_BetaOxidation_PPARa": ["Ppara", "Cpt1a", "Cpt1b", "Cpt2", "Acadm", "Acadl", "Acadvl", "Hadha", "Hadhb", "Ehhadh", "Acox1", "Cd36", "Slc27a1"],
    "04_Thermogenesis_BAT_Brown": ["Ucp1", "Dio2", "Ppargc1a", "Ppargc1b", "Cidea", "Prdm16", "Elovl3", "Cox7a1", "Cox8b", "Adrb3", "Esrra", "Ppard"],
    "05_Mitochondrial_OXPHOS": ["Ndufs1", "Ndufv1", "Ndufa9", "Sdha", "Sdhb", "Uqcrc1", "Uqcrc2", "Cox4i1", "Cox5a", "Atp5f1a", "Atp5f1b", "Cs"],
    "06_Translation_Ribosome": ["Rpl3", "Rpl4", "Rpl5", "Rpl7", "Rpl8", "Rpl10", "Rpl11", "Rpl13", "Rps2", "Rps3", "Rps4x", "Rps6", "Eef1a1", "Eef2", "Eif3e", "Eif4g1"],
    "07_Autophagy_Lysosome": ["Bnip3", "Bnip3l", "Gabarapl1", "Ulk1", "Ulk2", "Map1lc3b", "Sqstm1", "Becn1", "Lamp1", "Lamp2", "Atg5", "Atg7", "Ctsd"],
    "08_IGF_Insulin_PI3K_Anab": ["Insr", "Igf1r", "Irs1", "Irs2", "Pik3ca", "Pik3r1", "Akt1", "Akt2", "Mtor", "Rptor", "Rps6kb1", "Eif4ebp1"],
    "09_BMP_SMAD_Signaling": ["Bmpr1a", "Bmpr2", "Acvr2a", "Rgmb", "Smad1", "Smad3", "Smad4", "Smad5", "Id1", "Id2", "Id3"],
    "10_WNT_Hippo_Signaling": ["Lrp5", "Lrp6", "Axin2", "Ctnnb1", "Fzd1", "Fzd4", "Yap1", "Wwtr1", "Tead1", "Sfrp2", "Dkk3"],
    "11_ECM_Collagen_Fibrosis": ["Col1a1", "Col1a2", "Col3a1", "Col4a1", "Col5a1", "Col6a1", "Col6a6", "Fn1", "Postn", "Lox", "Mmp2", "Timp1", "Ccn2", "Tgfb1"],
    "12_Complement_Coagulation": ["C1qa", "C1qb", "C1qc", "C1s", "C1r", "C2", "C3", "C4a", "Cfb", "Cfh", "Serping1", "F3", "Fgg"],
    "13_TLR_NFkB_Inflammation": ["Tlr2", "Tlr4", "Myd88", "Nfkb1", "Nfkbia", "Rela", "Irak1", "Traf6", "Stat3", "Il6st", "Tnfrsf1a", "Cd14", "Cd68"],
    "14_MHCII_Antigen_Present": ["RT1-Da", "RT1-Db1", "RT1-Ba", "Cd74", "Ciita", "Ctss", "Hla-dma", "RT1-DMa", "Clec10a", "Adgre1", "Mrc1", "Csf1r"],
    "15_CellCycle_Mitosis": ["Mki67", "Top2a", "Cdk1", "Ccna2", "Ccnb1", "Ccnb2", "Ccnd1", "Rrm2", "Bub1", "Plk1", "Aurkb", "Pcna", "Mcm2", "Mcm6"],
    "16_SenMayo_SASP_Stress": ["Cdkn1a", "Cdkn2a", "Gadd45a", "Gadd45g", "Mmp3", "Mmp9", "Mmp12", "Serpine1", "Igfbp3", "Igfbp4", "Ccl2", "Cxcl1", "Spp1", "Gdf15"],
    "17_AA_Urea_Gluconeogenesis": ["Sds", "Gpt", "Gls2", "Ass1", "Asl", "Arg1", "Cps1", "Otc", "Got1", "Pck1", "G6pc", "Tat", "Hal"],
    "18_Osteoclast_Resorption": ["Acp5", "Ctsk", "Car2", "Mmp9", "Atp6v0d2", "Slc9b2", "Dcstamp", "Ocstamp", "Oscar", "Nfatc1", "Tfrc", "Calcr"],
}

COMP_ORDER = [
    "Mac_WholeBone_OVXE", "Osteoclast_OVXE",
    "Mac_Liver_OVXE", "R21_Liver_OVXC",
    "Mac_CleanWAT_OVXE", "R21_Fat_OVXC", "R21_iWAT_OVXE", "R21_BAT_OVXE",
    "Mac_TA_OVXE", "R21_Soleus_OVXE", "R21_TA_OVXE", "R21_EDL_OVXE", "R21_Femoral_OVXE", "R21_Gastroc_BAdj"
]

pw_rows = []
for pname, glist in SYSTEMIC_PATHWAYS.items():
    gs = [g for g in glist if g in sym_comp.index]
    rec = {"Pathway": pname, "N_Genes": len(gs)}
    for col in COMP_ORDER:
        vals = sym_comp.loc[gs, col].dropna().to_numpy(float)
        # Filter extreme zero-to-zero noise? Keep finite non-zero or all finite expressed
        rec[col] = round(float(np.mean(vals)), 3) if len(vals) >= 3 else np.nan
    pw_rows.append(rec)

pw_df = pd.DataFrame(pw_rows)
pw_df.to_csv(TAB_DIR / "08_ThreeCohort_14Compartment_18Pathways_Matrix.csv", index=False)

print("=== 1. 3-COHORT x 14-COMPARTMENT 18 SYSTEMIC PATHWAYS MATRIX (Mean log2FC) ===")
print(pw_df[["Pathway", "Mac_WholeBone_OVXE", "Osteoclast_OVXE", "Mac_Liver_OVXE", "R21_Liver_OVXC", "Mac_CleanWAT_OVXE", "R21_iWAT_OVXE", "R21_BAT_OVXE", "Mac_TA_OVXE", "R21_Soleus_OVXE", "R21_TA_OVXE"]].to_string(index=False))

# Check BAT & iWAT specific hallmark genes in R21FNQ0722 (brand-new clean subcutaneous & brown fat insights!)
print("\n=== 2. CLEAN iWAT & BAT HALLMARK REMODELING IN R21FNQ0722 (OVXC & OVXE vs SC) ===")
adipo_genes = ["Ucp1", "Dio2", "Ppargc1a", "Cidea", "Elovl3", "Prdm16", "Adipoq", "Lep", "Scd", "Fasn", "Acaca", "Elovl6",
               "Cpt1b", "Lpl", "Cd36", "Plin1", "Padi2", "Esr1", "Col1a1", "Col3a1", "Postn", "Sfrp2", "Lox", "Mmp2",
               "C1qa", "C3", "Cd68", "Adgre1", "Mrc1", "Cd74", "RT1-Da", "Insr", "Igf1", "Igfbp2", "Gdf10", "Dlk1", "Dkk3", "Mki67", "Top2a"]
adipo_rows = []
for g in adipo_genes:
    if g not in best_gid_all.index:
        continue
    gid = best_gid_all.loc[g]
    adipo_rows.append({
        "Gene": g,
        "Mac_CleanWAT_OVXE": round(float(mac_fat_oe.loc[gid, "DESeq2_lfc"]), 2) if gid in mac_fat_oe.index else np.nan,
        "R21_Fat_OVXC":      round(float(r21_lfc_df.loc[gid, "R21_Fat_OVXC"]), 2),
        "R21_iWAT_OVXC":     round(float(r21_lfc_df.loc[gid, "R21_iWAT_OVXC"]), 2),
        "R21_iWAT_OVXE":     round(float(r21_lfc_df.loc[gid, "R21_iWAT_OVXE"]), 2),
        "R21_iWAT_OEOC":     round(float(r21_lfc_df.loc[gid, "R21_iWAT_OEOC"]), 2),
        "R21_BAT_OVXE":      round(float(r21_lfc_df.loc[gid, "R21_BAT_OVXE"]), 2),
        "R21_BAT_SC_l2":     round(float(r21_norm["BAT"].loc[gid, "SC_390_BAT"]), 2),
        "R21_BAT_OVXE_l2":   round(float(r21_norm["BAT"].loc[gid, "OVXE_399_BAT"]), 2),
    })
adipo_df = pd.DataFrame(adipo_rows)
adipo_df.to_csv(TAB_DIR / "09_Clean_Adipose_Depot_Comparison_eWAT_iWAT_BAT.csv", index=False)
print(adipo_df.to_string(index=False))

# ------------------------------------------------------------------------------
# 4. PILLAR 3A: Cross-Cohort Same-Organ & Cross-Organ DEG Reproducibility Meta-Table
# ------------------------------------------------------------------------------
def cross_cohort_test(ref_df: pd.DataFrame, ref_lfc_col: str, ref_q_col: str,
                      tgt_ser: pd.Series, tgt_expr_mask: pd.Series, q_cut: float = 0.05, min_lfc: float = 0.0) -> dict:
    sub = ref_df[(ref_df[ref_q_col] < q_cut) & np.isfinite(ref_df[ref_lfc_col]) & (ref_df[ref_lfc_col].abs() >= min_lfc)]
    common = [g for g in sub.index if (g in tgt_ser.index) and (g in tgt_expr_mask.index) and bool(tgt_expr_mask.loc[g]) and (gid_to_sym.get(g, "") not in CLOCK_GENES)]
    if len(common) < 10:
        return {"N": len(common), "Spearman_rho": np.nan, "Spearman_p": np.nan, "Sign_Agree_Pct": np.nan, "Binom_p": np.nan, "Both2F_N": 0, "Both2F_Sign_Pct": np.nan}
    x = sub.loc[common, ref_lfc_col].to_numpy(float)
    y = tgt_ser.loc[common].to_numpy(float)
    rho, p = stats.spearmanr(x, y)
    nz = np.abs(y) > 1e-6
    n_ag = int(np.sum((np.sign(x) == np.sign(y)) & nz))
    n_nz = int(nz.sum())
    bp = float(stats.binomtest(n_ag, max(n_nz, 1), 0.5, alternative="greater").pvalue) if n_nz > 0 else np.nan
    b2 = (np.abs(x) >= 1.0) & (np.abs(y) >= 1.0)
    b2_n = int(b2.sum())
    b2_pct = round(100.0 * np.mean(np.sign(x[b2]) == np.sign(y[b2])), 1) if b2_n > 0 else np.nan
    return {"N": len(common), "Spearman_rho": round(float(rho), 4), "Spearman_p": float(p),
            "Sign_Agree_Pct": round(100.0 * n_ag / max(n_nz, 1), 1), "Binom_p": bp,
            "Both2F_N": b2_n, "Both2F_Sign_Pct": b2_pct}

meta_tests = [
    ("01_WholeBone_vs_Osteoclast",     mac_bm_oe,  "DESeq2_lfc",     "DESeq2_q",             ost_oe_sc_rn6,              ost_expr_mask,                    0.05, 0.0),
    ("02_Liver_OVXC_vs_R21_Liver_OVXC",mac_liv_oc, "log2FoldChange", "BH_q_all_finite_tests",r21_lfc_df["R21_Liver_OVXC"],r21_expr_mask["R21_Liver_OVXC"],   0.05, 0.0),
    ("03_Liver_OVXE_vs_R21_Liver_OVXC",mac_liv_oe, "log2FoldChange", "BH_q_all_finite_tests",r21_lfc_df["R21_Liver_OVXC"],r21_expr_mask["R21_Liver_OVXC"],   0.05, 0.0),
    ("04_CleanWAT_OVXE_vs_R21_Fat_OVXC",mac_fat_oe,"DESeq2_lfc",     "DESeq2_q",             r21_lfc_df["R21_Fat_OVXC"],  r21_expr_mask["R21_Fat_OVXC"],     0.05, 0.0),
    ("05_CleanWAT_OVXE_vs_R21_iWAT_OVXE",mac_fat_oe,"DESeq2_lfc",    "DESeq2_q",             r21_lfc_df["R21_iWAT_OVXE"], r21_expr_mask["R21_iWAT_OVXE"],    0.05, 0.0),
    ("06_CleanWAT_OVXE_vs_R21_iWAT_OVXC",mac_fat_oe,"DESeq2_lfc",    "DESeq2_q",             r21_lfc_df["R21_iWAT_OVXC"], r21_expr_mask["R21_iWAT_OVXC"],    0.05, 0.0),
    ("07_CleanWAT_OVXE_vs_R21_BAT_OVXE",mac_fat_oe,"DESeq2_lfc",     "DESeq2_q",             r21_lfc_df["R21_BAT_OVXE"],  r21_expr_mask["R21_BAT_OVXE"],     0.05, 0.0),
    ("08_CleanWAT_OVXE_vs_Osteoclast", mac_fat_oe, "DESeq2_lfc",     "DESeq2_q",             ost_oe_sc_rn6,              ost_expr_mask,                    0.05, 0.0),
    ("09_TA_OVXE_vs_R21_TA_OVXE",      mac_ta_oe,  "log2FoldChange", "BH_q_all_finite_tests",r21_lfc_df["R21_TA_OVXE"],   r21_expr_mask["R21_TA_OVXE"],      0.05, 0.0),
    ("10_TA_OVXE_vs_R21_Soleus_OVXE",  mac_ta_oe,  "log2FoldChange", "BH_q_all_finite_tests",r21_lfc_df["R21_Soleus_OVXE"],r21_expr_mask["R21_Soleus_OVXE"], 0.05, 0.0),
    ("11_TA_OVXE_vs_R21_Gastroc_BAdj", mac_ta_oe,  "log2FoldChange", "BH_q_all_finite_tests",r21_lfc_df["R21_Gastroc_BAdj"],r21_expr_mask["R21_Gastroc_BAdj"],0.05, 0.0),
    ("12_TA_OVXE_vs_R21_Femoral_OVXE", mac_ta_oe,  "log2FoldChange", "BH_q_all_finite_tests",r21_lfc_df["R21_Femoral_OVXE"],r21_expr_mask["R21_Femoral_OVXE"],0.05, 0.0),
    ("13_TA_OVXE_vs_R21_EDL_OVXE",     mac_ta_oe,  "log2FoldChange", "BH_q_all_finite_tests",r21_lfc_df["R21_EDL_OVXE"],  r21_expr_mask["R21_EDL_OVXE"],     0.05, 0.0),
]
mc_rows = []
for lbl, rdf, lc, qc, tser, tmask, qv, ml in meta_tests:
    res = cross_cohort_test(rdf, lc, qc, tser, tmask, qv, ml)
    mc_rows.append({"CrossCohort_Comparison": lbl, **res})
mc_df = pd.DataFrame(mc_rows)
mc_df.to_csv(TAB_DIR / "10_ThreeCohort_CrossPlatform_Concordance_Summary.csv", index=False)
print("\n=== 3. 3-COHORT CROSS-PLATFORM DEG REPRODUCIBILITY META-SUMMARY ===")
print(mc_df.to_string(index=False))

# ------------------------------------------------------------------------------
# 5. PILLAR 3B: Whole-Bone Canonical-33 Secretome Signed NicheNet Projection onto ALL 12 Peripheral Compartments!
# ------------------------------------------------------------------------------
c33 = pd.read_csv(UNI_TAB / "WholeBone_Tier1_Canonical33_Secretome.csv")
nn = pd.read_csv(NICHENET_PATH)
nn["target_rat_GeneID"] = nn["target_rat_GeneID"].astype(int)
nn_clean = pd.concat([nn, nn[nn["ligand_mouse"] == "Igf1"].assign(ligand_mouse="Igf1_Proxy")], ignore_index=True)

# Key 10 high-priority Bone-dominant ligands from Canonical-33
KEY_BONE_LIGS = ["Postn", "Igf1_Proxy", "Dlk1", "Gdf10", "Dkk3", "Mmp2", "Sost", "Ihh", "Ccl5", "Cxcl13", "Col2a1", "Vwf", "Serpine1"]

# Peripheral target compartments (using Wald stat for Macrogen n=3, Nuclear-PC DESeq2 lfc for R21 clean!)
PERIPH_SPECS = [
    ("Mac_Liver_OVXE",    mac_liv_oe["stat"],                 mac_liv_oe["baseMean"] >= 20),
    ("R21_Liver_OVXC",    r21_lfc_df["R21_Liver_OVXC"],       r21_expr_mask["R21_Liver_OVXC"]),
    ("Mac_CleanWAT_OVXE", mac_fat_oe["DESeq2_stat"],          mac_fat_oe["baseMean"] >= 20),
    ("R21_Fat_OVXC",      r21_lfc_df["R21_Fat_OVXC"],         r21_expr_mask["R21_Fat_OVXC"]),
    ("R21_iWAT_OVXE",     r21_lfc_df["R21_iWAT_OVXE"],        r21_expr_mask["R21_iWAT_OVXE"]),
    ("R21_BAT_OVXE",      r21_lfc_df["R21_BAT_OVXE"],         r21_expr_mask["R21_BAT_OVXE"]),
    ("Mac_TA_OVXE",       mac_ta_oe["stat"],                  mac_ta_oe["baseMean"] >= 20),
    ("R21_Soleus_OVXE",   r21_lfc_df["R21_Soleus_OVXE"],      r21_expr_mask["R21_Soleus_OVXE"]),
    ("R21_TA_OVXE",       r21_lfc_df["R21_TA_OVXE"],          r21_expr_mask["R21_TA_OVXE"]),
    ("R21_EDL_OEOC",      r21_lfc_df["R21_EDL_OEOC"],         nuc[["OVXC_401_EDL", "OVXE_399_EDL"]].max(axis=1) >= 10),
    ("R21_Femoral_OVXE",  r21_lfc_df["R21_Femoral_OVXE"],     r21_expr_mask["R21_Femoral_OVXE"]),
    ("R21_Gastroc_BAdj",  r21_lfc_df["R21_Gastroc_BAdj"],     r21_expr_mask["R21_Gastroc_BAdj"]),
]

nn_rows = []
for lig in KEY_BONE_LIGS:
    tset = set(nn_clean[nn_clean["ligand_mouse"] == lig]["target_rat_GeneID"].unique())
    rec = {"Bone_Ligand": lig}
    for cname, ser, mask in PERIPH_SPECS:
        bg = set(ser.index[mask.reindex(ser.index).fillna(False) & np.isfinite(ser)])
        t_in = list(tset & bg)
        t_out = list(bg - tset)
        if len(t_in) < 15:
            rec[cname + "_Z"] = np.nan
            rec[cname + "_p"] = np.nan
            continue
        u, p = stats.mannwhitneyu(ser.loc[t_in], ser.loc[t_out], alternative="two-sided")
        n1, n2 = len(t_in), len(t_out)
        z = (u - n1 * n2 / 2.0) / np.sqrt(n1 * n2 * (n1 + n2 + 1.0) / 12.0)
        rec[cname + "_Z"] = round(float(z), 2)
        rec[cname + "_p"] = float(p)
    nn_rows.append(rec)

nn_periph = pd.DataFrame(nn_rows)
nn_periph.to_csv(TAB_DIR / "11_WholeBone_Secretome_SignedNicheNet_12PeripheralCompartments.csv", index=False)
print("\n=== 4. WHOLE-BONE SECRETOME SIGNED NICHENET PROJECTION ONTO 12 PERIPHERAL COMPARTMENTS (Z-score) ===")
print(nn_periph[["Bone_Ligand"] + [c[0] + "_Z" for c in PERIPH_SPECS]].to_string(index=False))

# ------------------------------------------------------------------------------
# 6. PILLAR 3C: Systemic Pan-Organ Meta-Conserved OVX/E Genes Across All 3 Cohorts!
# ------------------------------------------------------------------------------
# Combine 8 independent clean OVXE/OVXC compartments across all 3 cohorts:
# 1. Mac_WholeBone_OVXE, 2. Osteoclast_OVXE, 3. Mac_Liver_OVXE, 4. Mac_CleanWAT_OVXE,
# 5. R21_iWAT_OVXE, 6. R21_BAT_OVXE, 7. Mac_TA_OVXE, 8. R21_Soleus_OVXE
META8 = ["Mac_WholeBone_OVXE", "Osteoclast_OVXE", "Mac_Liver_OVXE", "Mac_CleanWAT_OVXE",
         "R21_iWAT_OVXE", "R21_BAT_OVXE", "Mac_TA_OVXE", "R21_Soleus_OVXE"]
meta_sub = sym_comp[META8].dropna(thresh=7).copy()
meta_sub = meta_sub[~meta_sub.index.isin(CLOCK_GENES)]
n_pos = (meta_sub > 0.25).sum(axis=1)
n_neg = (meta_sub < -0.25).sum(axis=1)
n_valid = meta_sub.notna().sum(axis=1)
mean_lfc = meta_sub.mean(axis=1)
# Directional consistency score: # compartments agreeing with majority sign (|lfc|>0.25)
meta_sub["N_Valid"] = n_valid
meta_sub["N_Up_gt025"] = n_pos
meta_sub["N_Dn_lt025"] = n_neg
meta_sub["Mean_l2FC_8Comp"] = mean_lfc.round(3)
meta_sub["Max_Dir_Agree"] = np.maximum(n_pos, n_neg)
meta_sub = meta_sub.sort_values(["Max_Dir_Agree", "Mean_l2FC_8Comp"], ascending=[False, False])
meta_sub.to_csv(TAB_DIR / "12_ThreeCohort_8Compartment_Systemic_MetaGenes.csv")

print("\n=== 5. SYSTEMIC PAN-ORGAN META-CONSERVED OVXE GENES ACROSS ALL 3 COHORTS (8 Independent Compartments) ===")
print("-- Conserved UP (>=6 of 8 compartments > +0.25 lfc) --")
up_meta = meta_sub[(meta_sub["N_Up_gt025"] >= 6)].sort_values("Mean_l2FC_8Comp", ascending=False)
print(f"Total >=6/8 UP: {len(up_meta)} genes")
print(up_meta.head(15).round(2).to_string())
print("-- Conserved DOWN (>=6 of 8 compartments < -0.25 lfc) --")
dn_meta = meta_sub[(meta_sub["N_Dn_lt025"] >= 6)].sort_values("Mean_l2FC_8Comp", ascending=True)
print(f"Total >=6/8 DOWN: {len(dn_meta)} genes")
print(dn_meta.head(15).round(2).to_string())

# ------------------------------------------------------------------------------
# 7. PILLAR 3D: Multi-Organ Metabolome Atlas (Liver, iWAT, BAT, 5 Muscles -> Blood/Serum Bridge!)
# ------------------------------------------------------------------------------
wb = openpyxl.load_workbook(METAB_XLSX, data_only=True)
ws = wb["Raw data"]
RAT_TO_GRP = {"390": "SC", "397": "SE", "401": "OVXC", "399": "OVXE"}
TIS_MAP = [("Brown Fat","BAT"),("iWAT","iWAT"),("Liver","Liver"),("Pancreas","Pancreas"),("Fat","Fat"),
           ("Femoral Muscle","Femoral"),("Soleus Muscle","Soleus"),("EDL Muscle","EDL"),("TA Muscle","TA"),
           ("Gastronecnimus Muscle","Gastroc"),("Blood","Blood")]
s_ids = []
for c in range(29, 73):
    rat = str(ws.cell(6, c).value).strip().split("-")[0].strip()
    sub_n = str(ws.cell(7, c).value).strip()
    tis = next(v for k, v in TIS_MAP if k.lower() in sub_n.lower())
    s_ids.append(f"{RAT_TO_GRP[rat]}_{rat}_{tis}")
a_names, a_cls, rows_m = [], [], []
for r in range(9, ws.max_row + 1):
    nm, cl = ws.cell(r, 1).value, ws.cell(r, 2).value
    if nm is None or cl is None: continue
    a_names.append(str(nm).strip())
    a_cls.append(str(cl).strip())
    rows_m.append([float(ws.cell(r, c).value) if isinstance(ws.cell(r, c).value, (int, float)) else 0.0 for c in range(29, 73)])
mdf = pd.DataFrame(rows_m, index=a_names, columns=s_ids)
acls = pd.Series(a_cls, index=a_names)

# Per-organ PQN normalization (separate within each organ's 4 rats so cross-tissue extraction scale doesn't distort within-organ OVXE/SC!)
CLEAN_MET_ORGANS = ["Liver", "iWAT", "BAT", "Soleus", "EDL", "TA", "Femoral", "Gastroc", "Blood"]
org_met_oesc = {}
org_met_oeoc = {}
org_class_oesc = {}
org_class_oeoc = {}

KEY_MCLASSES = [
    ("Acylcarnitines_Short", lambda s: [a for a in ("C2","C3","C4","C5","C4-OH") if a in s]),
    ("Acylcarnitines_Long",  lambda s: [a for a in s if acls.loc[a]=="Acylcarnitines" and any(a.startswith(p) for p in ("C14","C16","C18"))]),
    ("Free_Carnitine_C0",    lambda s: ["C0"]),
    ("BCAA_ValLeuIle",       lambda s: ["Val","Leu","Ile"]),
    ("AminoAcids_All",       lambda s: [a for a in s if acls.loc[a]=="Aminoacids"]),
    ("Bile_Acids",           lambda s: [a for a in s if acls.loc[a]=="Bile Acids"]),
    ("Free_Fatty_Acids",     lambda s: [a for a in s if acls.loc[a]=="Fatty Acids"]),
    ("Triacylglycerols",     lambda s: [a for a in s if acls.loc[a]=="Triacylglycerols"]),
    ("Diacylglycerols",      lambda s: [a for a in s if acls.loc[a]=="Diacylglycerols"]),
    ("Cholesterol_Esters",   lambda s: [a for a in s if acls.loc[a]=="Cholesterol Esters"]),
    ("PC_aa",                lambda s: [a for a in s if a.startswith("PC aa ")]),
    ("PC_ae_Plasmalogen",    lambda s: [a for a in s if a.startswith("PC ae ")]),
    ("LysoPC",               lambda s: [a for a in s if a.startswith("lysoPC ")]),
    ("Sphingomyelins",       lambda s: [a for a in s if acls.loc[a]=="Sphingolipids"]),
    ("Ceramides",            lambda s: [a for a in s if acls.loc[a]=="Ceramides"]),
    ("HexCer",               lambda s: [a for a in s if acls.loc[a]=="Glycosylceramides"]),
]

for org in CLEAN_MET_ORGANS:
    cols = [f"SC_390_{org}", f"SE_397_{org}", f"OVXC_401_{org}", f"OVXE_399_{org}"]
    sub = mdf[cols].copy()
    if org != "Blood":
        ok = (sub > 0).mean(axis=1) >= 0.75
        ref = sub.loc[ok].median(axis=1)
        sf = sub.loc[ok].div(ref, axis=0).median(axis=0)
        sf = sf / np.exp(np.mean(np.log(sf)))
        sub = sub.div(sf, axis=1)
    # log2FC per analyte (using positive pseudo)
    l2s = sub.copy()
    for idx in l2s.index:
        v = l2s.loc[idx].to_numpy(float)
        pos = v[v > 0]
        ps = float(np.min(pos)*0.5) if len(pos)>0 else 1e-4
        l2s.loc[idx] = np.log2(np.where(v > 0, v, ps))
    org_met_oesc[org] = l2s[f"OVXE_399_{org}"] - l2s[f"SC_390_{org}"]
    org_met_oeoc[org] = l2s[f"OVXE_399_{org}"] - l2s[f"OVXC_401_{org}"]
    # Class totals log2FC
    c_oe, c_ev = {}, {}
    for clbl, fn in KEY_MCLASSES:
        alist = fn(sub.index)
        s_oe = float(sub.loc[alist, f"OVXE_399_{org}"].sum())
        s_sc = float(sub.loc[alist, f"SC_390_{org}"].sum())
        s_oc = float(sub.loc[alist, f"OVXC_401_{org}"].sum())
        c_oe[clbl] = round(float(np.log2((s_oe + 1e-5) / (s_sc + 1e-5))), 3)
        c_ev[clbl] = round(float(np.log2((s_oe + 1e-5) / (s_oc + 1e-5))), 3)
    # Add key enzymatic ratios (dilution-invariant!)
    for rlbl, num_fn, den_fn in [
        ("Ratio_BetaOx_C2_over_C0",       lambda d, c: d.loc["C2", c], lambda d, c: d.loc["C0", c]),
        ("Ratio_IncompBetaOx_LongAC_C2",  lambda d, c: d.loc[[a for a in d.index if acls.loc[a]=="Acylcarnitines" and any(a.startswith(p) for p in ("C14","C16","C18"))], c].sum(), lambda d, c: d.loc["C2", c]),
        ("Ratio_Kyn_over_Trp",            lambda d, c: d.loc["Kynurenine", c], lambda d, c: d.loc["Trp", c]),
        ("Ratio_Cer_over_SM",             lambda d, c: d.loc[acls=="Ceramides", c].sum(), lambda d, c: d.loc[acls=="Sphingolipids", c].sum()),
        ("Ratio_FA18_1_over_18_0_SCD",    lambda d, c: d.loc["FA(18:1)", c], lambda d, c: d.loc["FA(18:0)", c]),
    ]:
        r_oe = num_fn(sub, f"OVXE_399_{org}") / max(den_fn(sub, f"OVXE_399_{org}"), 1e-6)
        r_sc = num_fn(sub, f"SC_390_{org}")   / max(den_fn(sub, f"SC_390_{org}"), 1e-6)
        r_oc = num_fn(sub, f"OVXC_401_{org}") / max(den_fn(sub, f"OVXC_401_{org}"), 1e-6)
        c_oe[rlbl] = round(float(np.log2((r_oe + 1e-5) / (r_sc + 1e-5))), 3)
        c_ev[rlbl] = round(float(np.log2((r_oe + 1e-5) / (r_oc + 1e-5))), 3)
    org_class_oesc[org] = c_oe
    org_class_oeoc[org] = c_ev

morg_oesc_df = pd.DataFrame(org_class_oesc)
morg_oeoc_df = pd.DataFrame(org_class_oeoc)
morg_oesc_df.to_csv(TAB_DIR / "13a_MultiOrgan_Metabolome_Classes_OVXE_vs_SC.csv")
morg_oeoc_df.to_csv(TAB_DIR / "13b_MultiOrgan_Metabolome_Classes_OVXE_vs_OVXC.csv")

print("\n=== 6. MULTI-ORGAN METABOLOME ATLAS (OVXE vs SC, Clean 8 Solid Organs + Blood Serum!) ===")
print(morg_oesc_df.to_string())

print("\n=== 7. WHICH SOLID ORGAN METABOLOME BEST MIRRORS BLOOD/SERUM OVXE SHIFT? ===")
# Correlate class-level AND analyte-level shifts between each solid organ and Blood/Serum!
org_met_oesc_df = pd.DataFrame(org_met_oesc)
det_blood = (mdf[["SC_390_Blood","OVXC_401_Blood","OVXE_399_Blood"]] > 0).mean(axis=1) >= 0.66
bridge_rows = []
for org in CLEAN_MET_ORGANS[:-1]:
    det_org = (mdf[[f"SC_390_{org}", f"OVXC_401_{org}", f"OVXE_399_{org}"]] > 0).mean(axis=1) >= 0.66
    both = det_blood & det_org
    r_a, p_a = stats.spearmanr(org_met_oesc_df.loc[both, org], org_met_oesc_df.loc[both, "Blood"])
    r_c, p_c = stats.spearmanr(morg_oesc_df[org], morg_oesc_df["Blood"])
    r_ev, p_ev = stats.spearmanr(morg_oeoc_df[org], morg_oeoc_df["Blood"])
    bridge_rows.append({"Organ": org, "Shared_Analytes": int(both.sum()), "Analyte_OESC_rho_vs_Blood": round(float(r_a), 3),
                        "Analyte_p": float(p_a), "Class21_OESC_rho_vs_Blood": round(float(r_c), 3), "Class21_OEOC_rho_vs_Blood": round(float(r_ev), 3)})
bridge_df = pd.DataFrame(bridge_rows).sort_values("Analyte_OESC_rho_vs_Blood", ascending=False)
bridge_df.to_csv(TAB_DIR / "14_SolidOrgan_to_BloodSerum_Metabolome_Bridge.csv", index=False)
print(bridge_df.to_string(index=False))
print("\nSaved all Pillar 2 & 3 tables (08-14) to:", TAB_DIR)
