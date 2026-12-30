# -*- coding: utf-8 -*-
"""
01_five_muscle_baseline_and_secretome_reproduction.py
Comprehensive comparative analysis of the 5 hindlimb muscles (Soleus, EDL, TA, Femoral, Gastroc)
in R21FNQ0722 (n=1/group x muscle) benchmarked against Macrogen n=3 Bone Secretome - TA Muscle Axis.

Includes:
1. Empirical fiber-type profiling (Red/Slow-Oxidative vs White/Fast-Glycolytic), anatomical Hox markers,
   vascular/periosteal markers, and baseline cognate receptor & local autocrine ligand expression across 5 muscles.
2. Explicit forensic audit of the #25-#30 extraction batch (SC_390_Gastroc + SE_397 muscles) and
   clean empirical batch adjustment sensitivity analysis for Gastroc OVXE vs SC, alongside zero-batch
   OVXE vs OVXC (all 5 muscles on Run 402, all outside #25-#30!).
3. Reproduction of Macrogen n=3 TA OVXE DEGs (all 931, |lfc|>=1, BM_SecretomeScore-coupled, Tier-1/2
   candidates, and all 4 Canonical Bone Secretome -> TA axes + Signed NicheNet directional enrichment).
4. Decomposition of muscle responsiveness and divergence by:
   - Fiber type (Red vs White: Soleus vs EDL & continuous empirical White_Glycolytic_Index)
   - Bone proximity (Direct Shaft-Enveloping [TA, Femoral] vs Deep Crural [EDL, Soleus] vs Superficial [Gastroc])
   - Muscle size / mass (Small [Soleus ~115mg, EDL ~130mg] < Medium [TA ~530mg] < Large [Gastroc ~1450mg, Femoral ~2200mg])
"""
from __future__ import annotations

import os
import warnings
warnings.filterwarnings("ignore")

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

BASE = Path(r"D:\HN00222960")
R21_DIR = BASE / "outputs" / "R21FNQ0722_40Tissue_Alignment_Quant_SNP_2026-12-01"
TA_AUDIT_DIR = BASE / "outputs" / "TA_Muscle_Bone_Secretome_Reaudit_2026-11-20"
RANKS_DIR = BASE / "outputs" / "OVX_Aging_Senescence_2026-10-21" / "ranks"
NICHENET_PATH = BASE / "outputs" / "BM_Secretory_Factors_Link_2026-10-28" / "resources" / "NicheNet_v2_mouse_top250_targets_rat.csv.gz"
EXPR_MAC_PATH = BASE / "Macrogen n=3" / "result_RNAseq" / "Expression_profile" / "StringTie" / "Expression_Profile.rn6.gene.txt"

OUT_DIR = BASE / "outputs" / "FiveMuscle_BoneSecretome_Axis_Analysis_2026-12-01"
TAB_DIR = OUT_DIR / "tables"
FIG_DIR = OUT_DIR / "figures"
SCR_DIR = OUT_DIR / "scripts"
for d in (TAB_DIR, FIG_DIR, SCR_DIR):
    d.mkdir(parents=True, exist_ok=True)

# ------------------------------------------------------------------------------
# 1. Load R21FNQ0722 Matrices & Forensic Metadata (All 20 Muscle Samples)
# ------------------------------------------------------------------------------
meta = pd.read_csv(R21_DIR / "tables" / "07_R21FNQ0722_40Sample_Final_Usability_and_Forensic_Audit.csv")
rc_df = pd.read_csv(R21_DIR / "quantification" / "R21FNQ0722_40samples_Raw_Counts.tsv", sep="\t")
cpm_df = pd.read_csv(R21_DIR / "quantification" / "R21FNQ0722_40samples_CPM.tsv", sep="\t")
l2_df = pd.read_csv(R21_DIR / "quantification" / "R21FNQ0722_40samples_log2CPM.tsv", sep="\t")
deseq_df = pd.read_csv(R21_DIR / "quantification" / "R21FNQ0722_40samples_PerTissue_DESeq2_NormCounts.tsv", sep="\t")

# Ensure Gene_ID and Gene_Symbol indexing
print("R21 columns head:", list(rc_df.columns[:8]))
MUSCLES = ["Soleus", "EDL", "TA", "Femoral", "Gastroc"]
GROUPS = ["SC", "SE", "OVXC", "OVXE"]

# Reference anatomical properties (Adult Female SD Rat ~250-320g; Delp & Duan 1996, Armstrong & Phelps 1984)
MUSCLE_ANAT = pd.DataFrame([
    {"Muscle": "Soleus",  "Full_Name": "Soleus",                    "Fiber_Class": "Red (Slow-Oxidative)",       "Size_Class": "Small (~115 mg)",  "Est_Mass_mg": 115,  "Bone_Prox_Class": "Deep-Adjacent (Fibula/Post-Tibia)", "Bone_Prox_Rank": 2, "Direct_Periosteal_Shaft": 0, "Segment": "Zeugopod (Lower Leg)"},
    {"Muscle": "EDL",     "Full_Name": "Extensor Digitorum Longus", "Fiber_Class": "White (Fast-Glycolytic)",    "Size_Class": "Small (~130 mg)",  "Est_Mass_mg": 130,  "Bone_Prox_Class": "Deep-Adjacent (Ant-Tibia/Fibula)",  "Bone_Prox_Rank": 2, "Direct_Periosteal_Shaft": 0, "Segment": "Zeugopod (Lower Leg)"},
    {"Muscle": "TA",      "Full_Name": "Tibialis Anterior",         "Fiber_Class": "Mixed-White (Fast)",         "Size_Class": "Medium (~530 mg)", "Est_Mass_mg": 530,  "Bone_Prox_Class": "Direct Shaft-Enveloping (Tibia)",   "Bone_Prox_Rank": 3, "Direct_Periosteal_Shaft": 1, "Segment": "Zeugopod (Lower Leg)"},
    {"Muscle": "Femoral", "Full_Name": "Femoral (Thigh/Quad)",      "Fiber_Class": "Mixed-White (Fast)",         "Size_Class": "Largest (~2200 mg)","Est_Mass_mg": 2200,"Bone_Prox_Class": "Direct Shaft-Enveloping (Femur)",   "Bone_Prox_Rank": 3, "Direct_Periosteal_Shaft": 1, "Segment": "Stylopod (Thigh)"},
    {"Muscle": "Gastroc", "Full_Name": "Gastrocnemius (GW)",        "Fiber_Class": "White-Mixed (Fast)",         "Size_Class": "Large (~1450 mg)", "Est_Mass_mg": 1450, "Bone_Prox_Class": "Superficial / Bone-Distant",        "Bone_Prox_Rank": 1, "Direct_Periosteal_Shaft": 0, "Segment": "Zeugopod (Lower Leg)"},
])

mus_meta = meta[meta["Tissue_Code"].isin(MUSCLES)].copy()
mus_sids = [f"{g}_{rid}_{m}" for m in MUSCLES for g, rid in [("SC", 390), ("SE", 397), ("OVXC", 401), ("OVXE", 399)]]
print("\n=== 20 MUSCLE SAMPLES FORENSIC & QC OVERVIEW ===")
print(mus_meta.set_index("Standard_Sample_ID").loc[mus_sids, [
    "Ebiogen_Order_No", "Run_ID", "RIN", "Ratio_28S_18S", "FC_Assigned_Forward_Pct",
    "FC_Unassigned_NoFeatures_Pct", "ProteinCoding_Detected_GE10", "Clock_Phase_Z",
    "Skewed_BAF_Pct_DP20", "Final_Usability_Status"
]].to_string())

# Aggregate to unique Gene_Symbol (summing raw counts / CPM / DESeq norm, then log2(x+1))
def agg_by_symbol(df_in: pd.DataFrame, sids: list[str]) -> pd.DataFrame:
    sub = df_in[["Gene_Symbol"] + sids].dropna(subset=["Gene_Symbol"]).copy()
    sub["Gene_Symbol"] = sub["Gene_Symbol"].astype(str)
    return sub.groupby("Gene_Symbol")[sids].sum()

rc_sym = agg_by_symbol(rc_df, mus_sids)
cpm_sym = agg_by_symbol(cpm_df, mus_sids)
l2_sym = np.log2(cpm_sym + 1.0)
ds_sym = agg_by_symbol(deseq_df, mus_sids)
l2ds_sym = np.log2(ds_sym + 1.0)

# Also keep Gene_ID indexed tables for exact Entrez joins with Macrogen DESeq2
rc_gid = rc_df.set_index("Gene_ID")[mus_sids]
cpm_gid = cpm_df.set_index("Gene_ID")[mus_sids]
l2_gid = np.log2(cpm_gid + 1.0)
ds_gid = deseq_df.set_index("Gene_ID")[mus_sids]
l2ds_gid = np.log2(ds_gid + 1.0)
gid_to_sym = rc_df.set_index("Gene_ID")["Gene_Symbol"].to_dict()

# ------------------------------------------------------------------------------
# 2. Empirical Fiber-Type, Metabolic, Vascular, Hox, and Receptor Baseline Profile
# ------------------------------------------------------------------------------
# Compute baseline using CLEAN non-batch samples (SC, OVXC, OVXE; excluding SC_390_Gastroc for Gastroc baseline!)
clean_sids_by_mus = {
    "Soleus":  ["SC_390_Soleus", "OVXC_401_Soleus", "OVXE_399_Soleus"],
    "EDL":     ["SC_390_EDL",    "OVXC_401_EDL",    "OVXE_399_EDL"],
    "TA":      ["SC_390_TA",     "OVXC_401_TA",     "OVXE_399_TA"],
    "Femoral": ["SC_390_Femoral","OVXC_401_Femoral","OVXE_399_Femoral"],
    "Gastroc": ["OVXC_401_Gastroc", "OVXE_399_Gastroc"],  # SC_390_Gastroc is in #25-#30 batch!
}

def safe_mean(mat: pd.DataFrame, genes: list[str], cols: list[str]) -> float:
    gs = [g for g in genes if g in mat.index]
    if not gs:
        return np.nan
    return float(mat.loc[gs, cols].values.mean())

RED_SLOW_MARKERS = ["Myh7", "Tnni1", "Tnnc1", "Tnnt1", "Atp2a2", "Myl2", "Myl3", "Mb", "Myoz2", "Csrp3"]
WHITE_FAST_MARKERS = ["Myh4", "Tnni2", "Tnnc2", "Tnnt3", "Atp2a1", "Pvalb", "Actn3", "Myoz1", "Pygm", "Pfkm"]
OXIDATIVE_MITO = ["Ppargc1a", "Ppargc1b", "Esrra", "Cpt1b", "Cox4i1", "Ndufs1", "Sdha", "Uqcrc2", "Atp5f1b", "Cs", "Hadha"]
GLYCOLYTIC_GENES = ["Hk2", "Pfkm", "Aldoa", "Gapdh", "Pgk1", "Pgam2", "Eno3", "Pkm", "Ldha", "Pygm", "Phka1"]
VASCULAR_ENDOTH = ["Pecam1", "Cdh5", "Kdr", "Flt1", "Vegfa", "Nos3", "Vwf", "Tek"]
SATELLITE_REGEN = ["Pax7", "Myf5", "Myod1", "Myog", "Mymk", "Notch1", "Notch2", "Notch3", "Rbpj", "Hey1", "Hey2", "Hes1"]
STYLOPOD_HOX = ["Hoxa9", "Hoxa10", "Hoxc10", "Hoxd10"]
ZEUGOPOD_HOX = ["Hoxa11", "Hoxd11"]
TENDON_PERIOSTEUM = ["Scx", "Tnmd", "Mkx", "Postn", "Col1a1", "Col1a2", "Col3a1", "Lox", "Fmod"]

base_rows = []
for m in MUSCLES:
    cols = clean_sids_by_mus[m]
    myh7 = float(cpm_sym.loc["Myh7", cols].mean()) if "Myh7" in cpm_sym.index else 0.0
    myh2 = float(cpm_sym.loc["Myh2", cols].mean()) if "Myh2" in cpm_sym.index else 0.0
    myh1 = float(cpm_sym.loc["Myh1", cols].mean()) if "Myh1" in cpm_sym.index else 0.0
    myh4 = float(cpm_sym.loc["Myh4", cols].mean()) if "Myh4" in cpm_sym.index else 0.0
    myh_tot = max(myh7 + myh2 + myh1 + myh4, 1e-6)
    row = {
        "Muscle": m,
        "Myh7_TypeI_Pct": 100.0 * myh7 / myh_tot,
        "Myh2_TypeIIa_Pct": 100.0 * myh2 / myh_tot,
        "Myh1_TypeIIx_Pct": 100.0 * myh1 / myh_tot,
        "Myh4_TypeIIb_Pct": 100.0 * myh4 / myh_tot,
        "Red_Slow_Score_l2CPM": safe_mean(l2_sym, RED_SLOW_MARKERS, cols),
        "White_Fast_Score_l2CPM": safe_mean(l2_sym, WHITE_FAST_MARKERS, cols),
        "White_minus_Red_Index": safe_mean(l2_sym, WHITE_FAST_MARKERS, cols) - safe_mean(l2_sym, RED_SLOW_MARKERS, cols),
        "Oxidative_Mito_l2CPM": safe_mean(l2_sym, OXIDATIVE_MITO, cols),
        "Glycolytic_l2CPM": safe_mean(l2_sym, GLYCOLYTIC_GENES, cols),
        "Glyc_minus_Ox_Index": safe_mean(l2_sym, GLYCOLYTIC_GENES, cols) - safe_mean(l2_sym, OXIDATIVE_MITO, cols),
        "Vascular_Endoth_l2CPM": safe_mean(l2_sym, VASCULAR_ENDOTH, cols),
        "Satellite_Notch_l2CPM": safe_mean(l2_sym, SATELLITE_REGEN, cols),
        "Tendon_Periosteal_l2CPM": safe_mean(l2_sym, TENDON_PERIOSTEUM, cols),
        "Stylopod_Hox10_l2CPM": safe_mean(l2_sym, STYLOPOD_HOX, cols),
        "Zeugopod_Hox11_l2CPM": safe_mean(l2_sym, ZEUGOPOD_HOX, cols),
        # Key hormone & Bone-secretome cognate receptors at baseline
        "Base_Esr1": safe_mean(l2_sym, ["Esr1"], cols),
        "Base_Ar": safe_mean(l2_sym, ["Ar"], cols),
        "Base_Nr3c1": safe_mean(l2_sym, ["Nr3c1"], cols),
        "Base_Insr": safe_mean(l2_sym, ["Insr"], cols),
        "Base_Igf1r": safe_mean(l2_sym, ["Igf1r"], cols),
        "Base_Igf1": safe_mean(l2_sym, ["Igf1"], cols),
        "Base_Pappa2": safe_mean(l2_sym, ["Pappa2"], cols),
        "Base_Igfbp2": safe_mean(l2_sym, ["Igfbp2"], cols),
        "Base_Notch2": safe_mean(l2_sym, ["Notch2"], cols),
        "Base_Rbpj": safe_mean(l2_sym, ["Rbpj"], cols),
        "Base_Myod1": safe_mean(l2_sym, ["Myod1"], cols),
        "Base_Bmpr1a": safe_mean(l2_sym, ["Bmpr1a"], cols),
        "Base_Rgmb": safe_mean(l2_sym, ["Rgmb"], cols),
        "Base_Smad3": safe_mean(l2_sym, ["Smad3"], cols),
        "Base_Smad4": safe_mean(l2_sym, ["Smad4"], cols),
        "Base_Lrp5": safe_mean(l2_sym, ["Lrp5"], cols),
        "Base_Itgb1": safe_mean(l2_sym, ["Itgb1"], cols),
        "Base_Itgb5": safe_mean(l2_sym, ["Itgb5"], cols),
        "Base_Postn": safe_mean(l2_sym, ["Postn"], cols),
        "Base_Dlk1": safe_mean(l2_sym, ["Dlk1"], cols),
        "Base_Gdf10": safe_mean(l2_sym, ["Gdf10"], cols),
        "Base_Dkk3": safe_mean(l2_sym, ["Dkk3"], cols),
        "Base_Mmp2": safe_mean(l2_sym, ["Mmp2"], cols),
        "Base_Wnt16": safe_mean(l2_sym, ["Wnt16"], cols),
        "Base_Ostn": safe_mean(l2_sym, ["Ostn"], cols),
    }
    base_rows.append(row)

base_df = MUSCLE_ANAT.merge(pd.DataFrame(base_rows), on="Muscle")
base_df.to_csv(TAB_DIR / "01_FiveMuscle_Empirical_Physiology_and_Receptor_Baseline.csv", index=False)

print("\n=== EMPIRICAL FIBER-TYPE & ANATOMICAL PROFILE (5 MUSCLES) ===")
print(base_df[[
    "Muscle", "Est_Mass_mg", "Bone_Prox_Rank",
    "Myh7_TypeI_Pct", "Myh2_TypeIIa_Pct", "Myh1_TypeIIx_Pct", "Myh4_TypeIIb_Pct",
    "White_minus_Red_Index", "Glyc_minus_Ox_Index", "Vascular_Endoth_l2CPM",
    "Stylopod_Hox10_l2CPM", "Zeugopod_Hox11_l2CPM", "Base_Esr1", "Base_Insr", "Base_Bmpr1a", "Base_Lrp5"
]].round(2).to_string(index=False))

# ------------------------------------------------------------------------------
# 3. Audit & Quantify the #25-#30 Extraction Batch Effect (for Gastroc Sensitivity)
# ------------------------------------------------------------------------------
# Batch #25-#30 samples: SC_390_Gastroc + all 5 SE_397 muscles.
# Non-batch samples: all other 14 muscles (SC_390_[Sol/EDL/TA/Fem], OVXC_401_[all 5], OVXE_399_[all 5]).
# Notice: SE_397_Soleus is 100% pure #397 (0.0% #399 mix) and in #25-#30; SC_390_Gastroc is 100% pure #390 and in #25-#30!
# We can estimate the gene-wise #25-#30 batch shift cleanly via OLS on all 20 muscles:
#   y_gene ~ Muscle_FE (5 levels) + Group_FE (4 levels) + Batch25_30?
# Wait: Group=SE is collinear with Batch25_30 EXCEPT via SC_390_Gastroc!
# Better: Estimate Batch25_30 shift using ONLY pure non-chimeric samples where SE vs SC effect in Macrogen TA is near zero (SE had 0 DEGs in Macrogen TA!)
# Specifically, compare the 6 #25-#30 muscles vs their muscle-matched clean SC/OVXC controls, OR fit OLS:
#   y_{m,g} = alpha_m + beta_OVXC * I(g=OVXC) + beta_OVXE * I(g=OVXE) + beta_Batch * I(in #25-#30)
# on the 17 non-chimeric muscle samples (excluding the 3 chimeric SE muscles: SE_TA, SE_Femoral, SE_EDL -> leaving SC_Gastroc, SE_Soleus, SE_Gastroc as 3 batch samples vs 14 clean samples!).
# Even cleaner: let's check BOTH (a) Raw log2FC (using Per-Tissue DESeq2 normalized log2[norm+1] AND CPM log2[CPM+1]),
# and (b) Batch-adjusted Gastroc OVXE vs SC using beta_Batch estimated from the 17 non-chimeric muscles!

non_chim_sids = [s for s in mus_sids if s not in ("SE_397_TA", "SE_397_Femoral", "SE_397_EDL")]
batch2530_set = {"SC_390_Gastroc", "SE_397_Soleus", "SE_397_Gastroc", "SE_397_TA", "SE_397_Femoral", "SE_397_EDL"}

# Build design matrix on 17 non-chimeric samples (using log2(CPM+1))
X_rows = []
for s in non_chim_sids:
    g, rid, m = s.split("_")
    X_rows.append({
        "m_Soleus": 1.0 if m == "Soleus" else 0.0,
        "m_EDL":    1.0 if m == "EDL" else 0.0,
        "m_TA":     1.0 if m == "TA" else 0.0,
        "m_Femoral":1.0 if m == "Femoral" else 0.0,
        "m_Gastroc":1.0 if m == "Gastroc" else 0.0,
        "g_OVXC":   1.0 if g == "OVXC" else 0.0,
        "g_OVXE":   1.0 if g == "OVXE" else 0.0,
        "Batch2530":1.0 if s in batch2530_set else 0.0,
    })
X_mat = pd.DataFrame(X_rows, index=non_chim_sids).to_numpy(float)
# Solve OLS for all genes in l2_gid
Y_17 = l2_gid[non_chim_sids].to_numpy(float).T  # (17, G)
B_hat, _, _, _ = np.linalg.lstsq(X_mat, Y_17, rcond=None)
beta_batch_gid = pd.Series(B_hat[-1, :], index=l2_gid.index, name="Batch2530_l2FC")

# Batch-adjusted expression matrix (subtracting beta_batch ONLY from #25-#30 samples!)
l2_gid_adj = l2_gid.copy()
for s in batch2530_set:
    if s in l2_gid_adj.columns:
        l2_gid_adj[s] = l2_gid_adj[s] - beta_batch_gid

# Quick sanity check on how big beta_batch is
print("\n=== #25-#30 EXTRACTION BATCH SHIFT SUMMARY (17 non-chimeric muscles OLS) ===")
expr_mask = (rc_gid[non_chim_sids].mean(axis=1) >= 10)
print(f"Expressed genes (mean RC>=10): {expr_mask.sum()} | Median |Batch shift|: {beta_batch_gid[expr_mask].abs().median():.3f} log2 | Genes |Batch|>=1.0: {(beta_batch_gid[expr_mask].abs() >= 1.0).sum()}")

# Check Gastroc correlation with TA before vs after batch adjustment!
# Load Macrogen TA OVXE vs SC DESeq2 results
ta_mac_ovxe = pd.read_csv(RANKS_DIR / "TA_muscle__OVXE_vs_SC__all_genes.csv")
ta_mac_ovxe["Gene_ID"] = ta_mac_ovxe["Gene_ID"].astype(int)
ta_mac_ovxe = ta_mac_ovxe[np.isfinite(ta_mac_ovxe["stat"]) & np.isfinite(ta_mac_ovxe["BH_q_all_finite_tests"])].copy()
ta_mac_ovxe_idx = ta_mac_ovxe.set_index("Gene_ID")

ta_mac_ovxc = pd.read_csv(RANKS_DIR / "TA_muscle__OVXC_vs_SC__all_genes.csv")
ta_mac_ovxc["Gene_ID"] = ta_mac_ovxc["Gene_ID"].astype(int)
ta_mac_ovxc_idx = ta_mac_ovxc.set_index("Gene_ID")

ta_mac_evsc = pd.read_csv(RANKS_DIR / "TA_muscle__OVXE_vs_OVXC__all_genes.csv")
ta_mac_evsc["Gene_ID"] = ta_mac_evsc["Gene_ID"].astype(int)
ta_mac_evsc_idx = ta_mac_evsc.set_index("Gene_ID")

# Compute log2FC tables (using log2[CPM+1] AND Per-Tissue DESeq2 log2[Norm+1]) across all 5 muscles
lfc_ovxe_sc = pd.DataFrame(index=l2_gid.index)
lfc_ovxc_sc = pd.DataFrame(index=l2_gid.index)
lfc_ovxe_ovxc = pd.DataFrame(index=l2_gid.index)
lfc_ovxe_sc_adj = pd.DataFrame(index=l2_gid.index)
lfc_ovxc_sc_adj = pd.DataFrame(index=l2_gid.index)
lfc_ovxe_sc_ds = pd.DataFrame(index=l2ds_gid.index)

for m in MUSCLES:
    s_sc, s_oc, s_oe = f"SC_390_{m}", f"OVXC_401_{m}", f"OVXE_399_{m}"
    lfc_ovxe_sc[m]     = l2_gid[s_oe] - l2_gid[s_sc]
    lfc_ovxc_sc[m]     = l2_gid[s_oc] - l2_gid[s_sc]
    lfc_ovxe_ovxc[m]   = l2_gid[s_oe] - l2_gid[s_oc]
    lfc_ovxe_sc_adj[m] = l2_gid_adj[s_oe] - l2_gid_adj[s_sc]
    lfc_ovxc_sc_adj[m] = l2_gid_adj[s_oc] - l2_gid_adj[s_sc]
    lfc_ovxe_sc_ds[m]  = l2ds_gid[s_oe] - l2ds_gid[s_sc]

# ------------------------------------------------------------------------------
# 4. Reproduction of Macrogen n=3 TA OVXE DEGs & Bone-Secretome Coupled Sets
# ------------------------------------------------------------------------------
cand_df = pd.read_csv(TA_AUDIT_DIR / "tables" / "02_TA_OVXE_DEGs_BoneSecretome_Candidates_Ranked.csv")
unb_df = pd.read_csv(TA_AUDIT_DIR / "tables" / "03_Unbiased_All931_TA_DEGs_vs_BM_SecretomeScore.csv")
unb_df["Gene_ID"] = unb_df["Gene_ID"].astype(int)

CLOCK_GENES = {
    "Arntl", "Clock", "Npas2", "Per1", "Per2", "Per3", "Cry1", "Cry2",
    "Nr1d1", "Nr1d2", "Dbp", "Tef", "Hlf", "Ciart", "Nfil3", "Rora", "Rorc", "Bhlhe40", "Bhlhe41"
}

# Define exact Macrogen n=3 gene sets to test across all 5 muscles!
sig931 = ta_mac_ovxe[ta_mac_ovxe["BH_q_all_finite_tests"] < 0.05].copy()
sig931_noclk = sig931[~sig931["Gene_Symbol"].isin(CLOCK_GENES)].copy()
sig_2fold = sig931_noclk[sig931_noclk["log2FoldChange"].abs() >= 1.0].copy()

# Unbiased BM-Secretome-Coupled TA DEGs (Raw BH q < 0.05, non-clock, direction consistent)
bm_coupled_gids = set(unb_df[(unb_df["BM_Score_Raw_BH_q"] < 0.05) & (~unb_df["Is_Clock_Gene"]) & (unb_df["Direction_Consistent"])]["Gene_ID"])
bm_coupled_clkadj_gids = set(unb_df[(unb_df["BM_Score_ClkAdj_p"] < 0.05) & (~unb_df["Is_Clock_Gene"]) & (unb_df["Direction_Consistent"])]["Gene_ID"])

# Tier-1 (17 unique genes) and Tier-1+2 (unique genes) Bone-Secretome -> TA DEGs
t1_syms = sorted(cand_df[cand_df["Confidence_Tier"] == "Tier1_Robust_MultiControl"]["TA_DEG"].unique())
t12_syms = sorted(cand_df[cand_df["Confidence_Tier"].isin(["Tier1_Robust_MultiControl", "Tier2_FDR_Coupled_LOO_Stable"])]["TA_DEG"].unique())
sym_to_gid = ta_mac_ovxe.drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")["Gene_ID"].to_dict()
t1_gids = [sym_to_gid[s] for s in t1_syms if s in sym_to_gid]
t12_gids = [sym_to_gid[s] for s in t12_syms if s in sym_to_gid]

# 4 Canonical Bone-Secretome Axes from the Reaudit Report
CANON_AXES = {
    "Axis1_IGF_PI3K_Autophagy": ["Insr", "Pik3ca", "Gabarapl1", "Bnip3", "Ulk1", "Ube2h", "Hspa1a", "Klhl24", "Pdcd4", "Tnfrsf12a", "Amd1", "Arid5b"],
    "Axis2_DLK1_Notch_Myogenesis": ["Rbpj", "Myod1", "Hey2", "Maml1", "Myf5", "Vamp4", "Hyal2", "Traf6", "Pnisr"],
    "Axis3_GDF10_BMP_SMAD": ["Rgmb", "Smad3", "Smad4", "Bmpr1a", "Bmpr2", "Acvr2a", "Smad5", "Lmnb1"],
    "Axis4_POSTN_DKK3_WNT_ECM": ["Col6a6", "Pln", "Sept4", "Grb10", "Psd3", "Lrp5", "Axin2", "Sfrp2", "Yap1", "Itgb5", "Rcan1"],
}
all_canon_syms = sorted({g for gl in CANON_AXES.values() for g in gl})
all_canon_gids = [sym_to_gid[s] for s in all_canon_syms if s in sym_to_gid]

def eval_concordance(mac_df: pd.DataFrame, gids: list[int], r21_lfc_ser: pd.Series, min_rc_df: pd.Series | None = None) -> dict:
    common = [g for g in gids if (g in mac_df.index) and (g in r21_lfc_ser.index)]
    if min_rc_df is not None:
        common = [g for g in common if min_rc_df.loc[g] >= 10]
    if len(common) < 5:
        return {"N": len(common), "Spearman_rho": np.nan, "Spearman_p": np.nan, "Pearson_r": np.nan,
                "Sign_Agree_Pct": np.nan, "Binom_p": np.nan, "Slope_R21_on_Mac": np.nan, "Median_Ratio_Mag": np.nan, "Signed_Projection": np.nan}
    x = mac_df.loc[common, "log2FoldChange"].to_numpy(float)
    y = r21_lfc_ser.loc[common].to_numpy(float)
    rho, sp = stats.spearmanr(x, y)
    pr, _ = stats.pearsonr(x, y)
    agree = (np.sign(x) == np.sign(y)) & (np.abs(y) > 1e-6)
    n_nz = int((np.abs(y) > 1e-6).sum())
    n_ag = int(agree.sum())
    ag_pct = 100.0 * n_ag / max(n_nz, 1)
    bp = float(stats.binomtest(n_ag, max(n_nz, 1), 0.5, alternative="greater").pvalue) if n_nz > 0 else np.nan
    # OLS slope of R21_lfc on Macrogen_lfc (measures relative amplitude / gain!)
    slope = float(np.sum(x * y) / max(np.sum(x * x), 1e-9))  # through origin: exact signed amplitude scaling!
    # Mean directional response: mean(sign(x) * y)
    signed_resp = float(np.mean(np.sign(x) * y))
    return {
        "N": len(common),
        "Spearman_rho": round(float(rho), 4),
        "Spearman_p": float(sp),
        "Pearson_r": round(float(pr), 4),
        "Sign_Agree_Pct": round(ag_pct, 2),
        "Binom_p": bp,
        "Amplitude_Slope": round(slope, 3),
        "Mean_Directional_l2FC": round(signed_resp, 3),
    }

# Evaluate across all 5 muscles (+ Gastroc_BatchAdj) for BOTH OVXE vs SC AND OVXE vs OVXC!
gene_sets = [
    ("01_All_TA_OVXE_DEGs_NoClock", list(sig931_noclk["Gene_ID"])),
    ("02_TA_OVXE_DEGs_2Fold_NoClock", list(sig_2fold["Gene_ID"])),
    ("03_BM_SecretomeScore_Coupled_FDR05", sorted(bm_coupled_gids)),
    ("04_BM_SecretomeScore_ClkAdj_p05", sorted(bm_coupled_clkadj_gids)),
    ("05_Tier1_17_BoneTA_Core", t1_gids),
    ("06_Tier1_2_BoneTA_Coupled", t12_gids),
    ("07_FourCanonical_BoneTA_Axes", all_canon_gids),
]

conc_rows = []
for set_name, gids in gene_sets:
    for contrast, mac_ref, lfc_mat in [
        ("OVXE_vs_SC_Raw",   ta_mac_ovxe_idx, lfc_ovxe_sc),
        ("OVXE_vs_SC_BAdj",  ta_mac_ovxe_idx, lfc_ovxe_sc_adj),
        ("OVXE_vs_OVXC_ZeroBatch", ta_mac_evsc_idx, lfc_ovxe_ovxc),
        ("OVXC_vs_SC_Raw",   ta_mac_ovxc_idx, lfc_ovxc_sc),
    ]:
        for m in MUSCLES:
            if contrast == "OVXE_vs_SC_BAdj" and m != "Gastroc":
                continue
            s_sc, s_oc, s_oe = f"SC_390_{m}", f"OVXC_401_{m}", f"OVXE_399_{m}"
            # require gene expressed (>=10 counts in at least one of the two compared samples)
            if "OVXE_vs_OVXC" in contrast:
                max_rc = rc_gid[[s_oe, s_oc]].max(axis=1)
            elif "OVXC_vs_SC" in contrast:
                max_rc = rc_gid[[s_oc, s_sc]].max(axis=1)
            else:
                max_rc = rc_gid[[s_oe, s_sc]].max(axis=1)
            res = eval_concordance(mac_ref, gids, lfc_mat[m], max_rc)
            conc_rows.append({"Gene_Set": set_name, "Contrast": contrast, "Muscle": m, **res})

conc_df = pd.DataFrame(conc_rows)
conc_df.to_csv(TAB_DIR / "02_FiveMuscle_Macrogen_TA_BoneSecretome_Reproduction.csv", index=False)

print("\n=== MACROGEN TA & BONE-SECRETOME REPRODUCTION ACROSS 5 MUSCLES (OVXE vs SC Raw + Gastroc BAdj) ===")
sub_p = conc_df[conc_df["Contrast"].isin(["OVXE_vs_SC_Raw", "OVXE_vs_SC_BAdj"])].copy()
sub_p["M_Label"] = np.where(sub_p["Contrast"] == "OVXE_vs_SC_BAdj", "Gastroc_BAdj", sub_p["Muscle"])
for gs_name in [g[0] for g in gene_sets]:
    print(f"\n--- {gs_name} ---")
    print(sub_p[sub_p["Gene_Set"] == gs_name][["M_Label", "N", "Spearman_rho", "Spearman_p", "Sign_Agree_Pct", "Amplitude_Slope", "Mean_Directional_l2FC"]].to_string(index=False))

print("\n=== ZERO-BATCH / SAME-RUN402 VALIDATION: OVXE vs OVXC ACROSS ALL 5 MUSCLES ===")
sub_ev = conc_df[conc_df["Contrast"] == "OVXE_vs_OVXC_ZeroBatch"]
for gs_name in ["01_All_TA_OVXE_DEGs_NoClock", "03_BM_SecretomeScore_Coupled_FDR05", "05_Tier1_17_BoneTA_Core", "07_FourCanonical_BoneTA_Axes"]:
    print(f"\n--- {gs_name} (OVXE vs OVXC, Zero-Batch) ---")
    print(sub_ev[sub_ev["Gene_Set"] == gs_name][["Muscle", "N", "Spearman_rho", "Spearman_p", "Sign_Agree_Pct", "Amplitude_Slope", "Mean_Directional_l2FC"]].to_string(index=False))

# ------------------------------------------------------------------------------
# 5. Per-Axis (4 Canonical Bone-Secretome Axes) Breakdown Across All 5 Muscles
# ------------------------------------------------------------------------------
axis_rows = []
gene_detail_rows = []
for ax_name, genes in CANON_AXES.items():
    for g in genes:
        if g not in sym_to_gid:
            continue
        gid = sym_to_gid[g]
        mac_ovxe = float(ta_mac_ovxe_idx.loc[gid, "log2FoldChange"]) if gid in ta_mac_ovxe_idx.index else np.nan
        mac_ovxe_q = float(ta_mac_ovxe_idx.loc[gid, "BH_q_all_finite_tests"]) if gid in ta_mac_ovxe_idx.index else np.nan
        mac_ovxc = float(ta_mac_ovxc_idx.loc[gid, "log2FoldChange"]) if gid in ta_mac_ovxc_idx.index else np.nan
        mac_evsc = float(ta_mac_evsc_idx.loc[gid, "log2FoldChange"]) if gid in ta_mac_evsc_idx.index else np.nan
        row = {"Axis": ax_name, "Gene_Symbol": g, "Gene_ID": gid,
               "Mac_TA_OVXE_lfc": round(mac_ovxe, 3), "Mac_TA_OVXE_q": mac_ovxe_q,
               "Mac_TA_OVXC_lfc": round(mac_ovxc, 3), "Mac_TA_OVXE_vs_OVXC_lfc": round(mac_evsc, 3)}
        for m in MUSCLES:
            row[f"{m}_OVXE_SC"] = round(float(lfc_ovxe_sc.loc[gid, m]), 3) if gid in lfc_ovxe_sc.index else np.nan
            row[f"{m}_OVXC_SC"] = round(float(lfc_ovxc_sc.loc[gid, m]), 3) if gid in lfc_ovxc_sc.index else np.nan
            row[f"{m}_OVXE_OVXC"] = round(float(lfc_ovxe_ovxc.loc[gid, m]), 3) if gid in lfc_ovxe_ovxc.index else np.nan
        row["Gastroc_BAdj_OVXE_SC"] = round(float(lfc_ovxe_sc_adj.loc[gid, "Gastroc"]), 3) if gid in lfc_ovxe_sc_adj.index else np.nan
        gene_detail_rows.append(row)

gene_detail_df = pd.DataFrame(gene_detail_rows)
gene_detail_df.to_csv(TAB_DIR / "03_FourCanonical_BoneSecretome_Axes_GeneByGene_5Muscles.csv", index=False)

# Axis-level directional score (mean of sign(Mac_TA_OVXE_lfc) * Muscle_lfc) across the 4 axes!
for ax_name, sub in gene_detail_df.groupby("Axis"):
    sgn = np.sign(sub["Mac_TA_OVXE_lfc"].to_numpy(float))
    rec = {"Axis": ax_name, "N_Genes": len(sub), "Mac_TA_MeanDir": round(float(np.mean(sgn * sub["Mac_TA_OVXE_lfc"])), 3)}
    for m_col, lbl in [
        ("Soleus_OVXE_SC", "Soleus_OE_SC"), ("EDL_OVXE_SC", "EDL_OE_SC"), ("TA_OVXE_SC", "TA_OE_SC"),
        ("Femoral_OVXE_SC", "Femoral_OE_SC"), ("Gastroc_OVXE_SC", "Gastroc_Raw_OE_SC"), ("Gastroc_BAdj_OVXE_SC", "Gastroc_BAdj_OE_SC"),
        ("Soleus_OVXE_OVXC", "Soleus_OE_OC"), ("EDL_OVXE_OVXC", "EDL_OE_OC"), ("TA_OVXE_OVXC", "TA_OE_OC"),
        ("Femoral_OVXE_OVXC", "Femoral_OE_OC"), ("Gastroc_OVXE_OVXC", "Gastroc_OE_OC"),
    ]:
        vals = sub[m_col].to_numpy(float)
        ok = np.isfinite(vals)
        rec[lbl + "_DirLFC"] = round(float(np.mean(sgn[ok] * vals[ok])), 3)
        rec[lbl + "_SignPct"] = round(100.0 * np.mean((sgn[ok] * vals[ok]) > 0), 1)
    axis_rows.append(rec)

axis_sum_df = pd.DataFrame(axis_rows)
axis_sum_df.to_csv(TAB_DIR / "04_FourCanonical_Axes_Directional_Summary_5Muscles.csv", index=False)

print("\n=== 4 CANONICAL BONE-SECRETOME AXES DIRECTIONAL REPRODUCTION (OVXE vs SC) ===")
print(axis_sum_df[[
    "Axis", "N_Genes", "Mac_TA_MeanDir",
    "Soleus_OE_SC_DirLFC", "Soleus_OE_SC_SignPct",
    "EDL_OE_SC_DirLFC", "EDL_OE_SC_SignPct",
    "TA_OE_SC_DirLFC", "TA_OE_SC_SignPct",
    "Femoral_OE_SC_DirLFC", "Femoral_OE_SC_SignPct",
    "Gastroc_Raw_OE_SC_DirLFC", "Gastroc_BAdj_OE_SC_DirLFC", "Gastroc_BAdj_OE_SC_SignPct"
]].to_string(index=False))

print("\n=== 4 CANONICAL BONE-SECRETOME AXES DIRECTIONAL REPRODUCTION (ZERO-BATCH OVXE vs OVXC) ===")
print(axis_sum_df[[
    "Axis", "N_Genes",
    "Soleus_OE_OC_DirLFC", "Soleus_OE_OC_SignPct",
    "EDL_OE_OC_DirLFC", "EDL_OE_OC_SignPct",
    "TA_OE_OC_DirLFC", "TA_OE_OC_SignPct",
    "Femoral_OE_OC_DirLFC", "Femoral_OE_OC_SignPct",
    "Gastroc_OE_OC_DirLFC", "Gastroc_OE_OC_SignPct"
]].to_string(index=False))

print("\n=== GENE-BY-GENE TABLE FOR 4 CANONICAL AXES ===")
print(gene_detail_df[[
    "Axis", "Gene_Symbol", "Mac_TA_OVXE_lfc",
    "Soleus_OVXE_SC", "EDL_OVXE_SC", "TA_OVXE_SC", "Femoral_OVXE_SC", "Gastroc_OVXE_SC", "Gastroc_BAdj_OVXE_SC"
]].to_string(index=False))
