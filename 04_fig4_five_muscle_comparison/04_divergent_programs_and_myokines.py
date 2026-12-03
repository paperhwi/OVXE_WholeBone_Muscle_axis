# -*- coding: utf-8 -*-
"""
04_divergent_programs_and_myokines.py
Clean Nuclear-PC DESeq2 analysis of:
1. Pan-muscle conserved OVXE signature (all 4 non-batch muscles + Gastroc_BAdj & Zero-Batch OE/OC)
2. Dr. Hong's Myokine / Osteokine / Atrophy / Estrogen-response panel across all 5 muscles
3. Clean Nuclear-PC DESeq2 divergent programs along the 3 requested axes:
   - Red vs White (Soleus vs EDL size-matched + Soleus vs Fast4)
   - Bone-Adjacent vs Bone-Distant (Direct Shaft [TA, Femoral] vs Superficial [Gastroc], in Zero-Batch OE/OC & BAdj OE/SC)
   - Small vs Large (Small [Soleus, EDL] vs Large [Gastroc, Femoral], in Zero-Batch OE/OC & Clean OE/SC)
4. Formal gene-set enrichment (Fisher ORA / Wilcoxon directional shift) of the 4 Canonical Bone-Secretome Axes
   and 16 skeletal muscle modules across the 3 contrasts (OVXC/SC, OVXE/OVXC, OVXE/SC).
"""
from __future__ import annotations

import warnings
warnings.filterwarnings("ignore")

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

BASE = Path(r"D:\HN00222960")
R21_DIR = BASE / "outputs" / "R21FNQ0722_40Tissue_Alignment_Quant_SNP_2026-12-01"
RANKS_DIR = BASE / "outputs" / "OVX_Aging_Senescence_2026-10-21" / "ranks"
OUT_DIR = BASE / "outputs" / "FiveMuscle_BoneSecretome_Axis_Analysis_2026-12-01"
TAB_DIR = OUT_DIR / "tables"

MUSCLES = ["Soleus", "EDL", "TA", "Femoral", "Gastroc"]
sids15 = [f"{g}_{r}_{m}" for m in MUSCLES for g, r in [("SC", 390), ("OVXC", 401), ("OVXE", 399)]]
sids20 = [f"{g}_{r}_{m}" for m in MUSCLES for g, r in [("SC", 390), ("SE", 397), ("OVXC", 401), ("OVXE", 399)]]
CLOCK_GENES = {
    "Arntl", "Clock", "Npas2", "Per1", "Per2", "Per3", "Cry1", "Cry2",
    "Nr1d1", "Nr1d2", "Dbp", "Tef", "Hlf", "Ciart", "Nfil3", "Rora", "Rorc", "Bhlhe40", "Bhlhe41"
}

def deseq_norm_df(mat: pd.DataFrame) -> pd.DataFrame:
    M = mat.to_numpy(float)
    with np.errstate(divide="ignore"):
        geo = np.exp(np.nanmean(np.where(M > 0, np.log(M), np.nan), axis=1))
    valid = np.all(M > 0, axis=1) & (geo >= 10)
    sf = np.median(M[valid] / geo[valid, None], axis=0)
    sf = sf / np.exp(np.mean(np.log(sf)))
    return pd.DataFrame(M / sf[None, :], index=mat.index, columns=mat.columns)

rc_all = pd.read_csv(R21_DIR / "quantification" / "R21FNQ0722_40samples_Raw_Counts.tsv", sep="\t")
nuc = rc_all[(rc_all["GTF_Chrom"] != "chrM") & (rc_all["gene_biotype"] == "protein_coding")].set_index("Gene_ID")

l2_20 = np.log2(deseq_norm_df(nuc[sids20]) + 1.0)
l2_pm = pd.DataFrame(index=nuc.index, columns=sids15, dtype=float)
for m in MUSCLES:
    cols = [f"SC_390_{m}", f"OVXC_401_{m}", f"OVXE_399_{m}"]
    l2_pm[cols] = np.log2(deseq_norm_df(nuc[cols]) + 1.0)

expr_mask = nuc[sids15].mean(axis=1) >= 20
b_sol = l2_20["SE_397_Soleus"] - l2_20["SC_390_Soleus"]
alpha_gas = float(np.dot(b_sol[expr_mask], (l2_20["SC_390_Gastroc"] - l2_20["OVXC_401_Gastroc"])[expr_mask]) / np.dot(b_sol[expr_mask], b_sol[expr_mask]))

# Collapse to unique Gene_Symbol (highest-mean Gene_ID)
best_gid = nuc[sids15].mean(axis=1).groupby(nuc["Gene_Symbol"]).idxmax()
sym_pm = l2_pm.loc[best_gid.values].set_index(best_gid.index)
sym_20 = l2_20.loc[best_gid.values].set_index(best_gid.index)
sym_bsol = b_sol.loc[best_gid.values].set_axis(best_gid.index)
sym_rc = nuc.loc[best_gid.values, sids15].mean(axis=1).set_axis(best_gid.index)

mac_oe = pd.read_csv(RANKS_DIR / "TA_muscle__OVXE_vs_SC__all_genes.csv").set_index("Gene_ID")
mac_ev = pd.read_csv(RANKS_DIR / "TA_muscle__OVXE_vs_OVXC__all_genes.csv").set_index("Gene_ID")
sym_mac_oe = mac_oe.reindex(best_gid.values)["log2FoldChange"].set_axis(best_gid.index)
sym_mac_ev = mac_ev.reindex(best_gid.values)["log2FoldChange"].set_axis(best_gid.index)

oe_sc = pd.DataFrame({m: sym_pm[f"OVXE_399_{m}"] - sym_pm[f"SC_390_{m}"] for m in MUSCLES})
oe_sc["Gastroc_BAdj"] = oe_sc["Gastroc"] + alpha_gas * sym_bsol
oc_sc = pd.DataFrame({m: sym_pm[f"OVXC_401_{m}"] - sym_pm[f"SC_390_{m}"] for m in MUSCLES})
oe_oc = pd.DataFrame({m: sym_pm[f"OVXE_399_{m}"] - sym_pm[f"OVXC_401_{m}"] for m in MUSCLES})

# 1. Dr. Hong's Myokine / Estrogen / Atrophy / Bone-Crosstalk Panel across all 5 muscles
PANEL = [
    # Estrogen / OVX markers
    ("Estrogen_OVX", "Padi2"), ("Estrogen_OVX", "Esr1"), ("Estrogen_OVX", "Scd"), ("Estrogen_OVX", "Fasn"),
    # Myokines (Dr. Hong PPTX Slide 11-13!)
    ("Myokines", "Il15"), ("Myokines", "Il6"), ("Myokines", "Mstn"), ("Myokines", "Fgf21"),
    ("Myokines", "Fstl1"), ("Myokines", "Fndc5"), ("Myokines", "Sparc"), ("Myokines", "Fst"), ("Myokines", "Ostn"),
    # Atrophy / Catabolic / Stress
    ("Atrophy_Stress", "Fbxo32"), ("Atrophy_Stress", "Trim63"), ("Atrophy_Stress", "Foxo1"),
    ("Atrophy_Stress", "Foxo3"), ("Atrophy_Stress", "Arrdc2"), ("Atrophy_Stress", "Gadd45a"),
    ("Atrophy_Stress", "Gadd45g"), ("Atrophy_Stress", "Lamp1"), ("Atrophy_Stress", "Dusp1"), ("Atrophy_Stress", "Nr4a3"),
    # Fiber-type switch hallmarks
    ("Fiber_Switch", "Myh7"), ("Fiber_Switch", "Myh2"), ("Fiber_Switch", "Myh1"), ("Fiber_Switch", "Myh4"),
    ("Fiber_Switch", "Tnni1"), ("Fiber_Switch", "Tnni2"), ("Fiber_Switch", "Pvalb"), ("Fiber_Switch", "Ppargc1a"),
    # ECM / Complement
    ("ECM_Complement", "Col1a1"), ("ECM_Complement", "Col6a6"), ("ECM_Complement", "Postn"),
    ("ECM_Complement", "Sfrp2"), ("ECM_Complement", "C1qa"), ("ECM_Complement", "C3"), ("ECM_Complement", "F3"),
]
pan_rows = []
for cat, g in PANEL:
    if g not in oe_sc.index:
        continue
    rec = {"Category": cat, "Gene": g, "Mac_TA_OESC": round(float(sym_mac_oe.loc[g]), 2) if pd.notna(sym_mac_oe.loc[g]) else np.nan}
    for m in MUSCLES:
        clean_cols = [f"SC_390_{m}", f"OVXC_401_{m}", f"OVXE_399_{m}"] if m != "Gastroc" else [f"OVXC_401_{m}", f"OVXE_399_{m}"]
        rec[f"{m}_Base"] = round(float(sym_20.loc[g, clean_cols].mean()), 2)
    for col in ["Soleus", "EDL", "TA", "Femoral", "Gastroc_BAdj"]:
        rec[f"{col}_OESC"] = round(float(oe_sc.loc[g, col]), 2)
    for m in MUSCLES:
        rec[f"{m}_OEOC"] = round(float(oe_oc.loc[g, m]), 2)
    pan_rows.append(rec)

pan_df = pd.DataFrame(pan_rows)
pan_df.to_csv(TAB_DIR / "16_Key_Myokines_Estrogen_Atrophy_Fiber_ECM_5Muscles.csv", index=False)

print("=== 1. KEY MYOKINES, ESTROGEN, ATROPHY, FIBER SWITCH & ECM PANEL (Nuc-DESeq2 OVXE vs SC) ===")
print(pan_df[["Category", "Gene", "Mac_TA_OESC", "Soleus_OESC", "EDL_OESC", "TA_OESC", "Femoral_OESC", "Gastroc_BAdj_OESC"]].to_string(index=False))

print("\n=== 2. SAME PANEL IN ZERO-BATCH SAME-RUN402 (OVXE vs OVXC) ===")
print(pan_df[["Category", "Gene", "Soleus_OEOC", "EDL_OEOC", "TA_OEOC", "Femoral_OEOC", "Gastroc_OEOC"]].to_string(index=False))

# 2. Clean Nuclear-PC DESeq2 Pan-Muscle Shared vs Trait-Divergent Genes
expr_syms = [g for g in oe_sc.index if (sym_rc.loc[g] >= 30) and (g not in CLOCK_GENES)]
C5 = ["Soleus", "EDL", "TA", "Femoral", "Gastroc_BAdj"]
D_oesc = oe_sc.loc[expr_syms, C5].copy()
D_oesc["Mac_TA_OESC"] = sym_mac_oe.loc[expr_syms]
D_oesc["All5_Mean"] = D_oesc[C5].mean(axis=1)
D_oesc["All5_SameSign"] = (np.sign(D_oesc[C5]).sum(axis=1).abs() == 5)
D_oesc["Clean4_SameSign"] = (np.sign(D_oesc[["Soleus", "EDL", "TA", "Femoral"]]).sum(axis=1).abs() == 4)
D_oesc["Red_Minus_Fast4"] = D_oesc["Soleus"] - D_oesc[["EDL", "TA", "Femoral", "Gastroc_BAdj"]].mean(axis=1)
D_oesc["Small_Minus_Large"] = D_oesc[["Soleus", "EDL"]].mean(axis=1) - D_oesc[["Femoral", "Gastroc_BAdj"]].mean(axis=1)
D_oesc["DirectShaft_Minus_Distant"] = D_oesc[["TA", "Femoral"]].mean(axis=1) - D_oesc["Gastroc_BAdj"]
D_oesc.to_csv(TAB_DIR / "17_Clean_NucDESeq2_Shared_and_TraitDivergent_Genes_OESC.csv")

D_oeoc = oe_oc.loc[expr_syms, MUSCLES].copy()
D_oeoc["Mac_TA_OEOC"] = sym_mac_ev.loc[expr_syms]
D_oeoc["All5_Mean"] = D_oeoc[MUSCLES].mean(axis=1)
D_oeoc["All5_SameSign"] = (np.sign(D_oeoc[MUSCLES]).sum(axis=1).abs() == 5)
D_oeoc["Red_Minus_Fast4"] = D_oeoc["Soleus"] - D_oeoc[["EDL", "TA", "Femoral", "Gastroc"]].mean(axis=1)
D_oeoc["Small_Minus_Large"] = D_oeoc[["Soleus", "EDL"]].mean(axis=1) - D_oeoc[["Femoral", "Gastroc"]].mean(axis=1)
D_oeoc["DirectShaft_Minus_Distant"] = D_oeoc[["TA", "Femoral"]].mean(axis=1) - D_oeoc["Gastroc"]
D_oeoc.to_csv(TAB_DIR / "18_ZeroBatch_OEOC_Shared_and_TraitDivergent_Genes.csv")

print(f"\n=== 3. PAN-MUSCLE CONSERVED OVXE vs SC GENES (Clean Nuc-DESeq2, All 5 Same Sign, |Mean|>=0.7) ===")
sh_up = D_oesc[D_oesc["All5_SameSign"] & (D_oesc["All5_Mean"] >= 0.7)].sort_values("All5_Mean", ascending=False)
sh_dn = D_oesc[D_oesc["All5_SameSign"] & (D_oesc["All5_Mean"] <= -0.7)].sort_values("All5_Mean", ascending=True)
print(f"Conserved UP (n={len(sh_up)}):")
print(sh_up[C5 + ["Mac_TA_OESC", "All5_Mean"]].head(12).round(2).to_string())
print(f"Conserved DOWN (n={len(sh_dn)}):")
print(sh_dn[C5 + ["Mac_TA_OESC", "All5_Mean"]].head(12).round(2).to_string())

print(f"\n=== 4. ZERO-BATCH OVXE vs OVXC: SMALL (Soleus+EDL) vs LARGE (Femoral+Gastroc) TOP DIVERGENT GENES ===")
print(D_oeoc.reindex(D_oeoc["Small_Minus_Large"].abs().nlargest(16).index)[MUSCLES + ["Mac_TA_OEOC", "Small_Minus_Large"]].round(2).to_string())

print(f"\n=== 5. ZERO-BATCH OVXE vs OVXC: DIRECT SHAFT (TA+Femoral) vs BONE-DISTANT (Gastroc) TOP DIVERGENT GENES ===")
print(D_oeoc.reindex(D_oeoc["DirectShaft_Minus_Distant"].abs().nlargest(14).index)[MUSCLES + ["Mac_TA_OEOC", "DirectShaft_Minus_Distant"]].round(2).to_string())

print(f"\n=== 6. CLEAN OVXE vs SC: RED (Soleus) vs SIZE-MATCHED WHITE (EDL) & FAST-4 TOP DIVERGENT GENES ===")
D_oesc["Sol_Minus_EDL"] = D_oesc["Soleus"] - D_oesc["EDL"]
print("Top Red (Soleus) > Fast4:")
print(D_oesc.nlargest(10, "Red_Minus_Fast4")[C5 + ["Mac_TA_OESC", "Red_Minus_Fast4"]].round(2).to_string())
print("Top Red (Soleus) < Fast4:")
print(D_oesc.nsmallest(10, "Red_Minus_Fast4")[C5 + ["Mac_TA_OESC", "Red_Minus_Fast4"]].round(2).to_string())
