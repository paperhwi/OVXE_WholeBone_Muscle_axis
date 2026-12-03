# -*- coding: utf-8 -*-
"""
03_clean_nucDESeq2_five_muscle_deep_audit.py
Definitive, artifact-clean analysis of the 5 hindlimb muscles (Soleus, EDL, TA, Femoral, Gastroc)
using Nuclear Protein-Coding DESeq2 Median-of-Ratios Normalization (eliminating mt-Rnr2/chrM
library-composition distortion WITHOUT regressing out biological mt-Rnr2 remodeling!).

Key design principles:
1. Per-muscle Nuclear Protein-Coding DESeq2 normalization (excluding chrM & non-coding RNAs)
   for clean SC (#390) -> OVXC (#401) -> OVXE (#399) trajectories across all 5 muscles.
2. Explicit forensic stratification:
   - 4 Non-Batch Muscles (Soleus, EDL, TA, Femoral): 100% outside #25-#30 extraction batch across SC, OVXC, OVXE.
   - Gastroc: SC_390_Gastroc (#25) is in the #25-#30 extraction batch (28S/18S=0.1, NoFeatures=19.8%).
     Therefore Gastroc is evaluated BOTH via (a) Zero-Batch Same-Run402 OVXE vs OVXC (completely clean!),
     (b) Raw OVXE vs SC (flagged as Batch-#25 confounded), AND (c) Binary #25-#30 Batch-Adjusted OVXE vs SC
     (using the pure #25-#30 batch shift estimated ONLY from pure SE_397_Soleus vs clean Soleus + SE_397_Gastroc vs OVXC_Gastroc).
   - Special audit of SC_390_EDL (clean 28S/18S=1.4, NoFeatures=6.58%, outside #25-#30, yet elevated mt-Rnr2=49.4%
     and strong opposite OVXC/SC & OVXE/SC shift): diagnose whether EDL's divergence is driven by SC_390_EDL baseline
     or genuine OVX-1st-hit rebound + OVXE-2nd-hit suppression!
3. Complete quantification of:
   - Macrogen n=3 Bone Secretome -> TA Muscle Axis reproduction (All 931 DEGs, 2-fold DEGs, BM_SecretomeScore DEGs,
     Tier-1 17 Core, 4 Canonical Axes, Push-Pull Receptors, Signed NicheNet 24 ligands) across all 5 muscles.
   - Muscle Responsiveness & Divergence decomposed by:
     (A) Red vs White Fiber Type (Empirical Myh7/Myh2/Myh1/Myh4 & White-Red Index; natural pair Soleus vs EDL)
     (B) Bone Proximity (Direct Periosteal Shaft [TA, Femoral] vs Deep Crural [EDL, Soleus] vs Superficial [Gastroc])
     (C) Muscle Size / Mass (Small [Soleus ~115mg, EDL ~130mg] < Medium [TA ~530mg] < Large [Gastroc ~1450mg, Femoral ~2200mg])
   - Deep biological divergence: Slow<->Fast MyHC switch, Bone-Secretome receptor competence, local autocrine ligands,
     ECM/Fibrosis, Complement vs TLR, ER-alpha/Lipid/Atrogene/Autophagy/Myogenesis/BMP/WNT programs.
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
TA_AUDIT_DIR = BASE / "outputs" / "TA_Muscle_Bone_Secretome_Reaudit_2026-11-20"
RANKS_DIR = BASE / "outputs" / "OVX_Aging_Senescence_2026-10-21" / "ranks"
NICHENET_PATH = BASE / "outputs" / "BM_Secretory_Factors_Link_2026-10-28" / "resources" / "NicheNet_v2_mouse_top250_targets_rat.csv.gz"
UNI_TAB = BASE / "outputs" / "PPTX_3Paragraph_Final_Unified_2026-11-19" / "tables"

OUT_DIR = BASE / "outputs" / "FiveMuscle_BoneSecretome_Axis_Analysis_2026-12-01"
TAB_DIR = OUT_DIR / "tables"

MUSCLES = ["Soleus", "EDL", "TA", "Femoral", "Gastroc"]
sids15 = [f"{g}_{r}_{m}" for m in MUSCLES for g, r in [("SC", 390), ("OVXC", 401), ("OVXE", 399)]]
sids20 = [f"{g}_{r}_{m}" for m in MUSCLES for g, r in [("SC", 390), ("SE", 397), ("OVXC", 401), ("OVXE", 399)]]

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

def deseq_norm_df(mat: pd.DataFrame) -> tuple[pd.DataFrame, np.ndarray]:
    M = mat.to_numpy(float)
    with np.errstate(divide="ignore"):
        geo = np.exp(np.nanmean(np.where(M > 0, np.log(M), np.nan), axis=1))
    valid = np.all(M > 0, axis=1) & (geo >= 10)
    sf = np.median(M[valid] / geo[valid, None], axis=0)
    sf = sf / np.exp(np.mean(np.log(sf)))
    return pd.DataFrame(M / sf[None, :], index=mat.index, columns=mat.columns), sf

# 1. Load & Normalize Nuclear Protein-Coding Matrix
rc_all = pd.read_csv(R21_DIR / "quantification" / "R21FNQ0722_40samples_Raw_Counts.tsv", sep="\t")
meta = pd.read_csv(R21_DIR / "tables" / "07_R21FNQ0722_40Sample_Final_Usability_and_Forensic_Audit.csv").set_index("Standard_Sample_ID")
base_df = pd.read_csv(TAB_DIR / "01_FiveMuscle_Empirical_Physiology_and_Receptor_Baseline.csv")

nuc = rc_all[(rc_all["GTF_Chrom"] != "chrM") & (rc_all["gene_biotype"] == "protein_coding")].set_index("Gene_ID")

# Joint 20-sample nuclear-PC DESeq2 (for cross-muscle baseline & batch audit)
norm20, sf20 = deseq_norm_df(nuc[sids20])
l2_20 = np.log2(norm20 + 1.0)

# Per-muscle 3-sample nuclear-PC DESeq2 (SC, OVXC, OVXE) — exact per-tissue normalization!
l2_pm = pd.DataFrame(index=nuc.index, columns=sids15, dtype=float)
for m in MUSCLES:
    cols = [f"SC_390_{m}", f"OVXC_401_{m}", f"OVXE_399_{m}"]
    nm, _ = deseq_norm_df(nuc[cols])
    for c in cols:
        l2_pm[c] = np.log2(nm[c] + 1.0)

# Estimate PURE Binary #25-#30 Extraction Batch Vector from SE_397_Soleus (100% pure #397, 0% mix, in #25-#30)
# vs SC_390_Soleus (100% pure #390, clean, outside #25-#30) — remembering Macrogen TA SE vs SC has ~0 DEGs!
# Cross-check against (SE_397_Gastroc - OVXC_401_Gastroc) too!
b_sol = l2_20["SE_397_Soleus"] - l2_20["SC_390_Soleus"]
b_gas_se = l2_20["SE_397_Gastroc"] - l2_20["OVXC_401_Gastroc"]
b_gas_sc = l2_20["SC_390_Gastroc"] - l2_20["OVXC_401_Gastroc"]
expr_mask = nuc[sids15].mean(axis=1) >= 20
print("=== 1. VERIFY PURE #25-#30 EXTRACTION BATCH VECTOR CONSISTENCY (OUT-OF-SAMPLE!) ===")
print(f"Corr(SE_Soleus - SC_Soleus, SC_Gastroc - OVXC_Gastroc) across {expr_mask.sum()} genes: rho = {stats.spearmanr(b_sol[expr_mask], b_gas_sc[expr_mask])[0]:+.4f}")
print(f"Corr(SE_Soleus - SC_Soleus, SE_Gastroc - OVXC_Gastroc) across {expr_mask.sum()} genes: rho = {stats.spearmanr(b_sol[expr_mask], b_gas_se[expr_mask])[0]:+.4f}")
print(f"Corr(SE_Soleus - SC_Soleus, SC_EDL - OVXC_EDL)         across {expr_mask.sum()} genes: rho = {stats.spearmanr(b_sol[expr_mask], (l2_20['SC_390_EDL'] - l2_20['OVXC_401_EDL'])[expr_mask])[0]:+.4f}")
print(f"Corr(SE_Soleus - SC_Soleus, SC_TA  - OVXC_TA)          across {expr_mask.sum()} genes: rho = {stats.spearmanr(b_sol[expr_mask], (l2_20['SC_390_TA'] - l2_20['OVXC_401_TA'])[expr_mask])[0]:+.4f}")
print(f"Corr(SE_Soleus - SC_Soleus, SC_Fem - OVXC_Fem)         across {expr_mask.sum()} genes: rho = {stats.spearmanr(b_sol[expr_mask], (l2_20['SC_390_Femoral'] - l2_20['OVXC_401_Femoral'])[expr_mask])[0]:+.4f}")

# Construct CLEAN log2FC matrices (Per-muscle Nuclear-PC DESeq2!) + Out-of-Sample Batch-Adjusted Gastroc (using ONLY b_sol scaled by OLS projection!)
# Scale b_sol onto (SC_390_Gastroc - OVXC_401_Gastroc) ONLY as a single scalar alpha (1 degree of freedom -> zero gene-level overfitting!)
alpha_gas = float(np.dot(b_sol[expr_mask], b_gas_sc[expr_mask]) / np.dot(b_sol[expr_mask], b_sol[expr_mask]))
alpha_edl = float(np.dot(b_sol[expr_mask], (l2_20["SC_390_EDL"] - l2_20["OVXC_401_EDL"])[expr_mask]) / np.dot(b_sol[expr_mask], b_sol[expr_mask]))
alpha_ta  = float(np.dot(b_sol[expr_mask], (l2_20["SC_390_TA"]  - l2_20["OVXC_401_TA"])[expr_mask])  / np.dot(b_sol[expr_mask], b_sol[expr_mask]))
alpha_fem = float(np.dot(b_sol[expr_mask], (l2_20["SC_390_Femoral"] - l2_20["OVXC_401_Femoral"])[expr_mask]) / np.dot(b_sol[expr_mask], b_sol[expr_mask]))
print(f"Out-of-sample projection of #25-#30 batch signature (b_sol) onto SC_390 samples:")
print(f"  SC_390_Gastroc (#25, IN batch): alpha = {alpha_gas:+.3f}")
print(f"  SC_390_EDL     (#23, mtRnr2=49%): alpha = {alpha_edl:+.3f}")
print(f"  SC_390_Femoral (#21): alpha = {alpha_fem:+.3f}")
print(f"  SC_390_TA      (#24): alpha = {alpha_ta:+.3f}")

# Check OVXE vs SC raw AND 1-DOF Soleus-Batch-Adjusted for Gastroc (and sensitivity check for EDL!)
lfc_oe_sc = pd.DataFrame({m: l2_pm[f"OVXE_399_{m}"] - l2_pm[f"SC_390_{m}"] for m in MUSCLES})
lfc_oc_sc = pd.DataFrame({m: l2_pm[f"OVXC_401_{m}"] - l2_pm[f"SC_390_{m}"] for m in MUSCLES})
lfc_oe_oc = pd.DataFrame({m: l2_pm[f"OVXE_399_{m}"] - l2_pm[f"OVXC_401_{m}"] for m in MUSCLES})

# 1-DOF Out-of-Sample Batch-Adjusted Gastroc OVXE vs SC (removing ONLY alpha_gas * b_sol from SC_390_Gastroc!)
lfc_oe_sc["Gastroc_BAdj"] = lfc_oe_sc["Gastroc"] + alpha_gas * b_sol
lfc_oc_sc["Gastroc_BAdj"] = lfc_oc_sc["Gastroc"] + alpha_gas * b_sol
# Also check EDL sensitivity if its partial SC_390_EDL capture shift (alpha_edl * b_sol) is removed!
lfc_oe_sc["EDL_SensAdj"] = lfc_oe_sc["EDL"] + alpha_edl * b_sol
lfc_oc_sc["EDL_SensAdj"] = lfc_oc_sc["EDL"] + alpha_edl * b_sol

# 2. Load Macrogen n=3 TA Reference & Bone-Secretome Gene Sets
mac_oe = pd.read_csv(RANKS_DIR / "TA_muscle__OVXE_vs_SC__all_genes.csv")
mac_oe["Gene_ID"] = mac_oe["Gene_ID"].astype(int)
mac_oe = mac_oe[np.isfinite(mac_oe["stat"]) & np.isfinite(mac_oe["BH_q_all_finite_tests"])].set_index("Gene_ID")

mac_oc = pd.read_csv(RANKS_DIR / "TA_muscle__OVXC_vs_SC__all_genes.csv")
mac_oc["Gene_ID"] = mac_oc["Gene_ID"].astype(int)
mac_oc = mac_oc.set_index("Gene_ID")

mac_ev = pd.read_csv(RANKS_DIR / "TA_muscle__OVXE_vs_OVXC__all_genes.csv")
mac_ev["Gene_ID"] = mac_ev["Gene_ID"].astype(int)
mac_ev = mac_ev.set_index("Gene_ID")

cand_df = pd.read_csv(TA_AUDIT_DIR / "tables" / "02_TA_OVXE_DEGs_BoneSecretome_Candidates_Ranked.csv")
unb_df = pd.read_csv(TA_AUDIT_DIR / "tables" / "03_Unbiased_All931_TA_DEGs_vs_BM_SecretomeScore.csv")
unb_df["Gene_ID"] = unb_df["Gene_ID"].astype(int)
c33 = pd.read_csv(UNI_TAB / "WholeBone_Tier1_Canonical33_Secretome.csv")
nn = pd.read_csv(NICHENET_PATH)
nn["target_rat_GeneID"] = nn["target_rat_GeneID"].astype(int)
nn_clean = pd.concat([nn, nn[nn["ligand_mouse"] == "Igf1"].assign(ligand_mouse="Igf1_Proxy")], ignore_index=True)

sym_to_mac_gid = mac_oe.reset_index().drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")["Gene_ID"].to_dict()
sig_noclk = mac_oe[(mac_oe["BH_q_all_finite_tests"] < 0.05) & (~mac_oe["Gene_Symbol"].isin(CLOCK_GENES))]
sig2f_noclk = sig_noclk[sig_noclk["log2FoldChange"].abs() >= 1.0]
bm_fdr05_gids = sorted(set(unb_df[(unb_df["BM_Score_Raw_BH_q"] < 0.05) & (~unb_df["Is_Clock_Gene"]) & (unb_df["Direction_Consistent"])]["Gene_ID"]))
t1_gids = [sym_to_mac_gid[s] for s in sorted(cand_df[cand_df["Confidence_Tier"] == "Tier1_Robust_MultiControl"]["TA_DEG"].unique()) if s in sym_to_mac_gid]
t12_gids = [sym_to_mac_gid[s] for s in sorted(cand_df[cand_df["Confidence_Tier"].isin(["Tier1_Robust_MultiControl", "Tier2_FDR_Coupled_LOO_Stable"])]["TA_DEG"].unique()) if s in sym_to_mac_gid]

CANON_AXES = {
    "Axis1_IGF_PI3K_Autophagy": ["Insr", "Pik3ca", "Gabarapl1", "Bnip3", "Ulk1", "Ube2h", "Hspa1a", "Klhl24", "Pdcd4", "Tnfrsf12a", "Amd1", "Arid5b"],
    "Axis2_DLK1_Notch_Myogenesis": ["Rbpj", "Myod1", "Hey2", "Maml1", "Myf5", "Vamp4", "Hyal2", "Traf6", "Pnisr"],
    "Axis3_GDF10_BMP_SMAD": ["Rgmb", "Smad3", "Smad4", "Bmpr1a", "Bmpr2", "Acvr2a", "Smad5", "Lmnb1"],
    "Axis4_POSTN_DKK3_WNT_ECM": ["Col6a6", "Pln", "Sept4", "Grb10", "Psd3", "Lrp5", "Axin2", "Sfrp2", "Yap1", "Itgb5", "Rcan1"],
}
all_canon_gids = [sym_to_mac_gid[s] for s in sorted({g for gl in CANON_AXES.values() for g in gl}) if s in sym_to_mac_gid]

def eval_set(mac_ref: pd.DataFrame, gids: list[int], lfc_s: pd.Series, rc_max: pd.Series) -> dict:
    ok = [g for g in gids if (g in mac_ref.index) and (g in lfc_s.index) and (rc_max.loc[g] >= 10) and np.isfinite(mac_ref.loc[g, "log2FoldChange"])]
    if len(ok) < 5:
        return {"N": len(ok), "rho": np.nan, "p": np.nan, "SignPct": np.nan, "Binom_p": np.nan, "Slope": np.nan, "MeanDir": np.nan}
    x = mac_ref.loc[ok, "log2FoldChange"].to_numpy(float)
    y = lfc_s.loc[ok].to_numpy(float)
    rho, p = stats.spearmanr(x, y)
    nz = np.abs(y) > 1e-6
    n_ag = int(np.sum((np.sign(x) == np.sign(y)) & nz))
    n_nz = int(nz.sum())
    bp = float(stats.binomtest(n_ag, max(n_nz, 1), 0.5, alternative="greater").pvalue) if n_nz > 0 else np.nan
    slope = float(np.sum(x * y) / max(np.sum(x * x), 1e-9))
    mdir = float(np.mean(np.sign(x) * y))
    return {"N": len(ok), "rho": round(float(rho), 4), "p": float(p), "SignPct": round(100.0 * n_ag / max(n_nz, 1), 1),
            "Binom_p": bp, "Slope": round(slope, 3), "MeanDir": round(mdir, 3)}

print("\n=== 2. CHECK CORRELATION OF b_sol (#25-#30 PURE BATCH) WITH MACROGEN TA DEGS ===")
ok_b = [g for g in sig_noclk.index if g in b_sol.index]
print(f"Corr(b_sol, Mac_TA_OVXE_lfc) on {len(ok_b)} TA DEGs: rho = {stats.spearmanr(b_sol.loc[ok_b], sig_noclk.loc[ok_b, 'log2FoldChange'])[0]:+.4f} (NOTE: positive because high-mt/batch partially overlaps!)")

# Evaluate ALL sets on RAW Nuclear-PC DESeq2 (4 clean + Gastroc raw + 1-DOF BAdj Gastroc + 1-DOF SensAdj EDL) AND Zero-Batch OVXE vs OVXC!
COLS_EVAL = ["Soleus", "EDL", "EDL_SensAdj", "TA", "Femoral", "Gastroc", "Gastroc_BAdj"]
sets_spec = [
    ("01_All_TA_DEGs_NoClk", list(sig_noclk.index)),
    ("02_TA_2Fold_DEGs_NoClk", list(sig2f_noclk.index)),
    ("03_BM_SecretomeScore_FDR05", bm_fdr05_gids),
    ("04_Tier1_17_BoneTA_Core", t1_gids),
    ("05_Tier1_2_BoneTA_Coupled", t12_gids),
    ("06_FourCanonical_Axes_40g", all_canon_gids),
]

rep_rows = []
for sname, gids in sets_spec:
    for col in COLS_EVAL:
        base_m = col.split("_")[0]
        rc_max = nuc[[f"OVXE_399_{base_m}", f"SC_390_{base_m}"]].max(axis=1)
        res = eval_set(mac_oe, gids, lfc_oe_sc[col], rc_max)
        rep_rows.append({"Gene_Set": sname, "Contrast": "OVXE_vs_SC", "Muscle_Col": col, **res})
    for m in MUSCLES:
        rc_max_ev = nuc[[f"OVXE_399_{m}", f"OVXC_401_{m}"]].max(axis=1)
        res_ev = eval_set(mac_ev, gids, lfc_oe_oc[m], rc_max_ev)
        rep_rows.append({"Gene_Set": sname, "Contrast": "OVXE_vs_OVXC_ZeroBatch", "Muscle_Col": m, **res_ev})
        rc_max_oc = nuc[[f"OVXC_401_{m}", f"SC_390_{m}"]].max(axis=1)
        res_oc = eval_set(mac_oc, gids, lfc_oc_sc[m], rc_max_oc)
        rep_rows.append({"Gene_Set": sname, "Contrast": "OVXC_vs_SC", "Muscle_Col": m, **res_oc})

rep_df = pd.DataFrame(rep_rows)
rep_df.to_csv(TAB_DIR / "10_Definitive_NucDESeq2_BoneTA_Reproduction_5Muscles.csv", index=False)

for sname in ["01_All_TA_DEGs_NoClk", "02_TA_2Fold_DEGs_NoClk", "03_BM_SecretomeScore_FDR05", "04_Tier1_17_BoneTA_Core", "06_FourCanonical_Axes_40g"]:
    print(f"\n--- {sname} (OVXE vs SC, Per-Muscle Nuclear-PC DESeq2 + 1-DOF Out-of-Sample Batch Check) ---")
    print(rep_df[(rep_df["Gene_Set"] == sname) & (rep_df["Contrast"] == "OVXE_vs_SC")][["Muscle_Col", "N", "rho", "p", "SignPct", "Binom_p", "Slope", "MeanDir"]].to_string(index=False))

print("\n=== 3. ZERO-BATCH SAME-RUN402 VALIDATION (OVXE vs OVXC, ALL 5 MUSCLES RAW NUCLEAR-PC DESEQ2) ===")
for sname in ["01_All_TA_DEGs_NoClk", "03_BM_SecretomeScore_FDR05", "04_Tier1_17_BoneTA_Core", "06_FourCanonical_Axes_40g"]:
    print(f"\n--- {sname} (OVXE vs OVXC, Zero-Batch, Same Run 402) ---")
    print(rep_df[(rep_df["Gene_Set"] == sname) & (rep_df["Contrast"] == "OVXE_vs_OVXC_ZeroBatch")][["Muscle_Col", "N", "rho", "p", "SignPct", "Binom_p", "Slope", "MeanDir"]].to_string(index=False))

# 4. Per-Axis 4 Canonical Bone-Secretome Axes (Per-Muscle Nuclear-PC DESeq2!)
ax_rows = []
for ax_name, genes in CANON_AXES.items():
    gids = [sym_to_mac_gid[g] for g in genes if g in sym_to_mac_gid and sym_to_mac_gid[g] in lfc_oe_sc.index]
    x = mac_oe.loc[gids, "log2FoldChange"].to_numpy(float)
    sgn = np.sign(x)
    rec = {"Axis": ax_name, "N": len(gids), "Mac_TA_Dir": round(float(np.mean(sgn * x)), 3)}
    for col in COLS_EVAL:
        y = lfc_oe_sc.loc[gids, col].to_numpy(float)
        rec[f"{col}_Dir"] = round(float(np.mean(sgn * y)), 3)
        rec[f"{col}_SignPct"] = round(100.0 * np.mean((sgn * y) > 0), 1)
    for m in MUSCLES:
        y_ev = lfc_oe_oc.loc[gids, m].to_numpy(float)
        y_oc = lfc_oc_sc.loc[gids, m].to_numpy(float)
        rec[f"{m}_OEOC_Dir"] = round(float(np.mean(sgn * y_ev)), 3)
        rec[f"{m}_OEOC_SignPct"] = round(100.0 * np.mean((sgn * y_ev) > 0), 1)
        rec[f"{m}_OCSC_Dir"] = round(float(np.mean(sgn * y_oc)), 3)
    ax_rows.append(rec)
ax_clean = pd.DataFrame(ax_rows)
ax_clean.to_csv(TAB_DIR / "11_Definitive_FourCanonical_Axes_NucDESeq2_5Muscles.csv", index=False)

print("\n=== 4. 4 CANONICAL BONE-SECRETOME AXES (NUCLEAR-PC DESEQ2: OVXE vs SC) ===")
print(ax_clean[["Axis", "N", "Mac_TA_Dir"] + [f"{c}_Dir" for c in COLS_EVAL]].to_string(index=False))
print("\n-- Sign Agreement (%) on 4 Canonical Axes (OVXE vs SC) --")
print(ax_clean[["Axis"] + [f"{c}_SignPct" for c in COLS_EVAL]].to_string(index=False))
print("\n-- Zero-Batch OVXE vs OVXC (Same Run 402) on 4 Canonical Axes --")
print(ax_clean[["Axis"] + [f"{m}_OEOC_Dir" for m in MUSCLES] + [f"{m}_OEOC_SignPct" for m in MUSCLES]].to_string(index=False))
print("\n-- 1st Hit OVXC vs SC (Nuc-DESeq2) on 4 Canonical Axes --")
print(ax_clean[["Axis"] + [f"{m}_OCSC_Dir" for m in MUSCLES]].to_string(index=False))

# 5. 16 Biological Modules under CLEAN Nuclear-PC DESeq2 (NO over-subtraction!)
best_gid = nuc[sids15].mean(axis=1).groupby(nuc["Gene_Symbol"]).idxmax()
sym_oesc = lfc_oe_sc.loc[best_gid.values].set_index(best_gid.index)
sym_ocsc = lfc_oc_sc.loc[best_gid.values].set_index(best_gid.index)
sym_oeoc = lfc_oe_oc.loc[best_gid.values].set_index(best_gid.index)
sym_rc_mean = nuc.loc[best_gid.values, sids15].mean(axis=1).set_axis(best_gid.index)
sym_mac_oe = mac_oe.reindex(best_gid.values)["log2FoldChange"].set_axis(best_gid.index)
sym_mac_oc = mac_oc.reindex(best_gid.values)["log2FoldChange"].set_axis(best_gid.index)
sym_mac_ev = mac_ev.reindex(best_gid.values)["log2FoldChange"].set_axis(best_gid.index)

MODULES = {
    "01_Atrogenes_Ubiquitin": ["Fbxo32", "Trim63", "Foxo1", "Foxo3", "Ubb", "Ubc", "Ube2b", "Ube2h", "Psma1", "Psmb5", "Ctsl", "Gadd45a", "Cdkn1a", "Ddit4"],
    "02_Autophagy_Mitophagy": ["Bnip3", "Bnip3l", "Gabarapl1", "Ulk1", "Ulk2", "Map1lc3b", "Sqstm1", "Becn1", "Atg5", "Atg7", "Pink1", "Prkn"],
    "03_IGF_Insulin_PI3K_Anabolic": ["Insr", "Igf1r", "Irs1", "Irs2", "Pik3ca", "Pik3r1", "Akt1", "Akt2", "Mtor", "Rptor", "Rps6kb1", "Eif4ebp1", "Eif4ebp2"],
    "04_Translation_Ribosome": ["Rpl3", "Rpl4", "Rpl5", "Rpl7", "Rpl8", "Rpl10", "Rpl11", "Rpl13", "Rpl18", "Rpl23", "Rps2", "Rps3", "Rps4x", "Rps6", "Rps8", "Rps11", "Eef1a1", "Eef2", "Eif3e", "Eif4a1", "Eif4g1"],
    "05_Myogenesis_Notch_Regen": ["Myod1", "Myf5", "Myog", "Pax7", "Rbpj", "Notch1", "Notch2", "Notch3", "Hey1", "Hey2", "Maml1", "Mef2a", "Mef2c"],
    "06_BMP_SMAD_AntiAtrophy": ["Bmpr1a", "Bmpr2", "Acvr2a", "Rgmb", "Smad1", "Smad3", "Smad4", "Smad5", "Id1", "Id2", "Id3"],
    "07_WNT_Hippo_Signaling": ["Lrp5", "Lrp6", "Axin2", "Ctnnb1", "Fzd1", "Fzd4", "Yap1", "Wwtr1", "Tead1", "Sfrp2", "Dkk3"],
    "08_ECM_Collagen_Fibrosis": ["Col1a1", "Col1a2", "Col3a1", "Col4a1", "Col5a1", "Col6a1", "Col6a2", "Col6a6", "Fn1", "Postn", "Lox", "Mmp2", "Timp1", "Timp2", "Ccn2", "Tgfb1"],
    "09_OXPHOS_Mitochondria": ["Ppargc1a", "Esrra", "Ndufs1", "Ndufv1", "Sdha", "Sdhb", "Uqcrc1", "Uqcrc2", "Cox4i1", "Cox5a", "Atp5f1a", "Atp5f1b", "Cs", "Cpt1b", "Acadm", "Hadha"],
    "10_Glycolysis_FastMetab": ["Hk2", "Pfkm", "Aldoa", "Gapdh", "Pgk1", "Pgam2", "Eno3", "Pkm", "Ldha", "Pygm", "Phka1", "Slc2a4"],
    "11_Slow_Oxidative_Contractile": ["Myh7", "Tnni1", "Tnnc1", "Tnnt1", "Atp2a2", "Myl2", "Myl3", "Mb", "Myoz2", "Csrp3"],
    "12_Fast_Glycolytic_Contractile": ["Myh4", "Myh1", "Tnni2", "Tnnc2", "Tnnt3", "Atp2a1", "Pvalb", "Actn3", "Myoz1", "Mylpf"],
    "13_Complement_Coagulation": ["C1qa", "C1qb", "C1qc", "C1s", "C1r", "C2", "C3", "C4a", "Cfb", "Cfh", "Serping1", "F3", "Procr"],
    "14_TLR_Innate_Inflammation": ["Tlr2", "Tlr4", "Myd88", "Nfkb1", "Nfkbia", "Rela", "Irak1", "Traf6", "Stat3", "Il6st", "Tnfrsf1a", "Tnfrsf12a", "Cd14", "Cd68"],
    "15_Estrogen_NR_Metabolic": ["Esr1", "Esrra", "Nr4a1", "Nr4a2", "Nr4a3", "Nr3c1", "Ppara", "Ppard", "Pparg", "Srebf1", "Fasn", "Scd", "Lpl", "Cd36"],
    "16_Vascular_Endothelial": ["Pecam1", "Cdh5", "Kdr", "Flt1", "Vegfa", "Vegfb", "Nos3", "Vwf", "Tek", "Angpt1", "Angpt2", "Eng"],
}

mod_rows = []
for mname, glist in MODULES.items():
    gs = [g for g in glist if (g in sym_oesc.index) and (sym_rc_mean.loc[g] >= 5)]
    rec = {"Module": mname, "N": len(gs), "Mac_TA_OESC": round(float(sym_mac_oe.loc[gs].mean()), 3),
           "Mac_TA_OEOC": round(float(sym_mac_ev.loc[gs].mean()), 3)}
    for col in COLS_EVAL:
        rec[f"{col}_OESC"] = round(float(sym_oesc.loc[gs, col].mean()), 3)
    for m in MUSCLES:
        rec[f"{m}_OCSC"] = round(float(sym_ocsc.loc[gs, m].mean()), 3)
        rec[f"{m}_OEOC"] = round(float(sym_oeoc.loc[gs, m].mean()), 3)
    mod_rows.append(rec)

mod_clean = pd.DataFrame(mod_rows)
mod_clean.to_csv(TAB_DIR / "12_Definitive_16Modules_NucDESeq2_5Muscles.csv", index=False)

print("\n=== 5. 16 BIOLOGICAL MODULES (CLEAN NUCLEAR-PC DESEQ2: OVXE vs SC) ===")
print(mod_clean[["Module", "N", "Mac_TA_OESC"] + [f"{c}_OESC" for c in COLS_EVAL]].to_string(index=False))

print("\n=== 6. 16 BIOLOGICAL MODULES (ZERO-BATCH SAME-RUN402: OVXE vs OVXC) ===")
print(mod_clean[["Module", "Mac_TA_OEOC"] + [f"{m}_OEOC" for m in MUSCLES]].to_string(index=False))

# 6. Global Responsiveness & Trait Correlations (Fiber Type vs Bone Proximity vs Muscle Size)
expr_syms = [g for g in sym_oesc.index if (sym_rc_mean.loc[g] >= 20) and (g not in CLOCK_GENES)]
summary_rows = []
for m in MUSCLES:
    col_oe = "Gastroc_BAdj" if m == "Gastroc" else m
    v_oesc_raw = sym_oesc.loc[expr_syms, m]
    v_oesc_adj = sym_oesc.loc[expr_syms, col_oe]
    v_ocsc_raw = sym_ocsc.loc[expr_syms, m]
    v_oeoc_raw = sym_oeoc.loc[expr_syms, m]

    r_all_raw = rep_df[(rep_df["Gene_Set"] == "01_All_TA_DEGs_NoClk") & (rep_df["Contrast"] == "OVXE_vs_SC") & (rep_df["Muscle_Col"] == m)].iloc[0]
    r_all_adj = rep_df[(rep_df["Gene_Set"] == "01_All_TA_DEGs_NoClk") & (rep_df["Contrast"] == "OVXE_vs_SC") & (rep_df["Muscle_Col"] == col_oe)].iloc[0]
    r_2f_adj  = rep_df[(rep_df["Gene_Set"] == "02_TA_2Fold_DEGs_NoClk") & (rep_df["Contrast"] == "OVXE_vs_SC") & (rep_df["Muscle_Col"] == col_oe)].iloc[0]
    r_4ax_adj = rep_df[(rep_df["Gene_Set"] == "06_FourCanonical_Axes_40g") & (rep_df["Contrast"] == "OVXE_vs_SC") & (rep_df["Muscle_Col"] == col_oe)].iloc[0]
    r_t1_adj  = rep_df[(rep_df["Gene_Set"] == "04_Tier1_17_BoneTA_Core") & (rep_df["Contrast"] == "OVXE_vs_SC") & (rep_df["Muscle_Col"] == col_oe)].iloc[0]
    r_ev_bm   = rep_df[(rep_df["Gene_Set"] == "03_BM_SecretomeScore_FDR05") & (rep_df["Contrast"] == "OVXE_vs_OVXC_ZeroBatch") & (rep_df["Muscle_Col"] == m)].iloc[0]
    r_ev_4ax  = rep_df[(rep_df["Gene_Set"] == "06_FourCanonical_Axes_40g") & (rep_df["Contrast"] == "OVXE_vs_OVXC_ZeroBatch") & (rep_df["Muscle_Col"] == m)].iloc[0]

    # Pull key module shifts
    m_idx = mod_clean.set_index("Module")
    summary_rows.append({
        "Muscle": m,
        "Raw_OESC_N2F": int((v_oesc_raw.abs() >= 1.0).sum()),
        "Clean_OESC_N2F": int((v_oesc_adj.abs() >= 1.0).sum()),
        "Clean_OESC_RMS": round(float(np.sqrt(np.mean(v_oesc_adj ** 2))), 4),
        "OCSC_N2F": int((v_ocsc_raw.abs() >= 1.0).sum()),
        "OEOC_N2F_ZeroBatch": int((v_oeoc_raw.abs() >= 1.0).sum()),
        "OEOC_RMS_ZeroBatch": round(float(np.sqrt(np.mean(v_oeoc_raw ** 2))), 4),
        "Repro_All931_Raw_rho": r_all_raw["rho"],
        "Repro_All931_Clean_rho": r_all_adj["rho"],
        "Repro_All931_Clean_SignPct": r_all_adj["SignPct"],
        "Repro_2Fold_Clean_rho": r_2f_adj["rho"],
        "Repro_2Fold_Clean_SignPct": r_2f_adj["SignPct"],
        "Repro_Tier1_Clean_SignPct": r_t1_adj["SignPct"],
        "Repro_Tier1_Clean_MeanDir": r_t1_adj["MeanDir"],
        "Repro_4CanonAxes_Clean_SignPct": r_4ax_adj["SignPct"],
        "Repro_4CanonAxes_Clean_MeanDir": r_4ax_adj["MeanDir"],
        "ZeroBatch_OEOC_BMScore_rho": r_ev_bm["rho"],
        "ZeroBatch_OEOC_BMScore_SignPct": r_ev_bm["SignPct"],
        "ZeroBatch_OEOC_4Canon_SignPct": r_ev_4ax["SignPct"],
        "ZeroBatch_OEOC_4Canon_MeanDir": r_ev_4ax["MeanDir"],
        "Mod_SlowContractile_OESC": m_idx.loc["11_Slow_Oxidative_Contractile", f"{col_oe}_OESC"],
        "Mod_FastContractile_OESC": m_idx.loc["12_Fast_Glycolytic_Contractile", f"{col_oe}_OESC"],
        "Mod_ECM_Fibrosis_OESC": m_idx.loc["08_ECM_Collagen_Fibrosis", f"{col_oe}_OESC"],
        "Mod_Complement_OESC": m_idx.loc["13_Complement_Coagulation", f"{col_oe}_OESC"],
        "Mod_IGF_PI3K_OESC": m_idx.loc["03_IGF_Insulin_PI3K_Anabolic", f"{col_oe}_OESC"],
        "Mod_Autophagy_OESC": m_idx.loc["02_Autophagy_Mitophagy", f"{col_oe}_OESC"],
        "Mod_BMP_SMAD_OESC": m_idx.loc["06_BMP_SMAD_AntiAtrophy", f"{col_oe}_OESC"],
        "Mod_ECM_Fibrosis_OEOC": m_idx.loc["08_ECM_Collagen_Fibrosis", f"{m}_OEOC"],
        "Mod_Complement_OEOC": m_idx.loc["13_Complement_Coagulation", f"{m}_OEOC"],
        "Mod_FastContractile_OEOC": m_idx.loc["12_Fast_Glycolytic_Contractile", f"{m}_OEOC"],
    })

master5 = base_df.merge(pd.DataFrame(summary_rows), on="Muscle")
master5["log10_Mass_mg"] = np.log10(master5["Est_Mass_mg"])
master5.to_csv(TAB_DIR / "13_Definitive_FiveMuscle_Traits_vs_BoneAxis_Master.csv", index=False)

# 7. Compute Trait-to-Response Spearman & Pearson Matrix (5 Muscles: Fiber, Proximity, Size, Baseline Receptors!)
trait_cols = [
    ("White_minus_Red_Index", "White/Fast Fiber Index"),
    ("Myh4_TypeIIb_Pct", "Type IIb (Myh4%)"),
    ("Bone_Prox_Rank", "Bone Proximity Rank (1-3)"),
    ("Direct_Periosteal_Shaft", "Direct Periosteal Shaft (TA/Fem)"),
    ("log10_Mass_mg", "Muscle Size (log10 mg)"),
    ("Vascular_Endoth_l2CPM", "Baseline Vascularity"),
    ("Base_Insr", "Baseline Insr"),
    ("Base_Bmpr1a", "Baseline Bmpr1a"),
    ("Base_Esr1", "Baseline Esr1"),
]
outcome_cols = [
    ("Clean_OESC_RMS", "Global OVXE/SC Magnitude (RMS)"),
    ("OEOC_RMS_ZeroBatch", "2nd-Hit OVXE/OVXC Magnitude (RMS)"),
    ("Repro_All931_Clean_rho", "Macrogen 931-DEG Repro (rho)"),
    ("Repro_4CanonAxes_Clean_MeanDir", "4-Axis Bone-TA Dir (OVXE/SC)"),
    ("ZeroBatch_OEOC_BMScore_rho", "Zero-Batch BM-Coupled Repro (OE/OC)"),
    ("ZeroBatch_OEOC_4Canon_MeanDir", "Zero-Batch 4-Axis Dir (OE/OC)"),
    ("Mod_ECM_Fibrosis_OESC", "ECM/Fibrosis Shift (OVXE/SC)"),
    ("Mod_ECM_Fibrosis_OEOC", "ECM/Fibrosis Shift (OE/OC)"),
    ("Mod_Complement_OEOC", "Complement Shift (OE/OC)"),
    ("Mod_FastContractile_OESC", "Fast-Fiber Shift (OVXE/SC)"),
    ("Mod_SlowContractile_OESC", "Slow-Fiber Shift (OVXE/SC)"),
]

corr_rows = []
for tc, tlbl in trait_cols:
    rec = {"Trait": tlbl}
    x = master5[tc].to_numpy(float)
    for oc, olbl in outcome_cols:
        y = master5[oc].to_numpy(float)
        r_s, _ = stats.spearmanr(x, y)
        r_p, _ = stats.pearsonr(x, y)
        rec[olbl] = round(float(r_s), 3)
    corr_rows.append(rec)
corr_mat = pd.DataFrame(corr_rows)
corr_mat.to_csv(TAB_DIR / "14_Trait_vs_Response_Spearman_Matrix_5Muscles.csv", index=False)

print("\n=== 7. DEFINITIVE MASTER SUMMARY (5 MUSCLES) ===")
print(master5[[
    "Muscle", "Est_Mass_mg", "Bone_Prox_Rank", "Myh7_TypeI_Pct", "Myh4_TypeIIb_Pct",
    "Clean_OESC_N2F", "OEOC_N2F_ZeroBatch", "OEOC_RMS_ZeroBatch",
    "Repro_All931_Clean_rho", "Repro_4CanonAxes_Clean_SignPct", "Repro_4CanonAxes_Clean_MeanDir",
    "ZeroBatch_OEOC_BMScore_rho", "ZeroBatch_OEOC_4Canon_SignPct", "ZeroBatch_OEOC_4Canon_MeanDir"
]].round(3).to_string(index=False))

print("\n=== 8. TRAIT vs RESPONSE SPEARMAN MATRIX (Across n=5 Muscles — Exploratory/Descriptive!) ===")
print(corr_mat.to_string(index=False))

# Also save clean gene-by-gene 4 canonical axes table (Per-Muscle Nuclear-PC DESeq2 + Gastroc BAdj + Zero-Batch OE/OC)
g_rows = []
for ax_name, genes in CANON_AXES.items():
    for g in genes:
        if g not in sym_oesc.index:
            continue
        rec = {"Axis": ax_name, "Gene_Symbol": g, "Mac_TA_OESC": round(float(sym_mac_oe.loc[g]), 3),
               "Mac_TA_OEOC": round(float(sym_mac_ev.loc[g]), 3)}
        for col in COLS_EVAL:
            rec[f"{col}_OESC"] = round(float(sym_oesc.loc[g, col]), 3)
        for m in MUSCLES:
            rec[f"{m}_OEOC"] = round(float(sym_oeoc.loc[g, m]), 3)
        g_rows.append(rec)
pd.DataFrame(g_rows).to_csv(TAB_DIR / "15_Definitive_4CanonicalAxes_GeneByGene_NucDESeq2.csv", index=False)
print("\nSaved definitive tables 10-15 to:", TAB_DIR)
