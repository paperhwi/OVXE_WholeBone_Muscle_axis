# -*- coding: utf-8 -*-
"""
03_adipose_stress_sensors_and_muscle_secretome_benchmark.py
Pillars 1B, 3 & 4:
  - Pillar 1B: Curated Metabolic-Stress Sensors, Transporters & Injury Pathways across:
      (a) Muscle Kynurenine-Clearance (PGC1a -> KAT1/2/3/GOT2), Carnitine/OCTN2/FAO, Ceramide, BCAA enzymes (Mac TA + 5 R21 muscles)
      (b) Adipose Depots (Mac vWAT n=8 primary + n=9 sens, R21 iWAT OVXE/SC & OE/OC, R21 BAT OVXE/SC)
      (c) Strict Camera VIF (Wu & Smyth 2012) pathway tests on vWAT n=8 (and n=9)
  - Pillar 3: Unbiased Muscle Secretome (Myokines) Discovery in Mac TA (n=3/grp) with 4-Organ TPM Specificity Audit
      (TA vs vWAT vs Whole-Bone vs Liver) and 5-Muscle expression profile.
  - Pillar 4: Direction-Aware NicheNet + Strict Camera VIF Benchmark comparing
      Muscle (TA) Myokines vs Whole-Bone (Canonical-33) vs Liver (Hepatokines) on vWAT (n=8), R21 iWAT, and R21 BAT!
"""
from __future__ import annotations

import warnings
warnings.filterwarnings("ignore")

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

BASE = Path(r"D:\HN00222960")
OUT_DIR = BASE / "outputs" / "Muscle_Serum_Adipose_Axis_DeepAnalysis_2026-12-09"
TAB_DIR = OUT_DIR / "tables"

RANKS_DIR = BASE / "outputs" / "OVX_Aging_Senescence_2026-10-21" / "ranks"
FAT_DIR   = BASE / "outputs" / "Fat_Rerun_and_Marrow_PC1_Model_2026-10-28"
R21_DIR   = BASE / "outputs" / "R21FNQ0722_40Tissue_Alignment_Quant_SNP_2026-12-01"
RES_DIR   = BASE / "outputs" / "BM_Secretory_Factors_Link_2026-10-28" / "resources"
UNI_TAB   = BASE / "outputs" / "PPTX_3Paragraph_Final_Unified_2026-11-19" / "tables"
TPM_PATH  = BASE / "outputs" / "BM_Secretome_Reanalysis_2026-10-28" / "inputs" / "All48_TPM.csv.gz"
GA_PATH   = BASE / "outputs" / "DryLab_Complete_2026-11-18" / "de_qc" / "inputs" / "gene_annotation.csv"
META48_P  = BASE / "outputs" / "DryLab_Complete_2026-11-18" / "de_qc" / "metadata" / "all48_metadata.csv"
LIV_HEP   = BASE / "outputs" / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04" / "tables" / "03a_Unbiased_OVXE_Liver_Hepatokines_KW0964.csv"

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

def camera_vif_test(expr_mat: pd.DataFrame, group_labels: np.ndarray, target_ids: list[int], stat_series: pd.Series) -> tuple[float, float, float, float, int]:
    """Wu & Smyth (2012) Camera-style inter-gene correlation VIF adjustment."""
    common = [g for g in target_ids if g in expr_mat.index and g in stat_series.index and np.isfinite(stat_series.loc[g])]
    m = len(common)
    if m < 5:
        return np.nan, np.nan, np.nan, np.nan, m
    Y = expr_mat.loc[common].to_numpy(dtype=float)
    X = pd.get_dummies(group_labels, drop_first=False, dtype=float).to_numpy()
    df_res = Y.shape[1] - X.shape[1]
    P = X @ np.linalg.pinv(X)
    R = Y - Y @ P.T
    norms = np.linalg.norm(R, axis=1, keepdims=True)
    valid = norms[:, 0] > 1e-10
    R = R[valid] / norms[valid]
    mv = R.shape[0]
    if mv < 4:
        return np.nan, np.nan, np.nan, np.nan, m
    sum_corr = float(np.sum(np.sum(R, axis=0) ** 2) - mv)
    rho_bar = sum_corr / (mv * (mv - 1))
    vif = 1.0 + (mv - 1.0) * max(rho_bar, 0.0)

    s_in = stat_series.loc[common].to_numpy(dtype=float)
    bg_mask = (~stat_series.index.isin(common)) & np.isfinite(stat_series.to_numpy(dtype=float))
    s_out = stat_series.loc[bg_mask].to_numpy(dtype=float)
    m1, m2 = len(s_in), len(s_out)
    delta = float(np.mean(s_in) - np.mean(s_out))
    s_pool2 = ((m1 - 1) * np.var(s_in, ddof=1) + (m2 - 1) * np.var(s_out, ddof=1)) / (m1 + m2 - 2)
    se_cam = np.sqrt(s_pool2 * (vif / m1 + 1.0 / m2))
    t_cam = delta / max(se_cam, 1e-12)
    p_cam = float(2.0 * stats.t.sf(abs(t_cam), df=max(df_res, 1)))
    return rho_bar, vif, t_cam, p_cam, m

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
# 1. Load Expression Tables, Gene Annotation, TPMs, and Clean R21 Profiles
# ------------------------------------------------------------------------------
ga = pd.read_csv(GA_PATH).set_index("Gene_ID")
gid_to_sym = ga["Gene_Symbol"].astype(str).to_dict()
sym_to_gids = ga.groupby("Gene_Symbol").groups

meta48 = pd.read_csv(META48_P)
tpm48 = pd.read_csv(TPM_PATH).set_index("Gene_ID")
# Check TPM column names
print("TPM48 shape:", tpm48.shape, "sample cols[:6]:", list(tpm48.columns[:6]))

# Clean vWAT n=8 and n=9 DESeq2 fits from Step 1
vwat8_all = pd.read_csv(TAB_DIR / "01_DESeq2_edgeR_vWAT_clean_n8.csv.gz")
vwat9_all = pd.read_csv(TAB_DIR / "01_DESeq2_edgeR_vWAT_n9_sens.csv.gz")
vwat8_oe  = vwat8_all[vwat8_all["contrast"] == "OVXE_vs_SC"].set_index("Gene_ID")
vwat8_oc  = vwat8_all[vwat8_all["contrast"] == "OVXC_vs_SC"].set_index("Gene_ID")
vwat8_ev  = vwat8_all[vwat8_all["contrast"] == "OVXE_vs_OVXC"].set_index("Gene_ID")
vwat8_int = vwat8_all[vwat8_all["contrast"] == "Interaction"].set_index("Gene_ID")
vwat9_oe  = vwat9_all[vwat9_all["contrast"] == "OVXE_vs_SC"].set_index("Gene_ID")

vwat8_nl2 = pd.read_csv(TAB_DIR / "01_NormLog2_vWAT_clean_n8.csv", index_col=0)
vwat8_nl2.index = vwat8_nl2.index.astype(int)
vwat8_grps = meta48.set_index("sample").loc[vwat8_nl2.columns, "group"].to_numpy()

# Macrogen TA, Bone (muscle-adj), Liver DESeq2
ta_oe  = pd.read_csv(RANKS_DIR / "TA_muscle__OVXE_vs_SC__all_genes.csv").set_index("Gene_ID")
ta_oc  = pd.read_csv(RANKS_DIR / "TA_muscle__OVXC_vs_SC__all_genes.csv").set_index("Gene_ID")
ta_ev  = pd.read_csv(RANKS_DIR / "TA_muscle__OVXE_vs_OVXC__all_genes.csv").set_index("Gene_ID")
ta_int = pd.read_csv(RANKS_DIR / "TA_muscle__Interaction__all_genes.csv").set_index("Gene_ID")
bm_all = pd.read_csv(FAT_DIR / "fit_bm_muscle.csv.gz")
bm_oe  = bm_all[bm_all["contrast"] == "OVXE_vs_SC"].set_index("Gene_ID")
liv_oe = pd.read_csv(RANKS_DIR / "Liver__OVXE_vs_SC__all_genes.csv").set_index("Gene_ID")

# R21FNQ0722 Clean Nuclear-PC DESeq2 (5 muscles + iWAT + BAT)
rc_r21 = pd.read_csv(R21_DIR / "quantification" / "R21FNQ0722_40samples_Raw_Counts.tsv", sep="\t")
nuc = rc_r21[(rc_r21["GTF_Chrom"] != "chrM") & (rc_r21["gene_biotype"] == "protein_coding")].set_index("Gene_ID")

r21_sets = {
    "iWAT": ["SC_390_iWAT", "OVXC_401_iWAT", "OVXE_399_iWAT"],
    "BAT":  ["SC_390_BAT", "OVXE_399_BAT"],
    "Soleus":  ["SC_390_Soleus", "OVXC_401_Soleus", "OVXE_399_Soleus"],
    "EDL":     ["SC_390_EDL", "OVXC_401_EDL", "OVXE_399_EDL"],
    "TA":      ["SC_390_TA", "OVXC_401_TA", "OVXE_399_TA"],
    "Femoral": ["SC_390_Femoral", "OVXC_401_Femoral", "OVXE_399_Femoral"],
    "Gastroc": ["SC_390_Gastroc", "OVXC_401_Gastroc", "OVXE_399_Gastroc"],
}
r21_l2 = {t: np.log2(deseq_norm_df(nuc[c]) + 1.0) for t, c in r21_sets.items()}
r21_lfc = pd.DataFrame({
    "R21_iWAT_OESC":    r21_l2["iWAT"]["OVXE_399_iWAT"] - r21_l2["iWAT"]["SC_390_iWAT"],
    "R21_iWAT_OEOC":    r21_l2["iWAT"]["OVXE_399_iWAT"] - r21_l2["iWAT"]["OVXC_401_iWAT"],
    "R21_BAT_OESC":     r21_l2["BAT"]["OVXE_399_BAT"]   - r21_l2["BAT"]["SC_390_BAT"],
    "R21_Soleus_OESC":  r21_l2["Soleus"]["OVXE_399_Soleus"] - r21_l2["Soleus"]["SC_390_Soleus"],
    "R21_Soleus_OEOC":  r21_l2["Soleus"]["OVXE_399_Soleus"] - r21_l2["Soleus"]["OVXC_401_Soleus"],
    "R21_EDL_OESC":     r21_l2["EDL"]["OVXE_399_EDL"] - r21_l2["EDL"]["SC_390_EDL"],
    "R21_EDL_OEOC":     r21_l2["EDL"]["OVXE_399_EDL"] - r21_l2["EDL"]["OVXC_401_EDL"],
    "R21_TA_OESC":      r21_l2["TA"]["OVXE_399_TA"] - r21_l2["TA"]["SC_390_TA"],
    "R21_TA_OEOC":      r21_l2["TA"]["OVXE_399_TA"] - r21_l2["TA"]["OVXC_401_TA"],
    "R21_Femoral_OESC": r21_l2["Femoral"]["OVXE_399_Femoral"] - r21_l2["Femoral"]["SC_390_Femoral"],
    "R21_Femoral_OEOC": r21_l2["Femoral"]["OVXE_399_Femoral"] - r21_l2["Femoral"]["OVXC_401_Femoral"],
    "R21_Gastroc_OEOC": r21_l2["Gastroc"]["OVXE_399_Gastroc"] - r21_l2["Gastroc"]["OVXC_401_Gastroc"],
})

# Resolve best Gene_ID per Gene_Symbol (highest baseMean across Macrogen TA + vWAT)
def pick_gid(sym: str) -> int | None:
    if sym not in sym_to_gids:
        return None
    gids = list(sym_to_gids[sym])
    if len(gids) == 1:
        return int(gids[0])
    scores = []
    for g in gids:
        s1 = float(ta_oe.loc[g, "baseMean"]) if g in ta_oe.index else 0.0
        s2 = float(vwat8_oe.loc[g, "baseMean"]) if g in vwat8_oe.index else 0.0
        scores.append((s1 + s2, int(g)))
    return sorted(scores, reverse=True)[0][1]

# ------------------------------------------------------------------------------
# 2. PILLAR 1B: METABOLIC STRESS ENZYMES & SENSORS IN MUSCLE -> ADIPOSE + CAMERA VIF
# ------------------------------------------------------------------------------
STRESS_GENE_PANEL = [
    # 1. Kynurenine -> PGC1a-KAT clearance in muscle & AhR/GPR35/LAT1 in adipose
    ("1_Kynurenine_KAT_AhR_Axis", "Ppargc1a"), ("1_Kynurenine_KAT_AhR_Axis", "Kyat1"),
    ("1_Kynurenine_KAT_AhR_Axis", "Aadat"),    ("1_Kynurenine_KAT_AhR_Axis", "Kyat3"),
    ("1_Kynurenine_KAT_AhR_Axis", "Got2"),     ("1_Kynurenine_KAT_AhR_Axis", "Ido1"),
    ("1_Kynurenine_KAT_AhR_Axis", "Ido2"),     ("1_Kynurenine_KAT_AhR_Axis", "Tdo2"),
    ("1_Kynurenine_KAT_AhR_Axis", "Kmo"),      ("1_Kynurenine_KAT_AhR_Axis", "Kynu"),
    ("1_Kynurenine_KAT_AhR_Axis", "Haao"),     ("1_Kynurenine_KAT_AhR_Axis", "Slc7a5"),
    ("1_Kynurenine_KAT_AhR_Axis", "Slc7a8"),   ("1_Kynurenine_KAT_AhR_Axis", "Ahr"),
    ("1_Kynurenine_KAT_AhR_Axis", "Ahrr"),     ("1_Kynurenine_KAT_AhR_Axis", "Cyp1a1"),
    ("1_Kynurenine_KAT_AhR_Axis", "Cyp1b1"),   ("1_Kynurenine_KAT_AhR_Axis", "Gpr35"),
    # 2. Carnitine / OCTN2 / Incomplete FAO axis
    ("2_Carnitine_OCTN2_FAO", "Slc22a5"), ("2_Carnitine_OCTN2_FAO", "Slc22a4"),
    ("2_Carnitine_OCTN2_FAO", "Slc25a20"),("2_Carnitine_OCTN2_FAO", "Crat"),
    ("2_Carnitine_OCTN2_FAO", "Cpt1a"),   ("2_Carnitine_OCTN2_FAO", "Cpt1b"),
    ("2_Carnitine_OCTN2_FAO", "Cpt2"),    ("2_Carnitine_OCTN2_FAO", "Acadm"),
    ("2_Carnitine_OCTN2_FAO", "Acadl"),   ("2_Carnitine_OCTN2_FAO", "Acadvl"),
    ("2_Carnitine_OCTN2_FAO", "Hadha"),   ("2_Carnitine_OCTN2_FAO", "Hadhb"),
    ("2_Carnitine_OCTN2_FAO", "Ppara"),   ("2_Carnitine_OCTN2_FAO", "Ppard"),
    ("2_Carnitine_OCTN2_FAO", "Pparg"),   ("2_Carnitine_OCTN2_FAO", "Cd36"),
    ("2_Carnitine_OCTN2_FAO", "Slc27a1"), ("2_Carnitine_OCTN2_FAO", "Bbox1"),
    # 3. Ceramide / Sphingolipid / Lipotoxicity
    ("3_Ceramide_Sphingolipid", "Sptlc1"), ("3_Ceramide_Sphingolipid", "Sptlc2"),
    ("3_Ceramide_Sphingolipid", "Cers1"),  ("3_Ceramide_Sphingolipid", "Cers2"),
    ("3_Ceramide_Sphingolipid", "Cers5"),  ("3_Ceramide_Sphingolipid", "Cers6"),
    ("3_Ceramide_Sphingolipid", "Degs1"),  ("3_Ceramide_Sphingolipid", "Smpd1"),
    ("3_Ceramide_Sphingolipid", "Smpd2"),  ("3_Ceramide_Sphingolipid", "Smpd3"),
    ("3_Ceramide_Sphingolipid", "Asah1"),  ("3_Ceramide_Sphingolipid", "Ugcg"),
    ("3_Ceramide_Sphingolipid", "S1pr1"),  ("3_Ceramide_Sphingolipid", "S1pr3"),
    # 4. Metabolite GPCRs & Bile Acid / Succinate / Lactate / BCAA / Redox Sensors
    ("4_Metabolite_Sensors_BA_Suc_BCAA", "Sucnr1"), ("4_Metabolite_Sensors_BA_Suc_BCAA", "Hcar1"),
    ("4_Metabolite_Sensors_BA_Suc_BCAA", "Gpbar1"), ("4_Metabolite_Sensors_BA_Suc_BCAA", "Nr1h4"),
    ("4_Metabolite_Sensors_BA_Suc_BCAA", "Ffar2"),  ("4_Metabolite_Sensors_BA_Suc_BCAA", "Ffar4"),
    ("4_Metabolite_Sensors_BA_Suc_BCAA", "Gpr132"), ("4_Metabolite_Sensors_BA_Suc_BCAA", "Bcat2"),
    ("4_Metabolite_Sensors_BA_Suc_BCAA", "Bckdha"), ("4_Metabolite_Sensors_BA_Suc_BCAA", "Ppm1k"),
    ("4_Metabolite_Sensors_BA_Suc_BCAA", "Slc7a11"),("4_Metabolite_Sensors_BA_Suc_BCAA", "Gpx4"),
    ("4_Metabolite_Sensors_BA_Suc_BCAA", "Gatm"),   ("4_Metabolite_Sensors_BA_Suc_BCAA", "Gamt"),
    # 5. Adipose Inflammation, TLR/NFkB, ER Stress, Insulin, Fibrosis, Thermogenesis
    ("5_Adipose_Injury_Insulin_Thermo", "Tlr4"),    ("5_Adipose_Injury_Insulin_Thermo", "Tlr2"),
    ("5_Adipose_Injury_Insulin_Thermo", "Nfkb1"),   ("5_Adipose_Injury_Insulin_Thermo", "Rela"),
    ("5_Adipose_Injury_Insulin_Thermo", "Mapk8"),   ("5_Adipose_Injury_Insulin_Thermo", "Hspa5"),
    ("5_Adipose_Injury_Insulin_Thermo", "Ddit3"),   ("5_Adipose_Injury_Insulin_Thermo", "Xbp1"),
    ("5_Adipose_Injury_Insulin_Thermo", "Atf4"),    ("5_Adipose_Injury_Insulin_Thermo", "Insr"),
    ("5_Adipose_Injury_Insulin_Thermo", "Irs1"),    ("5_Adipose_Injury_Insulin_Thermo", "Irs2"),
    ("5_Adipose_Injury_Insulin_Thermo", "Slc2a4"),  ("5_Adipose_Injury_Insulin_Thermo", "Retn"),
    ("5_Adipose_Injury_Insulin_Thermo", "Adipoq"),  ("5_Adipose_Injury_Insulin_Thermo", "Lep"),
    ("5_Adipose_Injury_Insulin_Thermo", "Serpine1"),("5_Adipose_Injury_Insulin_Thermo", "Serpine2"),
    ("5_Adipose_Injury_Insulin_Thermo", "Mfap4"),   ("5_Adipose_Injury_Insulin_Thermo", "Ctgf"),
    ("5_Adipose_Injury_Insulin_Thermo", "Ucp1"),    ("5_Adipose_Injury_Insulin_Thermo", "Dio2"),
    ("5_Adipose_Injury_Insulin_Thermo", "Scd"),     ("5_Adipose_Injury_Insulin_Thermo", "Fasn"),
    ("5_Adipose_Injury_Insulin_Thermo", "Mrc1"),    ("5_Adipose_Injury_Insulin_Thermo", "Adgre1"),
]

ta_cols_tpm   = meta48[meta48["Tissue"] == "TA"]["sample"].tolist()
bm_cols_tpm   = meta48[meta48["Tissue"] == "Bone"]["sample"].tolist()
liv_cols_tpm  = meta48[meta48["Tissue"] == "Liver"]["sample"].tolist()
vwat_cols_tpm = list(vwat8_nl2.columns)

panel_rows = []
for axis, sym in STRESS_GENE_PANEL:
    gid = pick_gid(sym)
    if gid is None:
        continue
    rec = {"Axis": axis, "Gene_Symbol": sym, "Gene_ID": gid}
    # Macrogen TPMs
    rec["TA_MeanTPM"]   = round(float(tpm48.loc[gid, ta_cols_tpm].mean()), 2) if gid in tpm48.index else np.nan
    rec["vWAT_MeanTPM"] = round(float(tpm48.loc[gid, vwat_cols_tpm].mean()), 2) if gid in tpm48.index else np.nan
    # Macrogen TA & vWAT n=8
    rec["Mac_TA_OESC_lfc"]   = round(float(ta_oe.loc[gid, "log2FoldChange"]), 3) if gid in ta_oe.index else np.nan
    rec["Mac_TA_OESC_q"]     = float(ta_oe.loc[gid, "BH_q_all_finite_tests"]) if gid in ta_oe.index else np.nan
    rec["Mac_vWAT8_OESC_lfc"]= round(float(vwat8_oe.loc[gid, "DESeq2_lfc"]), 3) if gid in vwat8_oe.index else np.nan
    rec["Mac_vWAT8_OESC_p"]  = float(vwat8_oe.loc[gid, "DESeq2_p"]) if gid in vwat8_oe.index else np.nan
    rec["Mac_vWAT8_OESC_q"]  = float(vwat8_oe.loc[gid, "DESeq2_q"]) if gid in vwat8_oe.index else np.nan
    rec["Mac_vWAT8_OEOC_lfc"]= round(float(vwat8_ev.loc[gid, "DESeq2_lfc"]), 3) if gid in vwat8_ev.index else np.nan
    rec["Mac_vWAT8_Int_lfc"] = round(float(vwat8_int.loc[gid, "DESeq2_lfc"]), 3) if gid in vwat8_int.index else np.nan
    # R21 Muscles & Adipose
    for col in ["R21_Soleus_OESC", "R21_TA_OESC", "R21_EDL_OESC", "R21_Femoral_OESC", "R21_iWAT_OESC", "R21_iWAT_OEOC", "R21_BAT_OESC"]:
        rec[col] = round(float(r21_lfc.loc[gid, col]), 3) if gid in r21_lfc.index else np.nan
    panel_rows.append(rec)

df_03a = pd.DataFrame(panel_rows)
df_03a.to_csv(TAB_DIR / "03a_MetabolicStress_Sensors_Enzymes_Muscle_to_Adipose.csv", index=False)

print("\n=== SPOTLIGHT 1: KYNURENINE / KAT / AHR / GPR35 AXIS (MUSCLE -> ADIPOSE) ===")
print(df_03a[df_03a["Axis"] == "1_Kynurenine_KAT_AhR_Axis"][
    ["Gene_Symbol","TA_MeanTPM","vWAT_MeanTPM","Mac_TA_OESC_lfc","Mac_TA_OESC_q","R21_Soleus_OESC","R21_TA_OESC","Mac_vWAT8_OESC_lfc","Mac_vWAT8_OESC_q","R21_iWAT_OESC","R21_BAT_OESC"]
].to_string(index=False))

print("\n=== SPOTLIGHT 2: CARNITINE / OCTN2 / FAO AXIS (MUSCLE -> ADIPOSE) ===")
print(df_03a[df_03a["Axis"] == "2_Carnitine_OCTN2_FAO"][
    ["Gene_Symbol","TA_MeanTPM","vWAT_MeanTPM","Mac_TA_OESC_lfc","Mac_TA_OESC_q","R21_Soleus_OESC","R21_TA_OESC","Mac_vWAT8_OESC_lfc","Mac_vWAT8_OESC_q","R21_iWAT_OESC","R21_BAT_OESC"]
].to_string(index=False))

print("\n=== SPOTLIGHT 3: METABOLITE SENSORS (SUCNR1, HCAR1, GPBAR1/TGR5, FFAR2/4, BCAA, GATM/GAMT) ===")
print(df_03a[df_03a["Axis"] == "4_Metabolite_Sensors_BA_Suc_BCAA"][
    ["Gene_Symbol","TA_MeanTPM","vWAT_MeanTPM","Mac_TA_OESC_lfc","Mac_vWAT8_OESC_lfc","Mac_vWAT8_OESC_p","R21_iWAT_OESC","R21_BAT_OESC"]
].to_string(index=False))

# Camera VIF test on 14 Adipose Metabolic & Injury Modules in Clean vWAT n=8 (OVXE_vs_SC & OVXE_vs_OVXC) + R21 iWAT / BAT means!
ADIPOSE_MODULES = {
    "01_Estrogen_Response_ERa":  ["Esr1","Padi2","Lifr","Prlr","A1bg","Greb1","Pgr","Stat5a","Stat5b","Socs2","Igf1","Ghr","Pnrc1"],
    "02_Carnitine_FA_BetaOx":    ["Slc22a5","Slc25a20","Crat","Cpt1a","Cpt1b","Cpt2","Acadm","Acadl","Acadvl","Hadha","Hadhb","Ppara","Ppard","Acox1","Ehhadh"],
    "03_DeNovo_Lipogenesis":     ["Scd","Fasn","Acaca","Acly","Elovl6","Srebf1","Me1","G6pd","Thrsp","Mid1ip1","Pnpla3","Dgat2"],
    "04_Thermogenesis_Browning": ["Ucp1","Dio2","Ppargc1a","Ppargc1b","Cidea","Prdm16","Elovl3","Cox7a1","Cox8b","Adrb3","Esrra"],
    "05_Mitochondrial_OXPHOS":   ["Ndufs1","Ndufv1","Ndufa9","Sdha","Sdhb","Uqcrc1","Uqcrc2","Cox4i1","Cox5a","Atp5f1a","Atp5f1b","Cs"],
    "06_ECM_Collagen_Fibrosis":  ["Col1a1","Col1a2","Col3a1","Col4a1","Col5a1","Col6a1","Fn1","Postn","Lox","Mmp2","Timp1","Ctgf","Mfap4","Serpine1","Serpine2","Lama3","Aebp1"],
    "07_Adipokines_IR_Markers":  ["Retn","Lep","Adipoq","Rbp4","Nampt","Cfd","Serpine1","Il6","Ccl2","Spp1","Agt"],
    "08_Insulin_PI3K_GLUT4":     ["Insr","Igf1r","Irs1","Irs2","Pik3ca","Pik3r1","Akt1","Akt2","Slc2a4","Tbc1d4","Mtor"],
    "09_M2_Macrophage_MHCII":    ["RT1-Da","RT1-Db1","RT1-Ba","Cd74","Ciita","Ctss","Clec10a","Adgre1","Mrc1","Csf1r","Cd163","Arg1"],
    "10_TLR_NFkB_Inflammation":  ["Tlr2","Tlr4","Myd88","Nfkb1","Nfkbia","Rela","Irak1","Traf6","Stat3","Il6st","Tnfrsf1a","Cd14","Cd68","Mapk8"],
    "11_ER_Stress_UPR":          ["Hspa5","Ddit3","Xbp1","Atf4","Atf6","Eif2ak3","Ern1","Calr","Canx","Pdia4","Dnajb9","Herpud1"],
    "12_Ceramide_Sphingolipid":  ["Sptlc1","Sptlc2","Cers1","Cers2","Cers5","Cers6","Degs1","Smpd1","Smpd2","Smpd3","Asah1","Ugcg","Sphk1"],
    "13_Kynurenine_AhR_Pathway": ["Ahr","Ahrr","Cyp1a1","Cyp1b1","Gpr35","Slc7a5","Slc7a8","Ido1","Ido2","Kmo","Kynu","Haao","Qprt","Nqo1","Tiparp"],
    "14_CellCycle_Senescence":   ["Mki67","Top2a","Cdk1","Ccna2","Ccnb1","Ccnb2","Cdkn1a","Cdkn2a","Gadd45a","Gadd45g","Mmp3","Mmp12","Gdf15"],
}

mod_rows = []
for mname, syms in ADIPOSE_MODULES.items():
    gids = [g for s in syms if (g := pick_gid(s)) is not None]
    # vWAT n=8 OVXE_vs_SC
    st_oe = vwat8_oe["DESeq2_stat"].dropna()
    rb_oe, vif_oe, t_oe, p_oe, n_oe = camera_vif_test(vwat8_nl2, vwat8_grps, gids, st_oe)
    lfc_v8_oe = float(vwat8_oe.loc[[g for g in gids if g in vwat8_oe.index], "DESeq2_lfc"].mean())
    # vWAT n=8 OVXE_vs_OVXC
    st_ev = vwat8_ev["DESeq2_stat"].dropna()
    rb_ev, vif_ev, t_ev, p_ev, n_ev = camera_vif_test(vwat8_nl2, vwat8_grps, gids, st_ev)
    lfc_v8_ev = float(vwat8_ev.loc[[g for g in gids if g in vwat8_ev.index], "DESeq2_lfc"].mean())
    # R21 iWAT & BAT mean log2FC
    g_r21 = [g for g in gids if g in r21_lfc.index]
    lfc_iw_oe = float(r21_lfc.loc[g_r21, "R21_iWAT_OESC"].mean()) if g_r21 else np.nan
    lfc_iw_ev = float(r21_lfc.loc[g_r21, "R21_iWAT_OEOC"].mean()) if g_r21 else np.nan
    lfc_bt_oe = float(r21_lfc.loc[g_r21, "R21_BAT_OESC"].mean())  if g_r21 else np.nan
    mod_rows.append({
        "Module": mname, "N_Genes": n_oe,
        "vWAT8_OESC_MeanLFC": round(lfc_v8_oe, 3), "vWAT8_OESC_RhoBar": round(rb_oe, 3),
        "vWAT8_OESC_VIF": round(vif_oe, 2), "vWAT8_OESC_Camera_t": round(t_oe, 3), "vWAT8_OESC_Camera_p": p_oe,
        "vWAT8_OEOC_MeanLFC": round(lfc_v8_ev, 3), "vWAT8_OEOC_Camera_t": round(t_ev, 3), "vWAT8_OEOC_Camera_p": p_ev,
        "R21_iWAT_OESC_MeanLFC": round(lfc_iw_oe, 3), "R21_iWAT_OEOC_MeanLFC": round(lfc_iw_ev, 3),
        "R21_BAT_OESC_MeanLFC": round(lfc_bt_oe, 3),
    })
df_03b = pd.DataFrame(mod_rows)
df_03b["vWAT8_OESC_Camera_q"] = bh_fdr(df_03b["vWAT8_OESC_Camera_p"])
df_03b["vWAT8_OEOC_Camera_q"] = bh_fdr(df_03b["vWAT8_OEOC_Camera_p"])
df_03b.to_csv(TAB_DIR / "03b_Adipose_14Modules_CameraVIF_vWAT8_iWAT_BAT.csv", index=False)

print("\n=== ADIPOSE 14 METABOLIC & INJURY MODULES (STRICT CAMERA VIF IN vWAT n=8 + R21 iWAT & BAT) ===")
print(df_03b[["Module","N_Genes","vWAT8_OESC_MeanLFC","vWAT8_OESC_VIF","vWAT8_OESC_Camera_t","vWAT8_OESC_Camera_p","vWAT8_OESC_Camera_q","R21_iWAT_OESC_MeanLFC","R21_BAT_OESC_MeanLFC"]].to_string(index=False))

# ------------------------------------------------------------------------------
# 3. PILLAR 3: UNBIASED MUSCLE SECRETOME (MYOKINES) DISCOVERY & 4-ORGAN TPM ORIGIN AUDIT
# ------------------------------------------------------------------------------
uniprot = pd.read_csv(RES_DIR / "uniprot_rat_secreted_KW0964.tsv", sep="\t")
sec_gids = set()
for s in uniprot["GeneID"].dropna().astype(str):
    for tok in s.replace(";", " ").split():
        if tok.isdigit():
            sec_gids.add(int(tok))
sec_syms = set(uniprot["Gene Names (primary)"].dropna().astype(str).str.strip())

nn = pd.read_csv(RES_DIR / "NicheNet_v2_mouse_top250_targets_rat.csv.gz")
nn["target_rat_GeneID"] = nn["target_rat_GeneID"].astype(int)
ortho = pd.read_csv(RES_DIR / "RGD_rat_mouse_orthologs_1to1.csv")
print("\nOrtholog columns:", list(ortho.columns))
# Build rat Gene_ID <-> mouse ligand symbol mapping
rat_to_mouse = {}
for _, r in ortho.iterrows():
    if pd.notna(r.iloc[0]) and pd.notna(r.iloc[1]):
        try:
            rat_to_mouse[int(r.iloc[0])] = str(r.iloc[1]).strip()
        except Exception:
            pass
# Also fallback via Gene_Symbol capitalization match against NicheNet ligands
nn_ligs = set(nn["ligand_mouse"].unique())
nn_lig_lc = {l.lower(): l for l in nn_ligs}

# Filter Macrogen TA secreted genes: in UniProt KW-0964 OR in NicheNet ligands, AND altered in TA (OVXE/SC q<0.05, OR OVXE/OVXC q<0.05, OR Int q<0.05)
ta_sec_rows = []
for gid, row in ta_oe.iterrows():
    sym = gid_to_sym.get(gid, "")
    if sym in CLOCK_GENES:
        continue
    in_uniprot = (gid in sec_gids) or (sym in sec_syms)
    m_lig = rat_to_mouse.get(gid, nn_lig_lc.get(sym.lower(), ""))
    in_nn = (m_lig in nn_ligs)
    if not (in_uniprot or in_nn):
        continue
    q_oe = float(row["BH_q_all_finite_tests"]) if pd.notna(row["BH_q_all_finite_tests"]) else 1.0
    q_ev = float(ta_ev.loc[gid, "BH_q_all_finite_tests"]) if (gid in ta_ev.index and pd.notna(ta_ev.loc[gid, "BH_q_all_finite_tests"])) else 1.0
    q_in = float(ta_int.loc[gid, "BH_q_all_finite_tests"]) if (gid in ta_int.index and pd.notna(ta_int.loc[gid, "BH_q_all_finite_tests"])) else 1.0
    if not (q_oe < 0.05 or q_ev < 0.05 or q_in < 0.05):
        continue
    if float(row["baseMean"]) < 20:
        continue

    t_ta   = float(tpm48.loc[gid, ta_cols_tpm].mean())   if gid in tpm48.index else np.nan
    t_vwat = float(tpm48.loc[gid, vwat_cols_tpm].mean()) if gid in tpm48.index else np.nan
    t_bm   = float(tpm48.loc[gid, bm_cols_tpm].mean())   if gid in tpm48.index else np.nan
    t_liv  = float(tpm48.loc[gid, liv_cols_tpm].mean())  if gid in tpm48.index else np.nan
    eps = 0.05
    r_ta_vwat = (t_ta + eps) / (t_vwat + eps)
    r_ta_bm   = (t_ta + eps) / (t_bm + eps)
    r_ta_liv  = (t_ta + eps) / (t_liv + eps)

    # Classify organ specificity
    max_other = max(t_vwat, t_bm, t_liv)
    if (r_ta_vwat >= 1.5) and (t_ta >= max(t_bm, t_liv) * 0.8):
        orig_cls = "Class1_Muscle_Dominant_Myokine"
    elif (r_ta_vwat >= 1.5) and (t_bm >= t_ta or t_liv >= t_ta):
        orig_cls = "Class2_Muscle_gt_WAT_but_BoneOrLiver_Higher"
    else:
        orig_cls = "Class3_Adipose_Autocrine_High"

    # Also check R21 5-muscle OVXE/SC & OE/OC
    r21_sol = float(r21_lfc.loc[gid, "R21_Soleus_OESC"])  if gid in r21_lfc.index else np.nan
    r21_ta  = float(r21_lfc.loc[gid, "R21_TA_OESC"])      if gid in r21_lfc.index else np.nan
    r21_fem = float(r21_lfc.loc[gid, "R21_Femoral_OESC"]) if gid in r21_lfc.index else np.nan
    r21_edl = float(r21_lfc.loc[gid, "R21_EDL_OESC"])     if gid in r21_lfc.index else np.nan

    ta_sec_rows.append({
        "Gene_ID": gid, "Gene_Symbol": sym, "NicheNet_Ligand": m_lig if in_nn else "",
        "In_UniProt_KW0964": in_uniprot, "In_NicheNet": in_nn,
        "TA_baseMean": round(float(row["baseMean"]), 1),
        "TA_OESC_lfc": round(float(row["log2FoldChange"]), 3), "TA_OESC_q": q_oe,
        "TA_OCSC_lfc": round(float(ta_oc.loc[gid, "log2FoldChange"]), 3) if gid in ta_oc.index else np.nan,
        "TA_OEOC_lfc": round(float(ta_ev.loc[gid, "log2FoldChange"]), 3) if gid in ta_ev.index else np.nan, "TA_OEOC_q": q_ev,
        "TA_Int_lfc":  round(float(ta_int.loc[gid, "log2FoldChange"]), 3) if gid in ta_int.index else np.nan, "TA_Int_q": q_in,
        "TA_MeanTPM": round(t_ta, 2), "vWAT_MeanTPM": round(t_vwat, 2),
        "Bone_MeanTPM": round(t_bm, 2), "Liver_MeanTPM": round(t_liv, 2),
        "Ratio_TA_over_vWAT": round(r_ta_vwat, 2), "Ratio_TA_over_Bone": round(r_ta_bm, 2), "Ratio_TA_over_Liver": round(r_ta_liv, 2),
        "Origin_Class": orig_cls,
        "vWAT8_OESC_lfc": round(float(vwat8_oe.loc[gid, "DESeq2_lfc"]), 3) if gid in vwat8_oe.index else np.nan,
        "Bone_OESC_lfc":  round(float(bm_oe.loc[gid, "DESeq2_lfc"]), 3) if gid in bm_oe.index else np.nan,
        "Liver_OESC_lfc": round(float(liv_oe.loc[gid, "log2FoldChange"]), 3) if gid in liv_oe.index else np.nan,
        "R21_Soleus_OESC": round(r21_sol, 2) if np.isfinite(r21_sol) else np.nan,
        "R21_TA_OESC":     round(r21_ta, 2)  if np.isfinite(r21_ta)  else np.nan,
        "R21_EDL_OESC":    round(r21_edl, 2) if np.isfinite(r21_edl) else np.nan,
        "R21_Femoral_OESC":round(r21_fem, 2) if np.isfinite(r21_fem) else np.nan,
    })

df_03c = pd.DataFrame(ta_sec_rows).sort_values(["Origin_Class", "TA_OESC_q"])
df_03c.to_csv(TAB_DIR / "03c_Unbiased_TA_Muscle_Secretome_Myokines_4Organ_TPM_Audit.csv", index=False)

print(f"\n=== UNBIASED TA MUSCLE SECRETOME DISCOVERY (n={len(df_03c)} altered secreted genes at BH q<0.05) ===")
print(df_03c["Origin_Class"].value_counts().to_string())
print("\n--- Class 1: Muscle-Dominant Myokines (TA > 1.5x vWAT & >= 0.8x Bone/Liver) ---")
c1 = df_03c[df_03c["Origin_Class"] == "Class1_Muscle_Dominant_Myokine"].sort_values("TA_OESC_lfc", key=lambda s: s.abs(), ascending=False)
print(c1[["Gene_Symbol","In_NicheNet","TA_OESC_lfc","TA_OESC_q","TA_MeanTPM","vWAT_MeanTPM","Bone_MeanTPM","Liver_MeanTPM","Ratio_TA_over_vWAT","R21_Soleus_OESC","R21_TA_OESC"]].head(30).to_string(index=False))

# ------------------------------------------------------------------------------
# 4. PILLAR 4: COMPETING UPSTREAM ORGAN NICHENET + STRICT CAMERA VIF BENCHMARK
#    Compare: (A) Muscle TA Secretome vs (B) Whole-Bone Canonical-33 vs (C) Liver Top Hepatokines
#    Targets: Mac vWAT n=8 (OVXE/SC & OVXE/OVXC), Mac vWAT n=9 (sens), R21 iWAT (OESC & OEOC), R21 BAT (OESC)
# ------------------------------------------------------------------------------
# Assemble 3 organ ligand sets (all mapped to NicheNet mouse ligands)
mus_ligs = sorted(set(df_03c[df_03c["In_NicheNet"]]["NicheNet_Ligand"].unique()))
# Also record origin class per muscle ligand
mus_lig_meta = df_03c[df_03c["In_NicheNet"]].sort_values("TA_OESC_q").drop_duplicates("NicheNet_Ligand").set_index("NicheNet_Ligand")

c33 = pd.read_csv(UNI_TAB / "WholeBone_Tier1_Canonical33_Secretome.csv")
bone_ligs = []
for sym in c33["Ligand_Symbol"].astype(str):
    ml = nn_lig_lc.get(sym.lower(), "")
    if ml in nn_ligs:
        bone_ligs.append(ml)
bone_ligs = sorted(set(bone_ligs))

liv_h = pd.read_csv(LIV_HEP)
liv_col_sym = "Gene_Symbol" if "Gene_Symbol" in liv_h.columns else liv_h.columns[1]
liv_ligs = []
for sym in liv_h[liv_col_sym].astype(str):
    ml = nn_lig_lc.get(sym.lower(), "")
    if ml in nn_ligs:
        liv_ligs.append(ml)
liv_ligs = sorted(set(liv_ligs))

print(f"\nNicheNet-mapped altered secreted ligands: Muscle(TA)={len(mus_ligs)}, Whole-Bone(C33)={len(bone_ligs)}, Liver(131Hep)={len(liv_ligs)}")

# Precompute target gene sets per NicheNet ligand
nn_tsets = nn.groupby("ligand_mouse")["target_rat_GeneID"].apply(set).to_dict()

# Target adipose statistics
ADIP_TARGETS = [
    ("vWAT8_OESC", vwat8_oe["DESeq2_stat"], vwat8_oe["baseMean"] >= 20, True,  vwat8_nl2, vwat8_grps),
    ("vWAT8_OEOC", vwat8_ev["DESeq2_stat"], vwat8_ev["baseMean"] >= 20, True,  vwat8_nl2, vwat8_grps),
    ("vWAT9_OESC", vwat9_oe["DESeq2_stat"], vwat9_oe["baseMean"] >= 20, False, None,      None),
    ("R21_iWAT_OESC", r21_lfc["R21_iWAT_OESC"], nuc[["SC_390_iWAT","OVXE_399_iWAT"]].max(axis=1) >= 10, False, None, None),
    ("R21_iWAT_OEOC", r21_lfc["R21_iWAT_OEOC"], nuc[["OVXC_401_iWAT","OVXE_399_iWAT"]].max(axis=1) >= 10, False, None, None),
    ("R21_BAT_OESC",  r21_lfc["R21_BAT_OESC"],  nuc[["SC_390_BAT","OVXE_399_BAT"]].max(axis=1) >= 10,   False, None, None),
]

all_bench_rows = []
for src_org, lig_list in [("Muscle_TA", mus_ligs), ("WholeBone_C33", bone_ligs), ("Liver_Hepatokines", liv_ligs)]:
    for lig in lig_list:
        tset = nn_tsets.get(lig, set())
        rec = {"Source_Organ": src_org, "Ligand_Mouse": lig}
        if src_org == "Muscle_TA" and lig in mus_lig_meta.index:
            rec["Src_LFC_OESC"] = mus_lig_meta.loc[lig, "TA_OESC_lfc"]
            rec["Origin_Class"] = mus_lig_meta.loc[lig, "Origin_Class"]
            rec["Ratio_Src_over_vWAT"] = mus_lig_meta.loc[lig, "Ratio_TA_over_vWAT"]
        else:
            gid_l = pick_gid(lig)
            if src_org == "WholeBone_C33" and gid_l in bm_oe.index:
                rec["Src_LFC_OESC"] = round(float(bm_oe.loc[gid_l, "DESeq2_lfc"]), 3)
                t_s = float(tpm48.loc[gid_l, bm_cols_tpm].mean()) if gid_l in tpm48.index else np.nan
                t_w = float(tpm48.loc[gid_l, vwat_cols_tpm].mean()) if gid_l in tpm48.index else np.nan
                rec["Ratio_Src_over_vWAT"] = round((t_s + 0.05) / (t_w + 0.05), 2) if np.isfinite(t_s) else np.nan
            elif src_org == "Liver_Hepatokines" and gid_l in liv_oe.index:
                rec["Src_LFC_OESC"] = round(float(liv_oe.loc[gid_l, "log2FoldChange"]), 3)
                t_s = float(tpm48.loc[gid_l, liv_cols_tpm].mean()) if gid_l in tpm48.index else np.nan
                t_w = float(tpm48.loc[gid_l, vwat_cols_tpm].mean()) if gid_l in tpm48.index else np.nan
                rec["Ratio_Src_over_vWAT"] = round((t_s + 0.05) / (t_w + 0.05), 2) if np.isfinite(t_s) else np.nan
            else:
                rec["Src_LFC_OESC"] = np.nan
                rec["Ratio_Src_over_vWAT"] = np.nan
            rec["Origin_Class"] = src_org

        for tname, ser, mask, do_cam, emat, grps in ADIP_TARGETS:
            bg = set(ser.index[mask.reindex(ser.index).fillna(False) & np.isfinite(ser)])
            t_in = list(tset & bg)
            t_out = list(bg - tset)
            if len(t_in) < 15:
                rec[f"{tname}_N"] = len(t_in)
                rec[f"{tname}_MWU_Z"] = np.nan
                rec[f"{tname}_MWU_p"] = np.nan
                if do_cam:
                    rec[f"{tname}_Cam_t"] = np.nan
                    rec[f"{tname}_Cam_p"] = np.nan
                    rec[f"{tname}_Cam_VIF"] = np.nan
                continue
            u, p = stats.mannwhitneyu(ser.loc[t_in], ser.loc[t_out], alternative="two-sided")
            n1, n2 = len(t_in), len(t_out)
            z = (u - n1 * n2 / 2.0) / np.sqrt(n1 * n2 * (n1 + n2 + 1.0) / 12.0)
            rec[f"{tname}_N"] = n1
            rec[f"{tname}_MWU_Z"] = round(float(z), 3)
            rec[f"{tname}_MWU_p"] = float(p)
            if do_cam:
                _, vif, tc, pc, _ = camera_vif_test(emat, grps, t_in, ser.loc[list(bg)])
                rec[f"{tname}_Cam_t"] = round(float(tc), 3) if np.isfinite(tc) else np.nan
                rec[f"{tname}_Cam_p"] = float(pc) if np.isfinite(pc) else np.nan
                rec[f"{tname}_Cam_VIF"] = round(float(vif), 2) if np.isfinite(vif) else np.nan
        all_bench_rows.append(rec)

df_03d = pd.DataFrame(all_bench_rows)
# Apply BH-FDR within each Source_Organ x Target!
for src_org in ["Muscle_TA", "WholeBone_C33", "Liver_Hepatokines"]:
    idx = df_03d["Source_Organ"] == src_org
    for tname, _, _, do_cam, _, _ in ADIP_TARGETS:
        df_03d.loc[idx, f"{tname}_MWU_q"] = bh_fdr(df_03d.loc[idx, f"{tname}_MWU_p"])
        if do_cam:
            df_03d.loc[idx, f"{tname}_Cam_q"] = bh_fdr(df_03d.loc[idx, f"{tname}_Cam_p"])

df_03d.to_csv(TAB_DIR / "03d_Competing_Organ_Secretome_NicheNet_CameraVIF_to_Adipose.csv", index=False)

# Summary table comparing Muscle vs Whole-Bone vs Liver hit rates on vWAT n=8, iWAT, BAT!
sum_rows = []
for src_org in ["Muscle_TA", "WholeBone_C33", "Liver_Hepatokines"]:
    sub = df_03d[df_03d["Source_Organ"] == src_org]
    n_tot = len(sub)
    sum_rows.append({
        "Source_Organ": src_org, "N_Tested_Ligands": n_tot,
        "vWAT8_OESC_MWU_q05": int((sub["vWAT8_OESC_MWU_q"] < 0.05).sum()),
        "vWAT8_OESC_Cam_p05": int((sub["vWAT8_OESC_Cam_p"] < 0.05).sum()),
        "vWAT8_OESC_Cam_q05": int((sub["vWAT8_OESC_Cam_q"] < 0.05).sum()),
        "vWAT8_OEOC_MWU_q05": int((sub["vWAT8_OEOC_MWU_q"] < 0.05).sum()),
        "vWAT8_OEOC_Cam_p05": int((sub["vWAT8_OEOC_Cam_p"] < 0.05).sum()),
        "vWAT8_OEOC_Cam_q05": int((sub["vWAT8_OEOC_Cam_q"] < 0.05).sum()),
        "R21_iWAT_OESC_MWU_q05": int((sub["R21_iWAT_OESC_MWU_q"] < 0.05).sum()),
        "R21_iWAT_OEOC_MWU_q05": int((sub["R21_iWAT_OEOC_MWU_q"] < 0.05).sum()),
        "R21_BAT_OESC_MWU_q05":  int((sub["R21_BAT_OESC_MWU_q"] < 0.05).sum()),
        "Median_AbsZ_vWAT8_OESC": round(float(sub["vWAT8_OESC_MWU_Z"].abs().median()), 3),
        "Median_AbsZ_iWAT_OESC":  round(float(sub["R21_iWAT_OESC_MWU_Z"].abs().median()), 3),
        "Median_AbsZ_BAT_OESC":   round(float(sub["R21_BAT_OESC_MWU_Z"].abs().median()), 3),
    })
df_03e = pd.DataFrame(sum_rows)
df_03e.to_csv(TAB_DIR / "03e_Competing_Organ_Summary_Benchmark_to_Adipose.csv", index=False)

print("\n=== COMPETING UPSTREAM ORGAN BENCHMARK -> ADIPOSE TISSUES (vWAT8, iWAT, BAT) ===")
print(df_03e.to_string(index=False))

print("\n--- Top Muscle (TA) Ligands -> vWAT8 / iWAT / BAT (sorted by |vWAT8_OESC_MWU_Z|) ---")
m_top = df_03d[df_03d["Source_Organ"] == "Muscle_TA"].sort_values("vWAT8_OESC_MWU_Z", key=lambda s: s.abs(), ascending=False)
print(m_top[["Ligand_Mouse","Origin_Class","Src_LFC_OESC","Ratio_Src_over_vWAT","vWAT8_OESC_MWU_Z","vWAT8_OESC_MWU_q","vWAT8_OESC_Cam_t","vWAT8_OESC_Cam_p","vWAT8_OESC_Cam_q","R21_iWAT_OESC_MWU_Z","R21_BAT_OESC_MWU_Z"]].head(20).to_string(index=False))

print("\n--- Top Whole-Bone & Liver Ligands Passing vWAT8 Camera p<0.05 or MWU q<0.05 ---")
bl_top = df_03d[df_03d["Source_Organ"].isin(["WholeBone_C33", "Liver_Hepatokines"]) & ((df_03d["vWAT8_OESC_Cam_p"] < 0.05) | (df_03d["vWAT8_OESC_MWU_q"] < 0.05))].sort_values("vWAT8_OESC_Cam_p")
print(bl_top[["Source_Organ","Ligand_Mouse","Src_LFC_OESC","Ratio_Src_over_vWAT","vWAT8_OESC_MWU_Z","vWAT8_OESC_MWU_q","vWAT8_OESC_Cam_t","vWAT8_OESC_Cam_p","vWAT8_OESC_Cam_q","R21_iWAT_OESC_MWU_Z","R21_BAT_OESC_MWU_Z"]].head(20).to_string(index=False))

print("\nStep 3 complete! Saved Tables 03a-03e to:", TAB_DIR)
