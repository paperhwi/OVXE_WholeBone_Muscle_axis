# -*- coding: utf-8 -*-
"""
01_metabolomics_qc_and_five_muscle_multiomics.py
Pillar 1: Forensic QC of all 44 Biocrates MxP Quant 500 targeted metabolomics samples (629 analytes x 11 tissues x 4 rats)
AND deep same-rat (390 SC, 401 OVXC, 399 OVXE; plus 397 SE audit) 5-muscle Metabolome x Transcriptome integration
(Acylcarnitines, Amino Acids/Biogenic Amines, Lipids/SCD-desaturation/Ceramides/TG/PC/SM/Bile Acids/Hormones).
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
METAB_XLSX = BASE / "대사체 분석결과_서울성모병원_44ea.xlsx"
R21_DIR = BASE / "outputs" / "R21FNQ0722_40Tissue_Alignment_Quant_SNP_2026-12-01"
FIVE_M_DIR = BASE / "outputs" / "FiveMuscle_BoneSecretome_Axis_Analysis_2026-12-01"

OUT_DIR = BASE / "outputs" / "MultiOmics_Metabolome_MultiOrgan_3Cohort_Meta_2026-12-01"
TAB_DIR = OUT_DIR / "tables"
FIG_DIR = OUT_DIR / "figures"
SCR_DIR = OUT_DIR / "scripts"
for d in (TAB_DIR, FIG_DIR, SCR_DIR):
    d.mkdir(parents=True, exist_ok=True)

# ------------------------------------------------------------------------------
# 1. Parse All 629 Analytes x 44 Samples from Biocrates MetIDQ Workbook
# ------------------------------------------------------------------------------
wb = openpyxl.load_workbook(METAB_XLSX, data_only=True)
ws = wb["Raw data"]

RAT_TO_GRP = {"390": "SC", "397": "SE", "401": "OVXC", "399": "OVXE"}
# Check longer/more-specific strings FIRST ("Brown Fat" before "Fat"!)
TIS_MAP = [
    ("Brown Fat", "BAT"),
    ("iWAT", "iWAT"),
    ("Liver", "Liver"),
    ("Pancreas", "Pancreas"),
    ("Fat", "Fat"),
    ("Femoral Muscle", "Femoral"),
    ("Soleus Muscle", "Soleus"),
    ("EDL Muscle", "EDL"),
    ("TA Muscle", "TA"),
    ("Gastronecnimus Muscle", "Gastroc"),
    ("Blood", "Blood"),
]

sample_meta = []
col_indices = list(range(29, 73))
for c in col_indices:
    sid_raw = str(ws.cell(5, c).value).strip()
    desc = str(ws.cell(6, c).value).strip()
    sub_name = str(ws.cell(7, c).value).strip()
    rat = desc.split("-")[0].strip()
    grp = RAT_TO_GRP[rat]
    tis_found = None
    for k, v in TIS_MAP:
        if k.lower() in sub_name.lower():
            tis_found = v
            break
    std_id = f"{grp}_{rat}_{tis_found}"
    sample_meta.append({
        "Col_Idx": c, "Metab_Sample_No": sid_raw, "Raw_Desc": desc,
        "Submission_Name": sub_name, "Group": grp, "Rat_ID": int(rat),
        "Tissue": tis_found, "Standard_ID": std_id,
    })
smeta_df = pd.DataFrame(sample_meta)
assert smeta_df["Standard_ID"].nunique() == 44, f"Expected 44 unique IDs, got {smeta_df['Standard_ID'].nunique()}"

# Read analyte metadata + concentration matrix (µM)
analyte_rows = []
val_mat = []
for r in range(9, ws.max_row + 1):
    name = ws.cell(r, 1).value
    cls = ws.cell(r, 2).value
    if name is None or cls is None:
        continue
    name = str(name).strip()
    cls = str(cls).strip()
    bio_id = str(ws.cell(r, 3).value or "").strip()
    lod = ws.cell(r, 23).value
    uloq = ws.cell(r, 24).value
    lloq = ws.cell(r, 25).value
    cls_lc = str(ws.cell(r, 27).value or "").strip()
    cls_fia = str(ws.cell(r, 28).value or "").strip()
    quant_grade = cls_lc if cls_lc else cls_fia
    vals = []
    for c in col_indices:
        v = ws.cell(r, c).value
        if v is None or isinstance(v, str):
            vals.append(np.nan)
        else:
            vals.append(float(v))
    analyte_rows.append({
        "Analyte": name, "Class": cls, "HMDB_ID": bio_id,
        "LOD_uM": float(lod) if isinstance(lod, (int, float)) else np.nan,
        "LLOQ_uM": float(lloq) if isinstance(lloq, (int, float)) else np.nan,
        "ULOQ_uM": float(uloq) if isinstance(uloq, (int, float)) else np.nan,
        "Quant_Grade": quant_grade,
    })
    val_mat.append(vals)

ameta_df = pd.DataFrame(analyte_rows)
met_df = pd.DataFrame(val_mat, index=ameta_df["Analyte"].values, columns=smeta_df["Standard_ID"].values)

# Check duplicate analyte names if any
if met_df.index.duplicated().any():
    print("Duplicate analytes found:", met_df.index[met_df.index.duplicated()].tolist())
    met_df = met_df.groupby(level=0).first()
    ameta_df = ameta_df.drop_duplicates("Analyte")

ameta_df = ameta_df.set_index("Analyte")
print(f"Parsed Metabolomics Matrix: {met_df.shape[0]} analytes x {met_df.shape[1]} samples")
print("\nHormones & Indoles & Bile Acids & Key Small Molecules present:")
for c_chk in ["Hormones", "Indoles Derivatives", "Biogenic Amines", "Carboxylic Acids", "Fatty Acids", "Bile Acids", "Aminoacids Related"]:
    sub_a = ameta_df[ameta_df["Class"] == c_chk].index.tolist()
    print(f"  {c_chk} ({len(sub_a)}): {sub_a[:18]}")

# ------------------------------------------------------------------------------
# 2. Strict Metabolomics QC Audit (Missingness, Above-LOD, Tissue Totals, Forensic Swap Check!)
# ------------------------------------------------------------------------------
lod_vec = ameta_df["LOD_uM"].fillna(0.0).to_numpy(float)[:, None]
arr = met_df.to_numpy(float)
above_lod = (np.isfinite(arr)) & (arr > 0) & (arr >= lod_vec)
nonzero = (np.isfinite(arr)) & (arr > 0)

qc_rows = []
for i, r in smeta_df.iterrows():
    sid = r["Standard_ID"]
    col_v = met_df[sid].to_numpy(float)
    nz_n = int(np.sum((np.isfinite(col_v)) & (col_v > 0)))
    alod_n = int(np.sum(above_lod[:, i]))
    tot_uM = float(np.nansum(col_v))
    aa_uM = float(np.nansum(met_df.loc[ameta_df["Class"] == "Aminoacids", sid]))
    ac_uM = float(np.nansum(met_df.loc[ameta_df["Class"] == "Acylcarnitines", sid]))
    tg_uM = float(np.nansum(met_df.loc[ameta_df["Class"] == "Triacylglycerols", sid]))
    pc_uM = float(np.nansum(met_df.loc[ameta_df["Class"] == "Glycerophospholipids", sid]))
    cer_uM = float(np.nansum(met_df.loc[ameta_df["Class"] == "Ceramides", sid]))
    ba_uM = float(np.nansum(met_df.loc[ameta_df["Class"] == "Bile Acids", sid]))
    carn = float(met_df.loc["Carnosine", sid]) if "Carnosine" in met_df.index else np.nan
    ans = float(met_df.loc["Anserine", sid]) if "Anserine" in met_df.index else np.nan
    tau = float(met_df.loc["Taurine", sid]) if "Taurine" in met_df.index else np.nan
    qc_rows.append({
        "Standard_ID": sid, "Group": r["Group"], "Rat_ID": r["Rat_ID"], "Tissue": r["Tissue"],
        "NonZero_of_630": nz_n, "AboveLOD_of_630": alod_n,
        "Total_uM": round(tot_uM, 1), "AA_uM": round(aa_uM, 1), "AC_uM": round(ac_uM, 2),
        "TG_uM": round(tg_uM, 1), "PC_uM": round(pc_uM, 1), "Cer_uM": round(cer_uM, 2),
        "BileAcid_uM": round(ba_uM, 2), "Carnosine_uM": round(carn, 1), "Anserine_uM": round(ans, 1), "Taurine_uM": round(tau, 1),
    })
qc_df = pd.DataFrame(qc_rows)
qc_df.to_csv(TAB_DIR / "01_Metabolomics_44Sample_QC_and_ClassTotals.csv", index=False)

print("\n=== 1. METABOLOMICS 44-SAMPLE QC SUMMARY (Per Tissue Mean & Key Diagnostic Check) ===")
print(qc_df.groupby("Tissue", sort=False)[["NonZero_of_630", "AboveLOD_of_630", "AA_uM", "AC_uM", "TG_uM", "PC_uM", "Cer_uM", "BileAcid_uM", "Carnosine_uM", "Taurine_uM"]].mean().round(1).to_string())

# FORENSIC CHECK ON METABOLOMICS:
# (a) Check Pancreas, Fat, iWAT, BAT, Liver samples individually for tissue-identity outliers / swaps!
print("\n=== 2. METABOLOMICS FORENSIC IDENTITY CHECK (Liver, Fat, iWAT, BAT, Blood) ===")
print(qc_df[qc_df["Tissue"].isin(["Liver", "Fat", "iWAT", "BAT", "Blood"])][["Standard_ID", "AboveLOD_of_630", "AA_uM", "AC_uM", "TG_uM", "PC_uM", "Cer_uM", "BileAcid_uM", "Carnosine_uM"]].to_string(index=False))

# Check Hormones in Blood & Tissues!
horm_list = ameta_df[ameta_df["Class"] == "Hormones"].index.tolist()
print("\n=== 3. HORMONES IN BLOOD & LIVER (µM) ===")
print(met_df.loc[horm_list, [c for c in met_df.columns if c.endswith("_Blood") or c.endswith("_Liver")]].round(4).to_string())

# Check pairwise tissue correlation (log2[x + min_pos/2]) across all 44 samples to detect any mislabeled/contaminated metabolomics tube!
pos_min = np.nanmin(arr[arr > 0])
met_log2 = np.log2(met_df.fillna(0.0) + pos_min)
# Normalize within each sample? WAIT: Biocrates tissue extracts are prepared per fixed tissue weight (mg tissue -> fixed solvent volume -> µM),
# let's check total concentration CV within each tissue to see if tissue weight normalization varies across samples!
print("\n=== 4. CHECK WITHIN-TISSUE TOTAL CONCENTRATION CONSISTENCY (20 Muscle Samples!) ===")
mus_qc = qc_df[qc_df["Tissue"].isin(["Soleus", "EDL", "TA", "Femoral", "Gastroc"])]
print(mus_qc[["Standard_ID", "AboveLOD_of_630", "Total_uM", "AA_uM", "AC_uM", "TG_uM", "PC_uM", "Cer_uM", "Carnosine_uM", "Anserine_uM", "Taurine_uM"]].to_string(index=False))

# Check if any sample in metabolomics correlates MORE strongly with a DIFFERENT tissue than its own tissue!
corr44 = met_log2.corr(method="spearman")
print("\n=== 5. METABOLOMICS TISSUE IDENTITY FORENSIC AUDIT (Any sample mismatching its tissue?) ===")
anomalies = []
for sid in met_df.columns:
    my_tis = sid.split("_")[2]
    s_corrs = corr44.loc[sid].drop(sid).sort_values(ascending=False)
    top_match = s_corrs.index[0]
    top_tis = top_match.split("_")[2]
    same_tis_mean = corr44.loc[sid, [c for c in met_df.columns if c.endswith(f"_{my_tis}") and c != sid]].mean()
    # Note muscles share muscle identity, so flag only cross-organ anomalies or low same-tissue corr (<0.88)
    mus_set = {"Soleus", "EDL", "TA", "Femoral", "Gastroc"}
    is_cross = (my_tis != top_tis) and not (my_tis in mus_set and top_tis in mus_set)
    if is_cross or same_tis_mean < 0.88:
        anomalies.append((sid, round(same_tis_mean, 4), top_match, round(s_corrs.iloc[0], 4)))
print("Cross-organ or low-concordance metabolomics samples:", anomalies if anomalies else "NONE (All 44 cleanly match tissue!)")

# Check specifically Liver 399 vs 397 vs 401 vs 390 on Bile Acids, Urea-cycle (Orn/Arg/Cit), Cortisol, PC/TG!
print("\n=== 6. LIVER METABOLOMICS AUDIT: IS OVXE_399_Liver SWAPPED IN METABOLOMICS OR CLEAN?! ===")
liv_cols = ["SC_390_Liver", "SE_397_Liver", "OVXC_401_Liver", "OVXE_399_Liver"]
key_liv_m = [a for a in ["Arg", "Orn", "Cit", "Glu", "Gln", "Ala", "Gly", "Ser", "Val", "Leu", "Ile", "Trp", "Kynurenine",
                         "C0", "C2", "C3", "C16", "C18", "CA", "CDCA", "TCA", "TCDCA", "GCA", "TDCA", "TMCA",
                         "FA(16:0)", "FA(16:1)", "FA(18:0)", "FA(18:1)", "Cortisol", "Cortisone", "DHEAS"] if a in met_df.index]
print(met_df.loc[key_liv_m, liv_cols].round(3).to_string())

# ------------------------------------------------------------------------------
# 3. 5-MUSCLE METABOLOME DEEP PROFILING (Baseline Red vs White & OVXE/OVXC/SC Shifts!)
# ------------------------------------------------------------------------------
MUSCLES = ["Soleus", "EDL", "TA", "Femoral", "Gastroc"]
# Filter to reliably detected metabolites in muscle: nonzero & >= LOD in at least 50% of the 20 muscle samples (or >=3 of 4 in at least one muscle)
mus20_cols = [f"{g}_{r}_{m}" for m in MUSCLES for g, r in [("SC", 390), ("SE", 397), ("OVXC", 401), ("OVXE", 399)]]
mus15_cols = [f"{g}_{r}_{m}" for m in MUSCLES for g, r in [("SC", 390), ("OVXC", 401), ("OVXE", 399)]]

det_mus = (met_df[mus20_cols].fillna(0.0).to_numpy(float) >= ameta_df["LOD_uM"].fillna(0.0).to_numpy(float)[:, None]) & (met_df[mus20_cols].fillna(0.0).to_numpy(float) > 0)
det_frac_mus = pd.Series(det_mus.mean(axis=1), index=met_df.index)
# Keep analytes detected above LOD in >= 30% of muscle samples (>=6/20) so muscle-specific metabolites (e.g. Red-only or White-only) are preserved!
valid_mus_analytes = det_frac_mus[det_frac_mus >= 0.30].index.tolist()
print(f"\n=== 7. MUSCLE-DETECTED METABOLITES (>=LOD in >=30% of 20 muscles): {len(valid_mus_analytes)} / {len(met_df)} ===")
print(ameta_df.loc[valid_mus_analytes, "Class"].value_counts().to_string())

# Normalization check: Within each muscle, compute BOTH raw µM log2FC AND median-quotient (PQN) normalized log2FC
# (Probabilistic Quotient Normalization [Dieterle 2006] corrects any tiny sample-to-sample tissue-weight/homogenization dilution difference!)
def pqn_normalize(df_sub: pd.DataFrame, det_idx: list[str]) -> tuple[pd.DataFrame, pd.Series]:
    # Use robustly detected analytes (>=80% nonzero) for PQN reference quotient!
    sub = df_sub.loc[det_idx].copy()
    ok = (sub > 0).mean(axis=1) >= 0.85
    ref = sub.loc[ok].median(axis=1)
    quot = sub.loc[ok].div(ref, axis=0)
    sf = quot.median(axis=0)
    sf = sf / np.exp(np.mean(np.log(sf)))
    return df_sub.div(sf, axis=1), sf

met_mus_pqn, mus_pqn_sf = pqn_normalize(met_df[mus20_cols].fillna(0.0), valid_mus_analytes)
print("\nMuscle PQN dilution factors (check homogenization consistency across 20 tubes!):")
for m in MUSCLES:
    vals = [f"{g}:{mus_pqn_sf[f'{g}_{r}_{m}']:.2f}" for g, r in [("SC",390),("SE",397),("OVXC",401),("OVXE",399)]]
    print(f"  {m:8s}: " + " | ".join(vals))

# Compute PQN-normalized log2 concentration (using half of minimum positive value per analyte for zeros)
def log2_impute(df_in: pd.DataFrame) -> pd.DataFrame:
    out = df_in.copy().astype(float)
    for idx in out.index:
        row = out.loc[idx].to_numpy(float)
        pos = row[row > 0]
        pseudo = float(np.min(pos) * 0.5) if len(pos) > 0 else 1e-4
        out.loc[idx] = np.log2(np.where(row > 0, row, pseudo))
    return out

met_mus_l2 = log2_impute(met_mus_pqn.loc[valid_mus_analytes])
met_mus_raw_l2 = log2_impute(met_df.loc[valid_mus_analytes, mus20_cols].fillna(0.0))

# Build Functional Metabolite Classes & Enzymatic Ratios for every sample (20 muscles + 4 Blood)!
def compute_metab_indicators(raw_conc: pd.DataFrame, pqn_conc: pd.DataFrame, cols: list[str]) -> pd.DataFrame:
    # Note: Ratios are dilution-invariant (same in raw and PQN!); class totals use PQN-normalized µM!
    rows = []
    # Pre-identify MUFA vs SFA lipids for SCD desaturation indices!
    tg_all = [a for a in raw_conc.index if ameta_df.loc[a, "Class"] == "Triacylglycerols"]
    # Classify TGs by total double bonds (e.g., TG(16:0_34:1) -> sum double bonds)
    def count_db(name: str) -> int:
        import re
        nums = re.findall(r":(\d+)", name)
        return sum(int(x) for x in nums)
    def count_c(name: str) -> int:
        import re
        nums = re.findall(r"(\d+):", name)
        return sum(int(x) for x in nums)

    ac_all = [a for a in raw_conc.index if ameta_df.loc[a, "Class"] == "Acylcarnitines"]
    ac_short = [a for a in ac_all if a in ("C2", "C3", "C4", "C5", "C3-OH", "C4-OH", "C5-OH (C3-DC-M)", "C5:1")]
    ac_med   = [a for a in ac_all if any(a.startswith(p) for p in ("C6", "C7", "C8", "C9", "C10", "C12"))]
    ac_long  = [a for a in ac_all if any(a.startswith(p) for p in ("C14", "C16", "C18"))]
    aa_all   = [a for a in raw_conc.index if ameta_df.loc[a, "Class"] == "Aminoacids"]
    bcaa     = [a for a in ("Val", "Leu", "Ile") if a in raw_conc.index]
    aaa      = [a for a in ("Phe", "Tyr", "Trp") if a in raw_conc.index]
    gluc_aa  = [a for a in ("Ala", "Gln", "Glu", "Gly", "Ser", "Pro", "Asp", "Asn") if a in raw_conc.index]
    pc_aa    = [a for a in raw_conc.index if a.startswith("PC aa ")]
    pc_ae    = [a for a in raw_conc.index if a.startswith("PC ae ")]
    lyso_pc  = [a for a in raw_conc.index if a.startswith("lysoPC ")]
    sm_all   = [a for a in raw_conc.index if ameta_df.loc[a, "Class"] == "Sphingolipids"]
    cer_all  = [a for a in raw_conc.index if ameta_df.loc[a, "Class"] == "Ceramides"]
    dhcer    = [a for a in raw_conc.index if ameta_df.loc[a, "Class"] == "Dihydroceramides"]
    hexcer   = [a for a in raw_conc.index if ameta_df.loc[a, "Class"] == "Glycosylceramides"]
    dg_all   = [a for a in raw_conc.index if ameta_df.loc[a, "Class"] == "Diacylglycerols"]
    ce_all   = [a for a in raw_conc.index if ameta_df.loc[a, "Class"] == "Cholesterol Esters"]
    fa_all   = [a for a in raw_conc.index if ameta_df.loc[a, "Class"] == "Fatty Acids"]
    ba_all   = [a for a in raw_conc.index if ameta_df.loc[a, "Class"] == "Bile Acids"]

    # Specific SCD MUFA vs SFA lipids
    tg_sat_mono = [a for a in tg_all if count_db(a) <= 1]
    tg_mufa     = [a for a in tg_all if count_db(a) == 1]
    tg_sfa      = [a for a in tg_all if count_db(a) == 0]
    tg_pufa     = [a for a in tg_all if count_db(a) >= 4]
    ce_mufa     = [a for a in ce_all if count_db(a) == 1]
    ce_sfa      = [a for a in ce_all if count_db(a) == 0]
    ce_pufa     = [a for a in ce_all if count_db(a) >= 2]
    pc_mufa     = [a for a in pc_aa if count_db(a) == 1]
    pc_sfa      = [a for a in pc_aa if count_db(a) == 0]
    pc_pufa     = [a for a in pc_aa if count_db(a) >= 4]

    eps = 1e-6
    for s in cols:
        p = pqn_conc[s]
        r = raw_conc[s]
        c0 = float(r.get("C0", 0.0))
        c2 = float(r.get("C2", 0.0))
        c3 = float(r.get("C3", 0.0))
        c16 = float(r.get("C16", 0.0))
        c18 = float(r.get("C18", 0.0))
        c18_1 = float(r.get("C18:1", 0.0))
        fa16_0 = float(r.get("FA(16:0)", 0.0)) if "FA(16:0)" in r.index else np.nan
        fa16_1 = float(r.get("FA(16:1)", 0.0)) if "FA(16:1)" in r.index else np.nan
        fa18_0 = float(r.get("FA(18:0)", 0.0)) if "FA(18:0)" in r.index else np.nan
        fa18_1 = float(r.get("FA(18:1)", 0.0)) if "FA(18:1)" in r.index else np.nan

        sum_ac_long = float(p[ac_long].sum())
        sum_ac_med  = float(p[ac_med].sum())
        sum_ac_short= float(p[ac_short].sum())
        sum_bcaa    = float(p[bcaa].sum())
        sum_aaa     = float(p[aaa].sum())
        sum_aa      = float(p[aa_all].sum())
        sum_gluc_aa = float(p[gluc_aa].sum())
        sum_pc_aa   = float(p[pc_aa].sum())
        sum_pc_ae   = float(p[pc_ae].sum())
        sum_lpc     = float(p[lyso_pc].sum())
        sum_sm      = float(p[sm_all].sum())
        sum_cer     = float(p[cer_all].sum())
        sum_dhcer   = float(p[dhcer].sum())
        sum_hexcer  = float(p[hexcer].sum())
        sum_dg      = float(p[dg_all].sum())
        sum_tg      = float(p[tg_all].sum())
        sum_ce      = float(p[ce_all].sum())
        sum_fa      = float(p[fa_all].sum())
        sum_ba      = float(p[ba_all].sum())

        kyn = float(r.get("Kynurenine", 0.0))
        trp = float(r.get("Trp", 0.0))
        orn = float(r.get("Orn", 0.0))
        arg = float(r.get("Arg", 0.0))
        cit = float(r.get("Cit", 0.0))

        rows.append({
            "Standard_ID": s, "Group": s.split("_")[0], "Rat_ID": int(s.split("_")[1]), "Tissue": s.split("_")[2],
            # Carnitine & Fatty-Acid Beta-Oxidation
            "C0_FreeCarnitine": float(p.get("C0", np.nan)),
            "C2_AcetylCarnitine": float(p.get("C2", np.nan)),
            "AC_Short_Sum": sum_ac_short,
            "AC_Medium_Sum": sum_ac_med,
            "AC_Long_Sum": sum_ac_long,
            "Ratio_CPT1_C16C18_over_C0": (c16 + c18) / max(c0, eps),
            "Ratio_BetaOx_C2_over_C0": c2 / max(c0, eps),
            "Ratio_IncompleteBetaOx_LongAC_over_C2": float(r[ac_long].sum()) / max(c2, eps),
            # Amino Acids, Proteolysis, Muscle Buffers
            "AA_Total_Sum": sum_aa,
            "BCAA_Sum": sum_bcaa,
            "AAA_Sum": sum_aaa,
            "Glucogenic_AA_Sum": sum_gluc_aa,
            "Fischer_Ratio_BCAA_over_PheTyr": float(r[bcaa].sum()) / max(float(r.get("Phe",0)+r.get("Tyr",0)), eps),
            "Ratio_BCAA_Catab_C3C5_over_BCAA": float(r.get("C3",0)+r.get("C5",0)) / max(float(r[bcaa].sum()), eps),
            "Ratio_Kyn_over_Trp": kyn / max(trp, eps),
            "Ratio_Orn_over_Arg": orn / max(arg, eps),
            "Carnosine": float(p.get("Carnosine", np.nan)),
            "Anserine": float(p.get("Anserine", np.nan)),
            "Taurine": float(p.get("Taurine", np.nan)),
            "Creatinine": float(p.get("Creatinine", np.nan)),
            "Met3_His_MyofibBreak": float(p.get("3-Met-His", np.nan)),
            "Lactate": float(p.get("Lac", np.nan)),
            "Succinate": float(p.get("Suc", np.nan)),
            "t4_OH_Pro": float(p.get("t4-OH-Pro", np.nan)),
            "Putrescine": float(p.get("Putrescine", np.nan)),
            "Spermidine": float(p.get("Spermidine", np.nan)),
            "Spermine": float(p.get("Spermine", np.nan)),
            # Lipids, SCD-1 Desaturation, Lipotoxicity & Membranes
            "TG_Total_Sum": sum_tg,
            "DG_Total_Sum": sum_dg,
            "CE_Total_Sum": sum_ce,
            "FA_Free_Sum": sum_fa,
            "PC_aa_Sum": sum_pc_aa,
            "PC_ae_Plasmalogen_Sum": sum_pc_ae,
            "LysoPC_Sum": sum_lpc,
            "Ratio_LysoPC_over_PC_PLA2": float(r[lyso_pc].sum()) / max(float(r[pc_aa].sum() + r[pc_ae].sum()), eps),
            "Ratio_PCae_over_PCaa_Antiox": float(r[pc_ae].sum()) / max(float(r[pc_aa].sum()), eps),
            "SM_Sphingomyelin_Sum": sum_sm,
            "Ceramide_Sum": sum_cer,
            "DihydroCeramide_Sum": sum_dhcer,
            "HexCer_Sum": sum_hexcer,
            "Ratio_Cer_over_SM_SMase": float(r[cer_all].sum()) / max(float(r[sm_all].sum()), eps),
            "Cer_d18_1_18_0": float(p.get("Cer(d18:1/18:0)", np.nan)),
            "Cer_d18_1_16_0": float(p.get("Cer(d18:1/16:0)", np.nan)),
            "Ratio_SCD_PC_MUFA_over_SFA": float(r[pc_mufa].sum()) / max(float(r[pc_sfa].sum()), eps),
            "Ratio_SCD_TG_MUFA_over_SFA": float(r[tg_mufa].sum()) / max(float(r[tg_sfa].sum()), eps),
            "Ratio_SCD_FA18_1_over_18_0": (fa18_1 / max(fa18_0, eps)) if (np.isfinite(fa18_1) and np.isfinite(fa18_0) and fa18_0 > 0) else np.nan,
            "Ratio_TG_PUFA_Share": float(r[tg_pufa].sum()) / max(float(r[tg_all].sum()), eps),
            "BileAcid_Sum": sum_ba,
        })
    return pd.DataFrame(rows)

mus_ind = compute_metab_indicators(met_df[mus20_cols].fillna(0.0), met_mus_pqn, mus20_cols)
mus_ind.to_csv(TAB_DIR / "02_FiveMuscle_Metabolite_Classes_and_Ratios_20Samples.csv", index=False)

# Also compute Blood/Serum indicators (no PQN needed across 4 serum samples, or check raw!)
blood_cols = ["SC_390_Blood", "SE_397_Blood", "OVXC_401_Blood", "OVXE_399_Blood"]
blood_ind = compute_metab_indicators(met_df[blood_cols].fillna(0.0), met_df[blood_cols].fillna(0.0), blood_cols)
blood_ind.to_csv(TAB_DIR / "03_BloodSerum_Metabolite_Classes_and_Ratios_4Samples.csv", index=False)

print("\n=== 8. BASELINE METABOLIC IDENTITY OF THE 5 MUSCLES (Mean of SC/OVXC/OVXE, PQN-normalized) ===")
key_ind = [
    "C0_FreeCarnitine", "C2_AcetylCarnitine", "AC_Long_Sum", "Ratio_CPT1_C16C18_over_C0", "Ratio_BetaOx_C2_over_C0",
    "Carnosine", "Anserine", "Taurine", "BCAA_Sum", "AA_Total_Sum", "t4_OH_Pro",
    "TG_Total_Sum", "DG_Total_Sum", "PC_aa_Sum", "PC_ae_Plasmalogen_Sum", "SM_Sphingomyelin_Sum", "Ceramide_Sum",
    "Ratio_SCD_PC_MUFA_over_SFA", "Ratio_SCD_FA18_1_over_18_0"
]
base_met = mus_ind[mus_ind["Group"].isin(["SC", "OVXC", "OVXE"])].groupby("Tissue")[key_ind].mean().loc[MUSCLES]
print(base_met.round(2).T.to_string())

# Compute log2FC (OVXE vs SC, OVXC vs SC, OVXE vs OVXC, SE vs SC) for every metabolic class/ratio across the 5 muscles + Blood!
def lfc_ind_table(ind_df: pd.DataFrame, tissues: list[str], g_num: str, g_den: str, cols: list[str]) -> pd.DataFrame:
    out = []
    idx = ind_df.set_index(["Tissue", "Group"])
    for c in cols:
        rec = {"Indicator": c}
        for t in tissues:
            v1 = float(idx.loc[(t, g_num), c])
            v0 = float(idx.loc[(t, g_den), c])
            rec[t] = round(float(np.log2((v1 + 1e-6) / (v0 + 1e-6))), 3) if (np.isfinite(v1) and np.isfinite(v0) and v1 >= 0 and v0 >= 0) else np.nan
        out.append(rec)
    return pd.DataFrame(out)

all_ind_cols = [c for c in mus_ind.columns if c not in ("Standard_ID", "Group", "Rat_ID", "Tissue")]
comb_ind = pd.concat([mus_ind, blood_ind], ignore_index=True)
lfc_met_oesc = lfc_ind_table(comb_ind, MUSCLES + ["Blood"], "OVXE", "SC", all_ind_cols)
lfc_met_ocsc = lfc_ind_table(comb_ind, MUSCLES + ["Blood"], "OVXC", "SC", all_ind_cols)
lfc_met_oeoc = lfc_ind_table(comb_ind, MUSCLES + ["Blood"], "OVXE", "OVXC", all_ind_cols)
lfc_met_sesc = lfc_ind_table(comb_ind, MUSCLES + ["Blood"], "SE", "SC", all_ind_cols)

lfc_met_oesc.to_csv(TAB_DIR / "04a_FiveMuscle_and_Blood_MetabIndicators_log2FC_OVXE_vs_SC.csv", index=False)
lfc_met_ocsc.to_csv(TAB_DIR / "04b_FiveMuscle_and_Blood_MetabIndicators_log2FC_OVXC_vs_SC.csv", index=False)
lfc_met_oeoc.to_csv(TAB_DIR / "04c_FiveMuscle_and_Blood_MetabIndicators_log2FC_OVXE_vs_OVXC.csv", index=False)

print("\n=== 9. METABOLIC CLASS & RATIO SHIFT (log2FC OVXE vs SC: 5 MUSCLES + BLOOD SERUM!) ===")
print(lfc_met_oesc.to_string(index=False))

print("\n=== 10. METABOLIC CLASS & RATIO SHIFT (log2FC OVXE vs OVXC: 2ND-HIT ETHANOL ON OVX!) ===")
print(lfc_met_oeoc.to_string(index=False))

# ------------------------------------------------------------------------------
# 4. Pair Metabolome Shifts Directly with 5-Muscle Transcriptome & 3 Muscle Traits!
# ------------------------------------------------------------------------------
m5_traits = pd.read_csv(FIVE_M_DIR / "tables" / "13_Definitive_FiveMuscle_Traits_vs_BoneAxis_Master.csv").set_index("Muscle")
mod16 = pd.read_csv(FIVE_M_DIR / "tables" / "12_Definitive_16Modules_NucDESeq2_5Muscles.csv").set_index("Module")
pan_rna = pd.read_csv(FIVE_M_DIR / "tables" / "16_Key_Myokines_Estrogen_Atrophy_Fiber_ECM_5Muscles.csv").set_index("Gene")

# Load nuclear-PC DESeq2 muscle RNA expression to pull exact metabolic enzymes!
rc_all = pd.read_csv(R21_DIR / "quantification" / "R21FNQ0722_40samples_Raw_Counts.tsv", sep="\t")
nuc = rc_all[(rc_all["GTF_Chrom"] != "chrM") & (rc_all["gene_biotype"] == "protein_coding")].set_index("Gene_ID")

def deseq_norm_df(mat: pd.DataFrame) -> pd.DataFrame:
    M = mat.to_numpy(float)
    with np.errstate(divide="ignore"):
        geo = np.exp(np.nanmean(np.where(M > 0, np.log(M), np.nan), axis=1))
    valid = np.all(M > 0, axis=1) & (geo >= 10)
    sf = np.median(M[valid] / geo[valid, None], axis=0)
    sf = sf / np.exp(np.mean(np.log(sf)))
    return pd.DataFrame(M / sf[None, :], index=mat.index, columns=mat.columns)

l2_pm = pd.DataFrame(index=nuc.index, columns=mus15_cols, dtype=float)
for m in MUSCLES:
    cols = [f"SC_390_{m}", f"OVXC_401_{m}", f"OVXE_399_{m}"]
    l2_pm[cols] = np.log2(deseq_norm_df(nuc[cols]) + 1.0)
best_gid = nuc[mus15_cols].mean(axis=1).groupby(nuc["Gene_Symbol"]).idxmax()
sym_pm = l2_pm.loc[best_gid.values].set_index(best_gid.index)
rna_oe_sc = pd.DataFrame({m: sym_pm[f"OVXE_399_{m}"] - sym_pm[f"SC_390_{m}"] for m in MUSCLES})
rna_oe_oc = pd.DataFrame({m: sym_pm[f"OVXE_399_{m}"] - sym_pm[f"OVXC_401_{m}"] for m in MUSCLES})

# Check direct same-rat Transcriptome Enzyme <-> Metabolite Indicator coupling across the 5 muscles!
ENZYME_METAB_PAIRS = [
    ("Scd", "Ratio_SCD_PC_MUFA_over_SFA", "SCD-1 Lipid Desaturation (PC MUFA/SFA)"),
    ("Scd", "Ratio_SCD_TG_MUFA_over_SFA", "SCD-1 Lipid Desaturation (TG MUFA/SFA)"),
    ("Scd", "TG_Total_Sum", "Lipogenesis / Intramuscular TG"),
    ("Fasn", "TG_Total_Sum", "De Novo Lipogenesis -> TG"),
    ("Fasn", "DG_Total_Sum", "De Novo Lipogenesis -> DG"),
    ("Cpt1b", "Ratio_CPT1_C16C18_over_C0", "CPT-1b Mitochondrial FA Import"),
    ("Cpt1b", "AC_Long_Sum", "Long-Chain Acylcarnitine Pool"),
    ("Acadm", "AC_Medium_Sum", "Medium-Chain Beta-Oxidation"),
    ("Ppargc1a", "Ratio_BetaOx_C2_over_C0", "PGC1a -> Beta-Oxidation (C2/C0)"),
    ("Bcat2", "BCAA_Sum", "BCAA Transamination -> Muscle BCAA"),
    ("Bckdha", "Ratio_BCAA_Catab_C3C5_over_BCAA", "BCKDH -> BCAA Catabolic Flux (C3+C5/BCAA)"),
    ("Sptlc1", "Ceramide_Sum", "De Novo Ceramide Synthesis"),
    ("Sptlc2", "Ceramide_Sum", "De Novo Ceramide Synthesis (Sptlc2)"),
    ("Cers1", "Cer_d18_1_18_0", "Muscle C18:0 Ceramide Synthase (CerS1)"),
    ("Degs1", "Ceramide_Sum", "Dihydroceramide Desaturase -> Ceramide"),
    ("Carns1", "Carnosine", "Carnosine Synthase -> Carnosine"),
    ("Col1a1", "t4_OH_Pro", "Collagen Synthesis -> Hydroxyproline"),
    ("Trim63", "AA_Total_Sum", "MuRF1 Proteolysis -> Free AA Pool"),
    ("Fbxo32", "BCAA_Sum", "Atrogin-1 -> BCAA Pool"),
    ("Odc1", "Putrescine", "Polyamine Synthesis (ODC1 -> Putrescine)"),
    ("Srm", "Spermidine", "Polyamine Synthesis (SRM -> Spermidine)"),
]

pair_rows = []
for g, mind, desc in ENZYME_METAB_PAIRS:
    if g not in rna_oe_sc.index:
        continue
    m_oe = lfc_met_oesc.set_index("Indicator").loc[mind, MUSCLES].to_numpy(float)
    m_ev = lfc_met_oeoc.set_index("Indicator").loc[mind, MUSCLES].to_numpy(float)
    r_oe = rna_oe_sc.loc[g, MUSCLES].to_numpy(float)
    r_ev = rna_oe_oc.loc[g, MUSCLES].to_numpy(float)
    # Also baseline correlation across 5 muscles!
    b_r = np.array([sym_pm.loc[g, [f"SC_390_{m}", f"OVXC_401_{m}", f"OVXE_399_{m}"]].mean() for m in MUSCLES])
    b_m = mus_ind[mus_ind["Group"].isin(["SC", "OVXC", "OVXE"])].groupby("Tissue")[mind].mean().loc[MUSCLES].to_numpy(float)
    pair_rows.append({
        "Enzyme_Gene": g, "Metabolite_Indicator": mind, "Pathway": desc,
        "Baseline_5M_Spearman": round(float(stats.spearmanr(b_r, b_m)[0]), 3) if np.all(np.isfinite(b_m)) else np.nan,
        "OESC_5M_Spearman": round(float(stats.spearmanr(r_oe, m_oe)[0]), 3) if np.all(np.isfinite(m_oe)) else np.nan,
        "OEOC_5M_Spearman": round(float(stats.spearmanr(r_ev, m_ev)[0]), 3) if np.all(np.isfinite(m_ev)) else np.nan,
        "Soleus_RNA_OESC": round(float(r_oe[0]), 2), "Soleus_Met_OESC": round(float(m_oe[0]), 2),
        "TA_RNA_OESC": round(float(r_oe[2]), 2), "TA_Met_OESC": round(float(m_oe[2]), 2),
        "Soleus_RNA_OEOC": round(float(r_ev[0]), 2), "Soleus_Met_OEOC": round(float(m_ev[0]), 2),
        "TA_RNA_OEOC": round(float(r_ev[2]), 2), "TA_Met_OEOC": round(float(m_ev[2]), 2),
    })
pair_df = pd.DataFrame(pair_rows)
pair_df.to_csv(TAB_DIR / "05_SameRat_Enzyme_Metabolite_Coupling_5Muscles.csv", index=False)
print("\n=== 11. DIRECT SAME-RAT ENZYME (RNA) <-> METABOLITE COUPLING ACROSS 5 MUSCLES ===")
print(pair_df[["Enzyme_Gene", "Metabolite_Indicator", "Baseline_5M_Spearman", "OESC_5M_Spearman", "OEOC_5M_Spearman", "Soleus_RNA_OESC", "Soleus_Met_OESC", "TA_RNA_OESC", "TA_Met_OESC"]].to_string(index=False))

# Check Metabolite Class Shifts vs the 3 Muscle Traits (White/Red, Bone Proximity, Muscle Size) & Bone-TA Axis!
met_trait_rows = []
for mind in ["C0_FreeCarnitine", "C2_AcetylCarnitine", "AC_Long_Sum", "Ratio_CPT1_C16C18_over_C0", "Ratio_BetaOx_C2_over_C0",
             "Ratio_IncompleteBetaOx_LongAC_over_C2", "AA_Total_Sum", "BCAA_Sum", "Ratio_Kyn_over_Trp", "Carnosine", "Taurine", "t4_OH_Pro",
             "TG_Total_Sum", "DG_Total_Sum", "PC_aa_Sum", "PC_ae_Plasmalogen_Sum", "LysoPC_Sum", "SM_Sphingomyelin_Sum",
             "Ceramide_Sum", "Cer_d18_1_18_0", "Ratio_Cer_over_SM_SMase", "Ratio_SCD_PC_MUFA_over_SFA", "Ratio_SCD_TG_MUFA_over_SFA"]:
    y_oe = lfc_met_oesc.set_index("Indicator").loc[mind, MUSCLES].to_numpy(float)
    y_ev = lfc_met_oeoc.set_index("Indicator").loc[mind, MUSCLES].to_numpy(float)
    if not (np.all(np.isfinite(y_oe)) and np.all(np.isfinite(y_ev))):
        continue
    met_trait_rows.append({
        "Indicator": mind,
        "OESC_vs_WhiteIndex": round(float(stats.spearmanr(m5_traits.loc[MUSCLES, "White_minus_Red_Index"], y_oe)[0]), 3),
        "OESC_vs_BoneProx":   round(float(stats.spearmanr(m5_traits.loc[MUSCLES, "Bone_Prox_Rank"], y_oe)[0]), 3),
        "OESC_vs_Size":       round(float(stats.spearmanr(m5_traits.loc[MUSCLES, "log10_Mass_mg"], y_oe)[0]), 3),
        "OESC_vs_BoneTA4Ax":  round(float(stats.spearmanr(m5_traits.loc[MUSCLES, "Repro_4CanonAxes_Clean_MeanDir"], y_oe)[0]), 3),
        "OEOC_vs_WhiteIndex": round(float(stats.spearmanr(m5_traits.loc[MUSCLES, "White_minus_Red_Index"], y_ev)[0]), 3),
        "OEOC_vs_BoneProx":   round(float(stats.spearmanr(m5_traits.loc[MUSCLES, "Bone_Prox_Rank"], y_ev)[0]), 3),
        "OEOC_vs_Size":       round(float(stats.spearmanr(m5_traits.loc[MUSCLES, "log10_Mass_mg"], y_ev)[0]), 3),
        "OEOC_vs_BoneTA4Ax":  round(float(stats.spearmanr(m5_traits.loc[MUSCLES, "ZeroBatch_OEOC_4Canon_MeanDir"], y_ev)[0]), 3),
        "Soleus_OESC": round(float(y_oe[0]), 2), "EDL_OESC": round(float(y_oe[1]), 2),
        "TA_OESC": round(float(y_oe[2]), 2), "Femoral_OESC": round(float(y_oe[3]), 2), "Gastroc_OESC": round(float(y_oe[4]), 2),
    })
met_trait_df = pd.DataFrame(met_trait_rows)
met_trait_df.to_csv(TAB_DIR / "06_Metabolome_Shifts_vs_MuscleTraits_and_BoneAxis.csv", index=False)
print("\n=== 12. METABOLOME SHIFT vs 3 MUSCLE TRAITS & BONE-TA AXIS (Spearman across n=5 muscles) ===")
print(met_trait_df.to_string(index=False))

# Also save individual metabolite OVXE vs SC & OVXE vs OVXC matrix for all muscle-detected analytes
indiv_oesc = pd.DataFrame({m: met_mus_l2[f"OVXE_399_{m}"] - met_mus_l2[f"SC_390_{m}"] for m in MUSCLES})
indiv_oesc.insert(0, "Class", ameta_df.loc[indiv_oesc.index, "Class"])
indiv_oesc["Red_Minus_Fast4"] = indiv_oesc["Soleus"] - indiv_oesc[["EDL", "TA", "Femoral", "Gastroc"]].mean(axis=1)
indiv_oesc["Small_Minus_Large"] = indiv_oesc[["Soleus", "EDL"]].mean(axis=1) - indiv_oesc[["Femoral", "Gastroc"]].mean(axis=1)
indiv_oesc["Shaft_Minus_Distant"] = indiv_oesc[["TA", "Femoral"]].mean(axis=1) - indiv_oesc["Gastroc"]
indiv_oesc.to_csv(TAB_DIR / "07_Individual_Muscle_Metabolites_PQN_log2FC_OVXE_vs_SC.csv")

# Check overall metabolome divergence magnitude (RMS log2FC & N>=2-fold) across 5 muscles!
print("\n=== 13. GLOBAL METABOLOME RESPONSIVENESS ACROSS 5 MUSCLES (n=%d detected analytes, PQN-normalized) ===" % len(valid_mus_analytes))
for m in MUSCLES:
    v_oe = met_mus_l2[f"OVXE_399_{m}"] - met_mus_l2[f"SC_390_{m}"]
    v_oc = met_mus_l2[f"OVXC_401_{m}"] - met_mus_l2[f"SC_390_{m}"]
    v_ev = met_mus_l2[f"OVXE_399_{m}"] - met_mus_l2[f"OVXC_401_{m}"]
    print(f"  {m:8s} | OVXE/SC: RMS={np.sqrt(np.mean(v_oe**2)):.3f}, >=2F={int((v_oe.abs()>=1).sum()):3d} (Up {int((v_oe>=1).sum()):3d} / Dn {int((v_oe<=-1).sum()):3d}) | OVXC/SC: RMS={np.sqrt(np.mean(v_oc**2)):.3f} | OVXE/OVXC: RMS={np.sqrt(np.mean(v_ev**2)):.3f}, >=2F={int((v_ev.abs()>=1).sum()):3d}")
print("\nPairwise Spearman Correlation of Muscle Metabolome OVXE vs SC (n=%d analytes):" % len(valid_mus_analytes))
print(indiv_oesc[MUSCLES].corr(method="spearman").round(3))
indiv_oeoc = pd.DataFrame({m: met_mus_l2[f"OVXE_399_{m}"] - met_mus_l2[f"OVXC_401_{m}"] for m in MUSCLES})
print("\nPairwise Spearman Correlation of Muscle Metabolome OVXE vs OVXC:")
print(indiv_oeoc.corr(method="spearman").round(3))
