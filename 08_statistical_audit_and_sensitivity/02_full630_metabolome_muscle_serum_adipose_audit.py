# -*- coding: utf-8 -*-
"""
02_full630_metabolome_muscle_serum_adipose_audit.py
Pillar 2: Unbiased Full 630-Analyte Forensic Screen of Muscle -> Blood(Serum) -> Adipose (iWAT & BAT)
Metabolic Stress Relay with strict LOD/LLOQ grading, 3-way normalization sensitivity,
Liver specificity controls, and >=LOD-only Organ <-> Blood <-> Adipose partial correlations.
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
OUT_DIR = BASE / "outputs" / "Muscle_Serum_Adipose_Axis_DeepAnalysis_2026-12-09"
TAB_DIR = OUT_DIR / "tables"
TAB_DIR.mkdir(parents=True, exist_ok=True)

RAT_TO_GRP = {"390": "SC", "397": "SE", "401": "OVXC", "399": "OVXE"}
GRPS = ["SC", "SE", "OVXC", "OVXE"]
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
MUSCLES = ["Soleus", "EDL", "TA", "Femoral", "Gastroc"]
WHITE4  = ["EDL", "TA", "Femoral", "Gastroc"]
CLEAN_ORGANS = ["Soleus", "EDL", "TA", "Femoral", "Gastroc", "iWAT", "BAT", "Liver", "Pancreas"]

# 1. Load Raw Biocrates MxP Quant 500 Data (630 analytes x 44 samples)
wb = openpyxl.load_workbook(METAB_XLSX, data_only=True)
ws = wb["Raw data"]

smeta = []
col_indices = list(range(29, 73))
for c in col_indices:
    sid_raw = str(ws.cell(5, c).value).strip()
    desc = str(ws.cell(6, c).value).strip()
    sub_name = str(ws.cell(7, c).value).strip()
    rat = desc.split("-")[0].strip()
    grp = RAT_TO_GRP[rat]
    tis = next(v for k, v in TIS_MAP if k.lower() in sub_name.lower())
    smeta.append({
        "Col_Idx": c, "Metab_Sample_No": sid_raw, "Raw_Desc": desc,
        "Submission_Name": sub_name, "Group": grp, "Rat_ID": int(rat),
        "Tissue": tis, "Standard_ID": f"{grp}_{rat}_{tis}",
    })
smeta_df = pd.DataFrame(smeta)

ameta_rows, mat_rows = [], []
for r in range(9, ws.max_row + 1):
    name = ws.cell(r, 1).value
    cls  = ws.cell(r, 2).value
    if name is None or cls is None:
        continue
    name = str(name).strip()
    cls  = str(cls).strip()
    hmdb = str(ws.cell(r, 3).value or "").strip()
    lod  = ws.cell(r, 23).value
    uloq = ws.cell(r, 24).value
    lloq = ws.cell(r, 25).value
    g_lc = str(ws.cell(r, 27).value or "").strip()
    g_fia = str(ws.cell(r, 28).value or "").strip()
    vals = []
    for c in col_indices:
        v = ws.cell(r, c).value
        vals.append(float(v) if isinstance(v, (int, float)) else 0.0)
    ameta_rows.append({
        "Analyte": name, "Class": cls, "HMDB_ID": hmdb,
        "LOD_uM": float(lod) if isinstance(lod, (int, float)) else np.nan,
        "LLOQ_uM": float(lloq) if isinstance(lloq, (int, float)) else np.nan,
        "ULOQ_uM": float(uloq) if isinstance(uloq, (int, float)) else np.nan,
        "Quant_Grade": g_lc if g_lc else g_fia,
    })
    mat_rows.append(vals)

ameta = pd.DataFrame(ameta_rows)
raw_df = pd.DataFrame(mat_rows, index=ameta["Analyte"].values, columns=smeta_df["Standard_ID"].values)
if raw_df.index.duplicated().any():
    raw_df = raw_df.groupby(level=0).first()
    ameta = ameta.drop_duplicates("Analyte")
ameta = ameta.set_index("Analyte")
print(f"Loaded Biocrates MxP Quant 500: {raw_df.shape[0]} analytes x {raw_df.shape[1]} samples")

# Helper: extract 4-group DataFrame (columns SC, SE, OVXC, OVXE) for any organ
def get_organ_raw(org: str) -> pd.DataFrame:
    cols = [f"SC_390_{org}", f"SE_397_{org}", f"OVXC_401_{org}", f"OVXE_399_{org}"]
    df = raw_df[cols].copy()
    df.columns = GRPS
    return df

# Per-organ Standard PQN and Robust PQN (excluding <LOD in >25% & contamination-prone analytes like Carnosine/Anserine/BA/DG/TG)
CONTAM_EXCLUDE_FOR_ROBPQN = {"Carnosine", "Anserine"}
def normalize_organ(org: str) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict]:
    r = get_organ_raw(org)
    if org == "Blood":
        return r, r.copy(), r.copy(), {"std": {g: 1.0 for g in GRPS}, "rob": {g: 1.0 for g in GRPS}}
    lod = ameta["LOD_uM"].fillna(0.0)
    # Standard PQN: nonzero in >=75%
    ok_std = (r > 0).mean(axis=1) >= 0.75
    ref_std = r.loc[ok_std].median(axis=1)
    ref_std = ref_std[ref_std > 0]
    sf_std = r.loc[ref_std.index].div(ref_std, axis=0).median(axis=0)
    sf_std = sf_std / np.exp(np.mean(np.log(sf_std)))
    p_std = r.div(sf_std, axis=1)

    # Robust PQN: >=LOD in 4/4 AND excluding contamination-sensitive classes for non-liver/non-muscle
    ge_lod_all = r.ge(lod, axis=0).all(axis=1) & (r > 0).all(axis=1)
    if org in ("iWAT", "BAT", "Pancreas", "Fat"):
        ok_rob = ge_lod_all & (~ameta.index.isin(CONTAM_EXCLUDE_FOR_ROBPQN)) & (~ameta["Class"].isin(["Bile Acids", "Diacylglycerols", "Triacylglycerols"]))
    else:
        ok_rob = ge_lod_all
    if ok_rob.sum() < 30:
        ok_rob = ok_std
    ref_rob = r.loc[ok_rob].median(axis=1)
    ref_rob = ref_rob[ref_rob > 0]
    sf_rob = r.loc[ref_rob.index].div(ref_rob, axis=0).median(axis=0)
    sf_rob = sf_rob / np.exp(np.mean(np.log(sf_rob)))
    p_rob = r.div(sf_rob, axis=1)
    return r, p_std, p_rob, {"std": sf_std.to_dict(), "rob": sf_rob.to_dict(), "n_rob_anchors": int(ok_rob.sum())}

org_raw, org_std, org_rob, org_sf = {}, {}, {}, {}
for org in CLEAN_ORGANS + ["Fat", "Blood"]:
    org_raw[org], org_std[org], org_rob[org], org_sf[org] = normalize_organ(org)

# Print forensic contamination audit on Fat, iWAT, BAT
print("\n=== FORENSIC MUSCLE-CONTAMINATION CHECK ON ADIPOSE METABOLOME SAMPLES ===")
for org in ["Fat", "iWAT", "BAT"]:
    c_row = org_raw[org].loc["Carnosine"]
    a_row = org_raw[org].loc["Anserine"]
    tg_row = org_raw[org].loc[ameta["Class"] == "Triacylglycerols"].sum()
    print(f"  {org:5s} | Carnosine: " + ", ".join(f"{g}={c_row[g]:.2f}" for g in GRPS) +
          " | Anserine: " + ", ".join(f"{g}={a_row[g]:.2f}" for g in GRPS) +
          " | TG_sum: " + ", ".join(f"{g}={tg_row[g]:.0f}" for g in GRPS))

# ------------------------------------------------------------------------------
# 2. TABLE 02a: FULL 630-ANALYTE BLOOD/SERUM STRICT LOD/LLOQ AUDIT + CROSS-ORGAN CONCORDANCE
# ------------------------------------------------------------------------------
bld = org_raw["Blood"]
lod_s  = ameta["LOD_uM"]
lloq_s = ameta["LLOQ_uM"]
uloq_s = ameta["ULOQ_uM"]

def safe_lfc(num: float, den: float) -> float:
    if not (np.isfinite(num) and np.isfinite(den)) or num <= 0 or den <= 0:
        return np.nan
    return float(np.log2(num / den))

def organ_lfc_and_lod(org: str, analyte: str, g1: str, g0: str, mode: str = "rob") -> tuple[float, bool, bool]:
    r = org_raw[org].loc[analyte]
    m = {"raw": org_raw[org], "std": org_std[org], "rob": org_rob[org]}[mode].loc[analyte]
    lod_v = float(lod_s.loc[analyte]) if pd.notna(lod_s.loc[analyte]) else 0.0
    lloq_v = float(lloq_s.loc[analyte]) if pd.notna(lloq_s.loc[analyte]) else lod_v
    ok_lod = (r[g1] > 0) and (r[g0] > 0) and (r[g1] >= lod_v) and (r[g0] >= lod_v)
    ok_lloq = (r[g1] > 0) and (r[g0] > 0) and (r[g1] >= lloq_v) and (r[g0] >= lloq_v)
    return safe_lfc(float(m[g1]), float(m[g0])), bool(ok_lod), bool(ok_lloq)

rows_02a = []
for a in raw_df.index:
    cls = ameta.loc[a, "Class"]
    lod_v = float(lod_s.loc[a]) if pd.notna(lod_s.loc[a]) else np.nan
    lloq_v = float(lloq_s.loc[a]) if pd.notna(lloq_s.loc[a]) else np.nan
    uloq_v = float(uloq_s.loc[a]) if pd.notna(uloq_s.loc[a]) else np.nan
    bv = bld.loc[a]
    qgrade = str(ameta.loc[a, "Quant_Grade"]).strip()
    eff_lod = lod_v if (np.isfinite(lod_v) and lod_v > 0) else 0.0
    has_lloq = np.isfinite(lloq_v) and (lloq_v > 0)
    eff_lloq = max(eff_lod, lloq_v) if has_lloq else np.nan
    n_pos  = int((bv > 0).sum())
    n_lod  = int(((bv > 0) & (bv >= eff_lod)).sum())
    n_lloq = int(((bv > 0) & (bv >= eff_lloq)).sum()) if has_lloq else 0
    n_in_qr = int(((bv >= eff_lloq) & (bv <= (uloq_v if (np.isfinite(uloq_v) and uloq_v > 0) else np.inf))).sum()) if has_lloq else 0

    if qgrade == "Not Validated":
        grade = "Grade_NV_NotValidated"
    elif has_lloq and n_lloq == 4:
        grade = "Grade_A_4of4_LLOQ"
    elif n_lod == 4:
        grade = "Grade_B_4of4_LOD"
    elif n_lod >= 2:
        grade = "Grade_C_Partial_LOD"
    else:
        grade = "Grade_D_Below_LOD"

    b_oesc = safe_lfc(bv["OVXE"], bv["SC"])
    b_oeoc = safe_lfc(bv["OVXE"], bv["OVXC"])
    b_ocsc = safe_lfc(bv["OVXC"], bv["SC"])
    b_sesc = safe_lfc(bv["SE"],   bv["SC"])
    b_int  = (b_oeoc - b_sesc) if (np.isfinite(b_oeoc) and np.isfinite(b_sesc)) else np.nan

    # Same-analyte Robust-PQN & Raw log2FC across Soleus, White4 (TA/EDL/Femoral/Gastroc), iWAT, BAT, Liver
    rec = {
        "Analyte": a, "Class": cls, "HMDB_ID": ameta.loc[a, "HMDB_ID"], "Quant_Grade": ameta.loc[a, "Quant_Grade"],
        "LOD_uM": lod_v, "LLOQ_uM": lloq_v, "ULOQ_uM": uloq_v,
        "Blood_SC_uM": bv["SC"], "Blood_SE_uM": bv["SE"], "Blood_OVXC_uM": bv["OVXC"], "Blood_OVXE_uM": bv["OVXE"],
        "Blood_N_ge_LOD": n_lod, "Blood_N_ge_LLOQ": n_lloq, "Blood_N_in_QuantRange": n_in_qr,
        "Blood_Audit_Grade": grade,
        "Blood_OESC_lfc": round(b_oesc, 3) if np.isfinite(b_oesc) else np.nan,
        "Blood_OEOC_lfc": round(b_oeoc, 3) if np.isfinite(b_oeoc) else np.nan,
        "Blood_OCSC_lfc": round(b_ocsc, 3) if np.isfinite(b_ocsc) else np.nan,
        "Blood_SESC_lfc": round(b_sesc, 3) if np.isfinite(b_sesc) else np.nan,
        "Blood_2x2_Int":  round(b_int, 3)  if np.isfinite(b_int)  else np.nan,
    }

    for contrast, g1, g0 in [("OESC", "OVXE", "SC"), ("OEOC", "OVXE", "OVXC")]:
        w4_vals, w4_raw_vals, w4_lod = [], [], 0
        for m in WHITE4:
            lv_r, ok_l, _ = organ_lfc_and_lod(m, a, g1, g0, "rob")
            lv_raw, _, _  = organ_lfc_and_lod(m, a, g1, g0, "raw")
            if ok_l and np.isfinite(lv_r):
                w4_vals.append(lv_r)
                w4_raw_vals.append(lv_raw)
                w4_lod += 1
        rec[f"White4_N_LOD_{contrast}"] = w4_lod
        rec[f"White4_MeanRob_{contrast}"] = round(float(np.mean(w4_vals)), 3) if w4_lod >= 2 else np.nan
        rec[f"White4_MeanRaw_{contrast}"] = round(float(np.mean(w4_raw_vals)), 3) if w4_lod >= 2 else np.nan
        # Count white4 agreeing with Blood sign
        b_ref = b_oesc if contrast == "OESC" else b_oeoc
        if np.isfinite(b_ref) and w4_lod >= 2:
            rec[f"White4_AgreeBlood_{contrast}"] = int(sum(np.sign(v) == np.sign(b_ref) for v in w4_vals))
        else:
            rec[f"White4_AgreeBlood_{contrast}"] = np.nan

        for org in ["Soleus", "TA", "iWAT", "BAT", "Liver"]:
            lv_rob, ok_l, _ = organ_lfc_and_lod(org, a, g1, g0, "rob")
            lv_std, _, _    = organ_lfc_and_lod(org, a, g1, g0, "std")
            lv_raw, _, _    = organ_lfc_and_lod(org, a, g1, g0, "raw")
            rec[f"{org}_Rob_{contrast}"] = round(lv_rob, 3) if (ok_l and np.isfinite(lv_rob)) else np.nan
            rec[f"{org}_3WayInv_{contrast}"] = bool(
                ok_l and np.isfinite(lv_rob) and np.isfinite(lv_std) and np.isfinite(lv_raw)
                and (np.sign(lv_rob) == np.sign(lv_std) == np.sign(lv_raw))
            )
    rows_02a.append(rec)

df_02a = pd.DataFrame(rows_02a)
df_02a.to_csv(TAB_DIR / "02a_Full630_Blood_Forensic_Audit_and_CrossOrgan_Map.csv", index=False)

print("\n=== BLOOD/SERUM 630-ANALYTE FORENSIC AUDIT GRADE SUMMARY ===")
print(df_02a["Blood_Audit_Grade"].value_counts().to_string())
print("\nBy Metabolite Class (Grade A [4/4>=LLOQ] & Grade B [4/4>=LOD]):")
print(pd.crosstab(df_02a["Class"], df_02a["Blood_Audit_Grade"]).to_string())

# ------------------------------------------------------------------------------
# 3. TABLE 02b: STRICT CANDIDATE RELAY SCREEN (Muscle -> Blood -> Adipose vs Liver-Dominant vs Muscle-Only)
# ------------------------------------------------------------------------------
# Screen ALL Grade A & Grade B Blood analytes (4/4 >= LOD in Blood) + separately track strong White4 muscle signals that FAIL to enter Blood!
relay_rows = []
for _, row in df_02a.iterrows():
    a = row["Analyte"]
    grade = row["Blood_Audit_Grade"]
    for contrast in ("OESC", "OEOC"):
        b_lfc = row[f"Blood_{contrast}_lfc"]
        w4_lfc = row[f"White4_MeanRob_{contrast}"]
        sol_lfc = row[f"Soleus_Rob_{contrast}"]
        ta_lfc = row[f"TA_Rob_{contrast}"]
        iw_lfc = row[f"iWAT_Rob_{contrast}"]
        bt_lfc = row[f"BAT_Rob_{contrast}"]
        lv_lfc = row[f"Liver_Rob_{contrast}"]
        w4_n = row[f"White4_N_LOD_{contrast}"]
        w4_ag = row[f"White4_AgreeBlood_{contrast}"]

        # Classify every analyte with meaningful shift in either Blood (>=0.30, Grade A/B) OR White4 (>=0.80, >=3/4 >=LOD)
        blood_pass = grade in ("Grade_A_4of4_LLOQ", "Grade_B_4of4_LOD") and pd.notna(b_lfc) and abs(b_lfc) >= 0.30
        mus_strong = pd.notna(w4_lfc) and w4_n >= 3 and abs(w4_lfc) >= 0.80
        if not (blood_pass or mus_strong):
            continue

        # Determine mechanistic relay category
        cat = "Other"
        if blood_pass:
            sgn = np.sign(b_lfc)
            w_same  = pd.notna(w4_lfc) and (np.sign(w4_lfc) == sgn) and (abs(w4_lfc) >= 0.25) and (w4_ag >= 3)
            lv_same = pd.notna(lv_lfc) and (np.sign(lv_lfc) == sgn) and (abs(lv_lfc) >= 0.25)
            iw_same = pd.notna(iw_lfc) and (np.sign(iw_lfc) == sgn) and (abs(iw_lfc) >= 0.25)
            bt_same = pd.notna(bt_lfc) and (np.sign(bt_lfc) == sgn) and (abs(bt_lfc) >= 0.25)
            ad_same = iw_same or bt_same
            if w_same and ad_same and not lv_same:
                cat = "1_Muscle_Specific_to_Blood_Adipose"
            elif w_same and ad_same and lv_same:
                cat = "2_Systemic_Muscle_Liver_Blood_Adipose"
            elif lv_same and ad_same and not w_same:
                cat = "3_Liver_Dominant_to_Blood_Adipose"
            elif ad_same and not w_same and not lv_same:
                cat = "4_Adipose_Blood_Mirror_Not_Muscle"
            elif w_same and not ad_same:
                cat = "5_Muscle_to_Blood_Not_Adipose"
            elif lv_same and not ad_same:
                cat = "6_Liver_to_Blood_Not_Adipose"
            else:
                cat = "7_Blood_Only_Shift"
        else:
            # Strong White4 shift but Blood flat (<0.30) or <LOD!
            if grade in ("Grade_A_4of4_LLOQ", "Grade_B_4of4_LOD"):
                cat = "8_Muscle_Local_Only_Blood_Flat"
            else:
                cat = "9_Muscle_Local_Only_Blood_BelowLOD"

        sol_spared = (pd.notna(w4_lfc) and pd.notna(sol_lfc) and ((np.sign(sol_lfc) != np.sign(w4_lfc)) or (abs(sol_lfc) < 0.4 * abs(w4_lfc))))
        relay_rows.append({
            "Contrast": contrast, "Relay_Category": cat,
            "Analyte": a, "Class": row["Class"], "Blood_Audit_Grade": grade,
            "Blood_SC_uM": round(row["Blood_SC_uM"], 3), "Blood_OVXC_uM": round(row["Blood_OVXC_uM"], 3),
            "Blood_OVXE_uM": round(row["Blood_OVXE_uM"], 3), "LOD_uM": row["LOD_uM"], "LLOQ_uM": row["LLOQ_uM"],
            "Blood_lfc": b_lfc, "White4_N_LOD": w4_n, "White4_MeanRob_lfc": w4_lfc, "White4_MeanRaw_lfc": row[f"White4_MeanRaw_{contrast}"],
            "TA_Rob_lfc": ta_lfc, "Soleus_Rob_lfc": sol_lfc, "Soleus_Spared": bool(sol_spared),
            "iWAT_Rob_lfc": iw_lfc, "iWAT_3WayInv": row[f"iWAT_3WayInv_{contrast}"],
            "BAT_Rob_lfc": bt_lfc, "BAT_3WayInv": row[f"BAT_3WayInv_{contrast}"],
            "Liver_Rob_lfc": lv_lfc, "Liver_3WayInv": row[f"Liver_3WayInv_{contrast}"],
        })

df_02b = pd.DataFrame(relay_rows).sort_values(["Contrast", "Relay_Category", "Blood_lfc"], ascending=[True, True, False])
df_02b.to_csv(TAB_DIR / "02b_Muscle_Blood_Adipose_Relay_Candidates_Audited.csv", index=False)

print("\n=== RELAY CATEGORY COUNTS (STRICT >=LOD BLOOD & MUSCLE SCREEN) ===")
print(pd.crosstab(df_02b["Relay_Category"], df_02b["Contrast"]).to_string())

print("\n--- Top Category 1 (Muscle-Specific -> Blood -> Adipose) & Category 2 (Systemic Muscle+Liver -> Blood -> Adipose) ---")
c12 = df_02b[df_02b["Relay_Category"].isin(["1_Muscle_Specific_to_Blood_Adipose", "2_Systemic_Muscle_Liver_Blood_Adipose", "5_Muscle_to_Blood_Not_Adipose"])]
print(c12[["Contrast","Relay_Category","Analyte","Class","Blood_Audit_Grade","Blood_lfc","White4_MeanRob_lfc","Soleus_Rob_lfc","iWAT_Rob_lfc","BAT_Rob_lfc","Liver_Rob_lfc"]].head(40).to_string(index=False))

print("\n--- Top Category 8 & 9 (Strong White-Muscle Metabolic Stress that FAILS to spill into Blood!) ---")
c89 = df_02b[df_02b["Relay_Category"].isin(["8_Muscle_Local_Only_Blood_Flat", "9_Muscle_Local_Only_Blood_BelowLOD"])]
print(c89.sort_values("White4_MeanRob_lfc", key=lambda s: s.abs(), ascending=False)[
    ["Contrast","Relay_Category","Analyte","Class","Blood_Audit_Grade","Blood_lfc","White4_MeanRob_lfc","Soleus_Rob_lfc","iWAT_Rob_lfc","BAT_Rob_lfc","Liver_Rob_lfc"]
].head(25).to_string(index=False))

# ------------------------------------------------------------------------------
# 4. TABLE 02c & 02d: STRICT >=LOD-ONLY CROSS-ORGAN CORRELATION & MEDIATION (PARTIAL CORR)
# ------------------------------------------------------------------------------
# No <LOD imputation! Only analytes >=LOD in BOTH contrasted samples in BOTH organs!
def get_strict_lfc_vec(org: str, g1: str, g0: str, mode: str = "rob") -> pd.Series:
    r = org_raw[org]
    m = {"raw": org_raw[org], "std": org_std[org], "rob": org_rob[org]}[mode]
    lod = ameta["LOD_uM"].fillna(0.0)
    ok = (r[g1] > 0) & (r[g0] > 0) & (r[g1] >= lod) & (r[g0] >= lod)
    out = pd.Series(np.nan, index=r.index, dtype=float)
    out.loc[ok] = np.log2(m.loc[ok, g1] / m.loc[ok, g0])
    return out

def partial_spearman(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> tuple[float, float]:
    rx = stats.rankdata(x)
    ry = stats.rankdata(y)
    rz = stats.rankdata(z)
    X = np.column_stack([np.ones(len(rz)), rz])
    ex = rx - X @ np.linalg.lstsq(X, rx, rcond=None)[0]
    ey = ry - X @ np.linalg.lstsq(X, ry, rcond=None)[0]
    if np.std(ex) < 1e-12 or np.std(ey) < 1e-12:
        return np.nan, np.nan
    r = float(np.corrcoef(ex, ey)[0, 1])
    df = len(x) - 3
    if df <= 0:
        return r, np.nan
    t = r * np.sqrt(df / max(1.0 - r * r, 1e-15))
    return r, float(2.0 * stats.t.sf(abs(t), df=df))

# Map metabolite classes to clean grouped super-classes
CLASS_GROUPS = {
    "ALL_STRICT_GE_LOD": None,
    "Acylcarnitines": ["Acylcarnitines"],
    "AminoAcids_&_Related": ["Aminoacids", "Aminoacids Related", "Biogenic Amines", "Indoles Derivatives", "Carboxylic Acids"],
    "Fatty_Acids": ["Fatty Acids"],
    "Bile_Acids": ["Bile Acids"],
    "Sphingolipids_Cer_HexCer_SM": ["Ceramides", "Dihydroceramides", "Glycosylceramides", "Sphingolipids"],
    "Glycerophospholipids_PC_LysoPC": ["Glycerophospholipids"],
    "NeutralLipids_TG_DG_CE": ["Triacylglycerols", "Diacylglycerols", "Cholesterol Esters"],
}

rows_02c = []
for contrast, g1, g0 in [("OESC", "OVXE", "SC"), ("OEOC", "OVXE", "OVXC")]:
    vecs = {org: get_strict_lfc_vec(org, g1, g0, "rob") for org in CLEAN_ORGANS + ["Blood"]}
    for org in CLEAN_ORGANS:
        for cg_name, cg_list in CLASS_GROUPS.items():
            if cg_list is None:
                cmask = pd.Series(True, index=raw_df.index)
            else:
                cmask = ameta["Class"].isin(cg_list)
            # Organ <-> Blood
            m_ob = cmask & vecs[org].notna() & vecs["Blood"].notna()
            n_ob = int(m_ob.sum())
            r_ob, p_ob = stats.spearmanr(vecs[org][m_ob], vecs["Blood"][m_ob]) if n_ob >= 6 else (np.nan, np.nan)
            # Organ <-> iWAT
            m_oi = cmask & vecs[org].notna() & vecs["iWAT"].notna()
            n_oi = int(m_oi.sum())
            r_oi, p_oi = stats.spearmanr(vecs[org][m_oi], vecs["iWAT"][m_oi]) if n_oi >= 6 else (np.nan, np.nan)
            # Organ <-> BAT
            m_oba = cmask & vecs[org].notna() & vecs["BAT"].notna()
            n_oba = int(m_oba.sum())
            r_oba, p_oba = stats.spearmanr(vecs[org][m_oba], vecs["BAT"][m_oba]) if n_oba >= 6 else (np.nan, np.nan)
            rows_02c.append({
                "Contrast": contrast, "Organ": org, "Metab_ClassGroup": cg_name,
                "N_vs_Blood": n_ob, "Rho_vs_Blood": round(float(r_ob), 3) if np.isfinite(r_ob) else np.nan, "P_vs_Blood": p_ob,
                "N_vs_iWAT": n_oi, "Rho_vs_iWAT": round(float(r_oi), 3) if np.isfinite(r_oi) else np.nan, "P_vs_iWAT": p_oi,
                "N_vs_BAT": n_oba, "Rho_vs_BAT": round(float(r_oba), 3) if np.isfinite(r_oba) else np.nan, "P_vs_BAT": p_oba,
            })

df_02c = pd.DataFrame(rows_02c)
df_02c.to_csv(TAB_DIR / "02c_Strict_GeLOD_Organ_Blood_Adipose_ClassCoupling.csv", index=False)

print("\n=== STRICT >=LOD ALL-ANALYTE ORGAN <-> BLOOD / iWAT / BAT COUPLING ===")
print(df_02c[df_02c["Metab_ClassGroup"] == "ALL_STRICT_GE_LOD"][
    ["Contrast","Organ","N_vs_Blood","Rho_vs_Blood","P_vs_Blood","N_vs_iWAT","Rho_vs_iWAT","N_vs_BAT","Rho_vs_BAT"]
].to_string(index=False))

# Table 02d: Mediation / Confounder Test — Does Muscle <-> Adipose coupling pass through Blood or Liver?
rows_02d = []
for contrast, g1, g0 in [("OESC", "OVXE", "SC"), ("OEOC", "OVXE", "OVXC")]:
    vecs = {org: get_strict_lfc_vec(org, g1, g0, "rob") for org in CLEAN_ORGANS + ["Blood"]}
    for src in MUSCLES + ["Liver"]:
        for tgt in ["iWAT", "BAT"]:
            common = vecs[src].notna() & vecs[tgt].notna() & vecs["Blood"].notna() & vecs["Liver"].notna()
            n = int(common.sum())
            x = vecs[src][common].to_numpy()
            y = vecs[tgt][common].to_numpy()
            b = vecs["Blood"][common].to_numpy()
            lv = vecs["Liver"][common].to_numpy()
            r_raw, p_raw = stats.spearmanr(x, y)
            r_ctrlB, p_ctrlB = partial_spearman(x, y, b)
            r_ctrlL, p_ctrlL = partial_spearman(x, y, lv) if src != "Liver" else (np.nan, np.nan)
            r_srcB, p_srcB = stats.spearmanr(x, b)
            r_tgtB, p_tgtB = stats.spearmanr(y, b)
            # Also check Raw (unnormalized) sensitivity!
            v_raw = {org: get_strict_lfc_vec(org, g1, g0, "raw") for org in [src, tgt, "Blood"]}
            c_r = v_raw[src].notna() & v_raw[tgt].notna() & v_raw["Blood"].notna()
            r_unnorm, _ = stats.spearmanr(v_raw[src][c_r], v_raw[tgt][c_r])
            rows_02d.append({
                "Contrast": contrast, "Source_Organ": src, "Target_Adipose": tgt, "N_Shared_GeLOD_All4": n,
                "Rho_Src_vs_Blood": round(float(r_srcB), 3), "P_Src_vs_Blood": float(p_srcB),
                "Rho_Tgt_vs_Blood": round(float(r_tgtB), 3), "P_Tgt_vs_Blood": float(p_tgtB),
                "Rho_Src_vs_Tgt_Raw": round(float(r_raw), 3), "P_Src_vs_Tgt_Raw": float(p_raw),
                "Rho_Src_vs_Tgt_CtrlBlood": round(float(r_ctrlB), 3), "P_CtrlBlood": float(p_ctrlB),
                "Delta_Rho_After_CtrlBlood": round(float(r_ctrlB - r_raw), 3),
                "Rho_Src_vs_Tgt_CtrlLiver": round(float(r_ctrlL), 3) if np.isfinite(r_ctrlL) else np.nan,
                "P_CtrlLiver": float(p_ctrlL) if np.isfinite(p_ctrlL) else np.nan,
                "Sensitivity_UnnormRaw_Rho": round(float(r_unnorm), 3),
            })

df_02d = pd.DataFrame(rows_02d)
df_02d.to_csv(TAB_DIR / "02d_Muscle_to_Adipose_Blood_Liver_Mediation_Audit.csv", index=False)
print("\n=== MEDIATION AUDIT: MUSCLE <-> ADIPOSE (RAW vs CTRL_BLOOD vs CTRL_LIVER, STRICT >=LOD) ===")
print(df_02d[["Contrast","Source_Organ","Target_Adipose","N_Shared_GeLOD_All4","Rho_Src_vs_Blood","Rho_Tgt_vs_Blood","Rho_Src_vs_Tgt_Raw","Rho_Src_vs_Tgt_CtrlBlood","Rho_Src_vs_Tgt_CtrlLiver"]].to_string(index=False))

# ------------------------------------------------------------------------------
# 5. TABLE 02e: CURATED METABOLIC STRESS PANEL (RAW µM + LOD/LLOQ + ROBUST PQN LFC)
# ------------------------------------------------------------------------------
KEY_SPECIES = [
    # Carnitine & Acylcarnitines
    "C0", "C2", "C3", "C4", "C5", "C14", "C14:1", "C16", "C16:1", "C18", "C18:1", "C18:2",
    # Kynurenine / Trp / Indole
    "Trp", "Kynurenine", "Serotonin", "IPA", "3-IAA", "Indole",
    # Proteolysis / Redox / Muscle Buffers
    "3-Met-His", "1-Met-His", "AABA", "Cys", "HCys", "Met-SO", "Taurine", "Carnosine", "Anserine", "Creatinine", "Sarcosine",
    # BCAA / TCA / Lactate / Gluconeogenic AA
    "Val", "Leu", "Ile", "Lac", "Suc", "alpha-AAA", "Ala", "Ser", "Glu", "Gln", "Arg", "Orn", "Cit",
    # Ceramides & Fatty Acids & Bile Acids
    "Cer(d18:1/16:0)", "Cer(d18:1/18:0)", "Cer(d18:1/24:0)", "Cer(d18:1/24:1)",
    "HexCer(d18:1/24:1)", "FA(16:0)", "FA(18:0)", "FA(18:1)", "FA(18:2)",
    "CA", "CDCA", "TCA", "TCDCA", "TMCA", "GCA", "TDCA",
]
rows_02e = []
for a in KEY_SPECIES:
    if a not in raw_df.index:
        continue
    lod_v = float(lod_s.loc[a]) if pd.notna(lod_s.loc[a]) else np.nan
    lloq_v = float(lloq_s.loc[a]) if pd.notna(lloq_s.loc[a]) else np.nan
    eff_lod = lod_v if (np.isfinite(lod_v) and lod_v > 0) else 0.0
    has_lloq = np.isfinite(lloq_v) and (lloq_v > 0)
    eff_lloq = max(eff_lod, lloq_v) if has_lloq else np.nan
    for org in ["Soleus", "EDL", "TA", "Femoral", "Gastroc", "Blood", "iWAT", "BAT", "Liver"]:
        rv = org_raw[org].loc[a]
        pv = org_rob[org].loc[a]
        n_lod = int(((rv > 0) & (rv >= eff_lod)).sum())
        n_lloq = int(((rv > 0) & (rv >= eff_lloq)).sum()) if has_lloq else 0
        rows_02e.append({
            "Analyte": a, "Class": ameta.loc[a, "Class"], "Quant_Grade": ameta.loc[a, "Quant_Grade"], "Organ": org,
            "LOD_uM": lod_v, "LLOQ_uM": lloq_v if has_lloq else np.nan,
            "Raw_SC": round(float(rv["SC"]), 4), "Raw_SE": round(float(rv["SE"]), 4),
            "Raw_OVXC": round(float(rv["OVXC"]), 4), "Raw_OVXE": round(float(rv["OVXE"]), 4),
            "N_ge_LOD": n_lod, "N_ge_LLOQ": n_lloq,
            "RobPQN_OESC_lfc": round(safe_lfc(float(pv["OVXE"]), float(pv["SC"])), 3) if (rv["OVXE"] >= eff_lod and rv["SC"] >= eff_lod and rv["OVXE"] > 0 and rv["SC"] > 0) else np.nan,
            "RobPQN_OEOC_lfc": round(safe_lfc(float(pv["OVXE"]), float(pv["OVXC"])), 3) if (rv["OVXE"] >= eff_lod and rv["OVXC"] >= eff_lod and rv["OVXE"] > 0 and rv["OVXC"] > 0) else np.nan,
        })
df_02e = pd.DataFrame(rows_02e)
df_02e.to_csv(TAB_DIR / "02e_Key_Metabolic_Stress_Species_Raw_and_LOD_Audit.csv", index=False)

print("\n=== SPOTLIGHT ON BLOOD 4/4>=LLOQ KEY STRESS ANALYTES ===")
b_key = df_02e[(df_02e["Organ"] == "Blood") & (df_02e["N_ge_LOD"] == 4)]
print(b_key[["Analyte","Class","LOD_uM","LLOQ_uM","Raw_SC","Raw_SE","Raw_OVXC","Raw_OVXE","N_ge_LLOQ","RobPQN_OESC_lfc","RobPQN_OEOC_lfc"]].to_string(index=False))
print("\nStep 2 complete! Saved Tables 02a-02e to:", TAB_DIR)
