# -*- coding: utf-8 -*-
"""
04_samerat_TA_to_vWAT_coupling_and_organ_competition.py
Pillar 5: Same-Rat Germline SNP-Matched Multi-Organ Coupling & Competing-Organ Attribution:
  - n=8 SNP-matched TA <-> vWAT pairs (100% of Clean vWAT n=8!)
  - n=7 Bone+TA <-> vWAT pairs, n=7 Liver+TA <-> vWAT pairs, n=6 Quad-matched pairs
  Tests:
    (a) TA Muscle Metabolic Stress Programs (OCTN2, FAO, KAT/Kyn, Scd, BCAA, Ceramide, Fndc5/Irisin, Nppc, Hmgb1, Atrophy)
        vs Matched vWAT Pathological Modules (Raw, ClkAdj, CtrlLocal_SameModule, WithinGrp, LOO flips)
    (b) Class-1 Muscle-Dominant Myokines (n=18 + canonical myokines) vs Matched vWAT Modules & Top vWAT DEGs
        (Raw, CtrlLocal_Ligand, ClkAdj, LocClk, CtrlBone, CtrlLiver, WithinGrp, LOO flips)
    (c) Competing-Organ Attribution (Muscle TA vs Whole-Bone vs Liver -> vWAT PC1, ECM/Fibrosis, Retn/IR, ERa, M2/MHC-II)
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

GA_PATH  = BASE / "outputs" / "DryLab_Complete_2026-11-18" / "de_qc" / "inputs" / "gene_annotation.csv"
META48_P = BASE / "outputs" / "DryLab_Complete_2026-11-18" / "de_qc" / "metadata" / "all48_metadata.csv"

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

def partial_corr_df(x: np.ndarray, y: np.ndarray, cov: np.ndarray | None = None) -> tuple[float, float, int]:
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n = len(x)
    if cov is None:
        if np.std(x) < 1e-12 or np.std(y) < 1e-12:
            return np.nan, np.nan, n - 2
        r = float(np.corrcoef(x, y)[0, 1])
        df = n - 2
    else:
        c = np.asarray(cov, float)
        if c.ndim == 1:
            c = c[:, None]
        X = np.column_stack([np.ones(n), c])
        rk = int(np.linalg.matrix_rank(X))
        bx = np.linalg.lstsq(X, x, rcond=None)[0]
        by = np.linalg.lstsq(X, y, rcond=None)[0]
        rx, ry = x - X @ bx, y - X @ by
        if np.std(rx) < 1e-12 or np.std(ry) < 1e-12:
            return np.nan, np.nan, n - rk - 1
        r = float(np.corrcoef(rx, ry)[0, 1])
        df = n - rk - 1
    if df <= 0 or not np.isfinite(r):
        return r, np.nan, df
    t = r * np.sqrt(df / max(1.0 - r * r, 1e-15))
    return r, float(2.0 * stats.t.sf(abs(t), df=df)), df

def loo_flips(x: np.ndarray, y: np.ndarray, cov: np.ndarray | None = None) -> tuple[int, float]:
    r0, _, _ = partial_corr_df(x, y, cov)
    if not np.isfinite(r0) or r0 == 0:
        return len(x), np.nan
    sgn = np.sign(r0)
    flips = 0
    rmin = 1.0
    for i in range(len(x)):
        idx = [j for j in range(len(x)) if j != i]
        cs = cov[idx] if cov is not None else None
        ri, _, _ = partial_corr_df(x[idx], y[idx], cs)
        if not np.isfinite(ri) or np.sign(ri) != sgn:
            flips += 1
            rmin = 0.0
        else:
            rmin = min(rmin, abs(ri))
    return flips, round(rmin, 3)

def resid_within_group(y: np.ndarray, m: np.ndarray, grps: np.ndarray) -> np.ndarray:
    X = np.column_stack([pd.get_dummies(grps, drop_first=False, dtype=float).to_numpy(), m])
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    return y - b[-1] * m

# ------------------------------------------------------------------------------
# 1. Load Normalized Matrices & Build Exact SNP-Matched Animal Manifest
# ------------------------------------------------------------------------------
ga = pd.read_csv(GA_PATH).set_index("Gene_ID")
sym_to_gids = ga.groupby("Gene_Symbol").groups
meta48 = pd.read_csv(META48_P)

vwat_nl2 = pd.read_csv(TAB_DIR / "01_NormLog2_vWAT_clean_n8.csv", index_col=0); vwat_nl2.index = vwat_nl2.index.astype(int)
ta_nl2   = pd.read_csv(TAB_DIR / "01_NormLog2_Macrogen_TA_n12.csv", index_col=0); ta_nl2.index = ta_nl2.index.astype(int)
bm_nl2   = pd.read_csv(TAB_DIR / "01_NormLog2_Macrogen_Bone_n12.csv", index_col=0); bm_nl2.index = bm_nl2.index.astype(int)
liv_nl2  = pd.read_csv(TAB_DIR / "01_NormLog2_Macrogen_Liver_n12.csv", index_col=0); liv_nl2.index = liv_nl2.index.astype(int)

# Muscle-carryover-adjusted Bone matrix (within-group residualization on muscle133_z)
bm_meta = meta48[meta48["Tissue"] == "Bone"].set_index("sample").loc[bm_nl2.columns]
bm_m133 = bm_meta["muscle133_z"].to_numpy(float)
bm_grps = bm_meta["group"].to_numpy()
bm_adj_vals = np.vstack([resid_within_group(bm_nl2.iloc[i].to_numpy(float), bm_m133, bm_grps) for i in range(len(bm_nl2))])
bm_adj_nl2 = pd.DataFrame(bm_adj_vals, index=bm_nl2.index, columns=bm_nl2.columns)

# Build Matched Manifest for the 8 Clean vWAT samples
fat_m = meta48[(meta48["Tissue"] == "Fat") & (meta48["sample"].isin(vwat_nl2.columns))].copy()
rat_map = meta48.groupby(["Genetic_Rat_ID", "Tissue"])["sample"].first().unstack()
clk_map = meta48.set_index("sample")["Clock_Phase_Z"].to_dict()

man_rows = []
for _, r in fat_m.sort_values(["Group", "sample"]).iterrows():
    rid = r["Genetic_Rat_ID"]
    fs  = r["sample"]
    ts  = rat_map.loc[rid, "TA"]    if (rid in rat_map.index and "TA"    in rat_map.columns and pd.notna(rat_map.loc[rid, "TA"]))    else ""
    bs  = rat_map.loc[rid, "Bone"]  if (rid in rat_map.index and "Bone"  in rat_map.columns and pd.notna(rat_map.loc[rid, "Bone"]))  else ""
    ls  = rat_map.loc[rid, "Liver"] if (rid in rat_map.index and "Liver" in rat_map.columns and pd.notna(rat_map.loc[rid, "Liver"])) else ""
    man_rows.append({
        "Genetic_Rat_ID": rid, "Group": r["Group"],
        "vWAT_Sample": fs, "TA_Sample": ts, "Bone_Sample": bs, "Liver_Sample": ls,
        "vWAT_Clock_Z": round(clk_map[fs], 3),
        "TA_Clock_Z": round(clk_map[ts], 3) if ts else np.nan,
        "Mean_Clock_Z": round(float(np.nanmean([clk_map[fs], clk_map.get(ts, np.nan)])), 3),
    })
man_df = pd.DataFrame(man_rows)
man_df.to_csv(TAB_DIR / "04a_SameRat_Matched_Animal_Manifest_n8_TA_vWAT.csv", index=False)
print("=== SAME-RAT SNP-MATCHED MANIFEST (Clean vWAT n=8 <-> TA / Bone / Liver) ===")
print(man_df.to_string(index=False))

def pick_gid(sym: str, df_ref: pd.DataFrame = ta_nl2) -> int | None:
    if sym not in sym_to_gids:
        return None
    gids = [int(g) for g in sym_to_gids[sym] if int(g) in df_ref.index or int(g) in vwat_nl2.index]
    if not gids:
        return None
    if len(gids) == 1:
        return gids[0]
    best = max(gids, key=lambda g: (float(ta_nl2.loc[g].mean()) if g in ta_nl2.index else 0.0) + (float(vwat_nl2.loc[g].mean()) if g in vwat_nl2.index else 0.0))
    return best

def module_zscore(nl2_df: pd.DataFrame, samples: list[str], syms: list[str]) -> np.ndarray:
    gids = [g for s in syms if (g := pick_gid(s, nl2_df)) is not None and g in nl2_df.index]
    if not gids:
        return np.zeros(len(samples), dtype=float)
    sub = nl2_df.loc[gids, samples].to_numpy(float)
    sd = np.std(sub, axis=1, keepdims=True)
    ok = sd[:, 0] > 1e-8
    if not np.any(ok):
        return np.zeros(len(samples), dtype=float)
    sub = sub[ok]
    z = (sub - np.mean(sub, axis=1, keepdims=True)) / np.std(sub, axis=1, keepdims=True)
    return np.mean(z, axis=0)

# Samples for n=8 TA <-> vWAT
s_vwat8 = man_df["vWAT_Sample"].tolist()
s_ta8   = man_df["TA_Sample"].tolist()
clk8    = man_df["Mean_Clock_Z"].to_numpy(float)
grp8    = man_df["Group"].to_numpy()
grp8_dum = pd.get_dummies(grp8, drop_first=True, dtype=float).to_numpy()  # 3 dummy cols (df = 8 - 4 - 1 = 3)

# ------------------------------------------------------------------------------
# 2. TABLE 04b: SAME-RAT (n=8) TA MUSCLE STRESS PROGRAMS <-> vWAT PATHOLOGICAL MODULES
# ------------------------------------------------------------------------------
TA_STRESS_PROGRAMS = {
    "TA_Slc22a5_OCTN2":       ["Slc22a5"],
    "TA_FAO_Carnitine_Core":  ["Slc22a5","Cpt1b","Cpt2","Crat","Acadm","Acadl","Acadvl","Hadha","Hadhb"],
    "TA_KAT_KynClearance":    ["Ppargc1a","Kyat1","Kyat3","Got2"],
    "TA_Scd_DNL_Lipogenesis": ["Scd","Fasn","Acaca","Srebf1"],
    "TA_BCAA_Catabolism":     ["Bcat2","Bckdha","Bckdhb","Ppm1k","Dbt"],
    "TA_Ceramide_Synthesis":  ["Sptlc1","Sptlc2","Cers1","Cers2","Cers5","Degs1"],
    "TA_Fndc5_Irisin":        ["Fndc5"],
    "TA_Nppc_CNP":            ["Nppc"],
    "TA_Wnt16_Myokine":       ["Wnt16"],
    "TA_Hmgb1_DAMP":          ["Hmgb1"],
    "TA_Pla2g2c_sPLA2":       ["Pla2g2c"],
    "TA_Atrophy_CatabStress": ["Arrdc2","Gadd45g","Foxo1","Foxo3","Fbxo32","Trim63","Nr4a3"],
}

VWAT_MODULES = {
    "vWAT_ERa_Response":     ["Esr1","Padi2","Lifr","Prlr","A1bg","Greb1","Stat5a","Stat5b","Socs2","Igf1","Ghr","Pnrc1"],
    "vWAT_ECM_Fibrosis":     ["Col1a1","Col1a2","Col3a1","Mfap4","Serpine2","Ctgf","Lox","Lama3","Aebp1","Serpine1"],
    "vWAT_Retn_IR_Adipokine":["Retn","Serpine1","Serpine2","Zbtb16","Klf15","Mfap4"],
    "vWAT_M2_MHCII":         ["Mrc1","Adgre1","RT1-Da","RT1-Db1","Cd74","Cd163","Clec10a"],
    "vWAT_OCTN2_FAO":        ["Slc22a5","Slc25a20","Cpt1a","Cpt1b","Cpt2","Acadm","Hadha"],
    "vWAT_DNL_Lipogenesis":  ["Scd","Fasn","Acaca","Elovl6","Srebf1"],
    "vWAT_Insulin_PI3K":     ["Insr","Irs1","Irs2","Pik3ca","Akt1","Akt2","Slc2a4"],
    "vWAT_Kyn_AhR_Sensor":   ["Ahr","Cyp1b1","Gpr35","Slc7a5","Slc7a8"],
}

ta_scores   = {k: module_zscore(ta_nl2, s_ta8, v) for k, v in TA_STRESS_PROGRAMS.items()}
vwat_local  = {k: module_zscore(vwat_nl2, s_vwat8, v) for k, v in TA_STRESS_PROGRAMS.items()}  # same genes measured locally in vWAT!
vwat_scores = {k: module_zscore(vwat_nl2, s_vwat8, v) for k, v in VWAT_MODULES.items()}

rows_04b = []
for t_prog, x in ta_scores.items():
    x_loc = vwat_local[t_prog]
    for v_mod, y in vwat_scores.items():
        r_raw, p_raw, _ = partial_corr_df(x, y, None)
        fl_raw, rmin_raw = loo_flips(x, y, None)
        r_clk, p_clk, _ = partial_corr_df(x, y, clk8)
        fl_clk, _       = loo_flips(x, y, clk8)
        has_loc = np.all(np.isfinite(x_loc)) and (np.std(x_loc) > 1e-8)
        r_loc, p_loc, _ = partial_corr_df(x, y, x_loc) if has_loc else (r_raw, p_raw, 6)
        fl_loc, _       = loo_flips(x, y, x_loc) if has_loc else (fl_raw, np.nan)
        r_lc,  p_lc,  _ = partial_corr_df(x, y, np.column_stack([x_loc, clk8])) if has_loc else (r_clk, p_clk, 5)
        r_wg,  p_wg,  _ = partial_corr_df(x, y, grp8_dum)
        rows_04b.append({
            "TA_Stress_Program": t_prog, "vWAT_Target_Module": v_mod, "N_Rats": 8,
            "Raw_r": round(r_raw, 3), "Raw_p": p_raw, "Raw_LOO_Flips": fl_raw, "Raw_LOO_MinAbsR": rmin_raw,
            "ClkAdj_r": round(r_clk, 3), "ClkAdj_p": p_clk, "ClkAdj_LOO_Flips": fl_clk,
            "CtrlLocal_r": round(r_loc, 3), "CtrlLocal_p": p_loc, "CtrlLocal_LOO_Flips": fl_loc,
            "LocClk_r": round(r_lc, 3), "LocClk_p": p_lc,
            "WithinGrp_r": round(r_wg, 3), "WithinGrp_p": p_wg,
        })
df_04b = pd.DataFrame(rows_04b)
for col in ["Raw_p", "ClkAdj_p", "CtrlLocal_p", "LocClk_p", "WithinGrp_p"]:
    df_04b[col.replace("_p", "_q")] = bh_fdr(df_04b[col])
df_04b = df_04b.sort_values("CtrlLocal_p")
df_04b.to_csv(TAB_DIR / "04b_SameRat_n8_TA_StressPrograms_to_vWAT_Modules.csv", index=False)

print("\n=== SAME-RAT (n=8) TA STRESS PROGRAMS <-> vWAT MODULES (TOP BY CtrlLocal p) ===")
print(f"Counts passing BH q<0.05: Raw={(df_04b['Raw_q']<0.05).sum()}/{len(df_04b)}, ClkAdj={(df_04b['ClkAdj_q']<0.05).sum()}, CtrlLocal={(df_04b['CtrlLocal_q']<0.05).sum()}, LocClk={(df_04b['LocClk_q']<0.05).sum()}, WithinGrp={(df_04b['WithinGrp_q']<0.05).sum()}")
print(df_04b[["TA_Stress_Program","vWAT_Target_Module","Raw_r","Raw_p","Raw_q","ClkAdj_r","ClkAdj_p","CtrlLocal_r","CtrlLocal_p","CtrlLocal_LOO_Flips","WithinGrp_r","WithinGrp_p"]].head(20).to_string(index=False))

# ------------------------------------------------------------------------------
# 3. TABLE 04c: CLASS-1 MUSCLE-DOMINANT MYOKINES <-> TOP vWAT DEGs & MODULES (WITH BONE & LIVER CONTROLS!)
# ------------------------------------------------------------------------------
ta_sec = pd.read_csv(TAB_DIR / "03c_Unbiased_TA_Muscle_Secretome_Myokines_4Organ_TPM_Audit.csv")
c1_myokines = ta_sec[ta_sec["Origin_Class"] == "Class1_Muscle_Dominant_Myokine"]["Gene_Symbol"].tolist()
# Add classic myokines of interest if not already in Class 1
for extra in ["Fst", "Fgf21", "Il15", "Mstn", "Sparc", "Ostn"]:
    if extra not in c1_myokines:
        c1_myokines.append(extra)

# Subset masks for n=7 (Bone+TA+vWAT) and n=7 (Liver+TA+vWAT)
idx_bt = [i for i, r in man_df.iterrows() if r["Bone_Sample"] != ""]
idx_lt = [i for i, r in man_df.iterrows() if r["Liver_Sample"] != ""]
s_bm7  = man_df.loc[idx_bt, "Bone_Sample"].tolist()
s_liv7 = man_df.loc[idx_lt, "Liver_Sample"].tolist()

# Evaluate Class-1 myokines against the 4 core altered vWAT modules (ERa, ECM_Fibrosis, Retn_IR, M2_MHCII)
CORE_VMODS = ["vWAT_ERa_Response", "vWAT_ECM_Fibrosis", "vWAT_Retn_IR_Adipokine", "vWAT_M2_MHCII"]
rows_04c = []
for myo in c1_myokines:
    gid = pick_gid(myo, ta_nl2)
    if gid is None or gid not in ta_nl2.index:
        continue
    x_ta = ta_nl2.loc[gid, s_ta8].to_numpy(float)
    x_loc = vwat_nl2.loc[gid, s_vwat8].to_numpy(float) if gid in vwat_nl2.index else np.zeros(8)
    x_bm7 = bm_adj_nl2.loc[gid, s_bm7].to_numpy(float) if gid in bm_adj_nl2.index else None
    x_lv7 = liv_nl2.loc[gid, s_liv7].to_numpy(float) if gid in liv_nl2.index else None
    for vmod in CORE_VMODS:
        y = vwat_scores[vmod]
        r_raw, p_raw, _ = partial_corr_df(x_ta, y, None)
        fl_raw, _       = loo_flips(x_ta, y, None)
        r_loc, p_loc, _ = partial_corr_df(x_ta, y, x_loc) if np.std(x_loc) > 1e-8 else (r_raw, p_raw, 6)
        fl_loc, _       = loo_flips(x_ta, y, x_loc) if np.std(x_loc) > 1e-8 else (fl_raw, np.nan)
        r_clk, p_clk, _ = partial_corr_df(x_ta, y, clk8)
        r_wg,  p_wg,  _ = partial_corr_df(x_ta, y, grp8_dum)
        # Competing organ control: TA controlling for Bone (n=7) and TA controlling for Liver (n=7)
        if x_bm7 is not None and np.std(x_bm7) > 1e-8:
            r_cbm, p_cbm, _ = partial_corr_df(x_ta[idx_bt], y[idx_bt], x_bm7)
        else:
            r_cbm, p_cbm = np.nan, np.nan
        if x_lv7 is not None and np.std(x_lv7) > 1e-8:
            r_clv, p_clv, _ = partial_corr_df(x_ta[idx_lt], y[idx_lt], x_lv7)
        else:
            r_clv, p_clv = np.nan, np.nan
        rows_04c.append({
            "Myokine": myo, "vWAT_Module": vmod, "N_Rats": 8,
            "Raw_r": round(r_raw, 3), "Raw_p": p_raw, "Raw_LOO_Flips": fl_raw,
            "CtrlLocal_r": round(r_loc, 3), "CtrlLocal_p": p_loc, "CtrlLocal_LOO_Flips": fl_loc,
            "ClkAdj_r": round(r_clk, 3), "ClkAdj_p": p_clk,
            "CtrlBone_n7_r": round(r_cbm, 3) if np.isfinite(r_cbm) else np.nan, "CtrlBone_n7_p": p_cbm,
            "CtrlLiver_n7_r": round(r_clv, 3) if np.isfinite(r_clv) else np.nan, "CtrlLiver_n7_p": p_clv,
            "WithinGrp_r": round(r_wg, 3), "WithinGrp_p": p_wg,
        })
df_04c = pd.DataFrame(rows_04c)
for col in ["Raw_p", "CtrlLocal_p", "ClkAdj_p", "CtrlBone_n7_p", "CtrlLiver_n7_p", "WithinGrp_p"]:
    df_04c[col.replace("_p", "_q")] = bh_fdr(df_04c[col])
df_04c = df_04c.sort_values("CtrlLocal_p")
df_04c.to_csv(TAB_DIR / "04c_SameRat_n8_Class1_Myokines_to_vWAT_WithBoneLiverControls.csv", index=False)

print("\n=== SAME-RAT (n=8) CLASS-1 MYOKINES <-> vWAT CORE MODULES (WITH BONE & LIVER CONTROLS) ===")
print(f"BH q<0.05 counts: Raw={(df_04c['Raw_q']<0.05).sum()}/{len(df_04c)}, CtrlLocal={(df_04c['CtrlLocal_q']<0.05).sum()}, ClkAdj={(df_04c['ClkAdj_q']<0.05).sum()}, CtrlBone_n7={(df_04c['CtrlBone_n7_q']<0.05).sum()}, WithinGrp={(df_04c['WithinGrp_q']<0.05).sum()}")
print(df_04c[["Myokine","vWAT_Module","Raw_r","Raw_p","CtrlLocal_r","CtrlLocal_p","CtrlLocal_LOO_Flips","ClkAdj_r","CtrlBone_n7_r","CtrlLiver_n7_r","WithinGrp_r"]].head(20).to_string(index=False))

# ------------------------------------------------------------------------------
# 4. TABLE 04d: COMPETING-ORGAN COMPETITION (BONE vs MUSCLE TA vs LIVER -> vWAT AXES)
# ------------------------------------------------------------------------------
# Compute each upstream organ's OVXE disease axis score (top 200 non-clock DEGs signed score!) on the matched rats
# so we can directly ask: On matched rats, does vWAT remodeling track Whole-Bone, TA Muscle, or Liver most tightly?
vwat8_oe = pd.read_csv(TAB_DIR / "01_DESeq2_edgeR_vWAT_clean_n8.csv.gz")
vwat8_oe = vwat8_oe[vwat8_oe["contrast"] == "OVXE_vs_SC"].set_index("Gene_ID")
ta_oe    = pd.read_csv(BASE / "outputs/OVX_Aging_Senescence_2026-10-21/ranks/TA_muscle__OVXE_vs_SC__all_genes.csv").set_index("Gene_ID")
liv_oe   = pd.read_csv(BASE / "outputs/OVX_Aging_Senescence_2026-10-21/ranks/Liver__OVXE_vs_SC__all_genes.csv").set_index("Gene_ID")
bm_oe    = pd.read_csv(BASE / "outputs/Fat_Rerun_and_Marrow_PC1_Model_2026-10-28/fit_bm_muscle.csv.gz")
bm_oe    = bm_oe[bm_oe["contrast"] == "OVXE_vs_SC"].set_index("Gene_ID")

CLOCK_GENES = {"Arntl","Clock","Npas2","Per1","Per2","Per3","Cry1","Cry2","Nr1d1","Nr1d2","Dbp","Tef","Hlf","Ciart","Nfil3","Rora","Rorc","Bhlhe40","Bhlhe41"}
gid_to_sym = ga["Gene_Symbol"].astype(str).to_dict()

def signed_deg_axis(nl2: pd.DataFrame, samps: list[str], de_df: pd.DataFrame, lfc_col: str, q_col: str, top_n: int = 100) -> np.ndarray:
    sub = de_df[(de_df[q_col] < 0.05) & np.isfinite(de_df[lfc_col])].copy()
    sub = sub[[gid_to_sym.get(g, "") not in CLOCK_GENES and g in nl2.index for g in sub.index]]
    sub = sub.reindex(sub[lfc_col].abs().sort_values(ascending=False).index).head(top_n)
    gids = sub.index.tolist()
    sgn = np.sign(sub[lfc_col].to_numpy(float))[:, None]
    mat = nl2.loc[gids, samps].to_numpy(float)
    z = (mat - mat.mean(axis=1, keepdims=True)) / np.maximum(mat.std(axis=1, keepdims=True), 1e-8)
    return np.mean(z * sgn, axis=0)

# Compare on n=6 Quad-Matched Rats (SC=3, SE=1, OVXC=1, OVXE=1) AND n=7 Bone+TA / n=7 Liver+TA!
idx_q6 = [i for i, r in man_df.iterrows() if (r["Bone_Sample"] != "" and r["Liver_Sample"] != "")]
s_vw6  = man_df.loc[idx_q6, "vWAT_Sample"].tolist()
s_ta6  = man_df.loc[idx_q6, "TA_Sample"].tolist()
s_bm6  = man_df.loc[idx_q6, "Bone_Sample"].tolist()
s_lv6  = man_df.loc[idx_q6, "Liver_Sample"].tolist()
clk6   = man_df.loc[idx_q6, "Mean_Clock_Z"].to_numpy(float)

# Upstream organ axes on n=7 (Bone+TA) and n=7 (Liver+TA) and n=6 (Quad)
up_ta_bt   = signed_deg_axis(ta_nl2,     man_df.loc[idx_bt, "TA_Sample"].tolist(),    ta_oe,  "log2FoldChange", "BH_q_all_finite_tests", 150)
up_bm_bt   = signed_deg_axis(bm_adj_nl2, man_df.loc[idx_bt, "Bone_Sample"].tolist(),  bm_oe,  "DESeq2_lfc",     "DESeq2_q",              150)
up_ta_lt   = signed_deg_axis(ta_nl2,     man_df.loc[idx_lt, "TA_Sample"].tolist(),    ta_oe,  "log2FoldChange", "BH_q_all_finite_tests", 150)
up_lv_lt   = signed_deg_axis(liv_nl2,    man_df.loc[idx_lt, "Liver_Sample"].tolist(), liv_oe, "log2FoldChange", "BH_q_all_finite_tests", 150)

# Also Bone Canonical-33 secretome score and Liver Zone1/Hepatokine score and TA Myokine score!
c33_syms = pd.read_csv(BASE / "outputs/PPTX_3Paragraph_Final_Unified_2026-11-19/tables/WholeBone_Tier1_Canonical33_Secretome.csv")["Ligand_Symbol"].tolist()
c33_gids = [g for s in c33_syms if (g := pick_gid(s, bm_adj_nl2)) is not None and g in bm_oe.index and g in bm_adj_nl2.index]
c33_sgn  = np.sign(bm_oe.loc[c33_gids, "DESeq2_lfc"].to_numpy(float))[:, None]
def custom_signed_score(nl2: pd.DataFrame, samps: list[str], gids: list[int], sgn_vec: np.ndarray) -> np.ndarray:
    mat = nl2.loc[gids, samps].to_numpy(float)
    z = (mat - mat.mean(axis=1, keepdims=True)) / np.maximum(mat.std(axis=1, keepdims=True), 1e-8)
    return np.mean(z * sgn_vec, axis=0)

bm_sec_bt = custom_signed_score(bm_adj_nl2, man_df.loc[idx_bt, "Bone_Sample"].tolist(), c33_gids, c33_sgn)

c1_gids = [int(g) for g in ta_sec[ta_sec["Origin_Class"] == "Class1_Muscle_Dominant_Myokine"]["Gene_ID"] if int(g) in ta_nl2.index]
c1_sgn  = np.sign(ta_oe.loc[c1_gids, "log2FoldChange"].to_numpy(float))[:, None]
ta_sec_bt = custom_signed_score(ta_nl2, man_df.loc[idx_bt, "TA_Sample"].tolist(), c1_gids, c1_sgn)
ta_sec_lt = custom_signed_score(ta_nl2, man_df.loc[idx_lt, "TA_Sample"].tolist(), c1_gids, c1_sgn)

liv_hep = pd.read_csv(BASE / "outputs/WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04/tables/03a_Unbiased_OVXE_Liver_Hepatokines_KW0964.csv")
lv_gids = [g for s in liv_hep["Gene_Symbol"].astype(str) if (g := pick_gid(s, liv_nl2)) is not None and g in liv_nl2.index and g in liv_oe.index]
lv_gids = list(dict.fromkeys(lv_gids))
lv_sgn  = np.sign(liv_oe.loc[lv_gids, "log2FoldChange"].to_numpy(float))[:, None]
lv_sec_lt = custom_signed_score(liv_nl2, man_df.loc[idx_lt, "Liver_Sample"].tolist(), lv_gids, lv_sgn)

# Target vWAT outcomes: Global vWAT OVXE DEG Axis + 4 Core Modules
vwat_global_8 = signed_deg_axis(vwat_nl2, s_vwat8, vwat8_oe, "DESeq2_lfc", "DESeq2_q", 150)
VWAT_OUTCOMES = {"vWAT_Global_OVXE_Axis": vwat_global_8, **{k: vwat_scores[k] for k in CORE_VMODS}}

comp_rows = []
for oname, y8 in VWAT_OUTCOMES.items():
    # Head-to-head 1: Muscle TA vs Whole-Bone (n=7)
    y_bt = y8[idx_bt]
    r_ta_raw, p_ta_raw, _     = partial_corr_df(ta_sec_bt, y_bt, None)
    r_bm_raw, p_bm_raw, _     = partial_corr_df(bm_sec_bt, y_bt, None)
    r_ta_ctrlB, p_ta_ctrlB, _ = partial_corr_df(ta_sec_bt, y_bt, bm_sec_bt)
    r_bm_ctrlT, p_bm_ctrlT, _ = partial_corr_df(bm_sec_bt, y_bt, ta_sec_bt)
    # Head-to-head 2: Muscle TA vs Liver (n=7)
    y_lt = y8[idx_lt]
    r_ta_lt, p_ta_lt, _       = partial_corr_df(ta_sec_lt, y_lt, None)
    r_lv_lt, p_lv_lt, _       = partial_corr_df(lv_sec_lt, y_lt, None)
    r_ta_ctrlL, p_ta_ctrlL, _ = partial_corr_df(ta_sec_lt, y_lt, lv_sec_lt)
    r_lv_ctrlT, p_lv_ctrlT, _ = partial_corr_df(lv_sec_lt, y_lt, ta_sec_lt)
    comp_rows.append({
        "vWAT_Outcome": oname,
        "TA_Myokine_r_n7BT": round(r_ta_raw, 3), "TA_p_n7BT": round(p_ta_raw, 4),
        "Bone_C33_r_n7BT":   round(r_bm_raw, 3), "Bone_p_n7BT": round(p_bm_raw, 4),
        "TA_given_Bone_r":   round(r_ta_ctrlB, 3), "TA_given_Bone_p": round(p_ta_ctrlB, 4),
        "Bone_given_TA_r":   round(r_bm_ctrlT, 3), "Bone_given_TA_p": round(p_bm_ctrlT, 4),
        "TA_Myokine_r_n7LT": round(r_ta_lt, 3),  "TA_p_n7LT": round(p_ta_lt, 4),
        "Liver_Hep_r_n7LT":  round(r_lv_lt, 3),  "Liver_p_n7LT": round(p_lv_lt, 4),
        "TA_given_Liver_r":  round(r_ta_ctrlL, 3), "TA_given_Liver_p": round(p_ta_ctrlL, 4),
        "Liver_given_TA_r":  round(r_lv_ctrlT, 3), "Liver_given_TA_p": round(p_lv_ctrlT, 4),
    })
df_04d = pd.DataFrame(comp_rows)
df_04d.to_csv(TAB_DIR / "04d_Competing_Organ_Secretome_HeadToHead_to_vWAT.csv", index=False)

print("\n=== HEAD-TO-HEAD COMPETING ORGAN SECRETOME COMPETITION -> vWAT (SAME-RAT n=7) ===")
print(df_04d.to_string(index=False))
print("\nStep 4 complete! Saved Tables 04a-04d to:", TAB_DIR)
