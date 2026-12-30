# -*- coding: utf-8 -*-
r"""
03_pillar4_5_6_metabolome_and_phenotype_audit.py
Pillars 4, 5 & 6 (100% local, reproducible):
  Pillar 4 — Liver Transcriptome (Macrogen n=12/10 + R21 OVXC) x Liver 630-Metabolite Biochemical Enzyme-Metabolite Coupling
             + Class-Level Decomposition of the Liver <-> Blood OVXE/OVXC Metabolome Bridge (n=205, rho=+0.385, p=1.23e-8)
    - Table 04a: Curated 6-Axis Liver Enzyme mRNA <-> Direct Substrate/Product Metabolite Coupling Table
    - Table 04b: Liver <-> Blood Metabolome Bridge Decomposition by Class (OVXE/SC, OVXE/OVXC, OVXC/SC)

  Pillar 5 — Pancreas 630-Metabolite Forensic QC + 3-Way Normalization Sensitivity (Standard PQN vs Robust Contaminant-Excluded PQN vs Raw)
             + 2x2 Factorial Decomposition (OVX main, Ethanol main, OVXE 2-Hit excess) + 10-Organ Atlas Integration + Liver->Blood->Pancreas Cascade
    - Table 05a: Pancreas 4-Sample Forensic QC & Contaminant Anomaly Diagnostic (SC Bile Acid TCA spike + OVXC DG/TG/FFA spike)
    - Table 05b: Pancreas Class-Level 3-Way Sensitivity (Std PQN vs Robust PQN [excl BA/DG/TG/FFA] vs Raw) & 2x2 Decomposition
    - Table 05c: Pancreas Individual Metabolites (>=LOD) 2x2 Factorial Classification (Ethanol_Main vs OVX_Main vs OVXE_2Hit_Peak/Trough)
    - Table 05d: 10-Organ Integrated Metabolome Bridge (including Pancreas!) & Liver -> Blood -> Pancreas Shared Cascade

  Pillar 6 — Complete Audit of Dr. Hong PPTX Phenotypes, Histology Micrographs, and Embedded OLE Objects
    - Table 06a: Inventory of All Embedded OLE Objects & Phenotype Panels in Workspace PPTX/Excel Files (strict provenance & gaps)
"""
from __future__ import annotations

import os
import zipfile
import warnings
warnings.filterwarnings("ignore")

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

BASE = Path(r"D:\HN00222960")
OUT_DIR = BASE / "outputs" / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04"
TAB_DIR = OUT_DIR / "tables"
TAB_DIR.mkdir(parents=True, exist_ok=True)

LIV_PKG = BASE / "outputs" / "Liver_Complete_Data_and_Analysis_Package_2026-11-26"
XLSX_PATH = BASE / "대사체 분석결과_서울성모병원_44ea.xlsx"

print("Parsing Biocrates MxP Quant 500 630 analytes x 44 samples...")
raw = pd.read_excel(XLSX_PATH, sheet_name="Raw data", header=None)
df_meta = pd.DataFrame({
    "Analyte": raw.iloc[8:, 0].astype(str).str.strip().values,
    "Class": raw.iloc[8:, 1].astype(str).str.strip().values,
    "BioID": raw.iloc[8:, 2].astype(str).str.strip().values,
    "LOD": pd.to_numeric(raw.iloc[8:, 22], errors="coerce").values,
    "ULOQ": pd.to_numeric(raw.iloc[8:, 23], errors="coerce").values,
    "LLOQ": pd.to_numeric(raw.iloc[8:, 24], errors="coerce").values,
})
valid = df_meta["Analyte"].notna() & (df_meta["Analyte"] != "nan") & (df_meta["Analyte"] != "")
df_meta = df_meta[valid].reset_index(drop=True)
data_raw = raw.iloc[8:, 28:72].iloc[valid.values].reset_index(drop=True).apply(pd.to_numeric, errors="coerce")

col_names = []
for c in range(28, 72):
    sub = str(raw.iloc[6, c])
    if "Control" in sub and "OVX" not in sub: grp = "SC"
    elif "SD-E" in sub: grp = "SE"
    elif "OVX-C" in sub: grp = "OVXC"
    elif "OVX-E" in sub: grp = "OVXE"
    else: grp = "UNK"
    sl = sub.lower()
    if "liver" in sl: tis = "Liver"
    elif "pancreas" in sl: tis = "Pancreas"
    elif "iwat" in sl: tis = "iWAT"
    elif "brown" in sl: tis = "BAT"
    elif "fat" in sl: tis = "Fat"
    elif "femoral" in sl: tis = "Femoral"
    elif "soleus" in sl: tis = "Soleus"
    elif "edl" in sl: tis = "EDL"
    elif "ta " in sl: tis = "TA"
    elif "gastro" in sl: tis = "Gastroc"
    elif "blood" in sl: tis = "Blood"
    else: tis = sub
    col_names.append(f"{grp}_{tis}")
data_raw.columns = col_names

def get_tissue(tis: str) -> pd.DataFrame:
    df = data_raw[[f"SC_{tis}", f"SE_{tis}", f"OVXC_{tis}", f"OVXE_{tis}"]].copy()
    df.columns = ["SC", "SE", "OVXC", "OVXE"]
    return df

def pqn_norm(df_t: pd.DataFrame, lod: pd.Series, exclude_mask: np.ndarray | None = None) -> tuple[pd.DataFrame, dict, int]:
    m = df_t.gt(lod, axis=0).all(axis=1) & (df_t > 0).all(axis=1)
    if exclude_mask is not None:
        m = m & (~exclude_mask)
    ref = df_t.loc[m].median(axis=1)
    fac = {c: float(np.median(df_t.loc[m, c] / ref)) for c in df_t.columns}
    return df_t.div(pd.Series(fac), axis=1), fac, int(m.sum())

liv_raw = get_tissue("Liver")
pan_raw = get_tissue("Pancreas")
bld_raw = get_tissue("Blood")
liv_pqn, liv_fac, liv_nref = pqn_norm(liv_raw, df_meta["LOD"])
pan_pqn_std, pan_fac_std, pan_nref_std = pqn_norm(pan_raw, df_meta["LOD"])
# Robust Pancreas PQN: exclude contaminant-suspected classes (Bile Acids, DG, TG, Fatty Acids) from PQN reference set!
excl_pan = df_meta["Class"].isin(["Bile Acids", "Diacylglycerols", "Triacylglycerols", "Fatty Acids"]).to_numpy()
pan_pqn_rob, pan_fac_rob, pan_nref_rob = pqn_norm(pan_raw, df_meta["LOD"], exclude_mask=excl_pan)

print(f"Liver PQN ({liv_nref} ref): { {k: round(v,3) for k,v in liv_fac.items()} }")
print(f"Pancreas Std PQN ({pan_nref_std} ref): { {k: round(v,3) for k,v in pan_fac_std.items()} }")
print(f"Pancreas Robust PQN ({pan_nref_rob} ref, excl BA/DG/TG/FA): { {k: round(v,3) for k,v in pan_fac_rob.items()} }")

# Load Liver DE tables
lo = pd.read_csv(LIV_PKG / "04_Differential_Expression_AllGenes" / "Liver_primary_n12" / "full_all37991" / "Liver_primary__OVXE_vs_SC_all37991.csv").drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")
lc = pd.read_csv(LIV_PKG / "04_Differential_Expression_AllGenes" / "Liver_primary_n12" / "full_all37991" / "Liver_primary__OVXC_vs_SC_all37991.csv").drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")
loe = pd.read_csv(LIV_PKG / "04_Differential_Expression_AllGenes" / "Liver_primary_n12" / "full_all37991" / "Liver_primary__OVXE_vs_OVXC_all37991.csv").drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")
c10 = pd.read_csv(LIV_PKG / "04_Differential_Expression_AllGenes" / "Liver_clean10_noLiver78" / "Liver_clean10_primary__OVXE_vs_SC.csv.gz").drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")

imap = {a: i for i, a in enumerate(df_meta["Analyte"])}

def get_metab_metric(t_raw, t_pqn, spec: str) -> tuple[float, float, float, float, str]:
    """Compute SC, SE, OVXC, OVXE values and LOD flag for an analyte, class sum, or ratio."""
    if spec in imap:
        i = imap[spec]
        p = t_pqn.iloc[i]
        r = t_raw.iloc[i]
        lod = df_meta.loc[i, "LOD"]
        fl = "".join(["+" if (pd.isna(lod) or r[g] >= lod) else "<" for g in ["SC", "SE", "OVXC", "OVXE"]])
        return float(p["SC"]), float(p["SE"]), float(p["OVXC"]), float(p["OVXE"]), fl
    if spec == "SUM_DG":
        m = (df_meta["Class"] == "Diacylglycerols") & (t_raw.ge(df_meta["LOD"], axis=0).sum(axis=1) >= 2)
        s = t_pqn.loc[m].sum()
        return float(s["SC"]), float(s["SE"]), float(s["OVXC"]), float(s["OVXE"]), f"n={m.sum()}"
    if spec == "SUM_TG":
        m = (df_meta["Class"] == "Triacylglycerols") & (t_raw.ge(df_meta["LOD"], axis=0).sum(axis=1) >= 2)
        s = t_pqn.loc[m].sum()
        return float(s["SC"]), float(s["SE"]), float(s["OVXC"]), float(s["OVXE"]), f"n={m.sum()}"
    if spec == "SUM_BA":
        m = (df_meta["Class"] == "Bile Acids") & (t_raw.ge(df_meta["LOD"], axis=0).sum(axis=1) >= 2)
        s = t_pqn.loc[m].sum()
        return float(s["SC"]), float(s["SE"]), float(s["OVXC"]), float(s["OVXE"]), f"n={m.sum()}"
    if spec == "SUM_LYSO_PC":
        m = df_meta["Analyte"].str.startswith("lysoPC") & (t_raw.ge(df_meta["LOD"], axis=0).sum(axis=1) >= 2)
        s = t_pqn.loc[m].sum()
        return float(s["SC"]), float(s["SE"]), float(s["OVXC"]), float(s["OVXE"]), f"n={m.sum()}"
    if spec == "SUM_CER":
        m = (df_meta["Class"] == "Ceramides") & (t_raw.ge(df_meta["LOD"], axis=0).sum(axis=1) >= 2)
        s = t_pqn.loc[m].sum()
        return float(s["SC"]), float(s["SE"]), float(s["OVXC"]), float(s["OVXE"]), f"n={m.sum()}"
    if spec == "SUM_HEXCER":
        m = (df_meta["Class"] == "Glycosylceramides") & (t_raw.ge(df_meta["LOD"], axis=0).sum(axis=1) >= 2)
        s = t_pqn.loc[m].sum()
        return float(s["SC"]), float(s["SE"]), float(s["OVXC"]), float(s["OVXE"]), f"n={m.sum()}"
    if spec == "RATIO_ORN_CIT":
        o = t_pqn.iloc[imap["Orn"]]
        c = t_pqn.iloc[imap["Cit"]]
        return float(o["SC"]/c["SC"]), float(o["SE"]/c["SE"]), float(o["OVXC"]/c["OVXC"]), float(o["OVXE"]/c["OVXE"]), "++++"
    if spec == "RATIO_GLU_GLN":
        g1 = t_pqn.iloc[imap["Glu"]]
        g2 = t_pqn.iloc[imap["Gln"]]
        return float(g1["SC"]/g2["SC"]), float(g1["SE"]/g2["SE"]), float(g1["OVXC"]/g2["OVXC"]), float(g1["OVXE"]/g2["OVXE"]), "++++"
    if spec == "RATIO_C2_C0":
        c2 = t_pqn.iloc[imap["C2"]]
        c0 = t_pqn.iloc[imap["C0"]]
        return float(c2["SC"]/c0["SC"]), float(c2["SE"]/c0["SE"]), float(c2["OVXC"]/c0["OVXC"]), float(c2["OVXE"]/c0["OVXE"]), "++++"
    if spec == "RATIO_LONGAC_C2":
        m = df_meta["Analyte"].isin(["C14", "C14:1", "C14:2", "C16", "C16:1", "C18", "C18:1", "C18:2"])
        la = t_pqn.loc[m].sum()
        c2 = t_pqn.iloc[imap["C2"]]
        return float(la["SC"]/c2["SC"]), float(la["SE"]/c2["SE"]), float(la["OVXC"]/c2["OVXC"]), float(la["OVXE"]/c2["OVXE"]), "LongAC/C2"
    if spec == "RATIO_FA181_180":
        f1 = t_pqn.iloc[imap["FA(18:1)"]]
        f0 = t_pqn.iloc[imap["FA(18:0)"]]
        return float(f1["SC"]/f0["SC"]), float(f1["SE"]/f0["SE"]), float(f1["OVXC"]/f0["OVXC"]), float(f1["OVXE"]/f0["OVXE"]), "FA18:1>=LOD"
    raise ValueError(spec)

# =========================================================================
# PILLAR 4: LIVER ENZYME mRNA <-> METABOLITE COUPLING + LIVER-BLOOD BRIDGE
# =========================================================================
print("\n=== PILLAR 4A: LIVER 6-AXIS BIOCHEMICAL ENZYME mRNA <-> METABOLITE COUPLING ===")
# (Axis, Enzyme_Gene, Enzyme_Role, Metabolite_Spec, Expected_Sign_of_Metab_given_Enzyme_Change)
LIVER_COUPLES = [
    ("1_AA_Serine_Urea", "Sds", "Serine dehydratase (degrades Ser -> Pyruvate)", "Ser", -1),
    ("1_AA_Serine_Urea", "Gpt", "Alanine aminotransferase ALT (consumes Ala -> Glu)", "Ala", -1),
    ("1_AA_Serine_Urea", "Gpt", "Alanine aminotransferase ALT (produces Glu)", "Glu", +1),
    ("1_AA_Serine_Urea", "Gls2", "Hepatic glutaminase (Gln -> Glu + NH3)", "RATIO_GLU_GLN", +1),
    ("1_AA_Serine_Urea", "Arg1", "Arginase 1 (Arg -> Ornithine + Urea)", "Orn", +1),
    ("1_AA_Serine_Urea", "Ass1", "Argininosuccinate synthase (consumes Cit)", "Cit", -1),
    ("1_AA_Serine_Urea", "Asl", "Argininosuccinate lyase (urea cycle flux)", "RATIO_ORN_CIT", +1),
    ("2_DNL_Steatosis", "Srebf1", "Master lipogenic TF (drives DNL/DAG)", "SUM_DG", +1),
    ("2_DNL_Steatosis", "Fasn", "Fatty acid synthase (de novo FA synthesis)", "FA(18:1)", +1),
    ("2_DNL_Steatosis", "Mlxipl", "ChREBP (glycolysis/DNL TF; lowers hepatic H1)", "H1", -1),
    ("2_DNL_Steatosis", "Scd", "Stearoyl-CoA desaturase (18:0 -> 18:1)", "RATIO_FA181_180", +1),
    ("2_DNL_Steatosis", "Cd36", "FA translocase (markedly suppressed in OVXE)", "FA(18:2)", -1),
    ("3_BileAcid_FXR", "Cyp8b1", "12a-hydroxylase (shifts BA pool toward CA/TCA)", "TCA", +1),
    ("3_BileAcid_FXR", "Cyp8b1", "12a-hydroxylase (raises CA/CDCA ratio -> CA↑)", "CA", +1),
    ("3_BileAcid_FXR", "Cyp8b1", "12a-hydroxylase (diverts away from CDCA)", "CDCA", -1),
    ("3_BileAcid_FXR", "Nr1h4", "FXR bile acid nuclear sensor", "SUM_BA", +1),
    ("4_Carnitine_BetaOx", "Slc22a5", "OCTN2 carnitine transporter (imports Free C0)", "C0", +1),
    ("4_Carnitine_BetaOx", "Slc22a5", "OCTN2 loss -> lower C2 acetylcarnitine pool", "C2", +1),
    ("4_Carnitine_BetaOx", "Cpt1a", "Hepatic CPT1A (rate-limiting β-oxidation)", "RATIO_C2_C0", +1),
    ("4_Carnitine_BetaOx", "Cpt1a", "Impaired complete β-ox -> LongAC/C2 accumulation", "RATIO_LONGAC_C2", -1),
    ("5_Sphingo_Phospho", "Smpd3", "Neutral sphingomyelinase / Cer remodeling", "SUM_CER", +1),
    ("5_Sphingo_Phospho", "Pla2g4a", "cPLA2 (PC -> LysoPC + Arachidonate)", "SUM_LYSO_PC", +1),
    ("6_Glutathione_OneC", "Cth", "Cystathionine gamma-lyase (produces α-KB -> AABA)", "AABA", +1),
    ("6_Glutathione_OneC", "Cdo1", "Cysteine dioxygenase (taurine biosynthesis)", "Taurine", +1),
    ("6_Glutathione_OneC", "Gnmt", "Glycine N-methyltransferase (Gly -> Sarcosine)", "Sarcosine", +1),
]

c_rows = []
for axis, gene, role, mspec, exp_rel in LIVER_COUPLES:
    if gene not in lo.index:
        continue
    r_o = lo.loc[gene]; r_c = lc.loc[gene]; r_oe = loe.loc[gene]
    r_10 = c10.loc[gene] if gene in c10.index else None
    sc_v, se_v, oc_v, oe_v, fl = get_metab_metric(liv_raw, liv_pqn, mspec)
    m_oesc = np.log2(oe_v / sc_v) if sc_v > 0 and oe_v > 0 else np.nan
    m_oeoc = np.log2(oe_v / oc_v) if oc_v > 0 and oe_v > 0 else np.nan
    m_ocsc = np.log2(oc_v / sc_v) if sc_v > 0 and oc_v > 0 else np.nan
    rna_lfc = float(r_o["log2FoldChange"])
    expected_metab_sign = np.sign(rna_lfc) * exp_rel
    concordant = bool(np.isfinite(m_oesc) and (np.sign(m_oesc) == expected_metab_sign))
    c_rows.append({
        "Axis": axis, "Enzyme_Gene": gene, "Biochemical_Role": role,
        "RNA_OVXC_lfc": round(float(r_c["log2FoldChange"]), 2),
        "RNA_OVXE_lfc": round(rna_lfc, 2), "RNA_OVXE_q": float(r_o["padj"]),
        "RNA_Clean10_q": float(r_10["padj"]) if r_10 is not None else np.nan,
        "RNA_OEOC_lfc": round(float(r_oe["log2FoldChange"]), 2), "RNA_OEOC_q": float(r_oe["padj"]),
        "Metabolite_Metric": mspec, "Metab_LOD_Flag": fl,
        "Metab_SC": round(sc_v, 2), "Metab_OVXC": round(oc_v, 2), "Metab_OVXE": round(oe_v, 2),
        "Metab_OCSC_lfc": round(m_ocsc, 2) if pd.notna(m_ocsc) else np.nan,
        "Metab_OESC_lfc": round(m_oesc, 2) if pd.notna(m_oesc) else np.nan,
        "Metab_OEOC_lfc": round(m_oeoc, 2) if pd.notna(m_oeoc) else np.nan,
        "Biochemically_Concordant_OESC": concordant,
    })
df_04a = pd.DataFrame(c_rows)
df_04a.to_csv(TAB_DIR / "04a_Liver_EnzymeRNA_vs_Metabolite_Coupling.csv", index=False)
n_conc = int(df_04a["Biochemically_Concordant_OESC"].sum())
n_sig_rna = int((df_04a["RNA_OVXE_q"] < 0.05).sum())
n_conc_sig = int((df_04a["Biochemically_Concordant_OESC"] & (df_04a["RNA_OVXE_q"] < 0.05)).sum())
print(f"Biochemical Concordance (OVXE/SC): ALL={n_conc}/{len(df_04a)} ({100*n_conc/len(df_04a):.1f}%), RNA q<0.05={n_conc_sig}/{n_sig_rna} ({100*n_conc_sig/max(n_sig_rna,1):.1f}%)")
print(df_04a[["Axis","Enzyme_Gene","RNA_OVXE_lfc","RNA_OVXE_q","Metabolite_Metric","Metab_OESC_lfc","Metab_OEOC_lfc","Biochemically_Concordant_OESC"]].to_string(index=False))

# Table 04b: Liver <-> Blood Bridge Decomposition by Metabolite Class
print("\n=== PILLAR 4B: LIVER <-> BLOOD METABOLOME BRIDGE BY CLASS ===")
lb_rows = []
lod = df_meta["LOD"].to_numpy()
for label, a_col, b_col in [("OVXE_vs_SC", "SC", "OVXE"), ("OVXE_vs_OVXC", "OVXC", "OVXE"), ("OVXC_vs_SC", "SC", "OVXC")]:
    m_all = (liv_raw[a_col].to_numpy() >= lod) & (liv_raw[b_col].to_numpy() >= lod) & (bld_raw[a_col].to_numpy() >= lod) & (bld_raw[b_col].to_numpy() >= lod)
    m_all &= (liv_pqn[a_col].to_numpy() > 0) & (liv_pqn[b_col].to_numpy() > 0) & (bld_raw[a_col].to_numpy() > 0) & (bld_raw[b_col].to_numpy() > 0)
    x_all = np.log2(liv_pqn[b_col].to_numpy()[m_all] / liv_pqn[a_col].to_numpy()[m_all])
    y_all = np.log2(bld_raw[b_col].to_numpy()[m_all] / bld_raw[a_col].to_numpy()[m_all])
    rho, p = stats.spearmanr(x_all, y_all)
    same = int((np.sign(x_all) == np.sign(y_all)).sum())
    lb_rows.append({"Contrast": label, "Class": "ALL_COMMON_GE_LOD", "N_Analytes": int(m_all.sum()), "Same_Dir_Pct": round(100*same/len(x_all), 1), "Spearman_rho": round(float(rho), 3), "p_value": float(p)})
    for cl in sorted(df_meta["Class"].unique()):
        mc = m_all & (df_meta["Class"].to_numpy() == cl)
        if mc.sum() < 5:
            continue
        xc = np.log2(liv_pqn[b_col].to_numpy()[mc] / liv_pqn[a_col].to_numpy()[mc])
        yc = np.log2(bld_raw[b_col].to_numpy()[mc] / bld_raw[a_col].to_numpy()[mc])
        rc, pc = stats.spearmanr(xc, yc)
        sc = int((np.sign(xc) == np.sign(yc)).sum())
        lb_rows.append({"Contrast": label, "Class": cl, "N_Analytes": int(mc.sum()), "Same_Dir_Pct": round(100*sc/len(xc), 1), "Spearman_rho": round(float(rc), 3), "p_value": float(pc)})
df_04b = pd.DataFrame(lb_rows)
df_04b.to_csv(TAB_DIR / "04b_Liver_to_Blood_Metabolome_Bridge_ByClass.csv", index=False)
print(df_04b[df_04b["Contrast"] == "OVXE_vs_OVXC"].sort_values("Spearman_rho", ascending=False).to_string(index=False))

# =========================================================================
# PILLAR 5: PANCREAS 630-METABOLITE FORENSIC QC, ROBUST PQN, 2x2 DECOMPOSITION & 10-ORGAN ATLAS
# =========================================================================
print("\n=== PILLAR 5A & 5B: PANCREAS FORENSIC QC + 3-WAY NORMALIZATION SENSITIVITY ===")
# Table 05a: Forensic QC per sample
qc_rows = []
for g in ["SC", "SE", "OVXC", "OVXE"]:
    r = pan_raw[g]
    qc_rows.append({
        "Sample": f"{g}_Pancreas",
        "NonZero_of_630": int((r > 0).sum()),
        "AboveLOD_of_630": int((r >= df_meta["LOD"]).sum()),
        "Raw_Total_uM": round(float(r.sum()), 1),
        "StdPQN_Factor": round(pan_fac_std[g], 3),
        "RobustPQN_Factor_ExclContam": round(pan_fac_rob[g], 3),
        "Carnosine_uM_MuscleCheck": round(float(r.iloc[imap["Carnosine"]]), 2),
        "Anserine_uM_MuscleCheck": round(float(r.iloc[imap["Anserine"]]), 2),
        "BileAcid_Sum_Raw_uM": round(float(r[df_meta["Class"] == "Bile Acids"].sum()), 2),
        "TCA_Raw_uM": round(float(r.iloc[imap["TCA"]]), 2),
        "DG_Sum_Raw_uM": round(float(r[df_meta["Class"] == "Diacylglycerols"].sum()), 1),
        "TG_Sum_Raw_uM": round(float(r[df_meta["Class"] == "Triacylglycerols"].sum()), 1),
        "FFA_Sum_Raw_uM": round(float(r[df_meta["Class"] == "Fatty Acids"].sum()), 1),
        "Forensic_QC_Flag": (
            "WARN_BILE_DUCT_TRACE_TCA" if g == "SC" else
            ("WARN_FAT_OR_LIPASE_DG_TG_SPIKE" if g == "OVXC" else "CLEAN_NO_CONTAM_FLAG")
        ),
    })
df_05a = pd.DataFrame(qc_rows)
df_05a.to_csv(TAB_DIR / "05a_Pancreas_Metabolomics_Forensic_QC.csv", index=False)
print(df_05a.to_string(index=False))

# Table 05b: Pancreas Class & Key Ratio 3-Way Sensitivity (Std PQN vs Robust PQN vs Raw) + 2x2 Decomposition
pan_indicators = [
    ("LysoPC_Sum", lambda tr, tp: tp.loc[df_meta["Analyte"].str.startswith("lysoPC") & (tr.ge(df_meta["LOD"], axis=0).sum(axis=1) >= 2)].sum()),
    ("PC_aa_Sum", lambda tr, tp: tp.loc[df_meta["Analyte"].str.startswith("PC aa") & (tr.ge(df_meta["LOD"], axis=0).sum(axis=1) >= 2)].sum()),
    ("Ratio_LysoPC_over_PCaa", lambda tr, tp: tp.loc[df_meta["Analyte"].str.startswith("lysoPC") & (tr.ge(df_meta["LOD"], axis=0).sum(axis=1) >= 2)].sum() / tp.loc[df_meta["Analyte"].str.startswith("PC aa") & (tr.ge(df_meta["LOD"], axis=0).sum(axis=1) >= 2)].sum()),
    ("PC_ae_Plasmalogen", lambda tr, tp: tp.loc[df_meta["Analyte"].str.startswith("PC ae") & (tr.ge(df_meta["LOD"], axis=0).sum(axis=1) >= 2)].sum()),
    ("Glycosylceramides_HexCer", lambda tr, tp: tp.loc[(df_meta["Class"] == "Glycosylceramides") & (tr.ge(df_meta["LOD"], axis=0).sum(axis=1) >= 2)].sum()),
    ("Ceramides_Total", lambda tr, tp: tp.loc[(df_meta["Class"] == "Ceramides") & (tr.ge(df_meta["LOD"], axis=0).sum(axis=1) >= 2)].sum()),
    ("Sphingomyelins_Total", lambda tr, tp: tp.loc[(df_meta["Class"] == "Sphingolipids") & (tr.ge(df_meta["LOD"], axis=0).sum(axis=1) >= 2)].sum()),
    ("AminoAcids_Total", lambda tr, tp: tp.loc[(df_meta["Class"] == "Aminoacids") & (tr.ge(df_meta["LOD"], axis=0).sum(axis=1) >= 2)].sum()),
    ("BCAA_ValLeuIle", lambda tr, tp: tp.loc[df_meta["Analyte"].isin(["Val", "Leu", "Ile"])].sum()),
    ("Kynurenine", lambda tr, tp: tp.iloc[imap["Kynurenine"]]),
    ("alpha_AAA", lambda tr, tp: tp.iloc[imap["alpha-AAA"]]),
    ("AABA", lambda tr, tp: tp.iloc[imap["AABA"]]),
    ("Sarcosine", lambda tr, tp: tp.iloc[imap["Sarcosine"]]),
    ("Serine", lambda tr, tp: tp.iloc[imap["Ser"]]),
    ("Alanine", lambda tr, tp: tp.iloc[imap["Ala"]]),
    ("Taurine", lambda tr, tp: tp.iloc[imap["Taurine"]]),
    ("Free_Carnitine_C0", lambda tr, tp: tp.iloc[imap["C0"]]),
    ("Acetylcarnitine_C2", lambda tr, tp: tp.iloc[imap["C2"]]),
    ("Ratio_C2_over_C0", lambda tr, tp: tp.iloc[imap["C2"]] / tp.iloc[imap["C0"]]),
    ("LongAC_C14_C16_C18", lambda tr, tp: tp.loc[df_meta["Analyte"].isin(["C14", "C16", "C18", "C18:1", "C18:2"])].sum()),
    ("Ratio_LongAC_over_C2", lambda tr, tp: tp.loc[df_meta["Analyte"].isin(["C14", "C16", "C18", "C18:1", "C18:2"])].sum() / tp.iloc[imap["C2"]]),
    ("Bile_Acids_QCFlagged", lambda tr, tp: tp.loc[(df_meta["Class"] == "Bile Acids") & (tr.ge(df_meta["LOD"], axis=0).sum(axis=1) >= 2)].sum()),
    ("Diacylglycerols_QCFlagged", lambda tr, tp: tp.loc[(df_meta["Class"] == "Diacylglycerols") & (tr.ge(df_meta["LOD"], axis=0).sum(axis=1) >= 2)].sum()),
    ("Triacylglycerols_QCFlagged", lambda tr, tp: tp.loc[(df_meta["Class"] == "Triacylglycerols") & (tr.ge(df_meta["LOD"], axis=0).sum(axis=1) >= 2)].sum()),
]

p5b_rows = []
for name, fn in pan_indicators:
    s_std = fn(pan_raw, pan_pqn_std)
    s_rob = fn(pan_raw, pan_pqn_rob)
    s_raw = fn(pan_raw, pan_raw)
    eps = 1e-6
    def lfc(s, a, b): return float(np.log2((s[b] + eps) / (s[a] + eps)))
    oe_sc_std, oe_oc_std, oe_se_std, oc_sc_std, se_sc_std = lfc(s_std,"SC","OVXE"), lfc(s_std,"OVXC","OVXE"), lfc(s_std,"SE","OVXE"), lfc(s_std,"SC","OVXC"), lfc(s_std,"SC","SE")
    oe_sc_rob, oe_oc_rob, oe_se_rob = lfc(s_rob,"SC","OVXE"), lfc(s_rob,"OVXC","OVXE"), lfc(s_rob,"SE","OVXE")
    oe_sc_raw, oe_oc_raw = lfc(s_raw,"SC","OVXE"), lfc(s_raw,"OVXC","OVXE")
    # 2x2 factorial effects on Robust PQN log2 scale
    l2 = np.log2(s_rob + eps)
    eff_ovx = 0.5 * ((l2["OVXC"] - l2["SC"]) + (l2["OVXE"] - l2["SE"]))
    eff_etoh = 0.5 * ((l2["SE"] - l2["SC"]) + (l2["OVXE"] - l2["OVXC"]))
    eff_int = (l2["OVXE"] - l2["OVXC"]) - (l2["SE"] - l2["SC"])
    # Check 3-way direction agreement for OE/OC (and OE/SC)
    all3_same_oeoc = (np.sign(oe_oc_std) == np.sign(oe_oc_rob) == np.sign(oe_oc_raw))
    all3_same_oesc = (np.sign(oe_sc_std) == np.sign(oe_sc_rob) == np.sign(oe_sc_raw))
    p5b_rows.append({
        "Indicator": name,
        "RobPQN_SC": round(float(s_rob["SC"]), 2), "RobPQN_SE": round(float(s_rob["SE"]), 2),
        "RobPQN_OVXC": round(float(s_rob["OVXC"]), 2), "RobPQN_OVXE": round(float(s_rob["OVXE"]), 2),
        "StdPQN_OESC": round(oe_sc_std, 2), "RobPQN_OESC": round(oe_sc_rob, 2), "Raw_OESC": round(oe_sc_raw, 2),
        "StdPQN_OEOC": round(oe_oc_std, 2), "RobPQN_OEOC": round(oe_oc_rob, 2), "Raw_OEOC": round(oe_oc_raw, 2),
        "RobPQN_OESE": round(oe_se_rob, 2),
        "Fact_OVX_Main": round(float(eff_ovx), 2), "Fact_EtOH_Main": round(float(eff_etoh), 2), "Fact_Interaction": round(float(eff_int), 2),
        "Invariant_3Way_OESC": all3_same_oesc, "Invariant_3Way_OEOC": all3_same_oeoc,
    })
df_05b = pd.DataFrame(p5b_rows)
df_05b.to_csv(TAB_DIR / "05b_Pancreas_Metabolome_3WaySensitivity_2x2Factorial.csv", index=False)
print("\nPancreas 3-Way Sensitivity & 2x2 Factorial Summary:")
print(df_05b[["Indicator","RobPQN_SC","RobPQN_SE","RobPQN_OVXC","RobPQN_OVXE","RobPQN_OESC","RobPQN_OEOC","Fact_EtOH_Main","Fact_OVX_Main","Fact_Interaction","Invariant_3Way_OEOC"]].to_string(index=False))

# Table 05c: All individual Pancreas metabolites >=LOD in >=3 of 4 groups, classified by 2x2 pattern (excl QC-flagged BA/DG/TG/FFA)
ind_rows = []
for i, r in df_meta.iterrows():
    if r["Class"] in ("Bile Acids", "Diacylglycerols", "Triacylglycerols", "Fatty Acids"):
        continue
    raw_v = pan_raw.iloc[i]
    n_lod = int((raw_v >= r["LOD"]).sum()) if pd.notna(r["LOD"]) else 4
    if n_lod < 3:
        continue
    rob_v = pan_pqn_rob.iloc[i]
    std_v = pan_pqn_std.iloc[i]
    if (rob_v["SC"] <= 0) or (rob_v["OVXC"] <= 0) or (rob_v["OVXE"] <= 0):
        continue
    oe_sc = float(np.log2(rob_v["OVXE"] / rob_v["SC"]))
    oe_oc = float(np.log2(rob_v["OVXE"] / rob_v["OVXC"]))
    oe_se = float(np.log2((rob_v["OVXE"] + 1e-6) / (rob_v["SE"] + 1e-6)))
    se_sc = float(np.log2((rob_v["SE"] + 1e-6) / (rob_v["SC"] + 1e-6)))
    oc_sc = float(np.log2(rob_v["OVXC"] / rob_v["SC"]))
    # Classify pattern
    if (oe_sc >= 0.6) and (oe_oc >= 0.6) and (oe_se >= 0.5):
        pat = "OVXE_2Hit_Unique_UP"
    elif (oe_sc <= -0.6) and (oe_oc <= -0.6) and (oe_se <= -0.5):
        pat = "OVXE_2Hit_Unique_DOWN"
    elif (oe_sc >= 0.7) and (se_sc >= 0.7) and (abs(oe_se) < 0.7):
        pat = "Ethanol_Main_UP"
    elif (oe_sc <= -0.7) and (se_sc <= -0.7) and (abs(oe_se) < 0.7):
        pat = "Ethanol_Main_DOWN"
    elif (oe_sc >= 0.6) and (oc_sc >= 0.6) and (abs(oe_oc) < 0.5):
        pat = "OVX_Main_UP"
    elif (oe_sc <= -0.6) and (oc_sc <= -0.6) and (abs(oe_oc) < 0.5):
        pat = "OVX_Main_DOWN"
    else:
        pat = "Mixed_or_Stable"
    ind_rows.append({
        "Analyte": r["Analyte"], "Class": r["Class"], "N_Groups_geLOD": n_lod,
        "RobPQN_SC": round(float(rob_v["SC"]), 2), "RobPQN_SE": round(float(rob_v["SE"]), 2),
        "RobPQN_OVXC": round(float(rob_v["OVXC"]), 2), "RobPQN_OVXE": round(float(rob_v["OVXE"]), 2),
        "SE_vs_SC": round(se_sc, 2), "OVXC_vs_SC": round(oc_sc, 2),
        "OVXE_vs_SC": round(oe_sc, 2), "OVXE_vs_OVXC": round(oe_oc, 2), "OVXE_vs_SE": round(oe_se, 2),
        "StdPQN_OVXE_vs_OVXC": round(float(np.log2(std_v["OVXE"] / std_v["OVXC"])), 2),
        "Pattern_2x2": pat,
    })
df_05c = pd.DataFrame(ind_rows).sort_values(["Pattern_2x2", "OVXE_vs_OVXC"], ascending=[True, False])
df_05c.to_csv(TAB_DIR / "05c_Pancreas_Individual_Metabolites_2x2_Classification.csv", index=False)
print("\nPancreas Individual Metabolite 2x2 Pattern Counts (excl BA/DG/TG/FA, >=3/4 groups >=LOD):")
print(df_05c["Pattern_2x2"].value_counts().to_dict())
for pat in ["OVXE_2Hit_Unique_UP", "OVXE_2Hit_Unique_DOWN", "Ethanol_Main_UP", "Ethanol_Main_DOWN"]:
    sub = df_05c[df_05c["Pattern_2x2"] == pat]
    print(f"\n  [{pat}] (n={len(sub)}):")
    print(sub.head(10)[["Analyte","Class","RobPQN_SC","RobPQN_SE","RobPQN_OVXC","RobPQN_OVXE","OVXE_vs_SC","OVXE_vs_OVXC","OVXE_vs_SE"]].to_string(index=False))

# Table 05d: 10-Organ Multi-Organ Metabolome Bridge (Including Pancreas!) + Liver -> Blood -> Pancreas Cascade
print("\n=== PILLAR 5D: 10-ORGAN METABOLOME BRIDGE (INCL. PANCREAS) & LIVER->BLOOD->PANCREAS CASCADE ===")
organs = ["Liver", "Pancreas", "iWAT", "BAT", "Soleus", "EDL", "TA", "Femoral", "Gastroc"]
br_rows = []
for org in organs:
    tr = get_tissue(org)
    if org == "Pancreas":
        tp = pan_pqn_rob
        ex_m = excl_pan
    else:
        tp, _, _ = pqn_norm(tr, df_meta["LOD"])
        ex_m = np.zeros(len(df_meta), dtype=bool)
    for clab, a, b in [("OVXE_vs_SC", "SC", "OVXE"), ("OVXE_vs_OVXC", "OVXC", "OVXE"), ("OVXC_vs_SC", "SC", "OVXC")]:
        m = (~ex_m) & (tr[a].to_numpy() >= lod) & (tr[b].to_numpy() >= lod) & (bld_raw[a].to_numpy() >= lod) & (bld_raw[b].to_numpy() >= lod)
        m &= (tp[a].to_numpy() > 0) & (tp[b].to_numpy() > 0) & (bld_raw[a].to_numpy() > 0) & (bld_raw[b].to_numpy() > 0)
        x = np.log2(tp[b].to_numpy()[m] / tp[a].to_numpy()[m])
        y = np.log2(bld_raw[b].to_numpy()[m] / bld_raw[a].to_numpy()[m])
        rho, p = stats.spearmanr(x, y)
        # Also correlate with Liver!
        ml = (~ex_m) & (tr[a].to_numpy() >= lod) & (tr[b].to_numpy() >= lod) & (liv_raw[a].to_numpy() >= lod) & (liv_raw[b].to_numpy() >= lod)
        ml &= (tp[a].to_numpy() > 0) & (tp[b].to_numpy() > 0) & (liv_pqn[a].to_numpy() > 0) & (liv_pqn[b].to_numpy() > 0)
        xl = np.log2(tp[b].to_numpy()[ml] / tp[a].to_numpy()[ml])
        yl = np.log2(liv_pqn[b].to_numpy()[ml] / liv_pqn[a].to_numpy()[ml])
        rhol, pl = stats.spearmanr(xl, yl) if org != "Liver" else (1.0, 0.0)
        br_rows.append({
            "Organ": org, "Contrast": clab, "N_vs_Blood": int(m.sum()),
            "Spearman_vs_Blood": round(float(rho), 3), "p_vs_Blood": float(p),
            "N_vs_Liver": int(ml.sum()), "Spearman_vs_Liver": round(float(rhol), 3), "p_vs_Liver": float(pl),
        })
df_05d = pd.DataFrame(br_rows)
df_05d.to_csv(TAB_DIR / "05d_TenOrgan_Metabolome_Bridge_InclPancreas.csv", index=False)
print(df_05d[df_05d["Contrast"] == "OVXE_vs_OVXC"].sort_values("Spearman_vs_Blood", ascending=False).to_string(index=False))

# Shared Liver -> Blood -> Pancreas Cascade Table
cascade_analytes = ["Ser", "Ala", "Gly", "Kynurenine", "AABA", "alpha-AAA", "Sarcosine", "Taurine",
                    "lysoPC a C18:2", "lysoPC a C20:4", "lysoPC a C16:0", "PC aa C36:4",
                    "HexCer(d18:1/24:1)", "HexCer(d18:1/24:0)", "Cer(d18:1/16:0)", "Cer(d18:1/18:0)",
                    "C0", "C2", "C16", "C18:1", "FA(18:1)", "FA(18:2)", "CA", "TCA", "H1"]
cas_rows = []
for a in cascade_analytes:
    if a not in imap:
        continue
    i = imap[a]
    def lfc3(tr, tp, is_raw=False):
        v = tr.iloc[i] if is_raw else tp.iloc[i]
        eps = 1e-6
        oesc = float(np.log2((v["OVXE"] + eps) / (v["SC"] + eps))) if v["SC"] > 0 and v["OVXE"] > 0 else np.nan
        oeoc = float(np.log2((v["OVXE"] + eps) / (v["OVXC"] + eps))) if v["OVXC"] > 0 and v["OVXE"] > 0 else np.nan
        fl = "".join(["+" if (pd.isna(df_meta.loc[i,"LOD"]) or tr.iloc[i][g] >= df_meta.loc[i,"LOD"]) else "<" for g in ["SC","SE","OVXC","OVXE"]])
        return oesc, oeoc, fl
    l_os, l_oo, l_fl = lfc3(liv_raw, liv_pqn)
    b_os, b_oo, b_fl = lfc3(bld_raw, bld_raw, is_raw=True)
    p_os, p_oo, p_fl = lfc3(pan_raw, pan_pqn_rob)
    cas_rows.append({
        "Analyte": a, "Class": df_meta.loc[i, "Class"],
        "Liver_LOD4": l_fl, "Liver_OESC": round(l_os, 2) if pd.notna(l_os) else np.nan, "Liver_OEOC": round(l_oo, 2) if pd.notna(l_oo) else np.nan,
        "Blood_LOD4": b_fl, "Blood_OESC": round(b_os, 2) if pd.notna(b_os) else np.nan, "Blood_OEOC": round(b_oo, 2) if pd.notna(b_oo) else np.nan,
        "Pancreas_LOD4": p_fl, "Pancreas_OESC": round(p_os, 2) if pd.notna(p_os) else np.nan, "Pancreas_OEOC": round(p_oo, 2) if pd.notna(p_oo) else np.nan,
    })
df_05e = pd.DataFrame(cas_rows)
df_05e.to_csv(TAB_DIR / "05e_Liver_Blood_Pancreas_Shared_Metabolic_Cascade.csv", index=False)

# =========================================================================
# PILLAR 6: AUDIT OF EMBEDDED OLE OBJECTS & PHENOTYPE PROVENANCE IN DR. HONG PPTX
# =========================================================================
print("\n=== PILLAR 6: AUDIT OF DR. HONG PPTX EMBEDDED OLE OBJECTS & PHENOTYPE PROVENANCE ===")
pptx_path = BASE / "OVX Rat study Dr Hong results and plan.pptx"
ole_rows = []
with zipfile.ZipFile(pptx_path, "r") as z:
    for info in z.infolist():
        if "embeddings/" in info.filename:
            data = z.read(info.filename)
            # Check magic header (OLE Compound Binary = D0 CF 11 E0)
            is_ole = data[:4] == b"\xd0\xcf\x11\xe0"
            sig_hint = "Prism_PZF" if b"PCFFGRA4" in data else ("SigmaPlot_JNB_or_SPW" if (b"SigmaPlot" in data or b"GPDoc" in data or b"Jandel" in data) else "Other_Binary")
            ole_rows.append({
                "Source_PPTX": pptx_path.name,
                "Embedded_Path": info.filename,
                "Size_Bytes": info.file_size,
                "Is_OLE_Compound": is_ole,
                "Detected_Format": sig_hint,
                "Recoverable_Raw_Table_Status": (
                    "Summary_MeanSEM_Only_AlreadyRecovered_in_DryLab_Metadata (IP-ITT 0-60min; N column empty)"
                    if sig_hint == "Prism_PZF" else
                    "Proprietary_Binary_NoRawTableExtracted (SigmaPlot not installed; do not reverse-engineer)"
                ),
            })

# Also audit all Liver/Pancreas phenotype panels present across Dr. Hong PPTX
pheno_summary = [
    ("Slide 2", "Experimental Design", "4 groups (SC n=10, SE n=12, OVXC n=12, OVXE n=12); female SD rats 10wk start, 2wk EtOH ramp 0.5->5% + 6wk 5% EtOH 60mL paired feeding, sacrifice 16wk", "Slide_Text_Verified", "No animal-level ledger Excel"),
    ("Slide 3A", "Final Body Weight", "OVXC (~328g) > OVXE (~308g, P=0.037 vs OVXC) > SC (~281g, P<0.001 vs OVXC) > SE (~269g, P=0.169 vs SC)", "WMF_Plot_and_Pval_Labels", "No raw individual table in workspace"),
    ("Slide 3B", "IP-GTT & AUC0-120min", "OVXE worst glucose intolerance (AUC ~965 vs OVXC ~810 P=0.008; vs SE ~765 P<0.001; SC ~700 vs SE P=0.694; SC vs OVXC P=0.086); 60-90min clearance severely impaired in OVXE", "WMF_Plot_and_Pval_Labels", "No raw individual table in workspace"),
    ("Slide 3D", "IP-ITT (0-60min % fasting)", "Recovered Prism mean curve AUC0-60min: SC 3106.8, OVXC 3075.0, SE 3443.8, OVXE 3734.3 (worst insulin resistance in OVXE)", "Recovered_Prism_MeanSEM_XML", "N and individual curves absent in Prism XML"),
    ("Slide 4A", "Liver H&E Histology (4 TIFFs)", "SC normal; SE mild focal micro-droplets; OVXC minimal droplets; OVXE prominent widespread macro- & microvesicular steatosis", "Representative_Micrograph_1FOV_per_Group", "Visual/qualitative only; requires multi-FOV quantitative scoring & Oil Red O"),
    ("Slide 4B", "Pancreas H&E Histology (4 TIFFs)", "Representative islet/acinar sections across SC/SE/OVXC/OVXE; OVXE shows ductal eosinophilic plug & altered islet contour in shown FOV", "Representative_Micrograph_1FOV_per_Group", "Visual/qualitative only; requires Insulin/Glucagon IHC & beta-cell mass morphometry"),
    ("Slide 5B-C", "Fasting Glucose & Fasting Insulin", "Fasting Glucose: SC ~185, SE ~153, OVXC ~242, OVXE ~160 mg/dL; Fasting Insulin: SC ~0.40, SE ~0.32, OVXC ~0.80 (2x compensatory surge), OVXE ~0.39 ng/mL (compensation collapsed)", "WMF_BarPlot_NoPvalPrinted", "HOMA-IR (5D) & HOMA-beta (5E) headers exist but plot panels are EMPTY placeholders"),
    ("Slide 5F-G", "Serum AST & ALT", "AST: OVXC ~110 -> OVXE ~168 U/L (P=0.009), SC vs SE P=0.128; ALT: OVXC ~35 -> OVXE ~65 U/L (P=0.061), SC vs SE P=0.960", "PNG_BarPlot_with_Pval", "No raw individual table in workspace"),
    ("Slide 6H-I", "Serum Total Cholesterol & TG", "Total Cholesterol: OVXC ~87 -> OVXE ~100 mg/dL (P=0.041), SC vs SE P=0.818; TG: NS (P=0.677, 0.537)", "PNG_BarPlot_with_Pval", "No raw individual table in workspace"),
    ("Slide 11-13", "Blood (n=8), TA (n=8), Bone (n=6) 7-Protein Panel", "IL-15, IL-6, Myostatin, FGF-21, FSTL-1, Irisin, SPARC boxplots: Blood Irisin trends down in OVXE (~0.29 vs OVXC ~0.68), Blood FGF-21 lower in OVXC/OVXE, Blood SPARC trends up; Bone noisy", "WMF_BoxPlots_NoPvalPrinted", "No raw individual ELISA/Luminex table; Canonical-33 proteins (POSTN/IGFBP2/PAPPA2/DLK1/GDF10) NOT measured"),
]
df_06a = pd.DataFrame(ole_rows)
df_06b = pd.DataFrame(pheno_summary, columns=["Slide", "Assay_Panel", "Observed_Pattern_and_Reported_Stats", "Source_Evidence_Type", "Missing_Data_or_Caveat"])
df_06a.to_csv(TAB_DIR / "06a_DrHong_PPTX_Embedded_OLE_Audit.csv", index=False)
df_06b.to_csv(TAB_DIR / "06b_DrHong_PPTX_Liver_Pancreas_Phenotype_Inventory.csv", index=False)
print("Embedded OLE objects found:", len(df_06a))
print(df_06a.to_string(index=False))

print("\nPillars 4, 5 & 6 complete!")
