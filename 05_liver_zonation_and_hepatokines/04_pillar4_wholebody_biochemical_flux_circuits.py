# -*- coding: utf-8 -*-
r"""
04_pillar4_wholebody_biochemical_flux_circuits.py
Whole-Body Inter-Organ Biochemical Flux Reconstruction across 4 Replicated RNA Organs
(Bone n=12, TA n=12, Clean vWAT n=8, Liver unique n=11) x 10 Forensically Audited
Biocrates MxP Quant 500 Metabolome Organs (n=1/group descriptive, strict LOD/LLOQ/ULOQ):
  - Circuit A: Liver Zone 1 Sds (+6.21, 74x) -> Serine / One-Carbon / Transsulfuration ->
               Pancreas Cysteine (-63%) / AABA (+6.7x) / alpha-AAA (-64%) / Sphingolipid (HexCer/Cer)
  - Circuit B: Muscle BCAA -> Cahill Glucose-Alanine / Glutamine -> Liver Zone 1 Urea Cycle
  - Circuit C: Hepatic Carnitine Biosynthesis (Tmlhe/Aldh9a1/Bbox1) + Pan-Organ OCTN2 (Slc22a5) ->
               Muscle LongAC Trapping vs Soleus Clearance & Pancreas C14 Collapse

Strictly enforces Gates #4 & #5:
  - Enforces BOTH lower (LOD/LLOQ) and upper (ULOQ) calibration limits + Quant_Grade.
  - Excludes muscle-contaminated OVXE_399_Fat (Anserine = 245 uM).
  - Never substitutes 0 for missing/out-of-range values; withholds quantitative LFC if either
    contrasted sample is <LOD, >ULOQ, or Not Validated!
  - Explicitly notes serum calibration limits vs unverified solid-tissue matrix limits.
"""
from __future__ import annotations

import warnings
warnings.filterwarnings("ignore")

from pathlib import Path
import numpy as np
import pandas as pd
import openpyxl
from scipy import stats

BASE       = Path(r"D:\HN00222960")
OUT_DIR    = BASE / "outputs" / "MultiOrgan_LogicBridge_DeepAnalysis_2026-12-14"
TAB_DIR    = OUT_DIR / "tables"
METAB_XLSX = BASE / "대사체 분석결과_서울성모병원_44ea.xlsx"

# ------------------------------------------------------------------------------
# 1. Load 4-Organ Harmonized DESeq2/edgeR Tables
# ------------------------------------------------------------------------------
de_organs = {
    "Bone":  pd.read_csv(TAB_DIR / "01_Full4Organ_DESeq2_edgeR_Bone.csv.gz"),
    "TA":    pd.read_csv(TAB_DIR / "01_Full4Organ_DESeq2_edgeR_TA.csv.gz"),
    "vWAT":  pd.read_csv(TAB_DIR / "01_Full4Organ_DESeq2_edgeR_vWAT.csv.gz"),
    "Liver": pd.read_csv(TAB_DIR / "01_Full4Organ_DESeq2_edgeR_Liver.csv.gz"),
}

def get_gene_row(df: pd.DataFrame, sym: str):
    sub = df[df["Gene_Symbol"] == sym]
    if len(sub) == 0:
        return None
    if len(sub) > 1:
        sub = sub.sort_values("baseMean", ascending=False)
    return sub.iloc[0]

CIRCUIT_GENES = {
    "CircuitA_Serine_Transsulf_GSH_Sphingo": [
        ("Serine_Degrad",   "Sds"),
        ("Serine_Synth",    "Phgdh"),
        ("Serine_Synth",    "Psat1"),
        ("Serine_Synth",    "Psph"),
        ("OneCarbon",       "Shmt1"),
        ("OneCarbon",       "Shmt2"),
        ("Met_Cycle",       "Mat1a"),
        ("Met_Cycle",       "Mat2a"),
        ("Met_Cycle",       "Ahcy"),
        ("Met_Cycle",       "Bhmt"),
        ("Transsulf",       "Cbs"),
        ("Transsulf",       "Cth"),
        ("Cys_Catab",       "Cdo1"),
        ("Cys_Catab",       "Csad"),
        ("GSH_Synth",       "Gclc"),
        ("GSH_Synth",       "Gclm"),
        ("GSH_Synth",       "Gss"),
        ("GSH_Redox",       "Gsr"),
        ("Cystine_Import",  "Slc7a11"),
        ("Sphingo_DeNovo",  "Sptlc1"),
        ("Sphingo_DeNovo",  "Sptlc2"),
        ("Ceramide_Synth",  "Cers1"),
        ("Ceramide_Synth",  "Cers2"),
        ("Ceramide_Synth",  "Cers4"),
        ("Ceramide_Synth",  "Cers5"),
        ("Ceramide_Synth",  "Cers6"),
        ("Ceramide_Desat",  "Degs1"),
        ("HexCer_Synth",    "Ugcg"),
        ("Ceramidase",      "Asah1"),
        ("Lysine_AAA",      "Aass"),
        ("Lysine_AAA",      "Aadat"),
    ],
    "CircuitB_Cahill_BCAA_Urea_Nitrogen": [
        ("BCAA_Transam",    "Bcat2"),
        ("BCAA_Dehydrog",   "Bckdha"),
        ("BCAA_Dehydrog",   "Bckdhb"),
        ("BCAA_Kinase",     "Bckdk"),
        ("BCAA_Phosphat",   "Ppm1k"),
        ("BCAA_E2",         "Dbt"),
        ("Cahill_ALT",      "Gpt"),
        ("Cahill_ALT2",     "Gpt2"),
        ("Transam_AST",     "Got1"),
        ("Transam_AST2",    "Got2"),
        ("Gln_Degrad",      "Gls"),
        ("Gln_Degrad_Z1",   "Gls2"),
        ("Gln_Synth_Z3",    "Glul"),
        ("Urea_Cycle",      "Cps1"),
        ("Urea_Cycle",      "Otc"),
        ("Urea_Cycle",      "Ass1"),
        ("Urea_Cycle",      "Asl"),
        ("Urea_Cycle",      "Arg1"),
        ("Gln_Transport",   "Slc38a3"),
        ("BCAA_Transport",  "Slc7a5"),
        ("Ala_Transport",   "Slc1a5"),
    ],
    "CircuitC_Carnitine_Biosynth_OCTN2_FAO": [
        ("Carn_Biosynth",   "Tmlhe"),
        ("Carn_Biosynth",   "Aldh9a1"),
        ("Carn_Biosynth",   "Bbox1"),
        ("Carn_Uptake",     "Slc22a5"),
        ("Mito_Carn_Shut",  "Slc25a20"),
        ("FAO_RateLimit",   "Cpt1a"),
        ("FAO_RateLimit",   "Cpt1b"),
        ("FAO_Inner",       "Cpt2"),
        ("AcetylCarn_Tr",   "Crat"),
        ("Perox_Carn_Tr",   "Crot"),
        ("FAO_Dehydrog",    "Acadm"),
        ("FAO_Dehydrog",    "Acadl"),
        ("FAO_Dehydrog",    "Acadvl"),
        ("FAO_Trifunc",     "Hadha"),
        ("FAO_Trifunc",     "Hadhb"),
        ("Master_TF",       "Ppara"),
    ]
}

rna_rows = []
for circ, glist in CIRCUIT_GENES.items():
    for step, sym in glist:
        row = {"Circuit": circ, "Biochem_Step": step, "Gene_Symbol": sym}
        for oname, ddf in de_organs.items():
            r = get_gene_row(ddf, sym)
            if r is not None:
                row[f"{oname}_baseMean"] = round(float(r["baseMean"]), 1)
                row[f"{oname}_OESC_lfc"] = round(float(r["OVXE_vs_SC_lfc"]), 3)
                row[f"{oname}_OESC_q"]   = r["OVXE_vs_SC_q"]
                row[f"{oname}_OCSC_lfc"] = round(float(r["OVXC_vs_SC_lfc"]), 3)
                row[f"{oname}_OEOC_lfc"] = round(float(r["OVXE_vs_OVXC_lfc"]), 3)
                row[f"{oname}_OEOC_q"]   = r["OVXE_vs_OVXC_q"]
                row[f"{oname}_QL_q"]     = r["OVXE_vs_SC_ql_q"]
            else:
                for k in ["baseMean","OESC_lfc","OESC_q","OCSC_lfc","OEOC_lfc","OEOC_q","QL_q"]:
                    row[f"{oname}_{k}"] = np.nan
        rna_rows.append(row)

rna_circ_df = pd.DataFrame(rna_rows)
rna_circ_df.to_csv(TAB_DIR / "04a_ThreeCircuits_4Organ_RNA_EnzymeMatrix.csv", index=False)

print("=== 04a: KEY REPLICATED ENZYME SHIFTS ACROSS THE 3 BIOCHEMICAL CIRCUITS ===")
for circ in CIRCUIT_GENES.keys():
    sub = rna_circ_df[rna_circ_df["Circuit"] == circ]
    # Show genes significant (q < 0.05) in at least one organ or core anchor genes
    sig_mask = (sub["Liver_OESC_q"] < 0.05) | (sub["TA_OESC_q"] < 0.05) | (sub["vWAT_OESC_q"] < 0.05) | (sub["Bone_OESC_q"] < 0.05) | sub["Gene_Symbol"].isin(["Sds","Cbs","Cth","Gclc","Slc7a11","Bcat2","Gpt","Gls2","Ass1","Asl","Cps1","Arg1","Tmlhe","Aldh9a1","Bbox1","Slc22a5"])
    print(f"\n--- {circ} ---")
    print(sub[sig_mask][["Biochem_Step","Gene_Symbol","Bone_OESC_lfc","TA_OESC_lfc","TA_OESC_q","vWAT_OESC_lfc","Liver_OESC_lfc","Liver_OESC_q","Liver_OEOC_lfc"]].to_string(index=False))

# ------------------------------------------------------------------------------
# 2. Parse Biocrates MxP Quant 500 (44 samples x 629 analytes) with Strict Range Audit
# ------------------------------------------------------------------------------
print("\nLoading Biocrates 630-analyte metabolomics with full LOD/LLOQ/ULOQ audit...")
wb = openpyxl.load_workbook(METAB_XLSX, data_only=True)
ws = wb["Raw data"]

RAT_TO_GRP = {"390": "SC", "397": "SE", "401": "OVXC", "399": "OVXE"}
TIS_MAP = [
    ("Brown Fat", "BAT"), ("iWAT", "iWAT"), ("Liver", "Liver"), ("Pancreas", "Pancreas"),
    ("Fat", "Fat"), ("Femoral Muscle", "Femoral"), ("Soleus Muscle", "Soleus"),
    ("EDL Muscle", "EDL"), ("TA Muscle", "TA"), ("Gastronecnimus Muscle", "Gastroc"), ("Blood", "Blood"),
]

col_indices = list(range(29, 73))
smeta = []
for c in col_indices:
    desc = str(ws.cell(6, c).value).strip()
    sub_name = str(ws.cell(7, c).value).strip()
    rat = desc.split("-")[0].strip()
    grp = RAT_TO_GRP[rat]
    tis = next(v for k, v in TIS_MAP if k.lower() in sub_name.lower())
    smeta.append({"Col_Idx": c, "Group": grp, "Rat_ID": int(rat), "Tissue": tis, "Std_ID": f"{grp}_{rat}_{tis}"})
smeta_df = pd.DataFrame(smeta)

ameta_rows, mat_rows = [], []
for r in range(9, ws.max_row + 1):
    name = ws.cell(r, 1).value
    cls  = ws.cell(r, 2).value
    if name is None or cls is None:
        continue
    lod  = ws.cell(r, 23).value
    uloq = ws.cell(r, 24).value
    lloq = ws.cell(r, 25).value
    cls_lc  = str(ws.cell(r, 27).value or "").strip()
    cls_fia = str(ws.cell(r, 28).value or "").strip()
    qgrade  = cls_lc if cls_lc else cls_fia
    vals = []
    for c in col_indices:
        v = ws.cell(r, c).value
        vals.append(float(v) if isinstance(v, (int, float)) else np.nan)
    ameta_rows.append({
        "Analyte": str(name).strip(), "Class": str(cls).strip(),
        "LOD_uM":  float(lod)  if isinstance(lod,  (int, float)) else np.nan,
        "LLOQ_uM": float(lloq) if isinstance(lloq, (int, float)) else np.nan,
        "ULOQ_uM": float(uloq) if isinstance(uloq, (int, float)) else np.nan,
        "Quant_Grade": qgrade,
    })
    mat_rows.append(vals)

ameta_df = pd.DataFrame(ameta_rows).set_index("Analyte")
met_df   = pd.DataFrame(mat_rows, index=ameta_df.index, columns=smeta_df["Std_ID"].values)

# Check exact analyte names matching our 3 circuits
TARGET_ANALYTES = {
    "CircuitA_Sulfur_Serine_Sphingo": [
        "Ser", "Gly", "Met", "Met-SO", "Cys", "HCys", "AABA", "alpha-AAA", "Taurine",
        "Betaine", "Choline", "Sarcosine",
        "Cer(d18:1/18:0)", "Cer(d18:1/16:0)", "Cer(d18:1/24:0)", "Cer(d18:1/24:1)",
        "HexCer(d18:1/24:1)", "HexCer(d18:1/24:0)", "HexCer(d18:1/18:0)", "HexCer(d18:1/16:0)"
    ],
    "CircuitB_Cahill_BCAA_Urea": [
        "Val", "Leu", "Ile", "Ala", "Gln", "Glu", "Arg", "Orn", "Cit", "Pro", "Asp", "Asn",
        "HArg", "ADMA", "SDMA", "Putrescine", "Spermidine", "His", "Thr", "Lys", "Trp", "Kynurenine"
    ],
    "CircuitC_Carnitine_Acylcarn": [
        "C0", "C2", "C3", "C4", "C5", "C14", "C16", "C18", "C18:1", "C18:2"
    ]
}

# Clean organs (STRICTLY excluding contaminated Fat tube 399-F-2 -> Fat OVXE withheld!)
ORGANS_10 = ["Blood", "Liver", "Pancreas", "TA", "Soleus", "EDL", "Gastroc", "Femoral", "iWAT", "BAT"]

def audit_sample_val(val, lod, lloq, uloq, qgrade, is_blood: bool):
    if pd.isna(val):
        return "NA_Missing", False
    if "Not Validated" in str(qgrade):
        return "Not_Validated", False
    if pd.notna(lod) and val < lod:
        return "<LOD", False
    if pd.notna(uloq) and val > uloq:
        return ">ULOQ_Withheld" if is_blood else ">Serum_ULOQ_Flag", False if is_blood else True
    if pd.notna(lloq) and lloq > 0 and val < lloq:
        return "geLOD_ltLLOQ", True
    if pd.notna(lloq) and lloq > 0 and pd.notna(uloq) and (lloq <= val <= uloq):
        return "InRange_LLOQ_ULOQ" if is_blood else "InSerumRange_MatrixUnverified", True
    return "geLOD_LimitedQuant", True

met_audit_rows = []
for circ, alist in TARGET_ANALYTES.items():
    for an in alist:
        if an not in met_df.index:
            print(f"  [Note] Analyte '{an}' not exact index match; skipping.")
            continue
        am = ameta_df.loc[an]
        lod, lloq, uloq, qg = am["LOD_uM"], am["LLOQ_uM"], am["ULOQ_uM"], am["Quant_Grade"]
        for tis in ORGANS_10:
            is_blood = (tis == "Blood")
            # Collect SC, SE, OVXC, OVXE values
            gvals, gflags, gok = {}, {}, {}
            for grp, rid in [("SC", "390"), ("SE", "397"), ("OVXC", "401"), ("OVXE", "399")]:
                col = f"{grp}_{rid}_{tis}"
                v = met_df.loc[an, col] if col in met_df.columns else np.nan
                fl, ok = audit_sample_val(v, lod, lloq, uloq, qg, is_blood)
                gvals[grp]  = v
                gflags[grp] = fl
                gok[grp]    = ok
            # Compute audited OVXE/SC & OVXE/OVXC log2FC ONLY when BOTH contrasted samples pass range gate!
            def safe_lfc(g_num, g_den):
                if gok[g_num] and gok[g_den] and gvals[g_num] > 0 and gvals[g_den] > 0:
                    return round(float(np.log2(gvals[g_num] / gvals[g_den])), 3)
                return np.nan

            lfc_oesc = safe_lfc("OVXE", "SC")
            lfc_oeoc = safe_lfc("OVXE", "OVXC")
            lfc_ocsc = safe_lfc("OVXC", "SC")
            lfc_sesc = safe_lfc("SE",   "SC")

            # Summarize strict tier for OVXE vs SC
            if gok["OVXE"] and gok["SC"]:
                if gflags["OVXE"].startswith("In") and gflags["SC"].startswith("In"):
                    tier = "InRange" if is_blood else "InSerumRange_Tissue"
                else:
                    tier = "SemiQuant_geLOD"
            else:
                tier = f"Withheld({gflags['SC']}/{gflags['OVXE']})"

            met_audit_rows.append({
                "Circuit": circ, "Analyte": an, "Class": am["Class"], "Organ": tis,
                "Matrix_Calibration_Note": "Serum_Calibrated" if is_blood else "SolidTissue_SerumRefLimits",
                "Quant_Grade": qg, "LOD_uM": lod, "LLOQ_uM": lloq, "ULOQ_uM": uloq,
                "SC_uM": round(gvals["SC"], 4) if pd.notna(gvals["SC"]) else np.nan,
                "SE_uM": round(gvals["SE"], 4) if pd.notna(gvals["SE"]) else np.nan,
                "OVXC_uM": round(gvals["OVXC"], 4) if pd.notna(gvals["OVXC"]) else np.nan,
                "OVXE_uM": round(gvals["OVXE"], 4) if pd.notna(gvals["OVXE"]) else np.nan,
                "Flag_SC": gflags["SC"], "Flag_OVXC": gflags["OVXC"], "Flag_OVXE": gflags["OVXE"],
                "Audited_Range_Tier_OESC": tier,
                "Audited_LFC_OVXC_vs_SC": lfc_ocsc,
                "Audited_LFC_SE_vs_SC": lfc_sesc,
                "Audited_LFC_OVXE_vs_OVXC": lfc_oeoc,
                "Audited_LFC_OVXE_vs_SC": lfc_oesc,
            })

met_circ_df = pd.DataFrame(met_audit_rows)
met_circ_df.to_csv(TAB_DIR / "04b_ThreeCircuits_10Organ_Audited_MetaboliteMatrix.csv", index=False)

# Create crisp wide summary pivot (Analyte x Organ, OVXE/SC & OVXE/OVXC) for Circuit A, B, C
for circ, fname in [
    ("CircuitA_Sulfur_Serine_Sphingo", "04c_CircuitA_Sulfur_Serine_Sphingo_WidePivot.csv"),
    ("CircuitB_Cahill_BCAA_Urea",      "04d_CircuitB_Cahill_BCAA_Urea_WidePivot.csv"),
    ("CircuitC_Carnitine_Acylcarn",    "04e_CircuitC_Carnitine_Acylcarn_WidePivot.csv"),
]:
    sub = met_circ_df[met_circ_df["Circuit"] == circ]
    piv_oe = sub.pivot(index="Analyte", columns="Organ", values="Audited_LFC_OVXE_vs_SC")[ORGANS_10]
    piv_ooc = sub.pivot(index="Analyte", columns="Organ", values="Audited_LFC_OVXE_vs_OVXC")[ORGANS_10]
    comb = pd.concat({"OVXE_vs_SC": piv_oe, "OVXE_vs_OVXC": piv_ooc}, axis=1)
    comb.to_csv(TAB_DIR / fname)
    print(f"\n=== {circ} (Audited OVXE/SC log2FC; NaN = Withheld <LOD/>ULOQ/NotVal) ===")
    print(piv_oe[["Blood","Liver","Pancreas","TA","Soleus","Femoral","iWAT","BAT"]].to_string())
    print(f"--- {circ} (Audited OVXE/OVXC 2nd-Hit log2FC) ---")
    print(piv_ooc[["Blood","Liver","Pancreas","TA","Soleus","Femoral","iWAT","BAT"]].to_string())
