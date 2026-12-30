# -*- coding: utf-8 -*-
r"""
02_pillar2_portal_vwat_and_ta_to_liver_bridges.py
Closes the Missing Portal Vein Bridge (vWAT -> Liver Zone 1) & TA -> Liver Bridge,
Audits Adiponectin ER-Multimerization + Downstream AdipoR1/2 Signaling,
and Tests GR-Confounder Robustness + Head-to-Head Competing-Organ Attribution for Liver!

Outputs:
  02a_Unbiased_vWAT_Secreted_Adipokines_KW0964_4OrganTPM.csv
  02b_Adiponectin_Multimerization_and_AdipoR_Downstream_GeneAudit.csv
  02c_vWAT_and_TA_Secretome_SignedNicheNet_to_Liver.csv
  02d_SameRat_n7_vWAT_to_Liver_Portal_PartialCorr.csv
  02e_SameRat_n10_TA_to_Liver_Myokine_Metabolic_PartialCorr.csv
  02f_GR_Confounder_Adjusted_Sensitivity_All4Edges.csv
  02g_CompetingOrgan_Attribution_to_Liver_n9_and_Common_n6.csv
"""
from __future__ import annotations

import warnings
warnings.filterwarnings("ignore")

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

BASE    = Path(r"D:\HN00222960")
OUT_DIR = BASE / "outputs" / "MultiOrgan_LogicBridge_DeepAnalysis_2026-12-14"
TAB_DIR = OUT_DIR / "tables"
MSA_TAB = BASE / "outputs" / "Muscle_Serum_Adipose_Axis_DeepAnalysis_2026-12-09" / "tables"
GA_PATH = BASE / "outputs" / "DryLab_Complete_2026-11-18" / "de_qc" / "inputs" / "gene_annotation.csv"
META48_P = BASE / "outputs" / "DryLab_Complete_2026-11-18" / "de_qc" / "metadata" / "all48_metadata.csv"
TPM48_P  = BASE / "outputs" / "BM_Secretome_Reanalysis_2026-10-28" / "inputs" / "All48_TPM.csv.gz"
UNIPROT_SEC = BASE / "outputs" / "BM_Secretory_Factors_Link_2026-10-28" / "resources" / "uniprot_rat_secreted_KW0964.tsv"
NICHENET_P  = BASE / "outputs" / "BM_Secretory_Factors_Link_2026-10-28" / "resources" / "NicheNet_v2_mouse_top250_targets_rat.csv.gz"
ORTHO_P     = BASE / "outputs" / "BM_Secretory_Factors_Link_2026-10-28" / "resources" / "RGD_rat_mouse_orthologs_1to1.csv"
R21_NORM_P  = BASE / "outputs" / "R21FNQ0722_40Tissue_Alignment_Quant_SNP_2026-12-01" / "quantification" / "R21FNQ0722_40samples_PerTissue_DESeq2_NormCounts.tsv"

def bh_fdr(pvals) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    mask = np.isfinite(p)
    if not mask.any():
        return out
    pv = p[mask]
    n = len(pv)
    order = np.argsort(pv)
    ranked = np.minimum.accumulate((pv[order] * n / (np.arange(n) + 1.0))[::-1])[::-1]
    ranked = np.clip(ranked, 0.0, 1.0)
    inv = np.empty_like(order)
    inv[order] = np.arange(n)
    out[mask] = ranked[inv]
    return out

def partial_corr_df(x: np.ndarray, y: np.ndarray, cov: np.ndarray | None = None) -> tuple[float, float, int, float, float]:
    """Returns (r, p, df, ci_lo, ci_hi) with Fisher-z 95% CI."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n = len(x)
    if cov is None:
        if np.std(x) < 1e-12 or np.std(y) < 1e-12:
            return np.nan, np.nan, n - 2, np.nan, np.nan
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
            return np.nan, np.nan, n - rk - 1, np.nan, np.nan
        r = float(np.corrcoef(rx, ry)[0, 1])
        df = n - rk - 1
    if df <= 0 or not np.isfinite(r):
        return r, np.nan, df, np.nan, np.nan
    r_clip = np.clip(r, -0.999999, 0.999999)
    t = r_clip * np.sqrt(df / max(1.0 - r_clip * r_clip, 1e-15))
    p = float(2.0 * stats.t.sf(abs(t), df=df))
    # Fisher z 95% CI using effective sample size df + 2
    n_eff = df + 2
    if n_eff > 3:
        z = np.arctanh(r_clip)
        se = 1.0 / np.sqrt(n_eff - 3.0)
        ci_lo = float(np.tanh(z - 1.96 * se))
        ci_hi = float(np.tanh(z + 1.96 * se))
    else:
        ci_lo, ci_hi = np.nan, np.nan
    return float(r), p, int(df), ci_lo, ci_hi

def loo_flips(x: np.ndarray, y: np.ndarray, cov: np.ndarray | None = None) -> int:
    r0, _, _, _, _ = partial_corr_df(x, y, cov)
    if not np.isfinite(r0) or r0 == 0:
        return len(x)
    sgn = np.sign(r0)
    flips = 0
    for i in range(len(x)):
        idx = [j for j in range(len(x)) if j != i]
        cs = cov[idx] if cov is not None else None
        ri, _, _, _, _ = partial_corr_df(x[idx], y[idx], cs)
        if not np.isfinite(ri) or np.sign(ri) != sgn:
            flips += 1
    return flips

def resid_within_group(y: np.ndarray, m: np.ndarray, grps: np.ndarray) -> np.ndarray:
    X = np.column_stack([pd.get_dummies(grps, drop_first=False, dtype=float).to_numpy(), m])
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    return y - b[-1] * m

# ------------------------------------------------------------------------------
# Load Harmonized 4-Organ DE Tables, TPMs, NormLog2 Matrices, and Metadata
# ------------------------------------------------------------------------------
print("Loading harmonized 4-organ DE tables, TPMs, and SNP-verified metadata...")
ga = pd.read_csv(GA_PATH).set_index("Gene_ID")
meta48 = pd.read_csv(META48_P)
tpm48  = pd.read_csv(TPM48_P).set_index("Gene_ID")

de_bone = pd.read_csv(TAB_DIR / "01_Full4Organ_DESeq2_edgeR_Bone.csv.gz").set_index("Gene_ID")
de_ta   = pd.read_csv(TAB_DIR / "01_Full4Organ_DESeq2_edgeR_TA.csv.gz").set_index("Gene_ID")
de_vwat = pd.read_csv(TAB_DIR / "01_Full4Organ_DESeq2_edgeR_vWAT.csv.gz").set_index("Gene_ID")
de_liv  = pd.read_csv(TAB_DIR / "01_Full4Organ_DESeq2_edgeR_Liver.csv.gz").set_index("Gene_ID")

# Clean sample lists per organ for TPM
s_bone_all = [c for c in tpm48.columns if c.startswith("Bone-")]
s_ta_all   = [c for c in tpm48.columns if c.startswith("TA-")]
s_liv_u11  = [c for c in tpm48.columns if c.startswith("Liver-") and c != "Liver-8"]  # unique rat rep (or avg 7&8)
s_vwat8    = [c for c in tpm48.columns if c.startswith("5F2-") and c not in ("5F2-24", "5F2-26", "5F2-211", "5F2-27")]

tpm_summary = pd.DataFrame({
    "Bone_MeanTPM":  tpm48[s_bone_all].mean(axis=1),
    "TA_MeanTPM":    tpm48[s_ta_all].mean(axis=1),
    "vWAT8_MeanTPM": tpm48[s_vwat8].mean(axis=1),
    "Liver_MeanTPM": pd.concat([tpm48[[c for c in s_liv_u11 if c != "Liver-7"]],
                                tpm48[["Liver-7", "Liver-8"]].mean(axis=1).rename("Liver-78")], axis=1).mean(axis=1),
})

# Load UniProt Secreted KW-0964 catalog & NicheNet v2
sec = pd.read_csv(UNIPROT_SEC, sep="\t")
sec_syms = set(sec["Gene Names (primary)"].dropna().astype(str).str.strip())
sec_gids = set()
for raw in sec["GeneID"].dropna().astype(str):
    for tok in raw.replace(";", " ").split():
        if tok.isdigit():
            sec_gids.add(int(tok))

ortho = pd.read_csv(ORTHO_P)
gid2mouse = dict(zip(ortho["RAT_GENE_NCBI_GENE_ID"].astype(int), ortho["MOUSE_ORTHOLOG_SYMBOL"].astype(str)))
r2m = {}
for gid, r in ga.iterrows():
    rsym = str(r["Gene_Symbol"])
    if int(gid) in gid2mouse:
        r2m[rsym] = gid2mouse[int(gid)]
r2m.update({"Scd": "Scd1", "Ero1a": "Ero1l"})

nn = pd.read_csv(NICHENET_P)
nn["target_rat_GeneID"] = nn["target_rat_GeneID"].astype(int)
nn_ligs = set(nn["ligand_mouse"].unique())

# ------------------------------------------------------------------------------
# 2A. UNBIASED CLEAN vWAT SECRETOME SCREEN (KW-0964) + 4-ORGAN TPM SPECIFICITY
# ------------------------------------------------------------------------------
print("\n=== 2A: UNBIASED CLEAN vWAT (n=8) SECRETED ADIPOKINE SCREEN ===")
vw = de_vwat.copy()
vw["In_KW0964"] = vw.index.isin(sec_gids) | vw["Gene_Symbol"].isin(sec_syms)
vw["Mouse_Sym"] = vw["Gene_Symbol"].map(lambda s: r2m.get(str(s), str(s)))
vw["In_NicheNet"] = vw["Mouse_Sym"].isin(nn_ligs)
vw = vw.join(tpm_summary, how="left")

# Filter to secreted genes that are significant in OVXE/SC, OVXE/OVXC, or Interaction (q < 0.05) OR canonical adipokines
canon_adipo = {"Adipoq", "Lep", "Retn", "Agt", "Angptl4", "Cfd", "Rbp4", "Serpine1", "Serpine2",
               "Mfap4", "Ctgf", "Il6", "Tnf", "Ccl2", "Nampt", "Fgf21", "Gdf15", "Postn", "Sparc"}
vw_sec = vw[(vw["In_KW0964"] | vw["Gene_Symbol"].isin(canon_adipo)) & (vw["baseMean"] >= 20)].copy()
vw_sig = vw_sec[
    (vw_sec["OVXE_vs_SC_q"] < 0.05) | (vw_sec["OVXE_vs_OVXC_q"] < 0.05) |
    (vw_sec["Interaction_q"] < 0.05) | (vw_sec["Gene_Symbol"].isin(canon_adipo))
].copy()

# Compute 4-organ Yanai tau and vWAT/Liver TPM ratio
t4 = vw_sig[["Bone_MeanTPM", "TA_MeanTPM", "vWAT8_MeanTPM", "Liver_MeanTPM"]].fillna(0.0).to_numpy()
tmax = np.maximum(t4.max(axis=1), 1e-9)
vw_sig["Yanai_Tau_4Organ"] = np.round(np.sum(1.0 - t4 / tmax[:, None], axis=1) / 3.0, 3)
vw_sig["Ratio_vWAT_over_Liver"] = np.round((vw_sig["vWAT8_MeanTPM"] + 0.05) / (vw_sig["Liver_MeanTPM"] + 0.05), 2)
vw_sig["Ratio_vWAT_over_MaxOther"] = np.round(
    (vw_sig["vWAT8_MeanTPM"] + 0.05) / (np.maximum.reduce([vw_sig["Bone_MeanTPM"].fillna(0), vw_sig["TA_MeanTPM"].fillna(0), vw_sig["Liver_MeanTPM"].fillna(0)]) + 0.05), 2
)
vw_sig["vWAT_Origin_Class"] = np.where(
    vw_sig["Ratio_vWAT_over_MaxOther"] >= 2.0, "Class1_vWAT_Dominant",
    np.where(vw_sig["Ratio_vWAT_over_Liver"] >= 1.5, "Class2_vWAT_Enriched_vs_Liver", "Class3_Shared_or_LiverHigher")
)
# Add Liver own LFC for transparency
vw_sig["Liver_Own_OESC_lfc"] = vw_sig.index.map(de_liv["OVXE_vs_SC_lfc"])
vw_sig["Liver_Own_OESC_q"]   = vw_sig.index.map(de_liv["OVXE_vs_SC_q"])
vw_sig["Any_vWAT_Sig_q05"] = (vw_sig["OVXE_vs_SC_q"] < 0.05) | (vw_sig["OVXE_vs_OVXC_q"] < 0.05) | (vw_sig["Interaction_q"] < 0.05)
vw_sig = vw_sig.sort_values(["Any_vWAT_Sig_q05", "OVXE_vs_SC_q", "OVXE_vs_OVXC_q"], ascending=[False, True, True])
vw_sig.reset_index().to_csv(TAB_DIR / "02a_Unbiased_vWAT_Secreted_Adipokines_KW0964_4OrganTPM.csv", index=False)

n_vw_sig = int(vw_sig["Any_vWAT_Sig_q05"].sum())
n_vw_c1  = int((vw_sig["Any_vWAT_Sig_q05"] & (vw_sig["vWAT_Origin_Class"] == "Class1_vWAT_Dominant")).sum())
print(f"Total vWAT (n=8) secreted KW-0964 DEGs (any OVXE/SC, OVXE/OVXC, or Int q<0.05): {n_vw_sig} (Class1 vWAT-dominant: {n_vw_c1})")
print(vw_sig[vw_sig["Any_vWAT_Sig_q05"]].head(20)[["Gene_Symbol","vWAT8_MeanTPM","Liver_MeanTPM","Ratio_vWAT_over_Liver","vWAT_Origin_Class","OVXC_vs_SC_lfc","OVXE_vs_OVXC_lfc","OVXE_vs_OVXC_q","OVXE_vs_SC_lfc","OVXE_vs_SC_q","Interaction_lfc","Interaction_q","In_NicheNet"]].to_string(index=False))

# ------------------------------------------------------------------------------
# 2B. ADIPONECTIN MULTIMERIZATION (vWAT + iWAT + BAT) & DOWNSTREAM AdipoR1/2 (TA + Liver)
# ------------------------------------------------------------------------------
print("\n=== 2B: ADIPONECTIN MULTIMERIZATION CHAPERONES & DOWNSTREAM AdipoR1/2 SIGNALING ===")
r21 = pd.read_csv(R21_NORM_P, sep="\t").dropna(subset=["Gene_Symbol"]).drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")

adipo_genes = [
    ("AdipoQ_Core",       "Adipoq"),
    ("AdipoQ_ER_Retain",  "Erp44"),
    ("AdipoQ_ER_Release", "Ero1a"),
    ("AdipoQ_ER_Release", "Ero1l"),
    ("AdipoQ_Multimer",   "Gstk1"),   # DsbA-L! Key HMW adiponectin multimerization chaperone
    ("AdipoQ_ER_Chaper",  "Pdia3"),
    ("AdipoQ_ER_Chaper",  "Pdia4"),
    ("AdipoQ_ER_Chaper",  "P4hb"),
    ("AdipoQ_ER_Chaper",  "Txndc5"),
    ("AdipoQ_ER_Stress",  "Hspa5"),
    ("AdipoQ_ER_Stress",  "Ddit3"),
    ("AdipoQ_ER_Stress",  "Xbp1"),
    ("AdipoQ_Regulator",  "Sirt1"),
    ("AdipoQ_Regulator",  "Foxo1"),
    ("AdipoQ_Regulator",  "Pparg"),
    ("AdipoR_Receptor",   "Adipor1"),
    ("AdipoR_Receptor",   "Adipor2"),
    ("AdipoR_Adapter",    "Appl1"),
    ("AdipoR_Adapter",    "Appl2"),
    ("AMPK_Kinase",       "Prkaa1"),
    ("AMPK_Kinase",       "Prkaa2"),
    ("AMPK_Kinase",       "Stk11"),
    ("AMPK_Target",       "Acaca"),
    ("AMPK_Target",       "Acacb"),
    ("PPARa_FAO",         "Ppara"),
    ("PPARa_FAO",         "Ppargc1a"),
    ("PPARa_FAO",         "Cpt1a"),
    ("PPARa_FAO",         "Cpt1b"),
    ("Ceramidase",        "Asah1"),
    ("Ceramidase",        "Acer2"),
    ("Ceramidase",        "Acer3"),
    ("Ceramide_Synth",    "Sptlc1"),
    ("Ceramide_Synth",    "Sptlc2"),
    ("Ceramide_Synth",    "Cers1"),
    ("Ceramide_Synth",    "Cers2"),
    ("Ceramide_Synth",    "Cers6"),
]

def lookup_sym(df_de: pd.DataFrame, sym: str):
    sub = df_de[df_de["Gene_Symbol"] == sym]
    if len(sub) == 0:
        return None
    if len(sub) > 1:
        sub = sub.sort_values("baseMean", ascending=False)
    return sub.iloc[0]

ad_rows = []
for role, sym in adipo_genes:
    row = {"Role": role, "Gene_Symbol": sym}
    for oname, ddf in [("vWAT", de_vwat), ("TA", de_ta), ("Liver", de_liv), ("Bone", de_bone)]:
        r = lookup_sym(ddf, sym)
        if r is not None:
            row[f"{oname}_baseMean"] = round(float(r["baseMean"]), 1)
            row[f"{oname}_OESC_lfc"] = round(float(r["OVXE_vs_SC_lfc"]), 3)
            row[f"{oname}_OESC_q"]   = r["OVXE_vs_SC_q"]
            row[f"{oname}_OEOC_lfc"] = round(float(r["OVXE_vs_OVXC_lfc"]), 3)
            row[f"{oname}_OEOC_q"]   = r["OVXE_vs_OVXC_q"]
        else:
            for k in ["baseMean", "OESC_lfc", "OESC_q", "OEOC_lfc", "OEOC_q"]:
                row[f"{oname}_{k}"] = np.nan
    # Descriptive R21 iWAT & BAT OVXE/SC
    if sym in r21.index:
        row["R21_iWAT_OESC_lfc"] = round(float(np.log2((r21.loc[sym, "OVXE_399_iWAT"] + 1) / (r21.loc[sym, "SC_390_iWAT"] + 1))), 3)
        row["R21_BAT_OESC_lfc"]  = round(float(np.log2((r21.loc[sym, "OVXE_399_BAT"]  + 1) / (r21.loc[sym, "SC_390_BAT"]  + 1))), 3)
    else:
        row["R21_iWAT_OESC_lfc"] = np.nan
        row["R21_BAT_OESC_lfc"]  = np.nan
    ad_rows.append(row)

ad_df = pd.DataFrame(ad_rows)
ad_df.to_csv(TAB_DIR / "02b_Adiponectin_Multimerization_and_AdipoR_Downstream_GeneAudit.csv", index=False)
print(ad_df[ad_df["Role"].str.startswith(("AdipoQ", "AdipoR", "AMPK", "PPARa", "Ceramidase"))][["Role","Gene_Symbol","vWAT_OESC_lfc","vWAT_OEOC_lfc","vWAT_OEOC_q","R21_iWAT_OESC_lfc","TA_OESC_lfc","TA_OESC_q","Liver_OESC_lfc","Liver_OESC_q"]].to_string(index=False))

# ------------------------------------------------------------------------------
# 2C. SIGNED NICHENET: vWAT ADIPOKINES -> LIVER & TA MYOKINES -> LIVER
# ------------------------------------------------------------------------------
print("\n=== 2C: SIGNED NICHENET (vWAT -> LIVER & TA -> LIVER) ===")
# Build rank-based signed MWU + directional enrichment against Liver unique n=11 (OVXE/SC & OVXE/OVXC)
liv_stat_oesc = de_liv["OVXE_vs_SC_lfc"].dropna()
liv_stat_oeoc = de_liv["OVXE_vs_OVXC_lfc"].dropna()

def run_signed_nichenet_to_liver(src_name: str, lig_df: pd.DataFrame, lfc_col: str, dir_override: dict = None) -> pd.DataFrame:
    rows = []
    for _, r in lig_df.iterrows():
        sym = r["Gene_Symbol"]
        msym = r2m.get(sym, sym)
        if msym not in nn_ligs:
            continue
        t_ids = nn.loc[nn["ligand_mouse"] == msym, "target_rat_GeneID"].unique()
        t_in  = [g for g in t_ids if g in liv_stat_oesc.index]
        if len(t_in) < 15:
            continue
        s_src = float(r[lfc_col])
        if dir_override and sym in dir_override:
            sgn = dir_override[sym]
        else:
            sgn = 1.0 if s_src >= 0 else -1.0
        for cname, lstat in [("Liver_OVXE_vs_SC", liv_stat_oesc), ("Liver_OVXE_vs_OVXC", liv_stat_oeoc)]:
            in_vals  = lstat.loc[t_in].to_numpy()
            out_vals = lstat.loc[~lstat.index.isin(t_in)].to_numpy()
            u_stat, p_two = stats.mannwhitneyu(in_vals, out_vals, alternative="two-sided")
            # Signed Z: positive if target genes shift in same direction as ligand sign
            z_raw = (in_vals.mean() - out_vals.mean()) / (np.sqrt(in_vals.var()/len(in_vals) + out_vals.var()/len(out_vals)) + 1e-12)
            # Rank-biserial correlation
            rbc = 2.0 * u_stat / (len(in_vals) * len(out_vals)) - 1.0
            n_deg = int((de_liv.loc[t_in, "OVXE_vs_SC_q" if "SC" in cname else "OVXE_vs_OVXC_q"] < 0.05).sum())
            rows.append({
                "Source_Organ": src_name, "Ligand_Rat": sym, "Ligand_Mouse": msym,
                "Source_LFC": round(s_src, 3), "Expected_Sign": int(sgn),
                "Target_Contrast": cname, "N_Targets_Liver": len(t_in), "N_Target_DEGs": n_deg,
                "Target_Mean_LFC": round(float(in_vals.mean()), 4),
                "Bg_Mean_LFC": round(float(out_vals.mean()), 4),
                "Rank_Biserial_r": round(float(rbc), 4),
                "Signed_Concordance_r": round(float(rbc * sgn), 4),
                "MWU_P": float(p_two),
            })
    out = pd.DataFrame(rows)
    if len(out):
        for cn in out["Target_Contrast"].unique():
            m = out["Target_Contrast"] == cn
            out.loc[m, "BH_q"] = bh_fdr(out.loc[m, "MWU_P"])
    return out

# vWAT candidate ligands: ALL KW-0964 vWAT significant DEGs + HMW-Adipoq (functional direction = -1!)
vw_nn_cands = vw_sig[vw_sig["Any_vWAT_Sig_q05"] | vw_sig["Gene_Symbol"].isin(["Adipoq", "Angptl4", "Retn", "Agt", "Serpine2", "Ctgf", "Mfap4", "Lep"])].copy()
nn_vw_liv = run_signed_nichenet_to_liver("vWAT", vw_nn_cands, "OVXE_vs_SC_lfc", dir_override={"Adipoq": -1.0})

# TA candidate myokines: load unbiased TA secretome table + canonical myokines
ta_myo = pd.read_csv(MSA_TAB / "03c_Unbiased_TA_Muscle_Secretome_Myokines_4Organ_TPM_Audit.csv")
ta_nn_cands = ta_myo[(ta_myo["TA_OESC_q"] < 0.05) & (ta_myo["In_NicheNet"] == True)].copy()
nn_ta_liv = run_signed_nichenet_to_liver("TA", ta_nn_cands, "TA_OESC_lfc")

nn_comb = pd.concat([nn_vw_liv, nn_ta_liv], ignore_index=True).sort_values(["Source_Organ", "Target_Contrast", "MWU_P"])
nn_comb.to_csv(TAB_DIR / "02c_vWAT_and_TA_Secretome_SignedNicheNet_to_Liver.csv", index=False)
print("Top vWAT -> Liver & TA -> Liver Signed NicheNet hits (P < 0.05):")
print(nn_comb[nn_comb["MWU_P"] < 0.05][["Source_Organ","Ligand_Rat","Source_LFC","Target_Contrast","N_Targets_Liver","Target_Mean_LFC","Signed_Concordance_r","MWU_P","BH_q"]].to_string(index=False))

# ------------------------------------------------------------------------------
# 2D & 2E. SAME-RAT SNP-MATCHED PORTAL vWAT->LIVER (n=7) & TA->LIVER (n=10)
#          + 2F. GR-CONFOUNDER ADJUSTED SENSITIVITY ACROSS ALL 4 EDGES!
# ------------------------------------------------------------------------------
print("\n=== 2D/2E/2F: SAME-RAT SNP-MATCHED PORTAL (vWAT->Liver n=7), TA->Liver (n=10), & GR-CONFOUNDER SENSITIVITY ===")
vwat_nl2 = pd.read_csv(MSA_TAB / "01_NormLog2_vWAT_clean_n8.csv", index_col=0); vwat_nl2.index = vwat_nl2.index.astype(int)
ta_nl2   = pd.read_csv(MSA_TAB / "01_NormLog2_Macrogen_TA_n12.csv", index_col=0); ta_nl2.index = ta_nl2.index.astype(int)
bm_nl2   = pd.read_csv(MSA_TAB / "01_NormLog2_Macrogen_Bone_n12.csv", index_col=0); bm_nl2.index = bm_nl2.index.astype(int)
liv_nl2_raw = pd.read_csv(MSA_TAB / "01_NormLog2_Macrogen_Liver_n12.csv", index_col=0); liv_nl2_raw.index = liv_nl2_raw.index.astype(int)

# Deduplicate Liver-7 & Liver-8 (same donor Rat_OVXC_01) by averaging log2 expression
liv_nl2 = liv_nl2_raw.drop(columns=["Liver-7", "Liver-8"]).copy()
liv_nl2["Liver-7_8_merged"] = 0.5 * (liv_nl2_raw["Liver-7"] + liv_nl2_raw["Liver-8"])

# Muscle-carryover-adjusted Bone matrix
bm_m = meta48[meta48["Tissue"] == "Bone"].set_index("sample").loc[bm_nl2.columns]
bm_adj_vals = np.vstack([resid_within_group(bm_nl2.iloc[i].to_numpy(float), bm_m["muscle133_z"].to_numpy(float), bm_m["Group"].to_numpy()) for i in range(len(bm_nl2))])
bm_adj_nl2 = pd.DataFrame(bm_adj_vals, index=bm_nl2.index, columns=bm_nl2.columns)

# Build clean unique-rat lookup table
m_clean = meta48.copy()
m_clean = m_clean[~m_clean["sample"].isin(["5F2-24", "5F2-26", "5F2-211", "5F2-27"])]
# Replace Liver-7 / Liver-8 with Liver-7_8_merged
l78_clk = float(m_clean.loc[m_clean["sample"].isin(["Liver-7", "Liver-8"]), "Clock_Phase_Z"].mean())
m_clean = m_clean[~m_clean["sample"].isin(["Liver-7", "Liver-8"])]
m_clean = pd.concat([m_clean, pd.DataFrame([{
    "sample": "Liver-7_8_merged", "Tissue": "Liver", "Group": "OVXC",
    "Genetic_Rat_ID": "Rat_OVXC_01", "Clock_Phase_Z": l78_clk
}])], ignore_index=True)

rat_piv = m_clean.pivot(index="Genetic_Rat_ID", columns="Tissue", values="sample")
rat_grp = m_clean.groupby("Genetic_Rat_ID")["Group"].first()
clk_map = m_clean.set_index("sample")["Clock_Phase_Z"].to_dict()

sym_to_gids = ga.groupby("Gene_Symbol").groups
def pick_gid(sym: str, df_ref: pd.DataFrame) -> int | None:
    if sym not in sym_to_gids:
        return None
    gids = [int(g) for g in sym_to_gids[sym] if int(g) in df_ref.index]
    if not gids:
        return None
    if len(gids) == 1:
        return gids[0]
    return max(gids, key=lambda g: float(df_ref.loc[g].mean()))

def mod_z(nl2: pd.DataFrame, samples: list[str], syms: list[str]) -> np.ndarray:
    gids = [g for s in syms if (g := pick_gid(s, nl2)) is not None]
    if not gids:
        return np.zeros(len(samples))
    sub = nl2.loc[gids, samples].to_numpy(float)
    sd = np.std(sub, axis=1, keepdims=True)
    ok = sd[:, 0] > 1e-8
    if not ok.any():
        return np.zeros(len(samples))
    sub = sub[ok]
    z = (sub - sub.mean(axis=1, keepdims=True)) / sub.std(axis=1, keepdims=True)
    return z.mean(axis=0)

def gene_vec(nl2: pd.DataFrame, samples: list[str], sym: str) -> np.ndarray | None:
    g = pick_gid(sym, nl2)
    if g is None:
        return None
    return nl2.loc[g, samples].to_numpy(float)

# Pre-specified organ modules (strictly independent biological definitions — zero double-dipping!)
GR_GENES = ["Fkbp5", "Tsc22d3", "Zbtb16", "Klf15", "Ddit4", "Sgk1", "Per1", "Agt", "Hsd11b1", "Foxo1", "Foxo3", "Cebpd", "Pck1"]

VWAT_PROGS = {
    "vWAT_DNL_Collapse":          ["Fasn", "Acaca", "Acly", "Scd", "Scd2", "Elovl6", "Srebf1", "Mlxipl"],
    "vWAT_GR_Catabolic":          ["Fkbp5", "Tsc22d3", "Zbtb16", "Klf15", "Ddit4", "Agt", "Pik3r1", "Sgk1"],
    "vWAT_Lipolysis_LPL_Block":   ["Pnpla2", "Lipe", "Abhd5", "Angptl4", "Pdk4", "Mgll", "Aqp7"],
    "vWAT_AdipoQ_ER_Chaperone":   ["Erp44", "Ero1l", "Gstk1", "Pdia3", "Pdia4", "Hspa5", "Sirt1"],
    "vWAT_Adipokine_Stress":      ["Retn", "Mfap4", "Serpine2", "Ctgf", "Agt"],
    "vWAT_Retn":                  ["Retn"],
    "vWAT_Agt":                   ["Agt"],
    "vWAT_Angptl4":               ["Angptl4"],
    "vWAT_Scd":                   ["Scd"],
}

TA_PROGS = {
    "TA_Insulin_PI3K_Akt":        ["Insr", "Irs1", "Irs2", "Pik3ca", "Akt1", "Akt2", "Slc2a4", "Tbc1d4"],
    "TA_BCAA_Catabolism":         ["Bcat2", "Bckdha", "Bckdhb", "Ppm1k", "Dbt"],
    "TA_FAO_Carnitine_OCTN2":     ["Slc22a5", "Cpt1b", "Cpt2", "Crat", "Acadm", "Acadl", "Acadvl", "Hadha"],
    "TA_FAP_Sfrp2_Col6a6":        ["Sfrp2", "Col6a6", "Fap"],
    "TA_Atrophy_CatabStress":     ["Arrdc2", "Gadd45g", "Foxo1", "Foxo3", "Fbxo32", "Trim63"],
    "TA_AdipoR_AMPK_PPARa":       ["Adipor1", "Adipor2", "Appl1", "Prkaa1", "Prkaa2", "Ppara", "Ppargc1a"],
    "TA_Fndc5_Irisin":            ["Fndc5"],
    "TA_Nppc_CNP":                ["Nppc"],
    "TA_Wnt16_Myokine":           ["Wnt16"],
    "TA_Pla2g2c_sPLA2":           ["Pla2g2c"],
}

LIVER_OUTCOMES = {
    "Liv_Zone1_Periportal":       ["Ass1", "Asl", "Cps1", "Arg1", "Sds", "Gls2", "Hal", "Pck1", "G6pc", "Gpt", "Got1", "Fbp1", "Tat", "Slc38a3"],
    "Liv_Zone3_Pericentral":      ["Glul", "Cyp2e1", "Cyp1a2", "Oat", "Axin2", "Lgr5", "Tbx3", "Rgn", "Slc1a2", "Lect2"],
    "Liv_Serine_Transsulf_GSH":   ["Sds", "Phgdh", "Psat1", "Psph", "Cbs", "Cth", "Cdo1", "Gclc", "Gclm", "Gss", "Slc7a11"],
    "Liv_Lipid_Redistribution":   ["Vldlr", "Srebf1", "Fasn", "Acaca", "Elovl6", "Scd"],
    "Liv_HSC_Fibrogenesis":       ["Col1a1", "Col1a2", "Col3a1", "Mmp2", "Timp1", "Lox", "Ctgf", "Pdgfrb"],
    "Liv_GH_STAT5_Collapse":      ["Ghr", "Lifr", "Prlr", "Socs2", "Cish", "Klb", "Igf1", "Igfals"],
    "Liv_Hepatokine_ProDiab":     ["Spp1", "Enpp2", "Apoe", "Ahsg", "Gdf2", "Agt"],
    "Liv_Hepatokine_Protect":     ["Nucb2", "Gas6", "Manf", "Prg4", "Fgf21", "Angptl4"],
}

def run_pair_battery(src_organ: str, src_nl2: pd.DataFrame, src_progs: dict,
                     tgt_organ: str, tgt_nl2: pd.DataFrame, tgt_mods: dict,
                     rat_ids: list[str], src_col: str, tgt_col: str) -> pd.DataFrame:
    s_src = [rat_piv.loc[r, src_col] for r in rat_ids]
    s_tgt = [rat_piv.loc[r, tgt_col] for r in rat_ids]
    clk   = np.array([0.5 * (clk_map[a] + clk_map[b]) for a, b in zip(s_src, s_tgt)])
    tgt_gr = mod_z(tgt_nl2, s_tgt, GR_GENES)
    rows = []
    for sp, s_genes in src_progs.items():
        x = mod_z(src_nl2, s_src, s_genes)
        # Local target expression of the same source program/gene (when available)
        loc = mod_z(tgt_nl2, s_tgt, s_genes)
        loc_valid = np.std(loc) > 1e-8
        for tm, t_genes in tgt_mods.items():
            y = mod_z(tgt_nl2, s_tgt, t_genes)
            r_raw, p_raw, df_raw, lo_raw, hi_raw = partial_corr_df(x, y, None)
            fl_raw = loo_flips(x, y, None)
            r_clk, p_clk, df_clk, _, _ = partial_corr_df(x, y, clk)
            r_gr,  p_gr,  df_gr,  _, _ = partial_corr_df(x, y, tgt_gr)
            fl_gr = loo_flips(x, y, tgt_gr)
            r_cgr, p_cgr, df_cgr, _, _ = partial_corr_df(x, y, np.column_stack([clk, tgt_gr]))
            if loc_valid and len(s_genes) <= 3:
                r_loc, p_loc, df_loc, _, _ = partial_corr_df(x, y, loc)
            else:
                r_loc, p_loc, df_loc = np.nan, np.nan, np.nan
            rows.append({
                "Edge": f"{src_organ}->{tgt_organ}", "n_Rats": len(rat_ids),
                "Source_Program": sp, "Target_Module": tm,
                "r_Raw": round(r_raw, 4), "p_Raw": p_raw, "df_Raw": df_raw,
                "CI95_Lo_Raw": round(lo_raw, 3), "CI95_Hi_Raw": round(hi_raw, 3), "LOO_Flips_Raw": fl_raw,
                "r_ClkAdj": round(r_clk, 4), "p_ClkAdj": p_clk, "df_ClkAdj": df_clk,
                "r_GRAdj": round(r_gr, 4), "p_GRAdj": p_gr, "df_GRAdj": df_gr, "LOO_Flips_GRAdj": fl_gr,
                "r_ClkGRAdj": round(r_cgr, 4), "p_ClkGRAdj": p_cgr, "df_ClkGRAdj": df_cgr,
                "r_LocalLigAdj": round(r_loc, 4) if np.isfinite(r_loc) else np.nan,
                "p_LocalLigAdj": p_loc,
            })
    df = pd.DataFrame(rows)
    df["q_Raw"]      = bh_fdr(df["p_Raw"])
    df["q_ClkAdj"]   = bh_fdr(df["p_ClkAdj"])
    df["q_GRAdj"]    = bh_fdr(df["p_GRAdj"])
    df["q_ClkGRAdj"] = bh_fdr(df["p_ClkGRAdj"])
    return df

# 2D: Clean vWAT <-> Liver (n = 7 unique SNP-matched rats!)
rats_vl = rat_piv.dropna(subset=["Fat", "Liver"]).index.tolist()
print(f"SNP-matched Clean vWAT <-> Liver rats (n={len(rats_vl)}):", [(r, rat_grp[r]) for r in rats_vl])
df_vl = run_pair_battery("vWAT", vwat_nl2, VWAT_PROGS, "Liver", liv_nl2, LIVER_OUTCOMES, rats_vl, "Fat", "Liver")
df_vl.to_csv(TAB_DIR / "02d_SameRat_n7_vWAT_to_Liver_Portal_PartialCorr.csv", index=False)
print(f"vWAT -> Liver (n={len(rats_vl)}, m={len(df_vl)} pairs): Raw BH<0.05 = {(df_vl['q_Raw']<0.05).sum()}, ClkAdj BH<0.05 = {(df_vl['q_ClkAdj']<0.05).sum()}, GRAdj BH<0.05 = {(df_vl['q_GRAdj']<0.05).sum()}")
print(df_vl.sort_values("p_Raw").head(14)[["Source_Program","Target_Module","r_Raw","p_Raw","q_Raw","LOO_Flips_Raw","r_ClkAdj","p_ClkAdj","r_GRAdj","p_GRAdj"]].to_string(index=False))

# 2E: TA <-> Liver (n = 10 unique SNP-matched rats!)
rats_tl = rat_piv.dropna(subset=["TA", "Liver"]).index.tolist()
print(f"\nSNP-matched TA <-> Liver rats (n={len(rats_tl)}):", [(r, rat_grp[r]) for r in rats_tl])
df_tl = run_pair_battery("TA", ta_nl2, TA_PROGS, "Liver", liv_nl2, LIVER_OUTCOMES, rats_tl, "TA", "Liver")
df_tl.to_csv(TAB_DIR / "02e_SameRat_n10_TA_to_Liver_Myokine_Metabolic_PartialCorr.csv", index=False)
print(f"TA -> Liver (n={len(rats_tl)}, m={len(df_tl)} pairs): Raw BH<0.05 = {(df_tl['q_Raw']<0.05).sum()}, ClkAdj BH<0.05 = {(df_tl['q_ClkAdj']<0.05).sum()}, GRAdj BH<0.05 = {(df_tl['q_GRAdj']<0.05).sum()}")
print(df_tl.sort_values("p_Raw").head(16)[["Source_Program","Target_Module","r_Raw","p_Raw","q_Raw","LOO_Flips_Raw","r_ClkAdj","p_ClkAdj","r_GRAdj","p_GRAdj"]].to_string(index=False))

# 2F: GR-CONFOUNDER SENSITIVITY AUDIT ON HERO CROSS-ORGAN PAIRS ACROSS ALL 4 EDGES
# (Bone->TA n=10, Bone->Liver n=9, TA->Liver n=10, vWAT->Liver n=7)
rats_bt = rat_piv.dropna(subset=["Bone", "TA"]).index.tolist()
rats_bl = rat_piv.dropna(subset=["Bone", "Liver"]).index.tolist()

hero_checks = [
    # (Edge, rat_ids, src_nl2, src_col, src_label, src_syms, tgt_nl2, tgt_col, tgt_label, tgt_syms)
    ("Bone->TA",    rats_bt, bm_adj_nl2, "Bone", "Bone_Pappa2",  ["Pappa2"],  ta_nl2,  "TA",    "TA_Insr",             ["Insr"]),
    ("Bone->TA",    rats_bt, bm_adj_nl2, "Bone", "Bone_Pappa2",  ["Pappa2"],  ta_nl2,  "TA",    "TA_Insulin_PI3K",     TA_PROGS["TA_Insulin_PI3K_Akt"]),
    ("Bone->TA",    rats_bt, bm_adj_nl2, "Bone", "Bone_Postn",   ["Postn"],   ta_nl2,  "TA",    "TA_FAP_Sfrp2_Col6a6", ["Sfrp2","Col6a6","Fap"]),
    ("Bone->TA",    rats_bt, bm_adj_nl2, "Bone", "Bone_Dlk1",    ["Dlk1"],    ta_nl2,  "TA",    "TA_FAP_Sfrp2_Col6a6", ["Sfrp2","Col6a6","Fap"]),
    ("Bone->TA",    rats_bt, bm_adj_nl2, "Bone", "Bone_Mmp2",    ["Mmp2"],    ta_nl2,  "TA",    "TA_Grb10",            ["Grb10"]),
    ("Bone->TA",    rats_bt, bm_adj_nl2, "Bone", "Bone_Igfbp2",  ["Igfbp2"],  ta_nl2,  "TA",    "TA_Pdcd4",            ["Pdcd4"]),
    ("Bone->Liver", rats_bl, bm_adj_nl2, "Bone", "Bone_Postn",   ["Postn"],   liv_nl2, "Liver", "Liv_Zone1_Periportal",LIVER_OUTCOMES["Liv_Zone1_Periportal"]),
    ("Bone->Liver", rats_bl, bm_adj_nl2, "Bone", "Bone_Sema3g",  ["Sema3g"],  liv_nl2, "Liver", "Liv_Hepatokine_ProDiab",LIVER_OUTCOMES["Liv_Hepatokine_ProDiab"]),
    ("Bone->Liver", rats_bl, bm_adj_nl2, "Bone", "Bone_Pappa2",  ["Pappa2"],  liv_nl2, "Liver", "Liv_GH_STAT5",        LIVER_OUTCOMES["Liv_GH_STAT5_Collapse"]),
    ("Bone->Liver", rats_bl, bm_adj_nl2, "Bone", "Bone_Dlk1",    ["Dlk1"],    liv_nl2, "Liver", "Liv_Serine_Transsulf",LIVER_OUTCOMES["Liv_Serine_Transsulf_GSH"]),
    ("TA->Liver",   rats_tl, ta_nl2,     "TA",   "TA_BCAA_Catab",TA_PROGS["TA_BCAA_Catabolism"], liv_nl2, "Liver", "Liv_Zone1_Periportal", LIVER_OUTCOMES["Liv_Zone1_Periportal"]),
    ("TA->Liver",   rats_tl, ta_nl2,     "TA",   "TA_Fndc5",     ["Fndc5"],   liv_nl2, "Liver", "Liv_Zone1_Periportal",LIVER_OUTCOMES["Liv_Zone1_Periportal"]),
    ("TA->Liver",   rats_tl, ta_nl2,     "TA",   "TA_Wnt16",     ["Wnt16"],   liv_nl2, "Liver", "Liv_GH_STAT5",        LIVER_OUTCOMES["Liv_GH_STAT5_Collapse"]),
    ("TA->Liver",   rats_tl, ta_nl2,     "TA",   "TA_Insulin_PI3K",TA_PROGS["TA_Insulin_PI3K_Akt"], liv_nl2, "Liver", "Liv_Serine_Transsulf", LIVER_OUTCOMES["Liv_Serine_Transsulf_GSH"]),
    ("vWAT->Liver", rats_vl, vwat_nl2,   "Fat",  "vWAT_DNL",     VWAT_PROGS["vWAT_DNL_Collapse"], liv_nl2, "Liver", "Liv_Lipid_Redist", LIVER_OUTCOMES["Liv_Lipid_Redistribution"]),
    ("vWAT->Liver", rats_vl, vwat_nl2,   "Fat",  "vWAT_GR_Catab",VWAT_PROGS["vWAT_GR_Catabolic"], liv_nl2, "Liver", "Liv_Zone1_Periportal", LIVER_OUTCOMES["Liv_Zone1_Periportal"]),
    ("vWAT->Liver", rats_vl, vwat_nl2,   "Fat",  "vWAT_Adipokine",VWAT_PROGS["vWAT_Adipokine_Stress"], liv_nl2, "Liver", "Liv_Zone1_Periportal", LIVER_OUTCOMES["Liv_Zone1_Periportal"]),
    ("vWAT->Liver", rats_vl, vwat_nl2,   "Fat",  "vWAT_Retn",    ["Retn"],    liv_nl2, "Liver", "Liv_HSC_Fibrogenesis",LIVER_OUTCOMES["Liv_HSC_Fibrogenesis"]),
]

gr_rows = []
for edge, rids, snl, scol, slbl, ssyms, tnl, tcol, tlbl, tsyms in hero_checks:
    ss = [rat_piv.loc[r, scol] for r in rids]
    ts = [rat_piv.loc[r, tcol] for r in rids]
    x  = mod_z(snl, ss, ssyms)
    y  = mod_z(tnl, ts, tsyms)
    clk = np.array([0.5 * (clk_map[a] + clk_map[b]) for a, b in zip(ss, ts)])
    t_gr = mod_z(tnl, ts, GR_GENES)
    r0, p0, df0, _, _ = partial_corr_df(x, y, None)
    rc, pc, dfc, _, _ = partial_corr_df(x, y, clk)
    rg, pg, dfg, _, _ = partial_corr_df(x, y, t_gr)
    rcg, pcg, dfcg, _, _ = partial_corr_df(x, y, np.column_stack([clk, t_gr]))
    gr_rows.append({
        "Edge": edge, "n_Rats": len(rids), "Source": slbl, "Target": tlbl,
        "r_Raw": round(r0, 4), "p_Raw": p0, "df_Raw": df0,
        "r_ClkAdj": round(rc, 4), "p_ClkAdj": pc, "df_ClkAdj": dfc,
        "r_TargetGRAdj": round(rg, 4), "p_TargetGRAdj": pg, "df_GRAdj": dfg,
        "r_Clk_and_GRAdj": round(rcg, 4), "p_Clk_and_GRAdj": pcg, "df_ClkGRAdj": dfcg,
        "Survives_GRAdj_p05": bool(np.isfinite(pg) and pg < 0.05 and np.sign(rg) == np.sign(r0)),
        "Attenuation_Pct": round(100.0 * (1.0 - abs(rg) / max(abs(r0), 1e-9)), 1) if np.isfinite(rg) else np.nan
    })
gr_df = pd.DataFrame(gr_rows)
gr_df["q_Raw"] = bh_fdr(gr_df["p_Raw"])
gr_df["q_TargetGRAdj"] = bh_fdr(gr_df["p_TargetGRAdj"])
gr_df.to_csv(TAB_DIR / "02f_GR_Confounder_Adjusted_Sensitivity_All4Edges.csv", index=False)
print("\n=== 02f: GR-CONFOUNDER SENSITIVITY ACROSS ALL 4 INTER-ORGAN EDGES ===")
print(gr_df[["Edge","n_Rats","Source","Target","r_Raw","p_Raw","r_TargetGRAdj","p_TargetGRAdj","q_TargetGRAdj","Survives_GRAdj_p05","Attenuation_Pct"]].to_string(index=False))

# ------------------------------------------------------------------------------
# 2G. HEAD-TO-HEAD COMPETING-ORGAN ATTRIBUTION FOR LIVER OUTCOMES
#     (1) Bone vs TA -> Liver on exact shared n=9 rats
#     (2) Bone vs TA vs vWAT -> Liver on exact shared quad-matched common n=6 rats
#     Strictly using pre-specified independent upstream organ scores (ZERO circular DEGs!)
# ------------------------------------------------------------------------------
print("\n=== 2G: COMPETING-ORGAN ATTRIBUTION FOR LIVER OUTCOMES (n=9 Bone+TA & common n=6 Quad) ===")
rats_btl9 = rat_piv.dropna(subset=["Bone", "TA", "Liver"]).index.tolist()
rats_q6   = rat_piv.dropna(subset=["Bone", "TA", "Fat", "Liver"]).index.tolist()
print(f"Bone+TA+Liver shared n={len(rats_btl9)}: {[(r, rat_grp[r]) for r in rats_btl9]}")
print(f"Quad-matched common n={len(rats_q6)}: {[(r, rat_grp[r]) for r in rats_q6]}")

# Pre-specified biologically anchored upstream composite axes (zero in-sample liver DEG leakage)
BONE_UPSTREAM = ["Postn", "Wnt16", "Dlk1", "Gdf10", "Mmp3", "Mmp2", "Ostn", "Dkk3"]  # periosteal upregulated arm
BONE_ANABOLIC = ["Igfbp2", "Pappa2", "Sost", "Sema3g"]  # anabolic downregulated arm
TA_UPSTREAM   = ["Fndc5", "Nppc", "Wnt16", "Insr", "Irs2", "Slc22a5", "Bcat2"]       # muscle protective/anabolic axis
VWAT_UPSTREAM = ["Agt", "Fkbp5", "Zbtb16", "Tsc22d3", "Pik3r1", "Retn", "Mfap4", "Serpine2"]  # vWAT catabolic/adipokine axis

def signed_bone_score(nl2, samples):
    return mod_z(nl2, samples, BONE_UPSTREAM) - mod_z(nl2, samples, BONE_ANABOLIC)

comp_rows = []
# Part 1: Bone vs TA -> Liver on exact shared n = 9
s_b9 = [rat_piv.loc[r, "Bone"] for r in rats_btl9]
s_t9 = [rat_piv.loc[r, "TA"]   for r in rats_btl9]
s_l9 = [rat_piv.loc[r, "Liver"]for r in rats_btl9]
x_b9 = signed_bone_score(bm_adj_nl2, s_b9)
x_t9 = -mod_z(ta_nl2, s_t9, TA_UPSTREAM)  # higher = greater TA loss/stress

for tm, tgenes in LIVER_OUTCOMES.items():
    y9 = mod_z(liv_nl2, s_l9, tgenes)
    rb_raw, pb_raw, dfb_r, lob, hib = partial_corr_df(x_b9, y9, None)
    rt_raw, pt_raw, dft_r, lot, hit = partial_corr_df(x_t9, y9, None)
    rb_t,   pb_t,   dfb_t, lob_t, hib_t = partial_corr_df(x_b9, y9, x_t9)
    rt_b,   pt_b,   dft_b, lot_b, hit_b = partial_corr_df(x_t9, y9, x_b9)
    comp_rows.append({
        "Subset": f"Bone_TA_Liver_n{len(rats_btl9)}", "n_Rats": len(rats_btl9), "Liver_Outcome": tm,
        "Predictor": "Bone_Periosteal_Secretome", "Controlled_For": "TA_Anabolic_Loss",
        "r_Raw": round(rb_raw, 4), "p_Raw": pb_raw, "df_Raw": dfb_r, "CI95_Raw": f"[{lob:.2f}, {hib:.2f}]",
        "r_Partial": round(rb_t, 4), "p_Partial": pb_t, "df_Partial": dfb_t, "CI95_Partial": f"[{lob_t:.2f}, {hib_t:.2f}]",
    })
    comp_rows.append({
        "Subset": f"Bone_TA_Liver_n{len(rats_btl9)}", "n_Rats": len(rats_btl9), "Liver_Outcome": tm,
        "Predictor": "TA_Anabolic_Loss", "Controlled_For": "Bone_Periosteal_Secretome",
        "r_Raw": round(rt_raw, 4), "p_Raw": pt_raw, "df_Raw": dft_r, "CI95_Raw": f"[{lot:.2f}, {hit:.2f}]",
        "r_Partial": round(rt_b, 4), "p_Partial": pt_b, "df_Partial": dft_b, "CI95_Partial": f"[{lot_b:.2f}, {hit_b:.2f}]",
    })

# Part 2: Exact quad-matched common n = 6 (Bone vs TA vs vWAT -> Liver)
s_b6 = [rat_piv.loc[r, "Bone"]  for r in rats_q6]
s_t6 = [rat_piv.loc[r, "TA"]    for r in rats_q6]
s_v6 = [rat_piv.loc[r, "Fat"]   for r in rats_q6]
s_l6 = [rat_piv.loc[r, "Liver"] for r in rats_q6]
x_b6 = signed_bone_score(bm_adj_nl2, s_b6)
x_t6 = -mod_z(ta_nl2, s_t6, TA_UPSTREAM)
x_v6 = mod_z(vwat_nl2, s_v6, VWAT_UPSTREAM)

for tm, tgenes in LIVER_OUTCOMES.items():
    y6 = mod_z(liv_nl2, s_l6, tgenes)
    for pred_name, xp, ctrl_name, xc in [
        ("Bone_Periosteal_Secretome", x_b6, "vWAT_Catabolic_Adipokine", x_v6),
        ("vWAT_Catabolic_Adipokine",  x_v6, "Bone_Periosteal_Secretome", x_b6),
        ("TA_Anabolic_Loss",          x_t6, "vWAT_Catabolic_Adipokine", x_v6),
        ("vWAT_Catabolic_Adipokine",  x_v6, "TA_Anabolic_Loss",          x_t6),
    ]:
        r0, p0, df0, lo0, hi0 = partial_corr_df(xp, y6, None)
        rp, pp, dfp, lop, hip = partial_corr_df(xp, y6, xc)
        comp_rows.append({
            "Subset": f"Quad_Common_n{len(rats_q6)}", "n_Rats": len(rats_q6), "Liver_Outcome": tm,
            "Predictor": pred_name, "Controlled_For": ctrl_name,
            "r_Raw": round(r0, 4), "p_Raw": p0, "df_Raw": df0, "CI95_Raw": f"[{lo0:.2f}, {hi0:.2f}]",
            "r_Partial": round(rp, 4), "p_Partial": pp, "df_Partial": dfp, "CI95_Partial": f"[{lop:.2f}, {hip:.2f}]",
        })

comp_df = pd.DataFrame(comp_rows)
for sub_lbl in comp_df["Subset"].unique():
    m = comp_df["Subset"] == sub_lbl
    comp_df.loc[m, "q_Raw"]     = bh_fdr(comp_df.loc[m, "p_Raw"])
    comp_df.loc[m, "q_Partial"] = bh_fdr(comp_df.loc[m, "p_Partial"])
comp_df.to_csv(TAB_DIR / "02g_CompetingOrgan_Attribution_to_Liver_n9_and_Common_n6.csv", index=False)
print(comp_df[comp_df["p_Partial"] < 0.15][["Subset","Liver_Outcome","Predictor","Controlled_For","r_Raw","r_Partial","p_Partial","q_Partial","df_Partial","CI95_Partial"]].to_string(index=False))
