"""
analyze_multiorgan_postn_dlk1_isoforms_2026_12_29.py
Comprehensive, reproducible 10-gate-audited cross-organ Postn & Dlk1 isoform,
secretable PN4-TPM abundance, single-molecule paired-end phasing, splicing-regulator
correlation, proteolytic-release niche, and exploratory 5-muscle/adipose Postn audit.

Outputs:
  - additional_analyses_2026-12-29/tables/10a_MultiOrgan_Postn_Dlk1_Isoform_Summary.csv
  - additional_analyses_2026-12-29/tables/10b_MultiOrgan_Postn_SplicingFactor_Correlations.csv
  - additional_analyses_2026-12-29/tables/10c_MultiOrgan_Postn_PerRat_PN4_TPM.csv
  - additional_analyses_2026-12-29/tables/10d_R21_MultiTissue_Postn_Dlk1_Survey.csv
  - additional_analyses_2026-12-29/tables/10e_FiveMuscle_BoneProximity_Postn_Audit.csv
"""
from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

ROOT = Path(r"D:\HN00222960\outputs\JCSM_Manuscript_2026-12-10\JCSM_Audited_Final_2026-12-29")
OUT_TAB = ROOT / "additional_analyses_2026-12-29/tables"
OUT_TAB.mkdir(parents=True, exist_ok=True)

AUDIT_DIR = Path(r"D:\HN00222960\outputs\Postn_Splicing_Serum_Release_Audit_2026-12-27")
M48 = pd.read_csv(AUDIT_DIR / "Postn_BAM_Splicing_Master_48Samples.csv")
F14 = pd.read_csv(AUDIT_DIR / "MultiFactor_14Genes_Splicing_Master_48Samples.csv")
PHASE = pd.read_csv(AUDIT_DIR / "Postn_PairedEnd_Phasing_Ex23CDS.csv")
DE3 = pd.read_csv(AUDIT_DIR / "Postn_Axis_DESeq2_edgeR_3Organs.csv")

# Restrict to quality-controlled analytical cohort:
# Bone n=12, TA n=12, clean vWAT n=8 (excl. 5F2-24/26/27/211), Liver unique n=11 (avg Liver-7 & Liver-8)
m = M48.copy()
m = m[~((m["organ"] == "vWAT") & (~m["clean_vwat"]))].copy()
f = F14.copy()
f = f[~((f["organ"] == "vWAT") & (~f["clean_vwat"]))].copy()

# Merge duplicate OVXC liver libraries (Liver-7, Liver-8 -> Liver-7_8 mean) for unique-rat n=11 metrics
def collapse_dup_liver(df: pd.DataFrame) -> pd.DataFrame:
    is_dup = df["sample"].isin(["Liver-7", "Liver-8"])
    non_dup = df[~is_dup].copy()
    dup = df[is_dup]
    num_cols = dup.select_dtypes(include=[np.number]).columns
    row = dup.iloc[0].copy()
    row["sample"] = "Liver-7_8"
    for c in num_cols:
        row[c] = dup[c].mean()
    return pd.concat([non_dup, pd.DataFrame([row])], ignore_index=True)

m = collapse_dup_liver(m)
f = collapse_dup_liver(f)

# Compute estimated secretable PN4-specific TPM (Total TPM * PN4_ind_pct / 100) & Ex17/21-retaining TPM
m["pn4_tpm"] = np.where(m["pn4_ind_pct"].notna(), m["postn_tpm"] * m["pn4_ind_pct"] / 100.0, 0.0)
m["pn4_min_tpm"] = np.where(m["pn4_min_pct"].notna(), m["postn_tpm"] * m["pn4_min_pct"] / 100.0, 0.0)
m["non_pn4_tpm"] = np.maximum(0.0, m["postn_tpm"] - m["pn4_tpm"])

# Merge Dlk1 cleavable Ex5 % and Adam17_tpm
m = m.merge(f[["sample", "dlk1_cleavable_pct", "Adam17_tpm", "Adam10_tpm"]], on="sample", how="left")
m["dlk1_cleavable_tpm"] = np.where(m["dlk1_cleavable_pct"].notna(), m["Dlk1_tpm"] * m["dlk1_cleavable_pct"] / 100.0, 0.0)

# Merge paired-end phasing
m = m.merge(PHASE[["sample", "pn1_both_inc", "pn2_s17_i21", "pn3_i17_s21", "pn4_both_skip", "ex23cds_to_ex18"]], on="sample", how="left")

# Add muscle133_z for Whole Bone from our verified bone covariate
BONE_META_P = Path(r"D:\HN00222960\outputs\JCSM_Manuscript_2026-12-10\JCSM_Audited_Final_2026-12-29\additional_analyses_2026-12-29\tables\08a_4Organ_BulkDeconv_PerRat_Fractions.csv")
# Also compute standardized muscle_carryover within WholeBone (r>0.99 with muscle133_z)
bm_idx = m["organ"] == "WholeBone"
m.loc[bm_idx, "mc_z"] = (m.loc[bm_idx, "muscle_carryover"] - m.loc[bm_idx, "muscle_carryover"].mean()) / m.loc[bm_idx, "muscle_carryover"].std(ddof=1)

print("=== 1. CROSS-ORGAN POSTN & DLK1 ISOFORM SUMMARY (QC-VERIFIED COHORT) ===")
rows_sum = []
for org in ["WholeBone", "TA", "vWAT", "Liver"]:
    sub = m[m["organ"] == org]
    sc = sub[sub["group"] == "SC"]
    ovxe = sub[sub["group"] == "OVXE"]
    ovxc = sub[sub["group"] == "OVXC"]
    se = sub[sub["group"] == "SE"]

    # Get primary DESeq2 OVXE vs SC for Postn & Dlk1
    de_p = DE3[(DE3["Tissue"].str.startswith(org)) & (DE3["Contrast"] == "OVXE_vs_SC") & (DE3["Gene"] == "Postn")]
    de_d = DE3[(DE3["Tissue"].str.startswith(org)) & (DE3["Contrast"] == "OVXE_vs_SC") & (DE3["Gene"] == "Dlk1")]
    p_lfc = float(de_p["DESeq2_log2FC"].iloc[0]) if len(de_p) else np.nan
    p_q = float(de_p["DESeq2_q"].iloc[0]) if len(de_p) else np.nan
    d_lfc = float(de_d["DESeq2_log2FC"].iloc[0]) if len(de_d) else np.nan
    d_q = float(de_d["DESeq2_q"].iloc[0]) if len(de_d) else np.nan

    # OLS on log2(pn4_tpm + 1) for OVXE vs SC (with muscle_carryover covariate for WholeBone)
    if org != "Liver":
        y_pn4 = np.log2(sub["pn4_tpm"].values + 1.0)
        X = pd.DataFrame({
            "const": 1.0,
            "SE": (sub["group"] == "SE").astype(float).values,
            "OVXC": (sub["group"] == "OVXC").astype(float).values,
            "OVXE": (sub["group"] == "OVXE").astype(float).values,
        })
        if org == "WholeBone":
            X["mc_z"] = sub["mc_z"].values
        fit = sm.OLS(y_pn4, X).fit()
        pn4_lfc_ols = float(fit.params["OVXE"])
        pn4_p_ols = float(fit.pvalues["OVXE"])
    else:
        pn4_lfc_ols, pn4_p_ols = np.nan, np.nan

    # Paired-end phasing counts
    pn1_tot = int(sub["pn1_both_inc"].fillna(0).sum())
    pn2_tot = int(sub["pn2_s17_i21"].fillna(0).sum())
    pn3_tot = int(sub["pn3_i17_s21"].fillna(0).sum())
    pn4_tot = int(sub["pn4_both_skip"].fillna(0).sum())

    row = {
        "Organ": org,
        "n_rats": len(sub),
        "Postn_Mean_TPM": sub["postn_tpm"].mean(),
        "Postn_SC_TPM": sc["postn_tpm"].mean(),
        "Postn_OVXE_TPM": ovxe["postn_tpm"].mean(),
        "Postn_DESeq2_OESC_log2FC": p_lfc,
        "Postn_DESeq2_OESC_FDR": p_q,
        "Postn_Ex17_PSI_mean": sub["psi17_pct"].mean(),
        "Postn_Ex17_PSI_sd": sub["psi17_pct"].std(ddof=1),
        "Postn_Ex21_PSI_mean": sub["psi21_pct"].mean(),
        "Postn_Ex21_PSI_sd": sub["psi21_pct"].std(ddof=1),
        "Postn_PN4_ind_mean": sub["pn4_ind_pct"].mean(),
        "Postn_PN4_ind_sd": sub["pn4_ind_pct"].std(ddof=1),
        "Postn_PN4_ind_median": sub["pn4_ind_pct"].median(),
        "Postn_PN4_min_mean": sub["pn4_min_pct"].mean(),
        "Postn_PN4_TPM_SC": sc["pn4_tpm"].mean(),
        "Postn_PN4_TPM_SE": se["pn4_tpm"].mean(),
        "Postn_PN4_TPM_OVXC": ovxc["pn4_tpm"].mean(),
        "Postn_PN4_TPM_OVXE": ovxe["pn4_tpm"].mean(),
        "Postn_Delta_PN4_TPM_OESC": ovxe["pn4_tpm"].mean() - sc["pn4_tpm"].mean(),
        "Postn_PN4_TPM_log2FC_OLS": pn4_lfc_ols,
        "Postn_PN4_TPM_p_OLS": pn4_p_ols,
        "Phasing_PN1": pn1_tot,
        "Phasing_PN2": pn2_tot,
        "Phasing_PN3": pn3_tot,
        "Phasing_PN4": pn4_tot,
        "Dlk1_Mean_TPM": sub["Dlk1_tpm"].mean(),
        "Dlk1_SC_TPM": sc["Dlk1_tpm"].mean(),
        "Dlk1_OVXE_TPM": ovxe["Dlk1_tpm"].mean(),
        "Dlk1_DESeq2_OESC_log2FC": d_lfc,
        "Dlk1_DESeq2_OESC_FDR": d_q,
        "Dlk1_Cleavable_Ex5_mean": sub["dlk1_cleavable_pct"].mean(),
        "Dlk1_Cleavable_Ex5_sd": sub["dlk1_cleavable_pct"].std(ddof=1),
        "Dlk1_Cleavable_Ex5_median": sub["dlk1_cleavable_pct"].median(),
        "Ctsk_TPM": sub["Ctsk_tpm"].mean(),
        "Mmp13_TPM": sub["Mmp13_tpm"].mean(),
        "Mmp9_TPM": sub["Mmp9_tpm"].mean(),
        "Phex_TPM": sub["Phex_tpm"].mean(),
        "Mmp2_TPM": sub["Mmp2_tpm"].mean(),
        "Mmp3_TPM": sub["Mmp3_tpm"].mean(),
        "Adam17_TPM": sub["Adam17_tpm"].mean(),
    }
    rows_sum.append(row)

df_sum = pd.DataFrame(rows_sum)
df_sum.to_csv(OUT_TAB / "10a_MultiOrgan_Postn_Dlk1_Isoform_Summary.csv", index=False)
print(df_sum[["Organ","n_rats","Postn_Mean_TPM","Postn_DESeq2_OESC_log2FC","Postn_DESeq2_OESC_FDR",
              "Postn_PN4_ind_mean","Postn_PN4_TPM_SC","Postn_PN4_TPM_OVXE","Postn_Delta_PN4_TPM_OESC",
              "Postn_PN4_TPM_log2FC_OLS","Postn_PN4_TPM_p_OLS"]].to_string(index=False))

print("\n=== 2. INTER-ORGAN MANN-WHITNEY & PHASING FISHER TESTS ===")
b_sub = m[m["organ"] == "WholeBone"]
t_sub = m[m["organ"] == "TA"]
w_sub = m[m["organ"] == "vWAT"]
for metric in ["pn4_ind_pct", "pn4_min_pct", "psi17_pct", "psi21_pct"]:
    u_bt, p_bt = stats.mannwhitneyu(b_sub[metric].dropna(), t_sub[metric].dropna(), alternative="two-sided")
    u_bw, p_bw = stats.mannwhitneyu(b_sub[metric].dropna(), w_sub[metric].dropna(), alternative="two-sided")
    u_tw, p_tw = stats.mannwhitneyu(t_sub[metric].dropna(), w_sub[metric].dropna(), alternative="two-sided")
    print(f"  {metric:12s} | Bone vs TA P={p_bt:.3e} | Bone vs vWAT P={p_bw:.3e} | TA vs vWAT P={p_tw:.3e}")

# Paired-end phasing Fisher exact test: PN1 (full-length both included) vs non-PN1 (Bone vs TA & vWAT vs TA)
b_pn1 = int(b_sub["pn1_both_inc"].fillna(0).sum())
b_non1 = int(b_sub[["pn2_s17_i21", "pn3_i17_s21", "pn4_both_skip"]].fillna(0).sum().sum())
t_pn1 = int(t_sub["pn1_both_inc"].fillna(0).sum())
t_non1 = int(t_sub[["pn2_s17_i21", "pn3_i17_s21", "pn4_both_skip"]].fillna(0).sum().sum())
w_pn1 = int(w_sub["pn1_both_inc"].fillna(0).sum())
w_non1 = int(w_sub[["pn2_s17_i21", "pn3_i17_s21", "pn4_both_skip"]].fillna(0).sum().sum())
_, p_phase_bt = stats.fisher_exact([[b_pn1, b_non1], [t_pn1, t_non1]])
_, p_phase_wt = stats.fisher_exact([[w_pn1, w_non1], [t_pn1, t_non1]])
print(f"  Paired-end phasing PN1 vs non-PN1: Bone ({b_pn1}/{b_pn1+b_non1}) vs TA ({t_pn1}/{t_pn1+t_non1}) Fisher P = {p_phase_bt:.3e}; vWAT ({w_pn1}/{w_pn1+w_non1}) vs TA ({t_pn1}/{t_pn1+t_non1}) P = {p_phase_wt:.3e}")

print("\n=== 3. PROTEASE RELEASE NICHE (BONE vs TA vs vWAT vs LIVER) ===")
print(df_sum[["Organ","Ctsk_TPM","Mmp13_TPM","Mmp9_TPM","Phex_TPM","Mmp2_TPM","Mmp3_TPM","Adam17_TPM"]].to_string(index=False))
print("  Total POSTN-cleaving protease sum (Ctsk+Mmp13+Mmp9+Phex+Mmp2+Mmp3):")
for _, r in df_sum.iterrows():
    tot_p = r["Ctsk_TPM"] + r["Mmp13_TPM"] + r["Mmp9_TPM"] + r["Phex_TPM"] + r["Mmp2_TPM"] + r["Mmp3_TPM"]
    print(f"    {r['Organ']:10s}: {tot_p:7.1f} TPM (Bone-specific osteolytic Ctsk+Mmp13+Mmp9+Phex = {r['Ctsk_TPM']+r['Mmp13_TPM']+r['Mmp9_TPM']+r['Phex_TPM']:.1f} TPM)")

print("\n=== 4. SPLICING-FACTOR DRIVERS OF POSTN EX17/EX21 RETENTION (n = 32 EXPRESSING RATS) ===")
expr = m[m["organ"].isin(["WholeBone", "TA", "vWAT"])].copy()
sfs = ["Rbfox1_tpm", "Rbm24_tpm", "Rbm20_tpm", "Mbnl1_tpm", "Mbnl2_tpm", "Qk_tpm", "Rbfox2_tpm", "Ptbp1_tpm", "Ptbp2_tpm", "Srsf1_tpm", "Srsf2_tpm", "Srsf3_tpm", "Srsf6_tpm"]
sf_rows = []
for sf in sfs:
    for out_c in ["psi17_pct", "psi21_pct", "pn4_ind_pct"]:
        rho, p = stats.spearmanr(expr[sf], expr[out_c])
        sf_rows.append({
            "SplicingFactor": sf.replace("_tpm", ""),
            "Outcome": out_c,
            "Spearman_rho_n32": rho,
            "P_val": p,
            "Bone_mean_TPM": b_sub[sf].mean(),
            "TA_mean_TPM": t_sub[sf].mean(),
            "vWAT_mean_TPM": w_sub[sf].mean(),
        })
sf_df = pd.DataFrame(sf_rows)
sf_df["BH_q"] = multipletests(sf_df["P_val"], method="fdr_bh")[1]
sf_df.to_csv(OUT_TAB / "10b_MultiOrgan_Postn_SplicingFactor_Correlations.csv", index=False)
print(sf_df[sf_df["Outcome"] == "pn4_ind_pct"].sort_values("Spearman_rho_n32")[["SplicingFactor","Spearman_rho_n32","P_val","BH_q","Bone_mean_TPM","TA_mean_TPM","vWAT_mean_TPM"]].head(8).to_string(index=False))

print("\n=== 4b. WITHIN-ORGAN (TA n=12 & BONE n=12) SPLICING-FACTOR CHECK ===")
for org_chk in ["TA", "WholeBone"]:
    sub_chk = m[m["organ"] == org_chk]
    print(f"  Within {org_chk} (n={len(sub_chk)}) Spearman vs pn4_ind_pct:")
    for sf in ["Rbm24_tpm", "Rbfox1_tpm", "Rbm20_tpm", "Mbnl1_tpm"]:
        r_w, p_w = stats.spearmanr(sub_chk[sf], sub_chk["pn4_ind_pct"])
        print(f"    {sf.replace('_tpm',''):8s}: rho = {r_w:+.3f}, P = {p_w:.3f}")

print("\n=== 4c. BONE PER-RAT PN4_TPM & DLK1_CLEAVABLE_TPM ===")
bm_v = m[m["organ"] == "WholeBone"][["sample","group","postn_tpm","pn4_ind_pct","pn4_tpm","Dlk1_tpm","dlk1_cleavable_pct","dlk1_cleavable_tpm"]]
print(bm_v.to_string(index=False))
for g_k in ["SC", "SE", "OVXC", "OVXE"]:
    sg = bm_v[bm_v["group"] == g_k]
    print(f"  Bone {g_k:4s}: Postn_TPM={sg['postn_tpm'].mean():.1f}, PN4%={sg['pn4_ind_pct'].mean():.1f}%, PN4_TPM={sg['pn4_tpm'].mean():.1f} | Dlk1_TPM={sg['Dlk1_tpm'].mean():.2f}, Ex5%={sg['dlk1_cleavable_pct'].mean():.1f}%")

# Save per-rat table
m[["sample","organ","group","postn_tpm","psi17_pct","psi21_pct","pn4_min_pct","pn4_ind_pct","pn4_tpm","Dlk1_tpm","dlk1_cleavable_pct","dlk1_cleavable_tpm","Ctsk_tpm","Mmp13_tpm","Mmp9_tpm","Phex_tpm","Mmp2_tpm","Mmp3_tpm","Rbfox1_tpm","Rbm24_tpm","Rbm20_tpm","Mbnl1_tpm"]].to_csv(
    OUT_TAB / "10c_MultiOrgan_Postn_PerRat_PN4_TPM.csv", index=False
)

# Also check R21 5 muscles + iWAT + BAT exploratory Postn & Dlk1 expression
print("\n=== 5. EXPLORATORY R21 5-MUSCLE & ADIPOSE SURVEY (n = 1/GROUP, DESCRIPTIVE) ===")
r21_p = Path(r"D:\HN00222960\outputs\FiveMuscle_BoneSecretome_Axis_Analysis_2026-12-01\tables\07_BoneSecretome_Ligands_LocalExpression_5Muscles.csv")
if not r21_p.exists():
    # find exact match
    cands = list(Path(r"D:\HN00222960\outputs\FiveMuscle_BoneSecretome_Axis_Analysis_2026-12-01\tables").glob("07_*"))
    if cands:
        r21_p = cands[0]
if r21_p.exists():
    r21 = pd.read_csv(r21_p)
    sub_r21 = r21[r21.iloc[:, 0].isin(["Postn", "Dlk1"])]
    print(f"Source: {r21_p.name}")
    print(sub_r21.to_string(index=False))
    sub_r21.to_csv(OUT_TAB / "10d_R21_MultiTissue_Postn_Dlk1_Survey.csv", index=False)
else:
    print("R21 table not found at expected path.")

# ==============================================================================
# 6. DEFINITIVE NucDESeq2 5-MUSCLE BONE PROXIMITY vs POSTN RESPONSIVENESS AUDIT
# ==============================================================================
print("\n=== 6. FIVE-MUSCLE BONE PROXIMITY vs LOCAL POSTN & DOWNSTREAM RESPONSIVENESS (NucDESeq2, n=1/grp) ===")
R21_RAW_P = Path(r"D:\HN00222960\outputs\R21FNQ0722_40Tissue_Alignment_Quant_SNP_2026-12-01\quantification\R21FNQ0722_40samples_Raw_Counts.tsv")
NICHENET_P = Path(r"D:\HN00222960\outputs\BM_Secretory_Factors_Link_2026-10-28\resources\NicheNet_v2_mouse_top250_targets_rat.csv.gz")
TA_DE_P = Path(r"D:\HN00222960\outputs\DryLab_Complete_2026-11-18\de_qc\results\TA_primary__OVXE_vs_SC.csv.gz")
AX4_P = Path(r"D:\HN00222960\outputs\FiveMuscle_BoneSecretome_Axis_Analysis_2026-12-01\tables\11_Definitive_FourCanonical_Axes_NucDESeq2_5Muscles.csv")

MUSCLES_5 = ["TA", "Femoral", "EDL", "Soleus", "Gastroc"]
ANAT_5 = {
    "TA":      ("Rank 3: Direct Shaft (Tibia)", 3, 1, 530, 44.4),
    "Femoral": ("Rank 3: Direct Shaft (Femur)", 3, 1, 2200, 79.6),
    "EDL":     ("Rank 2: Deep-Adjacent (Ant. Tib/Fib)", 2, 0, 130, 72.2),
    "Soleus":  ("Rank 2: Deep-Adjacent (Post. Tib/Fib)", 2, 0, 115, 0.4),
    "Gastroc": ("Rank 1: Superficial / Bone-Distant", 1, 0, 1450, 67.7),
}

rc5 = pd.read_csv(R21_RAW_P, sep="\t")
gid_map5 = rc5.dropna(subset=["Gene_Symbol"]).drop_duplicates("Gene_ID").set_index("Gene_ID")["Gene_Symbol"].to_dict()
sids20_5 = [f"{g}_{r}_{mu}" for mu in MUSCLES_5 for g, r in [("SC", 390), ("SE", 397), ("OVXC", 401), ("OVXE", 399)]]
sids15_5 = [f"{g}_{r}_{mu}" for mu in MUSCLES_5 for g, r in [("SC", 390), ("OVXC", 401), ("OVXE", 399)]]
nuc5 = rc5[(rc5["GTF_Chrom"] != "chrM") & (rc5["gene_biotype"] == "protein_coding")].dropna(subset=["Gene_Symbol"]).groupby("Gene_Symbol")[sids20_5].sum()

def _deseq_norm(mat: pd.DataFrame) -> pd.DataFrame:
    M = mat.to_numpy(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        geo = np.exp(np.nanmean(np.where(M > 0, np.log(M), np.nan), axis=1))
    valid = np.all(M > 0, axis=1) & (geo >= 10)
    sf = np.median(M[valid] / geo[valid, None], axis=0)
    sf = sf / np.exp(np.mean(np.log(sf)))
    return pd.DataFrame(M / sf[None, :], index=mat.index, columns=mat.columns)

l2_20_5 = np.log2(_deseq_norm(nuc5) + 1.0)
expr5 = nuc5[sids15_5].mean(axis=1) >= 20
b_sol5 = l2_20_5["SE_397_Soleus"] - l2_20_5["SC_390_Soleus"]
b_gas5 = l2_20_5["SC_390_Gastroc"] - l2_20_5["OVXC_401_Gastroc"]
alpha_gas5 = float(np.dot(b_sol5[expr5], b_gas5[expr5]) / np.dot(b_sol5[expr5], b_sol5[expr5]))

lfc_oesc5, lfc_ocsc5, lfc_oeoc5 = {}, {}, {}
for mu in MUSCLES_5:
    cols = [f"SC_390_{mu}", f"OVXC_401_{mu}", f"OVXE_399_{mu}"]
    lm = np.log2(_deseq_norm(nuc5[cols]) + 1.0)
    lfc_oesc5[mu] = lm[f"OVXE_399_{mu}"] - lm[f"SC_390_{mu}"]
    lfc_ocsc5[mu] = lm[f"OVXC_401_{mu}"] - lm[f"SC_390_{mu}"]
    lfc_oeoc5[mu] = lm[f"OVXE_399_{mu}"] - lm[f"OVXC_401_{mu}"]
lfc_oesc5["Gastroc_BAdj"] = lfc_oesc5["Gastroc"] + alpha_gas5 * b_sol5
lfc_ocsc5["Gastroc_BAdj"] = lfc_ocsc5["Gastroc"] + alpha_gas5 * b_sol5

nn5 = pd.read_csv(NICHENET_P)
nn5["Target_Symbol"] = nn5["target_rat_GeneID"].map(gid_map5)
postn_tgts5 = set(nn5[(nn5["ligand_mouse"].str.lower() == "postn") & nn5["Target_Symbol"].notna()]["Target_Symbol"].unique())

def _nn_postn_z(lfc_s: pd.Series) -> float:
    bg = lfc_s.loc[expr5].dropna()
    in_t = bg.index.isin(postn_tgts5)
    x, y = bg[in_t].values, bg[~in_t].values
    u, _ = stats.mannwhitneyu(x, y, alternative="two-sided")
    n1, n2 = len(x), len(y)
    return float((u - n1 * n2 / 2.0) / np.sqrt(n1 * n2 * (n1 + n2 + 1.0) / 12.0))

ax4 = pd.read_csv(AX4_P).set_index("Axis").loc["Axis4_POSTN_DKK3_WNT_ECM"]
clean_cols5 = {
    "TA": ["SC_390_TA", "OVXC_401_TA", "OVXE_399_TA"],
    "Femoral": ["SC_390_Femoral", "OVXC_401_Femoral", "OVXE_399_Femoral"],
    "EDL": ["SC_390_EDL", "OVXC_401_EDL", "OVXE_399_EDL"],
    "Soleus": ["SC_390_Soleus", "OVXC_401_Soleus", "OVXE_399_Soleus"],
    "Gastroc": ["OVXC_401_Gastroc", "OVXE_399_Gastroc"],
}
rows5 = []
for mu in MUSCLES_5:
    key_oe = "Gastroc_BAdj" if mu == "Gastroc" else mu
    prox_lbl, rank, shaft, mass, myh4 = ANAT_5[mu]
    ax4_pct_col = "Gastroc_BAdj_SignPct" if mu == "Gastroc" else f"{mu}_SignPct"
    ax4_dir_col = "Gastroc_BAdj_Dir" if mu == "Gastroc" else f"{mu}_Dir"
    rows5.append({
        "Muscle": mu,
        "Bone_Prox_Class": prox_lbl,
        "Bone_Prox_Rank": rank,
        "Direct_Periosteal_Shaft": shaft,
        "Est_Mass_mg": mass,
        "Myh4_TypeIIb_Pct": myh4,
        "Base_Postn_l2": float(l2_20_5.loc["Postn", clean_cols5[mu]].mean()),
        "Base_Itgav_l2": float(l2_20_5.loc["Itgav", clean_cols5[mu]].mean()),
        "Base_Itgb1_l2": float(l2_20_5.loc["Itgb1", clean_cols5[mu]].mean()),
        "Base_Itgb5_l2": float(l2_20_5.loc["Itgb5", clean_cols5[mu]].mean()),
        "Base_Itgb3_l2": float(l2_20_5.loc["Itgb3", clean_cols5[mu]].mean()),
        "LocalPostn_OESC_l2FC": float(lfc_oesc5[key_oe]["Postn"]),
        "LocalPostn_OCSC_l2FC": float(lfc_ocsc5[key_oe]["Postn"]),
        "LocalPostn_OEOC_l2FC": float(lfc_oeoc5[mu]["Postn"]),
        "Itgav_OEOC_l2FC": float(lfc_oeoc5[mu]["Itgav"]),
        "Itgb5_OEOC_l2FC": float(lfc_oeoc5[mu]["Itgb5"]),
        "Ptk2_OESC_l2FC": float(lfc_oesc5[key_oe]["Ptk2"]),
        "Ptk2_OEOC_l2FC": float(lfc_oeoc5[mu]["Ptk2"]),
        "Postn_NicheNet_Z_OESC": _nn_postn_z(lfc_oesc5[key_oe]),
        "Postn_NicheNet_Z_OCSC": _nn_postn_z(lfc_ocsc5[key_oe]),
        "Postn_NicheNet_Z_OEOC": _nn_postn_z(lfc_oeoc5[mu]),
        "Axis4_SignPct_OESC": float(ax4[ax4_pct_col]),
        "Axis4_Dir_OESC": float(ax4[ax4_dir_col]),
    })
df5_prox = pd.DataFrame(rows5)
df5_prox.to_csv(OUT_TAB / "10e_FiveMuscle_BoneProximity_Postn_Audit.csv", index=False)
print(df5_prox[["Muscle","Bone_Prox_Rank","Est_Mass_mg","Myh4_TypeIIb_Pct","LocalPostn_OESC_l2FC","LocalPostn_OEOC_l2FC","Postn_NicheNet_Z_OESC","Postn_NicheNet_Z_OCSC","Postn_NicheNet_Z_OEOC","Axis4_SignPct_OESC"]].round(2).to_string(index=False))
for tr in ["Bone_Prox_Rank", "Direct_Periosteal_Shaft", "Est_Mass_mg", "Myh4_TypeIIb_Pct"]:
    r1 = stats.spearmanr(df5_prox[tr], df5_prox["LocalPostn_OEOC_l2FC"])[0]
    r2 = stats.spearmanr(df5_prox[tr], df5_prox["LocalPostn_OESC_l2FC"])[0]
    r3 = stats.spearmanr(df5_prox[tr], df5_prox["Postn_NicheNet_Z_OESC"])[0]
    r4 = stats.spearmanr(df5_prox[tr], df5_prox["Postn_NicheNet_Z_OEOC"])[0]
    print(f"  5-muscle Spearman ({tr:23s}): LocalPostn OE/OC={r1:+.2f}, OE/SC={r2:+.2f} | PostnNN_Z OE/SC={r3:+.2f}, OE/OC={r4:+.2f}")
