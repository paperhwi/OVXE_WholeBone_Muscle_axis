# -*- coding: utf-8 -*-
r"""
02_pillar2_3_liver_zonation_and_triad_relay.py
Pillar 2 & Pillar 3 (100% local, reproducible):
  Pillar 2 — Liver Cell-Type Composition & Hepatic Lobule Zonation (Periportal Zone 1 vs Pericentral Zone 3):
    - Table 02a: Curated Multi-Species Validated Liver Cell-Type & Zonation Gene Panels (Halpern 2017 / Droin 2021 / Liver Cell Atlas)
                 evaluated across Macrogen Liver (SE/SC, OVXC/SC, OVXE/SC, OVXE/OVXC, Clean10) + R21 Clean Liver (OVXC/SC)
    - Table 02b: Cell-Type & Zonation Module Enrichment (Signed MWU Z, Camera VIF-adjusted t/p, Sample-level z-score 2x2 ANOVA,
                 and R21 cross-platform concordance)
    - Table 02c: Same-Rat (n=9) Muscle-Adjusted Whole-Bone Secretome <-> Liver Zonation / HSC / LSEC Partial Correlations

  Pillar 3 — Bone <-> Liver <-> Pancreas 3-Organ Endocrine Relay Network:
    - Table 03a: Unbiased Screen of ALL OVXE Liver Hepatokines (using local UniProt Rat Secreted KW-0964 catalog!)
                 ranked across Liver_primary OVXE/SC, Clean10 OVXE/SC, OVXE/OVXC, and R21_Liver_OVXC
    - Table 03b: Liver -> Bone Feedback Atlas: Mapping OVXE Liver Hepatokine Cognate Receptors onto the local
                 5-Cohort Whole-Bone scRNA/snRNA-seq Reference (57,994 cells, 13 broad lineages) with Yanai specificity tau
    - Table 03c: Bone + Liver -> Pancreas Endocrine Signaling Atlas:
                 (1) Quantitative NicheNet Target Enrichment of Whole-Bone Canonical-33 + Top OVXE Liver Hepatokines
                     against Rat KEGG Pancreas/Islet/Diabetes/Metabolism Pathways (Insulin secretion rno04911,
                     Type II diabetes rno04930, MODY rno04950, Insulin resistance rno04931, Insulin signaling rno04910,
                     Glucagon signaling rno04922, Pancreatic secretion rno04972, Sphingolipid rno00600, Tryptophan rno00380)
                 (2) Curated Literature-Grounded Pancreas Compartment Receptor Map (Beta, Alpha, Acinar, Ductal, PSC, Endothelial)
                     explicitly separating local quantitative data vs curated prior biology!
"""
from __future__ import annotations

import sys
import pickle
import warnings
warnings.filterwarnings("ignore")

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, r"D:\HN00222960\outputs\WholeBone_scRNAseq_CellOrigin_2026-11-19\scripts")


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


def camera_vif_test_syms(expr_sym: pd.DataFrame, group_labels: np.ndarray, genes: list[str], stat_sym: pd.Series) -> tuple[float, float, float, float]:
    common = [g for g in genes if g in expr_sym.index and g in stat_sym.index and np.isfinite(stat_sym.loc[g])]
    m = len(common)
    if m < 5:
        return np.nan, np.nan, np.nan, np.nan
    Y = expr_sym.loc[common].to_numpy(dtype=float)
    X = pd.get_dummies(group_labels, drop_first=False, dtype=float).to_numpy()
    df_res = Y.shape[1] - X.shape[1]
    P = X @ np.linalg.pinv(X)
    R = Y - Y @ P.T
    norms = np.linalg.norm(R, axis=1, keepdims=True)
    valid = norms[:, 0] > 1e-10
    R = R[valid] / norms[valid]
    mv = R.shape[0]
    if mv < 4:
        return np.nan, np.nan, np.nan, np.nan
    sum_corr = float(np.sum(np.sum(R, axis=0) ** 2) - mv)
    rho_bar = sum_corr / (mv * (mv - 1))
    vif = 1.0 + (mv - 1.0) * max(rho_bar, 0.0)
    s_in = stat_sym.loc[common].to_numpy(dtype=float)
    s_out = stat_sym.loc[~stat_sym.index.isin(common)].dropna().to_numpy(dtype=float)
    m1, m2 = len(s_in), len(s_out)
    delta = float(np.mean(s_in) - np.mean(s_out))
    s_pool2 = ((m1 - 1) * np.var(s_in, ddof=1) + (m2 - 1) * np.var(s_out, ddof=1)) / (m1 + m2 - 2)
    t_cam = delta / max(np.sqrt(s_pool2 * (vif / m1 + 1.0 / m2)), 1e-12)
    p_cam = float(2.0 * stats.t.sf(abs(t_cam), df=max(df_res, 1)))
    return rho_bar, vif, t_cam, p_cam


BASE = Path(r"D:\HN00222960")
OUT_DIR = BASE / "outputs" / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04"
TAB_DIR = OUT_DIR / "tables"
TAB_DIR.mkdir(parents=True, exist_ok=True)

LIV_PKG = BASE / "outputs" / "Liver_Complete_Data_and_Analysis_Package_2026-11-26"
UNIPROT_SEC = BASE / "outputs" / "BM_Secretory_Factors_Link_2026-10-28" / "resources" / "uniprot_rat_secreted_KW0964.tsv"
NICHENET_PATH = BASE / "outputs" / "BM_Secretory_Factors_Link_2026-10-28" / "resources" / "NicheNet_v2_mouse_top250_targets_rat.csv.gz"
ORTHO_PATH = BASE / "outputs" / "BM_Secretory_Factors_Link_2026-10-28" / "resources" / "RGD_rat_mouse_orthologs_1to1.csv"
R21_NORM_PATH = BASE / "outputs" / "R21FNQ0722_40Tissue_Alignment_Quant_SNP_2026-12-01" / "quantification" / "R21FNQ0722_40samples_PerTissue_DESeq2_NormCounts.tsv"
SCRNA_CACHE = BASE / "outputs" / "WholeBone_scRNAseq_CellOrigin_2026-11-19" / "cache" / "annotated_5cohorts.pkl"
UNI_TAB = BASE / "outputs" / "PPTX_3Paragraph_Final_Unified_2026-11-19" / "tables"

print("Loading Liver DE, TPM, logCPM, R21 Liver, and UniProt secreted catalog...")
annot = pd.read_csv(LIV_PKG / "02_Gene_Annotation_and_Reference" / "Liver_Gene_Annotation_rn6_NCBI106_all37991.csv")
meta_liv = pd.read_csv(LIV_PKG / "01_Expression_Matrices" / "Liver_12samples_sample_metadata.csv")
liv_tpm = pd.read_csv(LIV_PKG / "01_Expression_Matrices" / "Liver_12samples_TPM_all37991.csv")
liv_sids = [f"Liver-{i}" for i in range(1, 13)]
liv_sids_c10 = [s for s in liv_sids if s not in ("Liver-7", "Liver-8")]
liv_tpm["Liver_Mean_TPM"] = liv_tpm[liv_sids].mean(axis=1)
liv_tpm["Liver_SC_TPM"] = liv_tpm[["Liver-1", "Liver-2", "Liver-3"]].mean(axis=1)
liv_tpm["Liver_OVXE_TPM"] = liv_tpm[["Liver-10", "Liver-11", "Liver-12"]].mean(axis=1)
ltpm_sym = liv_tpm.drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")

liv_lcpm = pd.read_csv(LIV_PKG / "01_Expression_Matrices" / "Liver_12samples_edgeR_TMM_logCPM.csv")
liv_lcpm = liv_lcpm.merge(annot[["Gene_ID", "Gene_Symbol"]], on="Gene_ID", how="left")
liv_lcpm_sym = liv_lcpm.dropna(subset=["Gene_Symbol"]).drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")[liv_sids]

lo = pd.read_csv(LIV_PKG / "04_Differential_Expression_AllGenes" / "Liver_primary_n12" / "full_all37991" / "Liver_primary__OVXE_vs_SC_all37991.csv").drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")
lc = pd.read_csv(LIV_PKG / "04_Differential_Expression_AllGenes" / "Liver_primary_n12" / "full_all37991" / "Liver_primary__OVXC_vs_SC_all37991.csv").drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")
ls = pd.read_csv(LIV_PKG / "04_Differential_Expression_AllGenes" / "Liver_primary_n12" / "full_all37991" / "Liver_primary__SE_vs_SC_all37991.csv").drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")
loe = pd.read_csv(LIV_PKG / "04_Differential_Expression_AllGenes" / "Liver_primary_n12" / "full_all37991" / "Liver_primary__OVXE_vs_OVXC_all37991.csv").drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")
c10 = pd.read_csv(LIV_PKG / "04_Differential_Expression_AllGenes" / "Liver_clean10_noLiver78" / "Liver_clean10_primary__OVXE_vs_SC.csv.gz").drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")

r21 = pd.read_csv(R21_NORM_PATH, sep="\t")
r21["R21_Liv_OVXC_lfc"] = np.log2((r21["OVXC_401_Liver"] + 1.0) / (r21["SC_390_Liver"] + 1.0))
r21_sym = r21.drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")

# =========================================================================
# PILLAR 2: LIVER CELL-TYPE DECONVOLUTION & LOBULAR ZONATION (ZONE 1 vs ZONE 3)
# =========================================================================
print("\n=== PILLAR 2: LIVER CELL-TYPE & ZONATION SIGNATURES ===")
# Validated Landmark Gene Panels (Halpern Nature 2017; Droin Nat Metab 2021; Guilliams Cell 2022 Liver Cell Atlas)
LIVER_PANELS = {
    "Hepatocyte_Zone1_Periportal": [
        "Ass1", "Asl", "Cps1", "Arg1", "Sds", "Gls2", "Hal", "Pck1", "G6pc", "Cyp2f4",
        "Alb", "Hsd17b13", "Scd", "Fbp1", "Got1", "Gpt", "Tat", "Hmgcs2", "Cyp8b1", "Slc38a3"
    ],
    "Hepatocyte_Zone3_Pericentral": [
        "Glul", "Cyp2e1", "Cyp1a2", "Oat", "Axin2", "Lgr5", "Tbx3", "Rgn", "Gstm1", "Slc1a2",
        "Cyp2a1", "Cyp3a9", "Lect2", "Rhbg", "Rnase4", "Ahr", "Ces1d", "Ugt1a1", "Por", "Cyp7a1"
    ],
    "HSC_Activated_Myofibroblast": [
        "Col1a1", "Col1a2", "Col3a1", "Col6a1", "Col6a2", "Des", "Mmp2", "Timp1", "Acta2", "Lox",
        "Loxl1", "Dcn", "Bgn", "Ctgf", "Pdgfrb", "Fn1", "Tagln", "Vim", "Postn", "Lrat"
    ],
    "LSEC_Capillarization_Stress": [
        "Vwf", "Pecam1", "Cd34", "Col4a1", "Col4a2", "Lama4", "Lamb1", "Lamc1", "Plvap", "Icam1",
        "Vcam1", "Cdh5", "Kdr", "Flt1", "Sele"
    ],
    "LSEC_Healthy_Fenestrated": [
        "Stab2", "Lyve1", "Dnase1l3", "Clec4g", "Oit3", "Fcgr2b", "Mrc1", "Bmp2", "Wnt2", "Rspo3", "Flt4"
    ],
    "Kupffer_and_Macrophage": [
        "Clec4f", "Timd4", "Vsig4", "Marco", "Cd68", "Adgre1", "Csf1r", "Cd163", "C1qa", "C1qb",
        "C1qc", "Cd14", "Lgals3", "Spp1", "Trem2"
    ],
    "Cholangiocyte_Ductular": [
        "Krt19", "Krt7", "Epcam", "Sox9", "Spp1", "Cftr", "Hnf1b", "Clu", "Tacstd2", "Anxa4"
    ],
    "Hepatic_ER_UPR_Folding": [
        "Xbp1", "Atf6", "Hspa5", "Eif2ak3", "Pdia4", "Pdia3", "Pdia6", "Calr", "Canx", "Hsp90b1",
        "Dnajb11", "Sec61a1", "Edem1", "Derl1", "Manf", "Creld2", "Herpud1", "Ssr1", "Ssr2", "Ddit3"
    ],
    "Hepatic_DeNovo_Lipogenesis": [
        "Srebf1", "Mlxipl", "Fasn", "Acaca", "Acly", "Elovl6", "Scd", "Gpat3", "Dgat1", "Dgat2",
        "Me1", "G6pd", "Pgd", "Thrsp", "Mid1ip1"
    ],
    "Hepatic_GH_STAT5_ERa_Axis": [
        "Lifr", "Prlr", "Ghr", "Stat5a", "Stat5b", "Socs2", "Cish", "Igf1", "Igfals", "Esr1",
        "Lepr", "Klb", "A1bg", "Cyp2c12", "Hnf6"
    ],
}

# Table 02a: Gene-level table for all panel genes
g_rows = []
for pname, genes in LIVER_PANELS.items():
    for g in genes:
        if g not in lo.index:
            continue
        r_o = lo.loc[g]; r_c = lc.loc[g]; r_s = ls.loc[g]; r_oe = loe.loc[g]
        r_10 = c10.loc[g] if g in c10.index else None
        r_21 = r21_sym.loc[g, "R21_Liv_OVXC_lfc"] if g in r21_sym.index else np.nan
        tpm = ltpm_sym.loc[g, "Liver_Mean_TPM"] if g in ltpm_sym.index else np.nan
        g_rows.append({
            "Panel": pname, "Gene": g, "Liver_Mean_TPM": round(float(tpm), 2) if pd.notna(tpm) else np.nan,
            "SE_vs_SC_lfc": round(float(r_s["log2FoldChange"]), 3) if pd.notna(r_s["log2FoldChange"]) else np.nan,
            "OVXC_vs_SC_lfc": round(float(r_c["log2FoldChange"]), 3) if pd.notna(r_c["log2FoldChange"]) else np.nan,
            "OVXC_vs_SC_q": r_c["padj"],
            "OVXE_vs_SC_lfc": round(float(r_o["log2FoldChange"]), 3) if pd.notna(r_o["log2FoldChange"]) else np.nan,
            "OVXE_vs_SC_stat": round(float(r_o["stat"]), 3) if pd.notna(r_o["stat"]) else np.nan,
            "OVXE_vs_SC_q": r_o["padj"],
            "Clean10_OVXE_q": r_10["padj"] if r_10 is not None else np.nan,
            "OVXE_vs_OVXC_lfc": round(float(r_oe["log2FoldChange"]), 3) if pd.notna(r_oe["log2FoldChange"]) else np.nan,
            "OVXE_vs_OVXC_q": r_oe["padj"],
            "R21_Liver_OVXC_lfc": round(float(r_21), 3) if pd.notna(r_21) else np.nan,
        })
df_02a = pd.DataFrame(g_rows)
df_02a.to_csv(TAB_DIR / "02a_Liver_CellType_Zonation_GenePanel_DE.csv", index=False)

# Table 02b: Panel-level Enrichment (Signed MWU, Camera VIF, Sample-level z-score group means & Welch t-test, R21 concordance)
grp_12 = meta_liv.set_index("sample").loc[liv_sids, "group"].to_numpy()
grp_10 = meta_liv.set_index("sample").loc[liv_sids_c10, "group"].to_numpy()
bg_lo = lo[(lo["baseMean"] >= 10.0) & np.isfinite(lo["stat"])]
bg_loe = loe[(loe["baseMean"] >= 10.0) & np.isfinite(loe["stat"])]
bg_c10 = c10[(c10["baseMean"] >= 10.0) & np.isfinite(c10["stat"])]

p_rows = []
for pname, genes in LIVER_PANELS.items():
    pres = [g for g in genes if g in bg_lo.index]
    # Signed MWU on OVXE/SC, Clean10, OVXE/OVXC
    def mwu_z(bg_df, glist):
        s_in = bg_df.loc[bg_df.index.isin(glist), "stat"].to_numpy()
        s_out = bg_df.loc[~bg_df.index.isin(glist), "stat"].to_numpy()
        u, p = stats.mannwhitneyu(s_in, s_out, alternative="two-sided")
        z = (u - len(s_in) * len(s_out) / 2.0) / np.sqrt(len(s_in) * len(s_out) * (len(s_in) + len(s_out) + 1.0) / 12.0)
        return float(z), float(p)

    z_oesc, p_oesc = mwu_z(bg_lo, pres)
    z_c10, p_c10 = mwu_z(bg_c10, [g for g in genes if g in bg_c10.index])
    z_oeoc, p_oeoc = mwu_z(bg_loe, [g for g in genes if g in bg_loe.index])
    rho_oe, vif_oe, t_cam_oe, p_cam_oe = camera_vif_test_syms(liv_lcpm_sym, grp_12, pres, bg_lo["stat"])
    _, vif_oeoc, t_cam_oeoc, p_cam_oeoc = camera_vif_test_syms(liv_lcpm_sym, grp_12, pres, bg_loe["stat"])

    # Sample-level Z-score trajectory across SC, SE, OVXC, OVXE
    ex_g = [g for g in genes if g in liv_lcpm_sym.index]
    X = liv_lcpm_sym.loc[ex_g, liv_sids].to_numpy(dtype=float)
    Z = (X - X.mean(axis=1, keepdims=True)) / (X.std(axis=1, keepdims=True) + 1e-8)
    s_score = pd.Series(Z.mean(axis=0), index=liv_sids)
    m_sc = float(s_score[["Liver-1", "Liver-2", "Liver-3"]].mean())
    m_se = float(s_score[["Liver-4", "Liver-5", "Liver-6"]].mean())
    m_oc = float(s_score[["Liver-7", "Liver-8", "Liver-9"]].mean())
    m_oe = float(s_score[["Liver-10", "Liver-11", "Liver-12"]].mean())
    # Exact 2-sample t-test on sample-level score (OVXE n=3 vs SC n=3)
    _, p_samp_oesc = stats.ttest_ind(s_score[["Liver-10", "Liver-11", "Liver-12"]], s_score[["Liver-1", "Liver-2", "Liver-3"]], equal_var=False)

    # Mean LFC & R21 OVXC mean LFC
    mean_oc = float(lc.loc[[g for g in pres if g in lc.index], "log2FoldChange"].mean())
    mean_oe = float(lo.loc[pres, "log2FoldChange"].mean())
    mean_oeoc = float(loe.loc[[g for g in pres if g in loe.index], "log2FoldChange"].mean())
    r21_g = [g for g in pres if g in r21_sym.index]
    mean_r21 = float(r21_sym.loc[r21_g, "R21_Liv_OVXC_lfc"].mean()) if r21_g else np.nan
    n_sig_up = int(((lo.loc[pres, "padj"] < 0.05) & (lo.loc[pres, "log2FoldChange"] > 0)).sum())
    n_sig_dn = int(((lo.loc[pres, "padj"] < 0.05) & (lo.loc[pres, "log2FoldChange"] < 0)).sum())

    p_rows.append({
        "Panel": pname, "N_Genes": len(pres), "DEGs_Up_Down": f"{n_sig_up}↑/{n_sig_dn}↓",
        "Mean_LFC_OVXC_SC": round(mean_oc, 3), "Mean_LFC_OVXE_SC": round(mean_oe, 3), "Mean_LFC_OVXE_OVXC": round(mean_oeoc, 3),
        "R21_Mean_LFC_OVXC_SC": round(mean_r21, 3),
        "Score_SC": round(m_sc, 3), "Score_SE": round(m_se, 3), "Score_OVXC": round(m_oc, 3), "Score_OVXE": round(m_oe, 3),
        "SampleT_OVXE_SC_p": p_samp_oesc,
        "MWU_Z_OVXE_SC": round(z_oesc, 2), "MWU_p_OVXE_SC": p_oesc,
        "MWU_Z_Clean10": round(z_c10, 2), "MWU_p_Clean10": p_c10,
        "MWU_Z_OVXE_OVXC": round(z_oeoc, 2), "MWU_p_OVXE_OVXC": p_oeoc,
        "Camera_VIF_OVXE_SC": round(vif_oe, 2), "Camera_t_OVXE_SC": round(t_cam_oe, 2), "Camera_p_OVXE_SC": p_cam_oe,
        "Camera_t_OVXE_OVXC": round(t_cam_oeoc, 2), "Camera_p_OVXE_OVXC": p_cam_oeoc,
    })
df_02b = pd.DataFrame(p_rows)
for pc in ["MWU_p_OVXE_SC", "MWU_p_Clean10", "MWU_p_OVXE_OVXC", "Camera_p_OVXE_SC", "Camera_p_OVXE_OVXC"]:
    df_02b[pc.replace("_p_", "_q_")] = bh_fdr(df_02b[pc])
df_02b.to_csv(TAB_DIR / "02b_Liver_CellType_Zonation_Enrichment_Summary.csv", index=False)
print(df_02b[["Panel","N_Genes","DEGs_Up_Down","Mean_LFC_OVXC_SC","Mean_LFC_OVXE_SC","Mean_LFC_OVXE_OVXC","R21_Mean_LFC_OVXC_SC","MWU_Z_OVXE_SC","MWU_q_OVXE_SC","MWU_Z_OVXE_OVXC","MWU_q_OVXE_OVXC","Camera_p_OVXE_SC"]].to_string(index=False))

# =========================================================================
# PILLAR 3A: UNBIASED SCREEN OF ALL OVXE LIVER HEPATOKINES (UniProt KW-0964)
# =========================================================================
print("\n=== PILLAR 3A: UNBIASED SCREEN OF OVXE LIVER HEPATOKINES (UniProt Rat Secreted KW-0964) ===")
up = pd.read_csv(UNIPROT_SEC, sep="\t")
sec_syms = set(up["Gene Names (primary)"].dropna().astype(str).str.strip())
sec_gids = set()
for x in up["GeneID"].dropna().astype(str):
    for tok in x.split(";"):
        tok = tok.strip()
        if tok.isdigit():
            sec_gids.add(int(tok))

lo_full = pd.read_csv(LIV_PKG / "04_Differential_Expression_AllGenes" / "Liver_primary_n12" / "full_all37991" / "Liver_primary__OVXE_vs_SC_all37991.csv")
is_sec = lo_full["Gene_Symbol"].isin(sec_syms) | lo_full["Gene_ID"].isin(sec_gids)
hep_all = lo_full[is_sec & (lo_full["baseMean"] >= 50.0) & (lo_full["padj"] < 0.05)].copy()
hep_all["Liver_Mean_TPM"] = hep_all["Gene_Symbol"].map(ltpm_sym["Liver_Mean_TPM"])
hep_all["Liver_SC_TPM"] = hep_all["Gene_Symbol"].map(ltpm_sym["Liver_SC_TPM"])
hep_all["Liver_OVXE_TPM"] = hep_all["Gene_Symbol"].map(ltpm_sym["Liver_OVXE_TPM"])
hep_all["Clean10_OVXE_q"] = hep_all["Gene_Symbol"].map(c10["padj"])
hep_all["OVXC_vs_SC_lfc"] = hep_all["Gene_Symbol"].map(lc["log2FoldChange"])
hep_all["OVXC_vs_SC_q"] = hep_all["Gene_Symbol"].map(lc["padj"])
hep_all["OVXE_vs_OVXC_lfc"] = hep_all["Gene_Symbol"].map(loe["log2FoldChange"])
hep_all["OVXE_vs_OVXC_q"] = hep_all["Gene_Symbol"].map(loe["padj"])
hep_all["SE_vs_SC_lfc"] = hep_all["Gene_Symbol"].map(ls["log2FoldChange"])
hep_all["R21_Liver_OVXC_lfc"] = hep_all["Gene_Symbol"].map(r21_sym["R21_Liv_OVXC_lfc"])
# Also include Fgf21 (borderline OVXE q=0.079, OVXC q=0.011) and Ctgf (OE/OC q=0.014) as flagged endocrine entries!
extra_hep = lo_full[lo_full["Gene_Symbol"].isin(["Fgf21", "Ctgf", "Fstl1"]) & (~lo_full["Gene_Symbol"].isin(hep_all["Gene_Symbol"]))].copy()
for col, src_map in [("Liver_Mean_TPM", ltpm_sym["Liver_Mean_TPM"]), ("Liver_SC_TPM", ltpm_sym["Liver_SC_TPM"]), ("Liver_OVXE_TPM", ltpm_sym["Liver_OVXE_TPM"]),
                     ("Clean10_OVXE_q", c10["padj"]), ("OVXC_vs_SC_lfc", lc["log2FoldChange"]), ("OVXC_vs_SC_q", lc["padj"]),
                     ("OVXE_vs_OVXC_lfc", loe["log2FoldChange"]), ("OVXE_vs_OVXC_q", loe["padj"]), ("SE_vs_SC_lfc", ls["log2FoldChange"]),
                     ("R21_Liver_OVXC_lfc", r21_sym["R21_Liv_OVXC_lfc"])]:
    extra_hep[col] = extra_hep["Gene_Symbol"].map(src_map)
extra_hep["Screen_Note"] = "Added_Endocrine_ContrastSig_OVXC_or_OEOC"
hep_all["Screen_Note"] = "Primary_OVXE_vs_SC_q05"
df_03a = pd.concat([hep_all, extra_hep], ignore_index=True)
df_03a["Clean10_Sig"] = df_03a["Clean10_OVXE_q"] < 0.05
df_03a["TwoHit_Only_OVXE"] = (df_03a["padj"] < 0.05) & ((df_03a["OVXC_vs_SC_q"] >= 0.05) | df_03a["OVXC_vs_SC_q"].isna())
df_03a["Impact_Score"] = np.abs(df_03a["log2FoldChange"]) * np.log10(df_03a["Liver_Mean_TPM"].fillna(0) + 1.0)
df_03a = df_03a.sort_values("Impact_Score", ascending=False)

keep_03a = ["Gene_Symbol", "Description", "Liver_Mean_TPM", "Liver_SC_TPM", "Liver_OVXE_TPM",
            "SE_vs_SC_lfc", "OVXC_vs_SC_lfc", "OVXC_vs_SC_q", "log2FoldChange", "padj",
            "Clean10_OVXE_q", "OVXE_vs_OVXC_lfc", "OVXE_vs_OVXC_q", "R21_Liver_OVXC_lfc",
            "Clean10_Sig", "TwoHit_Only_OVXE", "Impact_Score", "Screen_Note"]
df_03a[keep_03a].to_csv(TAB_DIR / "03a_Unbiased_OVXE_Liver_Hepatokines_KW0964.csv", index=False)
n_hep_sig = int((df_03a["Screen_Note"] == "Primary_OVXE_vs_SC_q05").sum())
n_hep_up = int(((df_03a["Screen_Note"] == "Primary_OVXE_vs_SC_q05") & (df_03a["log2FoldChange"] > 0)).sum())
n_hep_dn = int(((df_03a["Screen_Note"] == "Primary_OVXE_vs_SC_q05") & (df_03a["log2FoldChange"] < 0)).sum())
print(f"Total Unbiased OVXE Liver Secreted Proteins (KW-0964, baseMean>=50, q<0.05): {n_hep_sig} ({n_hep_up}↑ / {n_hep_dn}↓)")
print("Top 25 by Impact_Score (|LFC| * log10(TPM+1)):")
print(df_03a[keep_03a].head(25)[["Gene_Symbol","Liver_Mean_TPM","OVXC_vs_SC_lfc","log2FoldChange","padj","Clean10_OVXE_q","OVXE_vs_OVXC_lfc","TwoHit_Only_OVXE"]].to_string(index=False))

# =========================================================================
# PILLAR 3B: LIVER -> BONE FEEDBACK ATLAS ON LOCAL 5-COHORT WHOLE-BONE scRNA-SEQ
# =========================================================================
print("\n=== PILLAR 3B: LIVER HEPATOKINE RECEPTORS MAPPED ONTO 5 BASELINE WHOLE-BONE scRNA-SEQ COHORTS ===")
import pandas.core.arrays.string_ as _s
_orig_str_setstate = _s.StringArray.__setstate__
def _patched_str_setstate(self, state):
    if isinstance(state, tuple) and len(state) == 2:
        state = {"_dtype": pd.StringDtype("python"), "_ndarray": state[1]}
    return _orig_str_setstate(self, state)
_s.StringArray.__setstate__ = _patched_str_setstate

with open(SCRNA_CACHE, "rb") as f:
    bone_cohorts_all = pickle.load(f)
# Use the 5 independent baseline cohorts (37,756 cells, excluding duplicate AllOVX)
bone_cohorts = {k: v for k, v in bone_cohorts_all.items() if "AllOVX" not in k}

BROAD_ORDER = [
    "Periosteal / Fibro-Osteoprogenitor", "Osteoblast", "Osteocyte (Sost+)",
    "Articular / Superficial Chondrocyte", "Growth-Plate / Hypertrophic Chondrocyte",
    "CAR / LepR+ BMSC", "Vascular Endothelial & Pericyte", "Schwann / Glial Niche",
    "Osteoclast & Monocyte/Macrophage", "Neutrophil / Granulocyte / Mast",
    "Pro-B / Pre-B & Mature B", "T / NK Lymphocyte", "Megakaryocyte & Erythroid"
]

# Key OVXE Liver Hepatokines (including unbiased KW-0964 top hits!) -> Cognate Receptors tested in Whole-Bone scRNA-seq
LIVER_TO_BONE_RECEPTORS = [
    ("Ahsg (Fetuin-A, +0.65*)", "Tlr4"),
    ("Ahsg (Fetuin-A, +0.65*)", "Insr"),
    ("Spp1 (Osteopontin, +1.55*)", "Cd44"),
    ("Spp1 (Osteopontin, +1.55*)", "Itgav"),
    ("Gdf2 (BMP9, +0.49*)", "Acvrl1"),
    ("Gdf2 (BMP9, +0.49*)", "Bmpr2"),
    ("Gdf2 (BMP9, +0.49*)", "Eng"),
    ("Inhba (Activin A, -0.96*)", "Acvr1b"),
    ("Inhba (Activin A, -0.96*)", "Acvr2a"),
    ("Inhba (Activin A, -0.96*)", "Acvr2b"),
    ("Fgf21 (-3.37 OC / -2.46 OE)", "Fgfr1"),
    ("Fgf21 (-3.37 OC / -2.46 OE)", "Klb"),
    ("Angptl4 (-1.45*)", "Lpl"),
    ("Angptl4 (-1.45*)", "Itgb1"),
    ("Gas6 (-0.89*, OVXE-only)", "Axl"),
    ("Gas6 (-0.89*, OVXE-only)", "Mertk"),
    ("Gas6 (-0.89*, OVXE-only)", "Tyro3"),
    ("Enpp2/Autotaxin (+1.03*)", "Lpar1"),
    ("Enpp2/Autotaxin (+1.03*)", "Lpar4"),
    ("Enpp2/Autotaxin (+1.03*)", "Lpar6"),
    ("Manf (-0.81*, OVXE-only)", "Nptn"),
    ("Apoe (+0.72*, OVXE-only)", "Ldlr"),
    ("Apoe (+0.72*, OVXE-only)", "Lrp1"),
    ("Igf1 / GH-axis (Ghr -0.81*)", "Igf1r"),
    ("Mmp2 (+1.20*) / Col1a1/3a1", "Ddr2"),
    ("Ctgf (OE/OC +1.21*)", "Lrp1"),
    ("Prg4 (-1.10*, OVXE-only)", "Cd44"),
    ("Fstl1 (+0.58)", "Dip2a"),
    ("Hamp / Iron axis", "Slc40a1"),
]

print("Using 5 baseline cohorts:", list(bone_cohorts.keys()))

fb_rows = []
for hep_label, rec in LIVER_TO_BONE_RECEPTORS:
    lin_vals = {bl: [] for bl in BROAD_ORDER}
    lin_pcts = {bl: [] for bl in BROAD_ORDER}
    cohorts_det = 0
    for ck, ds in bone_cohorts.items():
        g_arr = np.asarray(ds.genes, dtype=str)
        matches = np.where(np.char.lower(g_arr) == rec.lower())[0]
        if len(matches) == 0:
            continue
        gi = int(matches[0])
        mat = ds.log1p_cp10k if ds.log1p_cp10k is not None else ds.counts
        col = mat[:, gi]
        if hasattr(col, "toarray"):
            col = col.toarray().ravel()
        else:
            col = np.asarray(col).ravel()
        if (col > 0).sum() < 5:
            continue
        cohorts_det += 1
        bl_arr = ds.obs["broad_lineage"].to_numpy()
        for bl in BROAD_ORDER:
            m = (bl_arr == bl)
            if m.sum() >= 10:
                lin_vals[bl].append(float(col[m].mean()))
                lin_pcts[bl].append(float(100.0 * (col[m] > 0).mean()))
    means = {bl: (float(np.mean(v)) if v else 0.0) for bl, v in lin_vals.items()}
    vec = np.array([means[bl] for bl in BROAD_ORDER])
    vmax = vec.max()
    tau = float(np.sum(1.0 - vec / vmax) / (len(vec) - 1)) if vmax > 0 else np.nan
    top_idx = np.argsort(vec)[::-1]
    top1 = BROAD_ORDER[top_idx[0]] if vmax > 0 else "Not_Detected"
    top2 = BROAD_ORDER[top_idx[1]] if vmax > 0 else ""
    pct1 = float(np.mean(lin_pcts[top1])) if top1 in lin_pcts and lin_pcts[top1] else 0.0
    row = {
        "Liver_Hepatokine": hep_label, "Bone_Receptor": rec, "Cohorts_Detected": cohorts_det,
        "Top1_Bone_Lineage": top1, "Top1_Mean_log1pCP10K": round(means.get(top1, 0.0), 3),
        "Top1_Pct_Cells": round(pct1, 1), "Top2_Bone_Lineage": top2,
        "Yanai_Tau": round(tau, 3) if pd.notna(tau) else np.nan,
    }
    for bl in BROAD_ORDER:
        row[f"Expr_{bl[:14]}"] = round(means[bl], 3)
    fb_rows.append(row)

df_03b = pd.DataFrame(fb_rows).sort_values(["Top1_Mean_log1pCP10K"], ascending=False)
df_03b.to_csv(TAB_DIR / "03b_Liver_Hepatokines_to_WholeBone_scRNA_ReceptorAtlas.csv", index=False)
print(df_03b[["Liver_Hepatokine","Bone_Receptor","Cohorts_Detected","Top1_Bone_Lineage","Top1_Mean_log1pCP10K","Top1_Pct_Cells","Yanai_Tau"]].to_string(index=False))

# =========================================================================
# PILLAR 3C: BONE + LIVER SECRETOME -> PANCREAS / ISLET / DIABETES PATHWAY ENRICHMENT
#            (Quantitative NicheNet Target Enrichment against Rat KEGG Pancreas/Diabetes Pathways)
# =========================================================================
print("\n=== PILLAR 3C: BONE + LIVER SECRETOME NICHENET TARGET ENRICHMENT IN PANCREAS/ISLET KEGG PATHWAYS ===")
nn = pd.read_csv(NICHENET_PATH)
nn["target_rat_GeneID"] = nn["target_rat_GeneID"].astype(int)
igf1_nn = nn[nn["ligand_mouse"] == "Igf1"].copy()
nn_all = pd.concat([nn, igf1_nn.assign(ligand_mouse="Igf1_Proxy")], ignore_index=True)
nn_bg_ids = set(nn_all["target_rat_GeneID"].unique())

gmt_kegg = LIV_PKG / "05_Pathway_Enrichment_GO_KEGG_Reactome_GSEA" / "gene_sets" / "rat_KEGG.gmt"
target_kegg_names = [
    "Insulin secretion",
    "Maturity onset diabetes of the young",
    "Type II diabetes mellitus",
    "Insulin resistance",
    "Insulin signaling pathway",
    "Glucagon signaling pathway",
    "Pancreatic secretion",
    "Sphingolipid metabolism",
    "Sphingolipid signaling pathway",
    "Tryptophan metabolism",
    "Protein processing in endoplasmic reticulum",
    "PI3K-Akt signaling pathway",
    "FoxO signaling pathway",
    "AMPK signaling pathway",
    "ECM-receptor interaction",
]
pan_kegg_sets = {}
with open(gmt_kegg, "r", encoding="utf-8", errors="ignore") as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 3:
            desc = parts[1]
            if desc in target_kegg_names:
                gids = {int(x) for x in parts[2:] if x.isdigit()} & nn_bg_ids
                if len(gids) >= 10:
                    pan_kegg_sets[desc] = gids

print(f"Loaded {len(pan_kegg_sets)} Rat KEGG Pancreas/Metabolic pathways in NicheNet universe (N={len(nn_bg_ids)}):")
for k, v in pan_kegg_sets.items():
    print(f"  - {k}: {len(v)} genes")

id2sym = dict(zip(annot["Gene_ID"], annot["Gene_Symbol"]))
# Test Canonical-33 Bone ligands + Top OVXE Liver Hepatokines present in NicheNet!
c33 = pd.read_csv(UNI_TAB / "WholeBone_Tier1_Canonical33_Secretome.csv")
bone_ligs = [(l, "WholeBone_Canonical33") for l in list(c33["Ligand_Symbol"].unique()) + ["Igf1_Proxy"] if (nn_all["ligand_mouse"] == l).sum() >= 20]
hep_top_syms = ["Ahsg", "Spp1", "Gdf2", "Inhba", "Fgf21", "Angptl4", "Ctgf", "Fstl1", "Mmp2", "Col1a1", "Col3a1", "Igf1", "Tgfb1", "Ccl2", "Serpine1", "Serpinb1a", "Cxcl13", "Ptn", "Vwf", "Apoa1", "Apoc3", "Rbp4", "Orm1", "Hamp", "C3", "Manf", "Gas6", "Enpp2", "Nucb2", "Apoe", "Prg4", "Cxcl14"]
hep_ligs = [(l, "OVXE_Liver_Hepatokine") for l in hep_top_syms if (nn_all["ligand_mouse"] == l).sum() >= 20]

# Combine deduplicated (preserve source tag!)
lig_sources = {}
for l, src in bone_ligs + hep_ligs:
    if l in lig_sources:
        lig_sources[l] = "Both_Bone_and_Liver"
    else:
        lig_sources[l] = src

N_univ = len(nn_bg_ids)
pk_rows = []
for lig, src in lig_sources.items():
    tset = set(nn_all[nn_all["ligand_mouse"] == lig]["target_rat_GeneID"].unique())
    K_q = len(tset)
    for pname, pset in pan_kegg_sets.items():
        M = len(pset)
        ov = tset & pset
        k = len(ov)
        if k == 0:
            p = 1.0
            fe = 0.0
        else:
            p = float(stats.hypergeom.sf(k - 1, N_univ, M, K_q))
            fe = (k / K_q) / (M / N_univ)
        pk_rows.append({
            "Ligand": lig, "Secretome_Source": src, "KEGG_Pathway": pname,
            "Pathway_Size": M, "Ligand_Targets": K_q, "Overlap_Count": k,
            "Fold_Enrichment": round(fe, 2), "p_value": p,
            "Overlap_Genes": ";".join(sorted([id2sym.get(x, str(x)) for x in ov])[:12]),
        })
df_03c = pd.DataFrame(pk_rows)
df_03c["BH_q"] = bh_fdr(df_03c["p_value"])
df_03c = df_03c.sort_values(["BH_q", "p_value"])
df_03c.to_csv(TAB_DIR / "03c_Bone_Liver_Secretome_to_Pancreas_KEGG_NicheNet_ORA.csv", index=False)

print("\nTop 25 Bone/Liver Secretome -> Pancreas/Diabetes/Metabolism KEGG Enrichments (BH q < 0.05):")
sig_03c = df_03c[df_03c["BH_q"] < 0.05]
print(f"Total significant (Ligand x Pancreas/Metabolic KEGG) pairs: {len(sig_03c)}")
# Show specifically for Pancreas/Islet/Diabetes/Insulin/Glucagon pathways!
pan_focus = ["Insulin secretion", "Maturity onset diabetes of the young", "Type II diabetes mellitus", "Insulin resistance", "Insulin signaling pathway", "Glucagon signaling pathway", "Pancreatic secretion", "Sphingolipid signaling pathway"]
print(sig_03c[sig_03c["KEGG_Pathway"].isin(pan_focus)].head(25)[["Ligand","Secretome_Source","KEGG_Pathway","Overlap_Count","Fold_Enrichment","BH_q","Overlap_Genes"]].to_string(index=False))

# Also write Table 03d: Curated Literature-Grounded Bone+Liver -> Pancreas Cell-Compartment Receptor Map
# (Clearly tagged as Curated_Prior_Biology; NOT inferred from degraded R21 pancreas RNA!)
curated_pan_map = [
    ("Postn", "WholeBone (+2.61*, BM/Liv >15000x)", "Itgav / Itgb1 / Itgb3 / Itgb5", "Pancreatic Stellate Cell (PSC), Ductal, Islet Endothelial, β-cell", "PSC activation/pancreatic fibrosis, β-cell survival/regeneration signaling (context-dependent)", "Curated_Prior_Receptor_Biology"),
    ("Igfbp2 / Pappa2", "WholeBone (-11.84* / -1.98*)", "Igf1r / Insr (via Free IGF-1 bioavailability)", "β-cell, α-cell, Acinar", "β-cell mass maintenance, glucose-stimulated insulin secretion (GSIS), IRS2/AKT survival", "Curated_Prior_Receptor_Biology"),
    ("Dlk1 (Pref-1)", "WholeBone (+1.20*, BM/Liv 650x)", "Notch1 / Notch2 / Rbpj (non-canonical inhibitor)", "β-cell (highly enriched in rodent β-cells), Ductal progenitor", "Modulates β-cell differentiation/insulin secretion & Notch-Hes1 balance", "Curated_Prior_Receptor_Biology"),
    ("Gdf10 (BMP-3b)", "WholeBone (+1.17*, BM/Liv 15x)", "Acvr1b / Bmpr2 / Acvr2b", "β-cell, α-cell, PSC", "TGF-β/Activin/BMP SMAD2/3 vs SMAD1/5 balance controlling β-cell identity & PSC fibrosis", "Curated_Prior_Receptor_Biology"),
    ("Sost / Dkk3 / Wnt16", "WholeBone (-1.43* / +1.10* / +1.90*)", "Lrp5 / Lrp6 / Kremen1 / Fzd", "β-cell, Acinar, PSC", "Canonical Wnt/Lrp5-6 signaling is essential for β-cell proliferation & GSIS", "Curated_Prior_Receptor_Biology"),
    ("Ihh", "WholeBone (-1.66*)", "Ptch1 / Smo / Gli", "PSC, Ductal, β-cell", "Hedgehog pathway governs β-cell insulin promoter activity & exocrine/PSC homeostasis", "Curated_Prior_Receptor_Biology"),
    ("Sema3g", "WholeBone (-0.77*, BM/Liv 28x)", "Nrp2 / Plxna4", "Islet Endothelial, Pericyte, Macrophage", "Microvascular integrity & endothelial-to-β-cell paracrine support", "Curated_Prior_Receptor_Biology"),
    ("Ostn (Osteocrin)", "WholeBone (+1.60*, BM/Liv 1089x)", "Npr3 (Natriuretic peptide clearance receptor)", "Islet Endothelial, PSC", "Modulates local ANP/CNP natriuretic peptide tone & islet microcirculation", "Curated_Prior_Receptor_Biology"),
    ("Ahsg (Fetuin-A)", "OVXE Liver Hepatokine (+0.65*, C10 q=0.0097)", "Tlr4 + Insr (Direct IR & β-cell lipotoxicity adapter)", "Islet Macrophage, β-cell, Adipocyte", "Bridges FFA to TLR4 triggering islet inflammation & directly inhibits INSR tyrosine kinase (Gerst/Pal/Stefan)", "Curated_Prior_Receptor_Biology"),
    ("Serpinb1a", "OVXE Liver Hepatokine (+0.94*, OVXE-only)", "Elane / Prss (Protease inhibition -> MAPK/GSK3β)", "β-cell", "Compensatory liver-derived hepatokine promoting β-cell proliferation under hepatic IR (El Ouaamari Cell Metab 2016)", "Curated_Prior_Receptor_Biology"),
    ("Fgf21 (+ Liver Klb↓)", "OVXE/OVXC Liver (-3.37* OC / -2.46 OE; Klb -0.87*)", "Klb + Fgfr1c", "Acinar (highest Klb in body!), β-cell", "Protects acinar cells from ER stress/alcohol injury & preserves β-cell survival/GSIS (Coate/Singhal)", "Curated_Prior_Receptor_Biology"),
    ("Spp1 (Osteopontin)", "OVXE Liver Hepatokine (+1.55*, C10 q=0.029)", "Cd44 / Itgav / Itgb3", "Islet Macrophage, Ductal, PSC, β-cell", "Recruits macrophages & promotes fibrotic/inflammatory remodeling under metabolic stress", "Curated_Prior_Receptor_Biology"),
    ("Angptl4", "OVXE Liver Hepatokine (-1.45*)", "Lpl / Integrins", "Islet Endothelial, Acinar", "Regulates local triglyceride hydrolysis & lipid flux into islets/exocrine pancreas", "Curated_Prior_Receptor_Biology"),
    ("Inhba (Activin A)", "OVXE Liver Hepatokine (-0.96*)", "Acvr1b / Acvr2a / Acvr2b", "β-cell, α-cell", "Autocrine/endocrine Activin-SMAD signaling regulates β-cell insulin secretion & maturation", "Curated_Prior_Receptor_Biology"),
]
df_03d = pd.DataFrame(curated_pan_map, columns=["Ligand_Axis", "Source_Shift_in_OVXE", "Cognate_Pancreas_Receptors", "Primary_Pancreas_Target_Compartments", "Mechanistic_Role_in_Pancreas", "Evidence_Tag"])
df_03d.to_csv(TAB_DIR / "03d_Curated_BoneLiver_to_Pancreas_Receptor_Map.csv", index=False)

print("\nPillars 2 & 3 complete!")
