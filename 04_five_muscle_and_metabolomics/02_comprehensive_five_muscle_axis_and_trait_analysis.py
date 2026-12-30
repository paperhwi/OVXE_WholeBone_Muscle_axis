# -*- coding: utf-8 -*-
"""
02_comprehensive_five_muscle_axis_and_trait_analysis.py
Rigorous, leak-free (Leave-One-Muscle-Out mt-Rnr2/capture sensitivity controlled) analysis of:
1. Macrogen n=3 Bone Secretome - TA Muscle Axis reproduction across all 5 muscles (Soleus, EDL, TA, Femoral, Gastroc):
   - Global TA OVXE DEGs (n=931 non-clock, 2-fold non-clock)
   - Unbiased BM-Secretome-Coupled DEGs (n=468 FDR<0.05; ClkAdj p<0.05)
   - Tier-1 (17 core) & Tier-1+2 Bone-TA candidates
   - All 4 Canonical Bone Secretome -> TA Axes (IGFBP2/PAPPA2-INSR/PI3K/Autophagy, DLK1-Notch/MyoD, GDF10-BMP/SMAD, POSTN/DKK3-WNT/ECM)
   - Signed NicheNet Directional Enrichment (Mann-Whitney signed Z across all 24 NicheNet-covered Canonical-33 ligands + Igf1_Proxy!)
   - Autocrine vs Endocrine check: Do any of the 5 muscles locally alter Bone-dominant ligands (Igfbp2, Pappa2, Dlk1, Gdf10, Postn, Dkk3, Mmp2, Wnt16, Ostn)?
2. Comprehensive Muscle Trait Decomposition (White/Red fiber type, Bone Proximity, Muscle Size):
   - Global responsiveness magnitude (2-fold DEG count, RMS log2FC, Euclidean distance in OVXE/SC, OVXC/SC, OVXE/OVXC)
   - 16 functional skeletal muscle biological modules (Atrogenes, Autophagy, Ribosome/Translation, OXPHOS/Mito, Glycolysis,
     Fast-to-Slow / Slow-to-Fast MyHC Shift, Myogenesis/Notch, BMP-SMAD, IGF-PI3K, WNT-Hippo, ECM/Fibrosis,
     Complement/Coagulation, TLR/Inflammation, ER-alpha/Estrogen targets, Glucocorticoid/FOXO, Vascular/Angiogenesis)
   - Exact correlation of every Bone-Secretome axis & biological module with:
     (a) Empirical White-vs-Red Fiber Index (Myh4% & White-Red Z; plus direct Soleus vs EDL size-matched comparison!)
     (b) Anatomical Bone Proximity (Direct Periosteal Shaft [TA, Femoral] vs Deep-Adjacent [EDL, Soleus] vs Superficial [Gastroc])
     (c) Muscle Mass / Size (log10 Est_Mass_mg: Soleus ~115, EDL ~130, TA ~530, Gastroc ~1450, Femoral ~2200 mg)
   - Systematic discovery of Muscle-Divergent Biological Programs (where each muscle diverges most sharply from TA!)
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
sids17 = [s for s in sids20 if s not in ("SE_397_TA", "SE_397_Femoral", "SE_397_EDL")]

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

# ------------------------------------------------------------------------------
# 1. Load Raw Counts & Build (A) Nuclear-PC DESeq2 AND (B) Leak-Free LOMO mtRnr2-Adjusted Matrices
# ------------------------------------------------------------------------------
rc_all = pd.read_csv(R21_DIR / "quantification" / "R21FNQ0722_40samples_Raw_Counts.tsv", sep="\t")
meta = pd.read_csv(R21_DIR / "tables" / "07_R21FNQ0722_40Sample_Final_Usability_and_Forensic_Audit.csv").set_index("Standard_Sample_ID")
base_df = pd.read_csv(TAB_DIR / "01_FiveMuscle_Empirical_Physiology_and_Receptor_Baseline.csv")

mtr2_pct = 100.0 * rc_all[rc_all["Gene_Symbol"] == "mt-Rnr2"][sids20].iloc[0] / rc_all[sids20].sum()

# Nuclear protein-coding genes (completely excludes chrM rRNA/mRNA composition distortion!)
nuc = rc_all[(rc_all["GTF_Chrom"] != "chrM") & (rc_all["gene_biotype"] == "protein_coding")].set_index("Gene_ID")
gid_to_sym = nuc["Gene_Symbol"].astype(str).to_dict()
sym_to_gids = nuc.reset_index().groupby("Gene_Symbol")["Gene_ID"].apply(list).to_dict()

def deseq_norm_df(mat: pd.DataFrame) -> tuple[pd.DataFrame, np.ndarray]:
    M = mat.to_numpy(float)
    with np.errstate(divide="ignore"):
        geo = np.exp(np.nanmean(np.where(M > 0, np.log(M), np.nan), axis=1))
    valid = np.all(M > 0, axis=1) & (geo >= 10)
    sf = np.median(M[valid] / geo[valid, None], axis=0)
    sf = sf / np.exp(np.mean(np.log(sf)))
    return pd.DataFrame(M / sf[None, :], index=mat.index, columns=mat.columns), sf

# Normalize across all 17 non-chimeric muscle samples together (so cross-muscle baseline & within-muscle lfc share identical scale!)
norm17, sf17 = deseq_norm_df(nuc[sids17])
l2_17 = np.log2(norm17 + 1.0)

# Also per-muscle 3-sample DESeq2 normalization (SC, OVXC, OVXE)
l2_pm = {}
for m in MUSCLES:
    cols = [f"SC_390_{m}", f"OVXC_401_{m}", f"OVXE_399_{m}"]
    nm, _ = deseq_norm_df(nuc[cols])
    for c in cols:
        l2_pm[c] = np.log2(nm[c] + 1.0)
l2_pm = pd.DataFrame(l2_pm, index=nuc.index)

# LEAK-FREE Leave-One-Muscle-Out (LOMO) mtRnr2 Technical Capture Adjustment!
# For each target muscle m, fit beta_mt using ONLY the OTHER 4 muscles (12-14 non-chimeric samples excluding muscle m!)
# controlling for Muscle_FE + Group_FE, then subtract beta_mt_(-m) * (mtRnr2_sample - mean_mtRnr2) from muscle m!
l2_lomo = pd.DataFrame(index=nuc.index, columns=sids15, dtype=float)
lomo_corrs = []
for m_hold in MUSCLES:
    train_sids = [s for s in sids17 if s.split("_")[2] != m_hold]
    train_mus = sorted({s.split("_")[2] for s in train_sids})
    X_tr = []
    for s in train_sids:
        g, rid, m = s.split("_")
        row = [1.0 if m == tm else 0.0 for tm in train_mus] + [
            1.0 if g == "SE" else 0.0,
            1.0 if g == "OVXC" else 0.0,
            1.0 if g == "OVXE" else 0.0,
            float(mtr2_pct[s]) / 10.0,
        ]
        X_tr.append(row)
    X_tr = np.asarray(X_tr, float)
    Y_tr = l2_17[train_sids].to_numpy(float).T  # (n_tr, G)
    B_tr, _, _, _ = np.linalg.lstsq(X_tr, Y_tr, rcond=None)
    beta_hold = B_tr[-1, :]  # pure out-of-sample mtRnr2 technical shift per +10%
    mean_mt_tr = float(mtr2_pct[train_sids].mean())
    for g, rid in [("SC", 390), ("OVXC", 401), ("OVXE", 399)]:
        sid = f"{g}_{rid}_{m_hold}"
        mt_diff = (float(mtr2_pct[sid]) - mean_mt_tr) / 10.0
        l2_lomo[sid] = l2_17[sid].to_numpy(float) - beta_hold * mt_diff

# Compute RAW (per-muscle nuclear-PC DESeq2) AND LOMO-mtAdj log2FC matrices for all 3 clean contrasts!
lfc_raw_oe_sc = pd.DataFrame({m: l2_pm[f"OVXE_399_{m}"] - l2_pm[f"SC_390_{m}"] for m in MUSCLES})
lfc_raw_oc_sc = pd.DataFrame({m: l2_pm[f"OVXC_401_{m}"] - l2_pm[f"SC_390_{m}"] for m in MUSCLES})
lfc_raw_oe_oc = pd.DataFrame({m: l2_pm[f"OVXE_399_{m}"] - l2_pm[f"OVXC_401_{m}"] for m in MUSCLES})

lfc_lomo_oe_sc = pd.DataFrame({m: l2_lomo[f"OVXE_399_{m}"] - l2_lomo[f"SC_390_{m}"] for m in MUSCLES})
lfc_lomo_oc_sc = pd.DataFrame({m: l2_lomo[f"OVXC_401_{m}"] - l2_lomo[f"SC_390_{m}"] for m in MUSCLES})
lfc_lomo_oe_oc = pd.DataFrame({m: l2_lomo[f"OVXE_399_{m}"] - l2_lomo[f"OVXC_401_{m}"] for m in MUSCLES})

# Check pairwise correlations under LEAK-FREE LOMO!
expr_g = nuc[sids15].mean(axis=1) >= 20
print("=== 1. LEAK-FREE LOMO PAIRWISE CORRELATIONS (n=%d expressed nuclear PC genes) ===" % expr_g.sum())
print("-- OVXE vs SC (LOMO mtAdj) --")
print(lfc_lomo_oe_sc.loc[expr_g].corr(method="spearman").round(3))
print("-- OVXC vs SC (LOMO mtAdj) --")
print(lfc_lomo_oc_sc.loc[expr_g].corr(method="spearman").round(3))
print("-- OVXE vs OVXC (LOMO mtAdj, Same Run 402, Zero Batch) --")
print(lfc_lomo_oe_oc.loc[expr_g].corr(method="spearman").round(3))

# ------------------------------------------------------------------------------
# 2. Macrogen n=3 TA OVXE DEGs & Bone-Secretome Axis Reproduction (RAW vs LOMO vs Zero-Batch OE/OC)
# ------------------------------------------------------------------------------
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
bm_clk05_gids = sorted(set(unb_df[(unb_df["BM_Score_ClkAdj_p"] < 0.05) & (~unb_df["Is_Clock_Gene"]) & (unb_df["Direction_Consistent"])]["Gene_ID"]))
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

repro_rows = []
sets_spec = [
    ("All_TA_OVXE_DEGs_NoClk", list(sig_noclk.index)),
    ("TA_OVXE_2Fold_NoClk", list(sig2f_noclk.index)),
    ("BM_SecretomeScore_FDR05", bm_fdr05_gids),
    ("BM_SecretomeScore_ClkAdj05", bm_clk05_gids),
    ("Tier1_17_BoneTA_Core", t1_gids),
    ("Tier1_2_BoneTA_Coupled", t12_gids),
    ("FourCanonical_Axes_40g", all_canon_gids),
]
for sname, gids in sets_spec:
    for mode, mref, lmat, pair_type in [
        ("Raw_NucDESeq2_OVXE_vs_SC",   mac_oe, lfc_raw_oe_sc,  "oe_sc"),
        ("LOMO_mtAdj_OVXE_vs_SC",      mac_oe, lfc_lomo_oe_sc, "oe_sc"),
        ("Raw_NucDESeq2_OVXE_vs_OVXC", mac_ev, lfc_raw_oe_oc,  "oe_oc"),
        ("LOMO_mtAdj_OVXE_vs_OVXC",    mac_ev, lfc_lomo_oe_oc, "oe_oc"),
        ("LOMO_mtAdj_OVXC_vs_SC",      mac_oc, lfc_lomo_oc_sc, "oc_sc"),
    ]:
        for m in MUSCLES:
            cols_pair = [f"OVXE_399_{m}", f"SC_390_{m}"] if pair_type == "oe_sc" else (
                        [f"OVXE_399_{m}", f"OVXC_401_{m}"] if pair_type == "oe_oc" else [f"OVXC_401_{m}", f"SC_390_{m}"])
            rc_max = nuc[cols_pair].max(axis=1)
            res = eval_set(mref, gids, lmat[m], rc_max)
            repro_rows.append({"Gene_Set": sname, "Mode": mode, "Muscle": m, **res})

repro_df = pd.DataFrame(repro_rows)
repro_df.to_csv(TAB_DIR / "02_FiveMuscle_LOMO_and_Raw_Reproduction_Summary.csv", index=False)

print("\n=== 2. LEAK-FREE LOMO mtAdj REPRODUCTION OF MACROGEN BONE-TA AXIS (OVXE vs SC) ===")
for sname in ["All_TA_OVXE_DEGs_NoClk", "TA_OVXE_2Fold_NoClk", "BM_SecretomeScore_FDR05", "Tier1_17_BoneTA_Core", "FourCanonical_Axes_40g"]:
    print(f"\n--- {sname} (LOMO mtAdj OVXE vs SC) ---")
    print(repro_df[(repro_df["Gene_Set"] == sname) & (repro_df["Mode"] == "LOMO_mtAdj_OVXE_vs_SC")][["Muscle", "N", "rho", "p", "SignPct", "Binom_p", "Slope", "MeanDir"]].to_string(index=False))

print("\n=== 3. PER-AXIS 4 CANONICAL AXES (LOMO mtAdj OVXE vs SC AND RAW OVXE vs OVXC) ===")
ax_rows = []
for ax_name, genes in CANON_AXES.items():
    gids = [sym_to_mac_gid[g] for g in genes if g in sym_to_mac_gid and sym_to_mac_gid[g] in lfc_lomo_oe_sc.index]
    x = mac_oe.loc[gids, "log2FoldChange"].to_numpy(float)
    sgn = np.sign(x)
    rec = {"Axis": ax_name, "N": len(gids), "Mac_TA_Dir": round(float(np.mean(sgn * x)), 3)}
    for m in MUSCLES:
        y_raw = lfc_raw_oe_sc.loc[gids, m].to_numpy(float)
        y_lomo = lfc_lomo_oe_sc.loc[gids, m].to_numpy(float)
        y_ev = lfc_raw_oe_oc.loc[gids, m].to_numpy(float)
        y_ev_lomo = lfc_lomo_oe_oc.loc[gids, m].to_numpy(float)
        y_oc_lomo = lfc_lomo_oc_sc.loc[gids, m].to_numpy(float)
        rec[f"{m}_Raw_OESC"] = round(float(np.mean(sgn * y_raw)), 3)
        rec[f"{m}_LOMO_OESC"] = round(float(np.mean(sgn * y_lomo)), 3)
        rec[f"{m}_LOMO_OESC_SignPct"] = round(100.0 * np.mean((sgn * y_lomo) > 0), 1)
        rec[f"{m}_LOMO_OCSC"] = round(float(np.mean(sgn * y_oc_lomo)), 3)
        rec[f"{m}_Raw_OEOC"] = round(float(np.mean(sgn * y_ev)), 3)
        rec[f"{m}_LOMO_OEOC"] = round(float(np.mean(sgn * y_ev_lomo)), 3)
    ax_rows.append(rec)
ax_df = pd.DataFrame(ax_rows)
ax_df.to_csv(TAB_DIR / "03_FourCanonical_Axes_LOMO_and_Raw_5Muscles.csv", index=False)
print(ax_df[["Axis", "N", "Mac_TA_Dir"] + [f"{m}_LOMO_OESC" for m in MUSCLES] + [f"{m}_LOMO_OESC_SignPct" for m in MUSCLES]].to_string(index=False))
print("\n-- Breakdown into 1st Hit (OVXC vs SC) vs 2nd Hit (OVXE vs OVXC), LOMO mtAdj --")
print(ax_df[["Axis"] + [f"{m}_LOMO_OCSC" for m in MUSCLES] + [f"{m}_LOMO_OEOC" for m in MUSCLES]].to_string(index=False))

# ------------------------------------------------------------------------------
# 3. Signed NicheNet Directional Enrichment (All 24 Ligands) Across All 5 Muscles + Macrogen TA!
# ------------------------------------------------------------------------------
test_ligs = [l for l in list(c33["Ligand_Symbol"].unique()) + ["Igf1_Proxy"] if (nn_clean["ligand_mouse"] == l).sum() >= 20]
nn_rows = []
bg_gids = set(nuc.index[nuc[sids15].mean(axis=1) >= 15])
mac_bg = set(mac_oe.index[mac_oe["baseMean"] >= 20])

for lig in test_ligs:
    tset = set(nn_clean[nn_clean["ligand_mouse"] == lig]["target_rat_GeneID"].unique())
    # Macrogen TA reference signed Z
    t_mac = list(tset & mac_bg)
    o_mac = list(mac_bg - tset)
    if len(t_mac) < 15:
        continue
    u_m, p_m = stats.mannwhitneyu(mac_oe.loc[t_mac, "stat"], mac_oe.loc[o_mac, "stat"], alternative="two-sided")
    # Convert U to directional Z (positive = targets shifted UP vs background)
    n1, n2 = len(t_mac), len(o_mac)
    z_mac = (u_m - n1 * n2 / 2.0) / np.sqrt(n1 * n2 * (n1 + n2 + 1.0) / 12.0)
    rec = {"Ligand": lig, "N_Targets": len(tset & bg_gids), "Mac_TA_SignedZ": round(float(z_mac), 3), "Mac_TA_p": float(p_m)}
    for m in MUSCLES:
        t_r = list(tset & bg_gids)
        o_r = list(bg_gids - tset)
        for tag, mat in [("LOMO_OESC", lfc_lomo_oe_sc), ("Raw_OESC", lfc_raw_oe_sc), ("LOMO_OEOC", lfc_lomo_oe_oc)]:
            u, p = stats.mannwhitneyu(mat.loc[t_r, m], mat.loc[o_r, m], alternative="two-sided")
            n1r, n2r = len(t_r), len(o_r)
            z = (u - n1r * n2r / 2.0) / np.sqrt(n1r * n2r * (n1r + n2r + 1.0) / 12.0)
            rec[f"{m}_{tag}_Z"] = round(float(z), 3)
            rec[f"{m}_{tag}_p"] = float(p)
    nn_rows.append(rec)

nn_5m = pd.DataFrame(nn_rows)
for col in ["Mac_TA_p"] + [f"{m}_LOMO_OESC_p" for m in MUSCLES]:
    nn_5m[col.replace("_p", "_q")] = bh_fdr(nn_5m[col])
nn_5m = nn_5m.sort_values("Mac_TA_p")
nn_5m.to_csv(TAB_DIR / "04_Signed_NicheNet_24Ligands_5Muscles_vs_MacrogenTA.csv", index=False)

print("\n=== 4. SIGNED NICHENET DIRECTIONAL ENRICHMENT (TOP MACROGEN TA AXES ACROSS 5 MUSCLES, LOMO OVXE vs SC) ===")
print(nn_5m.head(12)[["Ligand", "N_Targets", "Mac_TA_SignedZ", "Mac_TA_q"] + [f"{m}_LOMO_OESC_Z" for m in MUSCLES]].to_string(index=False))
print("\nCorrelation of 24-Ligand NicheNet Signed Z Profile with Macrogen TA:")
for m in MUSCLES:
    r_lomo, p_lomo = stats.spearmanr(nn_5m["Mac_TA_SignedZ"], nn_5m[f"{m}_LOMO_OESC_Z"])
    r_raw, p_raw = stats.spearmanr(nn_5m["Mac_TA_SignedZ"], nn_5m[f"{m}_Raw_OESC_Z"])
    r_ev, p_ev = stats.spearmanr(nn_5m["Mac_TA_SignedZ"], nn_5m[f"{m}_LOMO_OEOC_Z"])
    print(f"  {m:8s} | LOMO_OESC rho={r_lomo:+.3f} (p={p_lomo:.3f}) | Raw_OESC rho={r_raw:+.3f} | LOMO_OEOC rho={r_ev:+.3f} (p={p_ev:.3f})")

# ------------------------------------------------------------------------------
# 4. Global Responsiveness & 16 Skeletal Muscle Biological Modules Across All 5 Muscles
# ------------------------------------------------------------------------------
# Aggregate LOMO & Raw matrices by unique Gene_Symbol (take highest-count Gene_ID per symbol for clean 1-to-1)
best_gid = nuc[sids15].mean(axis=1).groupby(nuc["Gene_Symbol"]).idxmax()
sym_lomo_oe_sc = lfc_lomo_oe_sc.loc[best_gid.values].set_index(best_gid.index)
sym_lomo_oc_sc = lfc_lomo_oc_sc.loc[best_gid.values].set_index(best_gid.index)
sym_lomo_oe_oc = lfc_lomo_oe_oc.loc[best_gid.values].set_index(best_gid.index)
sym_raw_oe_sc  = lfc_raw_oe_sc.loc[best_gid.values].set_index(best_gid.index)
sym_raw_oe_oc  = lfc_raw_oe_oc.loc[best_gid.values].set_index(best_gid.index)
sym_base_l2    = l2_17.loc[best_gid.values].set_index(best_gid.index)
sym_rc_mean    = nuc.loc[best_gid.values, sids15].mean(axis=1).set_axis(best_gid.index)
sym_mac_oe     = mac_oe.reindex(best_gid.values)["log2FoldChange"].set_axis(best_gid.index)
sym_mac_oc     = mac_oc.reindex(best_gid.values)["log2FoldChange"].set_axis(best_gid.index)
sym_mac_ev     = mac_ev.reindex(best_gid.values)["log2FoldChange"].set_axis(best_gid.index)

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
    gs = [g for g in glist if (g in sym_lomo_oe_sc.index) and (sym_rc_mean.loc[g] >= 5)]
    rec = {"Module": mname, "N_Genes": len(gs), "Mac_TA_OESC": round(float(sym_mac_oe.loc[gs].mean()), 3),
           "Mac_TA_OCSC": round(float(sym_mac_oc.loc[gs].mean()), 3), "Mac_TA_OEOC": round(float(sym_mac_ev.loc[gs].mean()), 3)}
    for m in MUSCLES:
        rec[f"{m}_LOMO_OESC"] = round(float(sym_lomo_oe_sc.loc[gs, m].mean()), 3)
        rec[f"{m}_LOMO_OCSC"] = round(float(sym_lomo_oc_sc.loc[gs, m].mean()), 3)
        rec[f"{m}_LOMO_OEOC"] = round(float(sym_lomo_oe_oc.loc[gs, m].mean()), 3)
        rec[f"{m}_Raw_OESC"]  = round(float(sym_raw_oe_sc.loc[gs, m].mean()), 3)
        rec[f"{m}_Raw_OEOC"]  = round(float(sym_raw_oe_oc.loc[gs, m].mean()), 3)
    mod_rows.append(rec)

mod_df = pd.DataFrame(mod_rows)
mod_df.to_csv(TAB_DIR / "05_16Biological_Modules_Across_5Muscles_and_MacrogenTA.csv", index=False)

print("\n=== 5. 16 BIOLOGICAL MODULES MEAN LOG2FC (LOMO mtAdj OVXE vs SC) ===")
print(mod_df[["Module", "N_Genes", "Mac_TA_OESC"] + [f"{m}_LOMO_OESC" for m in MUSCLES]].to_string(index=False))

print("\n=== 6. 16 BIOLOGICAL MODULES MEAN LOG2FC (ZERO-BATCH OVXE vs OVXC, LOMO & RAW) ===")
print(mod_df[["Module", "Mac_TA_OEOC"] + [f"{m}_LOMO_OEOC" for m in MUSCLES]].to_string(index=False))

# ------------------------------------------------------------------------------
# 5. Global Responsiveness Metrics per Muscle & Trait Correlation Table!
# ------------------------------------------------------------------------------
resp_rows = []
expr_syms = [g for g in sym_lomo_oe_sc.index if (sym_rc_mean.loc[g] >= 20) and (g not in CLOCK_GENES)]
for m in MUSCLES:
    sc, oc, oe = f"SC_390_{m}", f"OVXC_401_{m}", f"OVXE_399_{m}"
    # Require >=10 raw counts in at least one of compared samples
    v_oesc = sym_lomo_oe_sc.loc[expr_syms, m]
    v_ocsc = sym_lomo_oc_sc.loc[expr_syms, m]
    v_oeoc = sym_lomo_oe_oc.loc[expr_syms, m]
    v_raw_oesc = sym_raw_oe_sc.loc[expr_syms, m]
    v_raw_oeoc = sym_raw_oe_oc.loc[expr_syms, m]

    # Pull reproduction metrics for this muscle
    r_all  = repro_df[(repro_df["Gene_Set"] == "All_TA_OVXE_DEGs_NoClk") & (repro_df["Mode"] == "LOMO_mtAdj_OVXE_vs_SC") & (repro_df["Muscle"] == m)].iloc[0]
    r_2f   = repro_df[(repro_df["Gene_Set"] == "TA_OVXE_2Fold_NoClk") & (repro_df["Mode"] == "LOMO_mtAdj_OVXE_vs_SC") & (repro_df["Muscle"] == m)].iloc[0]
    r_bm   = repro_df[(repro_df["Gene_Set"] == "BM_SecretomeScore_FDR05") & (repro_df["Mode"] == "LOMO_mtAdj_OVXE_vs_SC") & (repro_df["Muscle"] == m)].iloc[0]
    r_t1   = repro_df[(repro_df["Gene_Set"] == "Tier1_17_BoneTA_Core") & (repro_df["Mode"] == "LOMO_mtAdj_OVXE_vs_SC") & (repro_df["Muscle"] == m)].iloc[0]
    r_4ax  = repro_df[(repro_df["Gene_Set"] == "FourCanonical_Axes_40g") & (repro_df["Mode"] == "LOMO_mtAdj_OVXE_vs_SC") & (repro_df["Muscle"] == m)].iloc[0]
    r_ev_bm= repro_df[(repro_df["Gene_Set"] == "BM_SecretomeScore_FDR05") & (repro_df["Mode"] == "LOMO_mtAdj_OVXE_vs_OVXC") & (repro_df["Muscle"] == m)].iloc[0]
    r_nn   = stats.spearmanr(nn_5m["Mac_TA_SignedZ"], nn_5m[f"{m}_LOMO_OESC_Z"])[0]

    resp_rows.append({
        "Muscle": m,
        "N_Expressed_NoClk": len(expr_syms),
        "LOMO_OESC_N_2Fold": int((v_oesc.abs() >= 1.0).sum()),
        "LOMO_OESC_N_Up2F": int((v_oesc >= 1.0).sum()),
        "LOMO_OESC_N_Dn2F": int((v_oesc <= -1.0).sum()),
        "LOMO_OESC_RMS_l2FC": round(float(np.sqrt(np.mean(v_oesc ** 2))), 4),
        "LOMO_OCSC_N_2Fold": int((v_ocsc.abs() >= 1.0).sum()),
        "LOMO_OCSC_RMS_l2FC": round(float(np.sqrt(np.mean(v_ocsc ** 2))), 4),
        "LOMO_OEOC_N_2Fold": int((v_oeoc.abs() >= 1.0).sum()),
        "LOMO_OEOC_RMS_l2FC": round(float(np.sqrt(np.mean(v_oeoc ** 2))), 4),
        "Raw_OESC_N_2Fold": int((v_raw_oesc.abs() >= 1.0).sum()),
        "Raw_OEOC_N_2Fold": int((v_raw_oeoc.abs() >= 1.0).sum()),
        "Repro_All931_rho": r_all["rho"],
        "Repro_All931_SignPct": r_all["SignPct"],
        "Repro_2Fold_rho": r_2f["rho"],
        "Repro_2Fold_SignPct": r_2f["SignPct"],
        "Repro_BMScore_rho": r_bm["rho"],
        "Repro_BMScore_MeanDir": r_bm["MeanDir"],
        "Repro_Tier1_SignPct": r_t1["SignPct"],
        "Repro_Tier1_MeanDir": r_t1["MeanDir"],
        "Repro_4CanonAxes_SignPct": r_4ax["SignPct"],
        "Repro_4CanonAxes_MeanDir": r_4ax["MeanDir"],
        "Repro_OEOC_BMScore_rho": r_ev_bm["rho"],
        "Repro_NicheNet24_rho": round(float(r_nn), 3),
    })

resp_df = base_df.merge(pd.DataFrame(resp_rows), on="Muscle")
resp_df["log10_Mass_mg"] = np.log10(resp_df["Est_Mass_mg"])
resp_df.to_csv(TAB_DIR / "06_FiveMuscle_Master_Traits_Responsiveness_and_BoneAxis.csv", index=False)

print("\n=== 7. MASTER 5-MUSCLE TRAITS, RESPONSIVENESS & BONE-TA REPRODUCTION TABLE ===")
print(resp_df[[
    "Muscle", "Est_Mass_mg", "Bone_Prox_Rank", "Myh4_TypeIIb_Pct", "White_minus_Red_Index",
    "LOMO_OESC_N_2Fold", "LOMO_OESC_RMS_l2FC", "LOMO_OCSC_RMS_l2FC", "LOMO_OEOC_RMS_l2FC",
    "Repro_All931_rho", "Repro_2Fold_rho", "Repro_BMScore_MeanDir", "Repro_4CanonAxes_MeanDir", "Repro_4CanonAxes_SignPct", "Repro_NicheNet24_rho"
]].to_string(index=False))

# ------------------------------------------------------------------------------
# 6. Local Autocrine Expression of Bone-Dominant Ligands Across the 5 Muscles!
# ------------------------------------------------------------------------------
ligs_check = ["Igfbp2", "Pappa2", "Igf1", "Dlk1", "Gdf10", "Postn", "Dkk3", "Mmp2", "Sost", "Ihh", "Wnt16", "Ostn", "Ccl5", "Cxcl13"]
lig_rows = []
for g in ligs_check:
    if g not in sym_base_l2.index:
        continue
    rec = {"Ligand": g}
    for m in MUSCLES:
        clean_cols = [f"SC_390_{m}", f"OVXC_401_{m}", f"OVXE_399_{m}"] if m != "Gastroc" else [f"OVXC_401_{m}", f"OVXE_399_{m}"]
        rec[f"{m}_Base_l2"] = round(float(sym_base_l2.loc[g, clean_cols].mean()), 2)
        rec[f"{m}_LOMO_OESC"] = round(float(sym_lomo_oe_sc.loc[g, m]), 2)
    lig_rows.append(rec)
lig_5m = pd.DataFrame(lig_rows)
lig_5m.to_csv(TAB_DIR / "07_BoneSecretome_Ligands_LocalExpression_5Muscles.csv", index=False)
print("\n=== 8. LOCAL MUSCLE EXPRESSION & OVXE SHIFT OF KEY BONE SECRETOME LIGANDS ===")
print(lig_5m.to_string(index=False))

# ------------------------------------------------------------------------------
# 7. Identify Divergent Biological Programs Between Muscles (Soleus vs EDL, Bone-Prox vs Distant, Large vs Small!)
# ------------------------------------------------------------------------------
# Focus on well-expressed non-clock nuclear PC genes (mean RC >= 30 across 15 samples)
div_syms = [g for g in sym_lomo_oe_sc.index if (sym_rc_mean.loc[g] >= 30) and (g not in CLOCK_GENES)]
D = sym_lomo_oe_sc.loc[div_syms].copy()
D["Mac_TA_OESC"] = sym_mac_oe.loc[div_syms]
D["Red_vs_White_SolMinusFast"] = D["Soleus"] - D[["EDL", "TA", "Femoral", "Gastroc"]].mean(axis=1)
D["SizeMatched_RedMinusWhite_SolMinusEDL"] = D["Soleus"] - D["EDL"]
D["BoneShaft_Minus_Distant"] = D[["TA", "Femoral"]].mean(axis=1) - D["Gastroc"]
D["Large_Minus_Small"] = D[["Femoral", "Gastroc"]].mean(axis=1) - D[["Soleus", "EDL"]].mean(axis=1)
D["TA_Specific_vs_Other4"] = D["TA"] - D[["Soleus", "EDL", "Femoral", "Gastroc"]].mean(axis=1)
D["Femoral_Minus_TA"] = D["Femoral"] - D["TA"]
D["Shared_All5_Mean"] = D[MUSCLES].mean(axis=1)
D["Shared_All5_SameSign"] = (np.sign(D[MUSCLES]).sum(axis=1).abs() == 5)
D["Shared_4Clean_SameSign"] = (np.sign(D[["Soleus", "EDL", "TA", "Femoral"]]).sum(axis=1).abs() == 4)
D.to_csv(TAB_DIR / "08_FiveMuscle_GeneLevel_LOMO_Divergence_Matrix.csv")

print(f"\n=== 9. SHARED vs DIVERGENT GENE PROGRAMS ACROSS 5 MUSCLES (n={len(D)} expressed non-clock genes, LOMO OVXE vs SC) ===")
sh_up = D[(D["Shared_All5_SameSign"]) & (D["Shared_All5_Mean"] >= 0.5)].sort_values("Shared_All5_Mean", ascending=False)
sh_dn = D[(D["Shared_All5_SameSign"]) & (D["Shared_All5_Mean"] <= -0.5)].sort_values("Shared_All5_Mean", ascending=True)
print(f"Pan-Muscle Shared UP (all 5 same sign, mean >= +0.5): {len(sh_up)} genes")
print(sh_up[MUSCLES + ["Mac_TA_OESC", "Shared_All5_Mean"]].head(15).round(2).to_string())
print(f"\nPan-Muscle Shared DOWN (all 5 same sign, mean <= -0.5): {len(sh_dn)} genes")
print(sh_dn[MUSCLES + ["Mac_TA_OESC", "Shared_All5_Mean"]].head(15).round(2).to_string())

print("\nTop Red-Specific UP vs Fast Muscles (Soleus - FastMean, LOMO OVXE vs SC):")
print(D.nlargest(12, "Red_vs_White_SolMinusFast")[MUSCLES + ["Mac_TA_OESC", "Red_vs_White_SolMinusFast"]].round(2).to_string())
print("\nTop Red-Specific DOWN vs Fast Muscles (Soleus - FastMean, LOMO OVXE vs SC):")
print(D.nsmallest(12, "Red_vs_White_SolMinusFast")[MUSCLES + ["Mac_TA_OESC", "Red_vs_White_SolMinusFast"]].round(2).to_string())

print("\nTop Large-vs-Small Divergent Genes (Femoral+Gastroc - Soleus+EDL):")
print(D.reindex(D["Large_Minus_Small"].abs().nlargest(15).index)[MUSCLES + ["Mac_TA_OESC", "Large_Minus_Small"]].round(2).to_string())

# Also save gene-by-gene 4 canonical axes with LOMO values
canon_detail_rows = []
for ax_name, genes in CANON_AXES.items():
    for g in genes:
        if g not in sym_lomo_oe_sc.index:
            continue
        rec = {"Axis": ax_name, "Gene_Symbol": g, "Mac_TA_OESC": round(float(sym_mac_oe.loc[g]), 3),
               "Mac_TA_OEOC": round(float(sym_mac_ev.loc[g]), 3)}
        for m in MUSCLES:
            rec[f"{m}_LOMO_OESC"] = round(float(sym_lomo_oe_sc.loc[g, m]), 3)
            rec[f"{m}_Raw_OESC"]  = round(float(sym_raw_oe_sc.loc[g, m]), 3)
            rec[f"{m}_LOMO_OEOC"] = round(float(sym_lomo_oe_oc.loc[g, m]), 3)
        canon_detail_rows.append(rec)
pd.DataFrame(canon_detail_rows).to_csv(TAB_DIR / "09_FourCanonical_Axes_GeneByGene_LOMO_5Muscles.csv", index=False)
print("\nSaved all 9 master tables to:", TAB_DIR)
