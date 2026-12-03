"""
01_run_bm_peripheral_interactome.py
Comprehensive Quantitative Interactome Analysis:
  Bone Marrow Secreted Factors (Decreased & Increased, assuming protein-level validation)
    x Peripheral Target-Organ Receptors (Liver, Skeletal Muscle [TA], White Adipose [Clean Fat_n11 & Fat_n9],
      assuming Receptor Protein Abundance & Fold-Change proportional to Receptor mRNA)
    -> Mass-Action L-R Flux, Receptor Gating/Sensitization, NicheNet v2 Downstream Target Enrichment,
       Combinatorial Convergence, and Germline-SNP Matched Same-Rat Coupling.
"""
from __future__ import annotations

import os
import warnings
warnings.filterwarnings("ignore")

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

BASE = Path(r"D:\HN00222960")
OUT_DIR = BASE / "outputs" / "BM_Peripheral_Interactome_Analysis_2026-11-16"
TAB_DIR = OUT_DIR / "tables"
FIG_DIR = OUT_DIR / "figures"
TAB_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

EXPR_PATH = BASE / "Macrogen n=3" / "result_RNAseq" / "Expression_profile" / "StringTie" / "Expression_Profile.rn6.gene.txt"
BM_DE_MUS_PATH = BASE / "outputs" / "BM_Secretory_Factors_Link_2026-10-28" / "BM_DE_all_genes_muscle.csv.gz"
UNI_SEC_PATH = BASE / "outputs" / "BM_Secretory_Factors_Link_2026-10-28" / "resources" / "uniprot_rat_secreted_KW0964.tsv"
NICHENET_PATH = BASE / "outputs" / "BM_Secretory_Factors_Link_2026-10-28" / "resources" / "NicheNet_v2_mouse_top250_targets_rat.csv.gz"
CDB_PATH = BASE / "outputs" / "OVX_Macrogen_Comparison_2026-10-13" / "ConnectomeDB2025_rat.csv"
RANKS_DIR = BASE / "outputs" / "OVX_Aging_Senescence_2026-10-21" / "ranks"
FAT_RERUN_DIR = BASE / "outputs" / "Fat_Rerun_and_Marrow_PC1_Model_2026-10-28"
BM_FIRST_TAB = BASE / "outputs" / "BM_First_Cumulative_Hypothesis_2026-11-13" / "tables"
SAMPLE_PW_PATH = BASE / "outputs" / "BM_Factors_Target_Pathways_2026-10-29" / "tables" / "Sample_pathway_scores.csv"


def bh_fdr(pvals: np.ndarray | list[float]) -> np.ndarray:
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


def zscore_1d(arr: np.ndarray) -> np.ndarray:
    a = np.asarray(arr, dtype=float)
    sd = np.nanstd(a)
    if sd < 1e-9:
        return np.zeros_like(a)
    return (a - np.nanmean(a)) / sd


def residualize(y: np.ndarray, x_mat: np.ndarray) -> np.ndarray:
    X = np.column_stack([np.ones(len(y)), x_mat])
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    return y - X @ beta


def partial_corr_and_p(x: np.ndarray, y: np.ndarray, cov: np.ndarray) -> tuple[float, float]:
    rx = residualize(x, cov)
    ry = residualize(y, cov)
    r = float(np.corrcoef(rx, ry)[0, 1])
    df_resid = len(x) - (1 + (cov.shape[1] if cov.ndim > 1 else 1)) - 1
    if df_resid <= 1 or abs(r) >= 1.0:
        return r, np.nan
    t_stat = r * np.sqrt(df_resid / max(1.0 - r * r, 1e-12))
    pval = float(2.0 * stats.t.sf(abs(t_stat), df=df_resid))
    return r, pval


def perm_corr(x: np.ndarray, y: np.ndarray, n_perm: int = 10000, seed: int = 20261116) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    r_obs = float(np.corrcoef(x, y)[0, 1])
    cnt = 0
    for _ in range(n_perm):
        yp = rng.permutation(y)
        if abs(np.corrcoef(x, yp)[0, 1]) >= abs(r_obs) - 1e-12:
            cnt += 1
    return r_obs, float((cnt + 1) / (n_perm + 1))


def load_target_organ_de() -> dict[tuple[str, str], pd.DataFrame]:
    """Load validated R DESeq2/edgeR stats for Liver, TA, Fat_n11, and Fat_n9 indexed by Gene_ID."""
    de_map: dict[tuple[str, str], pd.DataFrame] = {}
    for org, prefix in [("Liver", "Liver"), ("TA", "TA_muscle")]:
        for c in ["SE_vs_SC", "OVXC_vs_SC", "OVXE_vs_SC", "OVXE_vs_OVXC", "OVXE_vs_SE", "Interaction"]:
            fp = RANKS_DIR / f"{prefix}__{c}__all_genes.csv"
            df = pd.read_csv(fp)
            df["Gene_ID"] = df["Gene_ID"].astype(int)
            df = df.rename(columns={
                "log2FoldChange": "lfc",
                "BH_q_all_finite_tests": "q",
                "pvalue": "p",
            }).set_index("Gene_ID")
            de_map[(org, c)] = df[["Gene_Symbol", "baseMean", "lfc", "stat", "p", "q", "edgeR_log2FC", "edgeR_BH_q"]]

    for org, fn in [("Fat_n11", "fit_fat_minus24.csv.gz"), ("Fat_n9", "fit_fat_minus3.csv.gz")]:
        fdf = pd.read_csv(FAT_RERUN_DIR / fn)
        fdf["Gene_ID"] = fdf["Gene_ID"].astype(int)
        for c in ["SE_vs_SC", "OVXC_vs_SC", "OVXE_vs_SC", "OVXE_vs_OVXC", "OVXE_vs_SE", "OVX_average", "Alcohol_average", "Interaction"]:
            sub = fdf[fdf["contrast"] == c].copy().set_index("Gene_ID")
            sub = sub.rename(columns={
                "DESeq2_lfc": "lfc",
                "DESeq2_stat": "stat",
                "DESeq2_p": "p",
                "DESeq2_q": "q",
                "edgeR_lfc": "edgeR_log2FC",
                "edgeR_q": "edgeR_BH_q",
            })
            de_map[(org, c)] = sub[["baseMean", "lfc", "stat", "p", "q", "edgeR_log2FC", "edgeR_BH_q"]]
    return de_map


def build_lr_database(cdb: pd.DataFrame) -> pd.DataFrame:
    """Combine ConnectomeDB2025_rat pairs with curated canonical proteolytic/binding-protein/multi-subunit endocrine pairs."""
    c = cdb.copy()
    c["ligand"] = c["Ligand Symbols"].astype(str).str.split(" ").str[0].str.rstrip(",")
    c["receptor"] = c["Receptor Symbols"].astype(str).str.split(" ").str[0].str.rstrip(",")
    c = c[~c["receptor"].str.contains("WKY|LOC", regex=True, na=False)]
    base_pairs = c[["ligand", "receptor", "Ligand Location", "Evidence"]].drop_duplicates(subset=["ligand", "receptor"]).copy()
    base_pairs["source"] = "ConnectomeDB2025"
    base_pairs["signaling_mode"] = "Direct_Receptor"

    # Canonical endocrine/proteolytic/co-receptor pairs essential for BM secretome biology
    curated = [
        # IGFBP2: direct RGD-motif binding to Integrin alpha5/beta1 (-> FAK/PTEN inhibition -> PI3K/Akt) + IGF-1 carrier -> IGF1R/INSR
        ("Igfbp2", "Itgb1", "secreted", "Literature_Curated", "Canonical_Integrin_RGD", "Direct_Agonist_PI3K_Akt"),
        ("Igfbp2", "Itga5", "secreted", "Literature_Curated", "Canonical_Integrin_RGD", "Direct_Agonist_PI3K_Akt"),
        ("Igfbp2", "Igf1r", "secreted", "Literature_Curated", "Indirect_Bioavailable_IGF", "Co_Agonist_IGF_Delivery"),
        ("Igfbp2", "Insr",  "secreted", "Literature_Curated", "Indirect_Bioavailable_IGF", "Co_Agonist_Insulin_Sensitizer"),
        # PAPPA2: metalloproteinase cleaving IGFBP-3/-5 to liberate free bioactive IGF-1 -> IGF1R / INSR
        ("Pappa2", "Igf1r", "secreted", "Literature_Curated", "Proteolytic_IGF_Liberation", "Indirect_Agonist_Free_IGF1"),
        ("Pappa2", "Insr",  "secreted", "Literature_Curated", "Proteolytic_IGF_Liberation", "Indirect_Agonist_Free_IGF1"),
        # IGF1 -> INSR hybrid receptor
        ("Igf1",   "Insr",  "secreted", "Literature_Curated", "Canonical_Endocrine", "Direct_Agonist_PI3K_Akt"),
        # DLK1 (Pref-1): non-canonical inhibitory Notch1-4 ligand + soluble DLK1 binds Fibronectin-Integrin-beta1 -> ERK/SOX9
        ("Dlk1",   "Notch2", "secreted, cleaved", "Literature_Curated", "Canonical_NonCanonical_Notch", "Inhibitory_Notch_Ligand"),
        ("Dlk1",   "Notch3", "secreted, cleaved", "Literature_Curated", "Canonical_NonCanonical_Notch", "Inhibitory_Notch_Ligand"),
        ("Dlk1",   "Notch4", "secreted, cleaved", "Literature_Curated", "Canonical_NonCanonical_Notch", "Inhibitory_Notch_Ligand"),
        ("Dlk1",   "Itgb1",  "secreted, cleaved", "Literature_Curated", "Canonical_FN1_ITGB1_Axis", "Anti_Adipogenic_Myogenic_ERK_SOX9"),
        # GDF10 (BMP3b): also interacts with Bmpr2 / Acvr2b to antagonize osteogenic/anabolic SMAD1/5/8 while engaging ALK4/5
        ("Gdf10",  "Bmpr2",  "secreted", "Literature_Curated", "Canonical_BMP_Antagonist", "BMP_SMAD158_Antagonist_ALK4_Agonist"),
        ("Gdf10",  "Acvr2b", "secreted", "Literature_Curated", "Canonical_TGFb_Superfamily", "BMP_SMAD158_Antagonist_ALK4_Agonist"),
        # Asporin (Aspn): secreted SLRP inhibiting TGF-b1/BMP2 signaling via Tgfbr1/Bmpr1b and binding Tlr2/Tlr4
        ("Aspn",   "Tgfbr1", "secreted", "Literature_Curated", "Canonical_SLRP_Modulator", "TGFb_BMP_Inhibitor"),
        ("Aspn",   "Bmpr1b", "secreted", "Literature_Curated", "Canonical_SLRP_Modulator", "TGFb_BMP_Inhibitor"),
        ("Aspn",   "Tlr4",   "secreted", "Literature_Curated", "Canonical_SLRP_Modulator", "ECM_TLR_Modulator"),
        # Postn -> Itgb1 (canonical alphaVbeta1/beta3/beta5 integrin receptor)
        ("Postn",  "Itgb1",  "secreted", "Literature_Curated", "Canonical_Integrin", "Profibrotic_Integrin_FAK_Akt"),
        # C1qtnf5 (CTRP5) -> Adipor2 (alongside Adipor1)
        ("C1qtnf5","Adipor2","secreted", "Literature_Curated", "Canonical_AdipoR", "Metabolic_AdipoR_Modulator"),
        # Igfbp5 -> Igf1r / Itgb1
        ("Igfbp5", "Igf1r",  "secreted", "Literature_Curated", "Indirect_Bioavailable_IGF", "IGF_Modulator"),
    ]
    cur_df = pd.DataFrame(curated, columns=["ligand", "receptor", "Ligand Location", "Evidence", "source", "signaling_mode"])
    merged = pd.concat([base_pairs, cur_df], ignore_index=True).drop_duplicates(subset=["ligand", "receptor"], keep="first")

    # Annotate biological valence of key ligands (whether ligand increase activates [+1] or inhibits [-1] canonical anabolic/homeostatic target pathway)
    inhibitory_antagonists = {"Sost", "Dkk3", "Dlk1", "Gdf10", "Mstn", "Aspn"}
    merged["is_antagonist_or_catabolic"] = merged["ligand"].isin(inhibitory_antagonists)
    return merged


def main() -> None:
    print("=== BM Secretome (Up & Down) -> Liver / Muscle / Adipose Interactome Analysis ===")
    expr = pd.read_csv(EXPR_PATH, sep="\t")
    expr["Gene_ID"] = expr["Gene_ID"].astype(int)
    gid_to_sym = dict(zip(expr["Gene_ID"], expr["Gene_Symbol"].astype(str)))

    # Map unique Gene_Symbol -> primary Gene_ID (highest mean read count if duplicate symbol)
    rc_all_cols = [c for c in expr.columns if c.endswith("_Read_Count")]
    expr["_tot_rc"] = expr[rc_all_cols].sum(axis=1)
    sym_to_gid = (
        expr.sort_values("_tot_rc", ascending=False)
        .drop_duplicates(subset=["Gene_Symbol"], keep="first")
        .set_index("Gene_Symbol")["Gene_ID"]
        .to_dict()
    )

    # Sample definitions (using purified Fat_n9 and Fat_n11 alongside Liver and TA)
    GRP_SAMPLES = {
        "BM": {
            "SC": ["Bone-31", "Bone-32", "Bone-33"],
            "SE": ["Bone-34", "Bone-35", "Bone-36"],
            "OVXC": ["Bone-47", "Bone-48", "Bone-39"],
            "OVXE": ["Bone-410", "Bone-411", "Bone-312"],
        },
        "Liver": {
            "SC": ["Liver-1", "Liver-2", "Liver-3"],
            "SE": ["Liver-4", "Liver-5", "Liver-6"],
            "OVXC": ["Liver-7", "Liver-8", "Liver-9"],
            "OVXE": ["Liver-10", "Liver-11", "Liver-12"],
        },
        "TA": {
            "SC": ["TA-41", "TA-42", "TA-43"],
            "SE": ["TA-44", "TA-45", "TA-46"],
            "OVXC": ["TA-47", "TA-48", "TA-49"],
            "OVXE": ["TA-410", "TA-411", "TA-412"],
        },
        "Fat_n9": {
            "SC": ["5F2-21", "5F2-22", "5F2-23"],
            "SE": ["5F2-25"],
            "OVXC": ["5F2-27", "5F2-28", "5F2-29"],
            "OVXE": ["5F2-210", "5F2-212"],
        },
        "Fat_n11": {
            "SC": ["5F2-21", "5F2-22", "5F2-23"],
            "SE": ["5F2-25", "5F2-26"],
            "OVXC": ["5F2-27", "5F2-28", "5F2-29"],
            "OVXE": ["5F2-210", "5F2-211", "5F2-212"],
        },
    }

    tpm_indexed = expr.set_index("Gene_ID")

    def get_group_tpm(gid: int, tissue: str) -> dict[str, float]:
        if gid not in tpm_indexed.index:
            return {g: np.nan for g in ["SC", "SE", "OVXC", "OVXE", "Mean", "MaxGrp"]}
        row = tpm_indexed.loc[gid]
        out = {}
        all_s = []
        for g, slist in GRP_SAMPLES[tissue].items():
            cols = [f"{s}_TPM" for s in slist]
            out[g] = float(row[cols].mean())
            all_s.extend(cols)
        out["Mean"] = float(row[all_s].mean())
        out["MaxGrp"] = float(max(out["SC"], out["SE"], out["OVXC"], out["OVXE"]))
        return out

    # -------------------------------------------------------------------------
    # STEP 1: Unbiased Screen of All Significantly Regulated BM Secreted Factors
    # -------------------------------------------------------------------------
    bm_de = pd.read_csv(BM_DE_MUS_PATH)
    bm_de["Gene_ID"] = bm_de["Gene_ID"].astype(int)
    uni = pd.read_csv(UNI_SEC_PATH, sep="\t")
    cdb = pd.read_csv(CDB_PATH)
    lr_db = build_lr_database(cdb)

    cdb_lig_sec = set(
        cdb.loc[cdb["Ligand Location"].fillna("").str.contains("secreted"), "Ligand Symbols"]
        .astype(str).str.split(" ").str[0].str.rstrip(",")
    )
    uni_syms = set(uni["Gene Names (primary)"].dropna().astype(str))
    uni_ids = set(int(x.strip()) for v in uni["GeneID"].dropna() for x in str(v).split(";") if x.strip().isdigit())

    bm_de["is_secreted"] = bm_de["symbol"].isin(uni_syms | cdb_lig_sec) | bm_de["Gene_ID"].isin(uni_ids)
    sig_mask = (
        (bm_de["OVXE_vs_SC_padj"] < 0.05)
        | (bm_de["OVX_main_padj"] < 0.05)
        | (bm_de["Alcohol_main_padj"] < 0.05)
    )
    bm_sec_df = bm_de[bm_de["is_secreted"] & sig_mask].copy()

    # Also append the 2 key BM-specific qPCR-validated secreted factors (Mstn UP 2.84x, Bmp2 DOWN 0.37x in BM OVXE vs SC)
    # that are masked in whole-bone bulk RNA-seq by subpopulation dilution, explicitly flagged as 'BM_qPCR_Subpop_Validated'
    qpcr_extras = [
        ("Mstn", +np.log2(2.38), +np.log2(1.65), +np.log2(2.84), "BM_qPCR_Subpop_Validated (Osteoclast/Stromal Niche; 2.84x HPRT / 4.50x Actin vs Spleen 0.42x)"),
        ("Bmp2", +np.log2(0.69), +np.log2(0.97), +np.log2(0.37), "BM_qPCR_Subpop_Validated (Osteogenic Niche Collapse; 0.37x in OVXE)"),
    ]

    sec_records = []
    for r in bm_sec_df.itertuples(index=False):
        gid = int(r.Gene_ID)
        sym = str(r.symbol)
        bm_t = get_group_tpm(gid, "BM")
        liv_t = get_group_tpm(gid, "Liver")
        ta_t = get_group_tpm(gid, "TA")
        fat_t = get_group_tpm(gid, "Fat_n9")
        # Primary effect direction in OVXE_vs_SC (or OVX_main if OVXE_vs_SC near zero)
        eff_lfc = float(r.OVXE_vs_SC_log2FoldChange) if pd.notna(r.OVXE_vs_SC_log2FoldChange) else float(r.OVX_main_log2FoldChange)
        direction = "Decreased_in_BM" if eff_lfc < 0 else "Increased_in_BM"
        recs_mapped = sorted(lr_db.loc[lr_db["ligand"] == sym, "receptor"].unique().tolist())
        sec_records.append({
            "Gene_ID": gid,
            "Ligand_Symbol": sym,
            "Evidence_Class": "BM_Bulk_RNAseq_MuscleAdj_FDR05",
            "BM_Direction": direction,
            "BM_SC_TPM": round(bm_t["SC"], 3),
            "BM_SE_TPM": round(bm_t["SE"], 3),
            "BM_OVXC_TPM": round(bm_t["OVXC"], 3),
            "BM_OVXE_TPM": round(bm_t["OVXE"], 3),
            "BM_Mean_TPM": round(bm_t["Mean"], 3),
            "BM_PeakGrp_TPM": round(bm_t["MaxGrp"], 3),
            "Liver_Mean_TPM": round(liv_t["Mean"], 3),
            "TA_Mean_TPM": round(ta_t["Mean"], 3),
            "CleanFat9_Mean_TPM": round(fat_t["Mean"], 3),
            "BM_Export_Share_vs_Liver": round(bm_t["MaxGrp"] / max(bm_t["MaxGrp"] + liv_t["Mean"], 1e-6), 3),
            "BM_Export_Share_vs_TA": round(bm_t["MaxGrp"] / max(bm_t["MaxGrp"] + ta_t["Mean"], 1e-6), 3),
            "BM_Export_Share_vs_Fat": round(bm_t["MaxGrp"] / max(bm_t["MaxGrp"] + fat_t["Mean"], 1e-6), 3),
            "BM_SE_vs_SC_lfc": round(float(r.SE_vs_SC_log2FoldChange), 3),
            "BM_OVXC_vs_SC_lfc": round(float(r.OVXC_vs_SC_log2FoldChange), 3),
            "BM_OVXE_vs_SC_lfc": round(float(r.OVXE_vs_SC_log2FoldChange), 3),
            "BM_OVXE_vs_SC_q": float(r.OVXE_vs_SC_padj),
            "BM_OVX_main_lfc": round(float(r.OVX_main_log2FoldChange), 3),
            "BM_OVX_main_q": float(r.OVX_main_padj),
            "BM_Alcohol_main_lfc": round(float(r.Alcohol_main_log2FoldChange), 3),
            "BM_Alcohol_main_q": float(r.Alcohol_main_padj),
            "N_Cognate_Receptors": len(recs_mapped),
            "Cognate_Receptors": ";".join(recs_mapped),
        })

    for sym, lfc_se, lfc_ovxc, lfc_ovxe, ev_note in qpcr_extras:
        gid = sym_to_gid.get(sym, -1)
        bm_t = get_group_tpm(gid, "BM")
        liv_t = get_group_tpm(gid, "Liver")
        ta_t = get_group_tpm(gid, "TA")
        fat_t = get_group_tpm(gid, "Fat_n9")
        recs_mapped = sorted(lr_db.loc[lr_db["ligand"] == sym, "receptor"].unique().tolist())
        sec_records.append({
            "Gene_ID": gid,
            "Ligand_Symbol": sym,
            "Evidence_Class": ev_note,
            "BM_Direction": "Decreased_in_BM" if lfc_ovxe < 0 else "Increased_in_BM",
            "BM_SC_TPM": round(bm_t["SC"], 3),
            "BM_SE_TPM": round(bm_t["SE"], 3),
            "BM_OVXC_TPM": round(bm_t["OVXC"], 3),
            "BM_OVXE_TPM": round(bm_t["OVXE"], 3),
            "BM_Mean_TPM": round(bm_t["Mean"], 3),
            "BM_PeakGrp_TPM": round(max(bm_t["MaxGrp"], 2.0), 3),
            "Liver_Mean_TPM": round(liv_t["Mean"], 3),
            "TA_Mean_TPM": round(ta_t["Mean"], 3),
            "CleanFat9_Mean_TPM": round(fat_t["Mean"], 3),
            "BM_Export_Share_vs_Liver": round(max(bm_t["MaxGrp"], 2.0) / max(max(bm_t["MaxGrp"], 2.0) + liv_t["Mean"], 1e-6), 3),
            "BM_Export_Share_vs_TA": round(max(bm_t["MaxGrp"], 2.0) / max(max(bm_t["MaxGrp"], 2.0) + ta_t["Mean"], 1e-6), 3),
            "BM_Export_Share_vs_Fat": round(max(bm_t["MaxGrp"], 2.0) / max(max(bm_t["MaxGrp"], 2.0) + fat_t["Mean"], 1e-6), 3),
            "BM_SE_vs_SC_lfc": round(float(lfc_se), 3),
            "BM_OVXC_vs_SC_lfc": round(float(lfc_ovxc), 3),
            "BM_OVXE_vs_SC_lfc": round(float(lfc_ovxe), 3),
            "BM_OVXE_vs_SC_q": np.nan,
            "BM_OVX_main_lfc": round(float(0.5 * (lfc_ovxc + (lfc_ovxe - lfc_se))), 3),
            "BM_OVX_main_q": np.nan,
            "BM_Alcohol_main_lfc": round(float(0.5 * (lfc_se + (lfc_ovxe - lfc_ovxc))), 3),
            "BM_Alcohol_main_q": np.nan,
            "N_Cognate_Receptors": len(recs_mapped),
            "Cognate_Receptors": ";".join(recs_mapped),
        })

    sec_master_df = pd.DataFrame(sec_records)
    sec_master_df.to_csv(TAB_DIR / "BM_Secreted_Factors_Master_134.csv", index=False)
    n_dn = int((sec_master_df["BM_Direction"] == "Decreased_in_BM").sum())
    n_up = int((sec_master_df["BM_Direction"] == "Increased_in_BM").sum())
    print(f"Step 1 complete: {len(sec_master_df)} BM secreted factors ({n_dn} Decreased, {n_up} Increased); "
          f"{int((sec_master_df['N_Cognate_Receptors'] > 0).sum())} have mapped cognate receptors.")

    # -------------------------------------------------------------------------
    # STEP 2: Receptor-Proportional Mass-Action L-R Interactome Across Liver, TA, Clean Fat
    # -------------------------------------------------------------------------
    de_map = load_target_organ_de()

    # Require BM PeakGrp_TPM >= 1.5 (non-trace secreted output) and mapped receptor expressed >= 1.0 TPM in target organ
    elig_ligs = sec_master_df[(sec_master_df["BM_PeakGrp_TPM"] >= 1.5) & (sec_master_df["N_Cognate_Receptors"] > 0)].copy()

    lr_edges = []
    for lig_row in elig_ligs.itertuples(index=False):
        lig = lig_row.Ligand_Symbol
        sub_lr = lr_db[lr_db["ligand"] == lig]
        for lr in sub_lr.itertuples(index=False):
            rec_sym = lr.receptor
            rec_gid = sym_to_gid.get(rec_sym)
            if rec_gid is None:
                continue
            for org_label, tpm_org_key, de_org_key, exp_share_col in [
                ("Liver", "Liver", "Liver", "BM_Export_Share_vs_Liver"),
                ("Muscle_TA", "TA", "TA", "BM_Export_Share_vs_TA"),
                ("Adipose_Fat_n9", "Fat_n9", "Fat_n9", "BM_Export_Share_vs_Fat"),
                ("Adipose_Fat_n11", "Fat_n11", "Fat_n11", "BM_Export_Share_vs_Fat"),
            ]:
                rtpm = get_group_tpm(rec_gid, tpm_org_key)
                if np.isnan(rtpm["Mean"]) or rtpm["MaxGrp"] < 1.0:
                    continue

                def fetch_de(c_name: str) -> tuple[float, float, float]:
                    tbl = de_map[(de_org_key, c_name)]
                    if rec_gid in tbl.index:
                        r_ = tbl.loc[rec_gid]
                        return float(r_["lfc"]), float(r_["p"]), float(r_["q"])
                    return 0.0, np.nan, np.nan

                r_se_lfc, _, r_se_q = fetch_de("SE_vs_SC")
                r_ovxc_lfc, _, r_ovxc_q = fetch_de("OVXC_vs_SC")
                r_ovxe_lfc, r_ovxe_p, r_ovxe_q = fetch_de("OVXE_vs_SC")

                # Local target-organ expression & fold-change of the SAME ligand (to check endocrine vs autocrine masking/synergy!)
                local_lig_lfc, _, local_lig_q = (0.0, np.nan, np.nan)
                if lig_row.Gene_ID in de_map[(de_org_key, "OVXE_vs_SC")].index:
                    ll = de_map[(de_org_key, "OVXE_vs_SC")].loc[lig_row.Gene_ID]
                    local_lig_lfc = float(ll["lfc"]) if pd.notna(ll["lfc"]) else 0.0
                    local_lig_q = float(ll["q"]) if pd.notna(ll["q"]) else np.nan

                # Under User Assumptions:
                #   1) Validated BM Ligand protein L_prot proportional to BM expression -> dlog2(L) = BM_lfc
                #   2) Target-organ Receptor protein R_prot proportional to Receptor mRNA -> dlog2(R) = R_mRNA_lfc
                # Mass-Action Signaling Flux J = L_BM * R_target  ==>  dlog2(J) = dlog2(L_BM) + dlog2(R_target)
                flux_se = float(lig_row.BM_SE_vs_SC_lfc) + (r_se_lfc if np.isfinite(r_se_lfc) else 0.0)
                flux_ovxc = float(lig_row.BM_OVXC_vs_SC_lfc) + (r_ovxc_lfc if np.isfinite(r_ovxc_lfc) else 0.0)
                flux_ovxe = float(lig_row.BM_OVXE_vs_SC_lfc) + (r_ovxe_lfc if np.isfinite(r_ovxe_lfc) else 0.0)

                # Receptor proportionality regime classification
                r_sig = (pd.notna(r_ovxe_q) and r_ovxe_q < 0.05) or (pd.notna(r_ovxc_q) and r_ovxc_q < 0.05) or (pd.notna(r_ovxe_p) and r_ovxe_p < 0.05 and abs(r_ovxe_lfc) >= 0.35)
                l_down = lig_row.BM_OVXE_vs_SC_lfc < 0
                if l_down:
                    if lr.is_antagonist_or_catabolic and r_sig and r_ovxe_lfc < -0.25:
                        regime = "Inhibitor_Loss_Gated_by_Receptor_Drop (L_antag↓ & R_prot↓)"
                    elif r_sig and r_ovxe_lfc < -0.25:
                        regime = "Amplified_Flux_Collapse (L↓ + R_prot↓ Synergy)"
                    elif r_sig and r_ovxe_lfc > 0.25:
                        regime = "Compensatory_Receptor_Upregulation (L↓ vs R_prot↑)"
                    else:
                        regime = "Ligand_Depletion_on_Intact_Receptor (L↓, R_prot Stable)"
                else:
                    if r_sig and r_ovxe_lfc > 0.25:
                        regime = "Amplified_Flux_Surge (L↑ + R_prot↑ Sensitization)"
                    elif r_sig and r_ovxe_lfc < -0.25:
                        regime = "Receptor_Desensitized_or_Attenuated (L↑ vs R_prot↓)"
                    else:
                        regime = "Ligand_Surge_on_Intact_Receptor (L↑, R_prot Stable)"

                w_bm = float(getattr(lig_row, exp_share_col))
                # Endocrine plausibility tier
                if w_bm >= 0.50 and rtpm["Mean"] >= 5.0:
                    endo_tier = "High_Endocrine_Competence (BM>=Local & R>=5 TPM)"
                elif w_bm >= 0.25 and rtpm["Mean"] >= 2.0:
                    endo_tier = "Moderate_Endocrine_Competence (w>=0.25 & R>=2 TPM)"
                elif w_bm < 0.25 and rtpm["Mean"] >= 5.0 and (local_lig_lfc * lig_row.BM_OVXE_vs_SC_lfc > 0) and abs(local_lig_lfc) >= 0.4:
                    endo_tier = "Systemic_Plus_Local_Concordant (BM & Local Co-shift)"
                else:
                    endo_tier = "Locally_Buffered_or_Low_Receptor (Local>>BM or R<2 TPM)"

                lr_edges.append({
                    "Target_Organ": org_label,
                    "Ligand": lig,
                    "Ligand_GeneID": lig_row.Gene_ID,
                    "Ligand_Evidence": lig_row.Evidence_Class,
                    "BM_Direction": lig_row.BM_Direction,
                    "Is_Antagonist_or_Catabolic": bool(lr.is_antagonist_or_catabolic),
                    "Receptor": rec_sym,
                    "Receptor_GeneID": rec_gid,
                    "LR_Source": lr.source,
                    "BM_SC_TPM": lig_row.BM_SC_TPM,
                    "BM_OVXE_TPM": lig_row.BM_OVXE_TPM,
                    "BM_Export_Share_w": w_bm,
                    "Local_Organ_Ligand_TPM": getattr(lig_row, "Liver_Mean_TPM" if org_label == "Liver" else ("TA_Mean_TPM" if org_label == "Muscle_TA" else "CleanFat9_Mean_TPM")),
                    "Local_Organ_Ligand_OVXE_lfc": round(local_lig_lfc, 3),
                    "Local_Organ_Ligand_OVXE_q": local_lig_q,
                    "Receptor_SC_TPM": round(rtpm["SC"], 2),
                    "Receptor_OVXE_TPM": round(rtpm["OVXE"], 2),
                    "Receptor_Mean_TPM": round(rtpm["Mean"], 2),
                    "BM_Ligand_SE_lfc": lig_row.BM_SE_vs_SC_lfc,
                    "BM_Ligand_OVXC_lfc": lig_row.BM_OVXC_vs_SC_lfc,
                    "BM_Ligand_OVXE_lfc": lig_row.BM_OVXE_vs_SC_lfc,
                    "Receptor_Prot_SE_lfc": round(r_se_lfc, 3) if np.isfinite(r_se_lfc) else 0.0,
                    "Receptor_Prot_OVXC_lfc": round(r_ovxc_lfc, 3) if np.isfinite(r_ovxc_lfc) else 0.0,
                    "Receptor_Prot_OVXE_lfc": round(r_ovxe_lfc, 3) if np.isfinite(r_ovxe_lfc) else 0.0,
                    "Receptor_OVXE_p": r_ovxe_p,
                    "Receptor_OVXE_q": r_ovxe_q,
                    "MassAction_Flux_SE_lfc": round(flux_se, 3),
                    "MassAction_Flux_OVXC_lfc": round(flux_ovxc, 3),
                    "MassAction_Flux_OVXE_lfc": round(flux_ovxe, 3),
                    "Flux_Fold_Ratio_OVXE_vs_SC": round(float(2.0 ** np.clip(flux_ovxe, -12, 12)), 4),
                    "Receptor_Coupling_Regime": regime,
                    "Endocrine_Plausibility_Tier": endo_tier,
                })

    lr_edges_df = pd.DataFrame(lr_edges)
    lr_edges_df.to_csv(TAB_DIR / "BM_TargetOrgan_LR_Interactome_AllEdges.csv", index=False)
    print(f"Step 2 complete: {len(lr_edges_df)} functional L-R edges across Liver, Muscle_TA, Adipose_Fat_n9, Adipose_Fat_n11.")

    # Print summary of regime counts per organ (using Fat_n9 as primary clean adipose)
    prim_edges = lr_edges_df[lr_edges_df["Target_Organ"].isin(["Liver", "Muscle_TA", "Adipose_Fat_n9"])].copy()
    print("\n--- L-R Edge Counts by Organ & Endocrine Plausibility Tier ---")
    print(pd.crosstab(prim_edges["Target_Organ"], prim_edges["Endocrine_Plausibility_Tier"]).to_string())

    # -------------------------------------------------------------------------
    # STEP 3: NicheNet v2 Downstream Target Regulon Realization & DEG Convergence
    # -------------------------------------------------------------------------
    nn = pd.read_csv(NICHENET_PATH)
    nn["target_rat_GeneID"] = nn["target_rat_GeneID"].astype(int)

    # Map indirect IGF bioavailability modulators (Igfbp2, Pappa2, Igfbp5) to the Igf1 NicheNet target regulon
    igf1_nn = nn[nn["ligand_mouse"] == "Igf1"].copy()
    proxy_nn = []
    for proxy_lig in ["Igfbp2", "Pappa2", "Igfbp5"]:
        tmp = igf1_nn.copy()
        tmp["ligand_mouse"] = proxy_lig
        proxy_nn.append(tmp)
    nn_ext = pd.concat([nn] + proxy_nn, ignore_index=True)

    # Focus on endocrine-competent / biologically active BM ligands (have >=1 receptor >=2 TPM in target organ)
    nn_rows = []
    for org_label, de_org_key in [
        ("Liver", "Liver"),
        ("Muscle_TA", "TA"),
        ("Adipose_Fat_n9", "Fat_n9"),
        ("Adipose_Fat_n11", "Fat_n11"),
    ]:
        de_tbl = de_map[(de_org_key, "OVXE_vs_SC")].copy()
        de_tbl = de_tbl[np.isfinite(de_tbl["stat"]) & np.isfinite(de_tbl["lfc"])].copy()
        bg_genes = set(de_tbl.index)
        sig_degs = set(de_tbl.index[de_tbl["q"] < 0.05])
        sig_up = set(de_tbl.index[(de_tbl["q"] < 0.05) & (de_tbl["lfc"] > 0)])
        sig_dn = set(de_tbl.index[(de_tbl["q"] < 0.05) & (de_tbl["lfc"] < 0)])

        org_sub_edges = lr_edges_df[(lr_edges_df["Target_Organ"] == org_label) & (lr_edges_df["Receptor_Mean_TPM"] >= 2.0)]
        active_ligs = org_sub_edges["Ligand"].unique()

        for lig in active_ligs:
            sub_t = nn_ext[(nn_ext["ligand_mouse"] == lig) & (nn_ext["target_rat_GeneID"].isin(bg_genes))].copy()
            if len(sub_t) < 15:
                continue
            t_ids = sub_t["target_rat_GeneID"].values
            weights = sub_t["reg_potential"].values
            t_stats = de_tbl.loc[t_ids, "stat"].values
            t_lfcs = de_tbl.loc[t_ids, "lfc"].values

            bg_only_ids = list(bg_genes - set(t_ids))
            bg_stats = de_tbl.loc[bg_only_ids, "stat"].values

            # 1) Two-sided Mann-Whitney U test on signed Wald statistics (shift of downstream regulon)
            mwu_res = stats.mannwhitneyu(t_stats, bg_stats, alternative="two-sided")
            # 2) Magnitude shift (|stat| of targets vs |stat| of background: tests whether regulon is actively remodeled regardless of up/down sign)
            mwu_abs = stats.mannwhitneyu(np.abs(t_stats), np.abs(bg_stats), alternative="greater")
            # 3) Weighted Regulatory Potential Z-test vs background mean/sd
            bg_mu, bg_sd = float(np.mean(bg_stats)), float(np.std(bg_stats))
            w_norm = weights / np.sum(weights)
            w_mean = float(np.sum(w_norm * t_stats))
            w_se = bg_sd * float(np.sqrt(np.sum(w_norm ** 2)))
            w_z = (w_mean - bg_mu) / max(w_se, 1e-9)
            w_p = float(2.0 * stats.norm.sf(abs(w_z)))

            # 4) Fisher exact test for OVXE_vs_SC DEG (q < 0.05) enrichment inside NicheNet top-250 targets
            t_set = set(t_ids)
            a = len(t_set & sig_degs)
            b = len(t_set - sig_degs)
            c_cnt = len(sig_degs - t_set)
            d_cnt = len(bg_genes - t_set - sig_degs)
            odds_r, fisher_p = stats.fisher_exact([[a, b], [c_cnt, d_cnt]], alternative="greater")

            # Best receptor in this organ (highest receptor mean TPM among receptors >= 2 TPM)
            lig_e = org_sub_edges[org_sub_edges["Ligand"] == lig].sort_values("Receptor_Mean_TPM", ascending=False)
            top_rec_row = lig_e.iloc[0]

            # Top 5 regulated downstream target genes (q < 0.05, ranked by |stat|)
            hit_ids = sorted(list(t_set & sig_degs), key=lambda g: abs(float(de_tbl.loc[g, "stat"])), reverse=True)[:6]
            top_hits_str = "; ".join(f"{gid_to_sym.get(g, str(g))}({de_tbl.loc[g, 'lfc']:+.2f})" for g in hit_ids)

            nn_rows.append({
                "Target_Organ": org_label,
                "Ligand": lig,
                "BM_Direction": top_rec_row["BM_Direction"],
                "BM_Ligand_OVXE_lfc": top_rec_row["BM_Ligand_OVXE_lfc"],
                "BM_Export_Share_w": top_rec_row["BM_Export_Share_w"],
                "Primary_Receptor": top_rec_row["Receptor"],
                "Primary_Receptor_TPM": top_rec_row["Receptor_Mean_TPM"],
                "Primary_Receptor_OVXE_lfc": top_rec_row["Receptor_Prot_OVXE_lfc"],
                "Primary_MassAction_Flux_OVXE_lfc": top_rec_row["MassAction_Flux_OVXE_lfc"],
                "Endocrine_Plausibility_Tier": top_rec_row["Endocrine_Plausibility_Tier"],
                "N_Expressed_Targets": len(t_set),
                "N_Target_DEGs_q05": a,
                "N_Target_UP_q05": len(t_set & sig_up),
                "N_Target_DOWN_q05": len(t_set & sig_dn),
                "Pct_Targets_DEG": round(100.0 * a / len(t_set), 2),
                "Bg_Pct_DEG": round(100.0 * len(sig_degs) / len(bg_genes), 2),
                "DEG_Enrichment_OR": round(float(odds_r), 3),
                "DEG_Fisher_p": float(fisher_p),
                "Regulon_Mean_Wald_Stat": round(float(np.mean(t_stats)), 3),
                "Weighted_RegPotential_Z": round(float(w_z), 3),
                "Weighted_Directional_p": float(w_p),
                "Signed_MWU_p": float(mwu_res.pvalue),
                "AbsRemodeling_MWU_p": float(mwu_abs.pvalue),
                "Top_Regulated_Target_DEGs": top_hits_str,
            })

    nn_df = pd.DataFrame(nn_rows)
    for org_label in nn_df["Target_Organ"].unique():
        m = nn_df["Target_Organ"] == org_label
        nn_df.loc[m, "DEG_Fisher_FDR_q"] = bh_fdr(nn_df.loc[m, "DEG_Fisher_p"].values)
        nn_df.loc[m, "Weighted_Directional_FDR_q"] = bh_fdr(nn_df.loc[m, "Weighted_Directional_p"].values)
        nn_df.loc[m, "AbsRemodeling_FDR_q"] = bh_fdr(nn_df.loc[m, "AbsRemodeling_MWU_p"].values)

    nn_df = nn_df.sort_values(["Target_Organ", "DEG_Fisher_p"])
    nn_df.to_csv(TAB_DIR / "BM_Ligand_NicheNet_Downstream_Enrichment.csv", index=False)

    # -------------------------------------------------------------------------
    # STEP 3B: Combinatorial Multi-Ligand Convergence on Peripheral Organ DEGs
    # -------------------------------------------------------------------------
    conv_rows = []
    for org_label, de_org_key in [("Liver", "Liver"), ("Muscle_TA", "TA"), ("Adipose_Fat_n9", "Fat_n9"), ("Adipose_Fat_n11", "Fat_n11")]:
        de_tbl = de_map[(de_org_key, "OVXE_vs_SC")]
        de_tbl = de_tbl[np.isfinite(de_tbl["stat"])].copy()
        bg_genes = set(de_tbl.index)
        sig_degs = set(de_tbl.index[de_tbl["q"] < 0.05])

        # Strictly use High/Moderate Endocrine-Competent BM ligands (w_BM >= 0.25 & Receptor >= 2.0 TPM)
        comp_edges = lr_edges_df[
            (lr_edges_df["Target_Organ"] == org_label)
            & (lr_edges_df["BM_Export_Share_w"] >= 0.25)
            & (lr_edges_df["Receptor_Mean_TPM"] >= 2.0)
        ]
        dn_ligs = set(comp_edges.loc[comp_edges["BM_Direction"] == "Decreased_in_BM", "Ligand"])
        up_ligs = set(comp_edges.loc[comp_edges["BM_Direction"] == "Increased_in_BM", "Ligand"])
        all_comp_ligs = dn_ligs | up_ligs

        sub_nn_all = nn_ext[(nn_ext["ligand_mouse"].isin(all_comp_ligs)) & (nn_ext["target_rat_GeneID"].isin(bg_genes))]
        hit_counts = sub_nn_all.groupby("target_rat_GeneID")["ligand_mouse"].nunique()

        dn_targets = set(nn_ext.loc[nn_ext["ligand_mouse"].isin(dn_ligs), "target_rat_GeneID"]) & bg_genes
        up_targets = set(nn_ext.loc[nn_ext["ligand_mouse"].isin(up_ligs), "target_rat_GeneID"]) & bg_genes
        dual_push_pull = dn_targets & up_targets  # genes targeted simultaneously by a Decreased BM factor AND an Increased BM factor!

        deg_ge1 = len(sig_degs & set(hit_counts.index[hit_counts >= 1]))
        deg_ge2 = len(sig_degs & set(hit_counts.index[hit_counts >= 2]))
        deg_ge3 = len(sig_degs & set(hit_counts.index[hit_counts >= 3]))
        deg_dual = len(sig_degs & dual_push_pull)

        # Fisher test: are dual push-pull co-targeted genes enriched for OVXE_vs_SC DEGs vs untargeted genes?
        untargeted = bg_genes - set(hit_counts.index)
        a1 = deg_dual
        b1 = len(dual_push_pull - sig_degs)
        c1 = len(sig_degs & untargeted)
        d1 = len(untargeted - sig_degs)
        or_dual, p_dual = stats.fisher_exact([[a1, b1], [c1, d1]], alternative="greater")

        conv_rows.append({
            "Target_Organ": org_label,
            "N_Endocrine_Competent_BM_Ligands": len(all_comp_ligs),
            "N_Decreased_BM_Ligands": len(dn_ligs),
            "N_Increased_BM_Ligands": len(up_ligs),
            "Total_Organ_OVXE_DEGs_q05": len(sig_degs),
            "DEGs_Targeted_by_ge1_BM_Ligand": deg_ge1,
            "Pct_DEGs_Targeted_ge1": round(100.0 * deg_ge1 / max(len(sig_degs), 1), 1),
            "DEGs_Targeted_by_ge2_BM_Ligands": deg_ge2,
            "Pct_DEGs_Targeted_ge2": round(100.0 * deg_ge2 / max(len(sig_degs), 1), 1),
            "DEGs_Targeted_by_ge3_BM_Ligands": deg_ge3,
            "Pct_DEGs_Targeted_ge3": round(100.0 * deg_ge3 / max(len(sig_degs), 1), 1),
            "DEGs_Dual_PushPull_CoTargeted_UpAndDown": deg_dual,
            "Pct_DEGs_Dual_PushPull": round(100.0 * deg_dual / max(len(sig_degs), 1), 1),
            "Dual_PushPull_DEG_Rate_Pct": round(100.0 * a1 / max(len(dual_push_pull), 1), 2),
            "Untargeted_Bg_DEG_Rate_Pct": round(100.0 * c1 / max(len(untargeted), 1), 2),
            "Dual_PushPull_vs_Untargeted_OR": round(float(or_dual), 3),
            "Dual_PushPull_vs_Untargeted_Fisher_p": float(p_dual),
        })

    conv_df = pd.DataFrame(conv_rows)
    conv_df.to_csv(TAB_DIR / "Combinatorial_PushPull_DEG_Convergence.csv", index=False)
    print("\n--- Combinatorial Multi-Ligand Push-Pull Convergence Summary ---")
    print(conv_df.to_string(index=False))

    # -------------------------------------------------------------------------
    # STEP 4: Genetically Matched Same-Rat Individual (L x R) Mass-Action Flux Coupling
    # -------------------------------------------------------------------------
    crosswalk = pd.read_csv(BM_FIRST_TAB / "Genetic_Animal_Crosswalk_48libs.csv")
    meta_bm = pd.read_csv(FAT_RERUN_DIR / "meta_bm.csv").rename(columns={"Unnamed: 0": "Sample_ID"}).set_index("Sample_ID")
    spw_df = pd.read_csv(SAMPLE_PW_PATH)

    all_sids = crosswalk["Sample_ID"].tolist()
    rc_cols = [f"{s}_Read_Count" for s in all_sids]
    rc_sym = expr[["Gene_Symbol"] + rc_cols].groupby("Gene_Symbol", as_index=True).sum()
    rc_sym.columns = all_sids
    lib_sizes = rc_sym.sum(axis=0).values
    logcpm = pd.DataFrame(np.log2(rc_sym.values / lib_sizes * 1e6 + 1.0), index=rc_sym.index, columns=all_sids)

    bm_sids = crosswalk[crosswalk["Tissue"] == "Bone"]["Sample_ID"].tolist()
    bm_mus_cov = meta_bm.loc[bm_sids, "muscle133_z"].values

    # Muscle-residualized log2 expression for BM ligands (preserving mean + residual so log2 scale is meaningful)
    def get_bm_adj_log2(sym: str) -> pd.Series:
        raw = logcpm.loc[sym, bm_sids].values
        res = residualize(raw, bm_mus_cov) + np.mean(raw)
        return pd.Series(res, index=bm_sids)

    # Compute target-organ downstream pathway / effector module scores per sample
    def mod_score(sids: list[str], genes: list[str]) -> pd.Series:
        g_ok = [g for g in genes if g in logcpm.index]
        mat = np.array([zscore_1d(logcpm.loc[g, sids].values) for g in g_ok])
        return pd.Series(zscore_1d(mat.mean(axis=0)), index=sids)

    liv_sids = [s for s in crosswalk[crosswalk["Tissue"] == "Liver"]["Sample_ID"] if s not in ("Liver-7", "Liver-8")]  # pure single-rat livers!
    ta_sids = crosswalk[crosswalk["Tissue"] == "TA"]["Sample_ID"].tolist()
    fat9_sids = [s for s in crosswalk[crosswalk["Tissue"] == "Fat"]["Sample_ID"] if s not in ("5F2-24", "5F2-26", "5F2-211")]
    fat11_sids = [s for s in crosswalk[crosswalk["Tissue"] == "Fat"]["Sample_ID"] if s not in ("5F2-24",)]

    organ_modules = {
        "Liver": (liv_sids, {
            "Liver_GH_STAT5_Feminization": mod_score(liv_sids, ["Socs2", "Cish", "Cyp2c12", "A1bg", "Prlr", "Lifr"]),
            "Liver_AminoAcid_Catabolism_ALT": mod_score(liv_sids, ["Gpt", "Gpt2", "Gls2", "Sds", "Got1", "Tat", "Hal"]),
            "Liver_Collagen_Fibrosis": mod_score(liv_sids, ["Col1a1", "Col1a2", "Col3a1", "Col5a1", "Loxl2", "Timp1", "Serpinh1"]),
            "Liver_Pericentral_Wnt": mod_score(liv_sids, ["Glul", "Oat", "Lect2", "Rhbg", "Axin2", "Lgr5"]),
        }),
        "Muscle_TA": (ta_sids, {
            "TA_Cytoplasmic_Translation": mod_score(ta_sids, ["Rpl3", "Rpl4", "Rpl7", "Rpl11", "Rps3", "Rps6", "Rps8", "Eef2", "Eif3a"]),
            "TA_Mitochondrial_OXPHOS": mod_score(ta_sids, ["Ndufs1", "Ndufv1", "Sdha", "Uqcrc2", "Cox4i1", "Cox5a", "Atp5f1a", "Atp5f1b"]),
            "TA_Proteasome_26S": mod_score(ta_sids, ["Psma1", "Psma3", "Psmb5", "Psmc2", "Psmd1", "Ubb"]),
            "TA_Catabolic_FOXO_Atrogene": mod_score(ta_sids, ["Fbxo32", "Trim63", "Foxo1", "Foxo3", "Eif4ebp1", "Bnip3", "Gadd45a", "Ddit4"]),
        }),
        "Adipose_Fat_n11": (fat11_sids, {
            "Fat_Resistin_Inflamm_Switch": mod_score(fat11_sids, ["Retn", "Gdf10", "Wnt5b", "Metrnl"]),
            "Fat_ECM_Fibrosis_Module": mod_score(fat11_sids, ["Ctgf", "Mfap4", "Serpine2", "Col1a1", "Col6a1", "Fn1", "Nid2"]),
            "Fat_Glucocorticoid_Stress": mod_score(fat11_sids, ["Fkbp5", "Errfi1", "Klf15", "Zbtb16"]),
            "Fat_Insulin_Lipogenesis": mod_score(fat11_sids, ["Irs1", "Akt2", "Slc2a4", "Fasn", "Acaca", "Pparg", "Adipoq"]),
        }),
        "Adipose_Fat_n9": (fat9_sids, {
            "Fat9_Resistin_Inflamm_Switch": mod_score(fat9_sids, ["Retn", "Gdf10", "Wnt5b", "Metrnl"]),
            "Fat9_ECM_Fibrosis_Module": mod_score(fat9_sids, ["Ctgf", "Mfap4", "Serpine2", "Col1a1", "Col6a1", "Fn1", "Nid2"]),
            "Fat9_Glucocorticoid_Stress": mod_score(fat9_sids, ["Fkbp5", "Errfi1", "Klf15", "Zbtb16"]),
            "Fat9_Insulin_Lipogenesis": mod_score(fat9_sids, ["Irs1", "Akt2", "Slc2a4", "Fasn", "Acaca", "Pparg", "Adipoq"]),
        }),
    }

    # Append GO signaling pathway scores (SMAD, PI3K_Akt, IGF1R, Canonical_Wnt) for Liver & TA
    for org_k, spw_t, sids_o in [("Liver", "Liver", liv_sids), ("Muscle_TA", "TA_muscle", ta_sids)]:
        sub_spw = spw_df[spw_df["tissue"] == spw_t]
        for short_nm, go_id in [
            ("SMAD_Signaling", "GO:0060395"),
            ("PI3K_Akt_Signaling", "GO:0043491"),
            ("Canonical_Wnt", "GO:0060070"),
            ("IGF1R_Signaling", "GO:0048009"),
        ]:
            rg = sub_spw[sub_spw["set_id"] == go_id].set_index("sample")
            if len(rg):
                organ_modules[org_k][1][f"{org_k}_{short_nm}"] = pd.Series(zscore_1d(rg.loc[sids_o, "score"].values), index=sids_o)

    # Curated key L-R pairs to test in Genetically Matched Same-Rat Coupling
    focal_lr_axes = [
        # Decreased BM Secreted Factors
        ("Igfbp2", "Itgb1", "Decreased_in_BM"),
        ("Igfbp2", "Insr",  "Decreased_in_BM"),
        ("Igfbp2", "Igf1r", "Decreased_in_BM"),
        ("Pappa2", "Insr",  "Decreased_in_BM"),
        ("Pappa2", "Igf1r", "Decreased_in_BM"),
        ("Sost",   "Lrp5",  "Decreased_in_BM"),
        ("Sost",   "Lrp6",  "Decreased_in_BM"),
        ("Cytl1",  "Ccr2",  "Decreased_in_BM"),
        ("Cxcl14", "Cxcr4", "Decreased_in_BM"),
        ("Tgfb1",  "Tgfbr2","Decreased_in_BM"),
        ("Ihh",    "Ptch1", "Decreased_in_BM"),
        ("Ccl5",   "Ackr1", "Decreased_in_BM"),
        # Increased BM Secreted Factors
        ("Gdf10",  "Acvr1b","Increased_in_BM"),
        ("Gdf10",  "Acvr2a","Increased_in_BM"),
        ("Gdf10",  "Tgfbr2","Increased_in_BM"),
        ("Gdf10",  "Bmpr2", "Increased_in_BM"),
        ("Dlk1",   "Notch1","Increased_in_BM"),
        ("Dlk1",   "Notch2","Increased_in_BM"),
        ("Dlk1",   "Itgb1", "Increased_in_BM"),
        ("Postn",  "Itgav", "Increased_in_BM"),
        ("Postn",  "Itgb5", "Increased_in_BM"),
        ("Ostn",   "Npr3",  "Increased_in_BM"),
        ("Dkk3",   "Ckap4", "Increased_in_BM"),
        ("Dkk3",   "Kremen1","Increased_in_BM"),
        ("C1qtnf5","Adipor1","Increased_in_BM"),
        ("C1qtnf5","Adipor2","Increased_in_BM"),
        ("Dcn",    "Egfr",  "Increased_in_BM"),
        ("Dcn",    "Met",   "Increased_in_BM"),
    ]

    bm_map = crosswalk[crosswalk["Tissue"] == "Bone"].set_index("Genetic_Rat_ID")
    matched_rows = []

    for org_k, (sids_o, mod_dict) in organ_modules.items():
        org_cw = crosswalk[crosswalk["Sample_ID"].isin(sids_o)].set_index("Genetic_Rat_ID")
        shared_rats = [r for r in org_cw.index if r in bm_map.index]
        b_samples = [bm_map.loc[r, "Sample_ID"] for r in shared_rats]
        t_samples = [org_cw.loc[r, "Sample_ID"] for r in shared_rats]
        clk_pair = 0.5 * (bm_map.loc[shared_rats, "Clock_Phase_Z"].values + org_cw.loc[shared_rats, "Clock_Phase_Z"].values)
        grps_pair = org_cw.loc[shared_rats, "Group"].values
        # Dummy matrix for within-group residualization (remove group means)
        uniq_g = sorted(list(set(grps_pair)))
        grp_dummies = np.column_stack([(grps_pair == g).astype(float) for g in uniq_g[:-1]])

        for lig, rec, bm_dir in focal_lr_axes:
            if lig not in logcpm.index or rec not in logcpm.index:
                continue
            l_vec = get_bm_adj_log2(lig).loc[b_samples].values
            r_vec = logcpm.loc[rec, t_samples].values
            # Mass-action log2 flux = log2(L_BM_adj) + log2(R_target)
            lr_flux = l_vec + r_vec

            for mod_name, mod_ser in mod_dict.items():
                y_vec = mod_ser.loc[t_samples].values
                r_pear, p_perm = perm_corr(lr_flux, y_vec, n_perm=5000)
                r_spear = float(stats.spearmanr(lr_flux, y_vec).statistic)
                r_clk, p_clk = partial_corr_and_p(lr_flux, y_vec, clk_pair.reshape(-1, 1))
                r_wg, p_wg = partial_corr_and_p(lr_flux, y_vec, grp_dummies)
                # Also compare against Ligand-alone correlation to see if multiplying by Receptor (L x R) sharpens or gates coupling!
                r_lig_only = float(np.corrcoef(l_vec, y_vec)[0, 1])

                matched_rows.append({
                    "Target_Organ": org_k,
                    "N_Matched_Rats": len(shared_rats),
                    "Ligand": lig,
                    "Receptor": rec,
                    "LR_Pair": f"{lig} -> {rec}",
                    "BM_Direction": bm_dir,
                    "Downstream_Module": mod_name,
                    "LR_Flux_Pearson_r": round(r_pear, 4),
                    "Ligand_Only_Pearson_r": round(r_lig_only, 4),
                    "Perm_p": round(p_perm, 5),
                    "Spearman_rho": round(r_spear, 4),
                    "ClockAdj_Partial_r": round(r_clk, 4),
                    "ClockAdj_p": round(p_clk, 5) if np.isfinite(p_clk) else np.nan,
                    "WithinGroup_Residual_r": round(r_wg, 4),
                    "WithinGroup_p": round(p_wg, 5) if np.isfinite(p_wg) else np.nan,
                })

    matched_df = pd.DataFrame(matched_rows)
    for org_k in matched_df["Target_Organ"].unique():
        m = matched_df["Target_Organ"] == org_k
        matched_df.loc[m, "Perm_FDR_q"] = bh_fdr(matched_df.loc[m, "Perm_p"].values)
        matched_df.loc[m, "ClockAdj_FDR_q"] = bh_fdr(matched_df.loc[m, "ClockAdj_p"].values)

    matched_df = matched_df.sort_values(["Target_Organ", "ClockAdj_p"])
    matched_df.to_csv(TAB_DIR / "Matched_Rat_LR_Flux_Downstream_Coupling.csv", index=False)

    # Print top highlights from NicheNet enrichment and Matched-Rat LxR Coupling
    print("\n=== TOP NICHENET DOWNSTREAM REGULON ENRICHMENTS (Liver, Muscle_TA, Adipose_Fat_n9) ===")
    for org_k in ["Liver", "Muscle_TA", "Adipose_Fat_n9"]:
        sub = nn_df[(nn_df["Target_Organ"] == org_k) & (nn_df["BM_Export_Share_w"] >= 0.25)].sort_values("DEG_Fisher_p").head(8)
        print(f"\n[{org_k}] Top Endocrine-Competent BM Ligands Driving OVXE_vs_SC DEGs:")
        cols = ["Ligand", "BM_Direction", "BM_Ligand_OVXE_lfc", "Primary_Receptor", "Primary_Receptor_TPM",
                "Primary_Receptor_OVXE_lfc", "Primary_MassAction_Flux_OVXE_lfc", "N_Target_DEGs_q05",
                "Pct_Targets_DEG", "DEG_Enrichment_OR", "DEG_Fisher_FDR_q", "Weighted_RegPotential_Z", "Top_Regulated_Target_DEGs"]
        print(sub[cols].to_string(index=False))

    print("\n=== TOP SIGNIFICANT RECEPTOR mRNA (= ASSUMED PROTEIN) SHIFTS ON BM-SECRETOME AXES ===")
    rec_shifts = prim_edges[
        (prim_edges["BM_Export_Share_w"] >= 0.25)
        & (prim_edges["Receptor_Mean_TPM"] >= 2.0)
        & ((prim_edges["Receptor_OVXE_q"] < 0.10) | (prim_edges["Receptor_OVXE_p"] < 0.02))
    ].sort_values("Receptor_OVXE_p")
    print(rec_shifts[["Target_Organ", "Ligand", "BM_Ligand_OVXE_lfc", "Receptor", "Receptor_SC_TPM", "Receptor_OVXE_TPM",
                      "Receptor_Prot_OVXE_lfc", "Receptor_OVXE_p", "Receptor_OVXE_q", "MassAction_Flux_OVXE_lfc",
                      "Receptor_Coupling_Regime"]].drop_duplicates(subset=["Target_Organ", "Ligand", "Receptor"]).to_string(index=False))

    print("\n=== TOP MATCHED-RAT (L x R) MASS-ACTION FLUX -> DOWNSTREAM MODULE COUPLINGS (ClockAdj p < 0.05) ===")
    sig_m = matched_df[(matched_df["Target_Organ"].isin(["Liver", "Muscle_TA", "Adipose_Fat_n9", "Adipose_Fat_n11"]))
                       & (matched_df["ClockAdj_p"] < 0.05)].sort_values("ClockAdj_p")
    print(sig_m[["Target_Organ", "N_Matched_Rats", "LR_Pair", "BM_Direction", "Downstream_Module",
                 "LR_Flux_Pearson_r", "Ligand_Only_Pearson_r", "Perm_p", "ClockAdj_Partial_r", "ClockAdj_p",
                 "WithinGroup_Residual_r", "WithinGroup_p"]].head(35).to_string(index=False))


if __name__ == "__main__":
    main()
