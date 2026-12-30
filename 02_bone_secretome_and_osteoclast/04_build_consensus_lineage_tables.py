"""
04_build_consensus_lineage_tables.py
Harmonizes cell populations across all 5 Rodent Whole-Bone scRNA/snRNA cohorts into
11 canonical Whole-Bone Lineages, computes cross-cohort consensus cellular origins
(Rat-weighted + Mouse high-depth stroma/osteocyte verification, requiring >=5 positive cells
in a cohort to vote so tissue-trimmed cohorts like epiphysis-free GSE325591 don't cast noise votes
on growth-plate genes), and prepares clean plotting matrices for figures4papers publication figures.
"""
from __future__ import annotations

import pickle
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

BASE = Path(r"D:\HN00222960")
OUT_DIR = BASE / "outputs" / "WholeBone_scRNAseq_CellOrigin_2026-11-19"
CACHE = OUT_DIR / "cache"
TAB_DIR = OUT_DIR / "tables"

BROAD_ORDER = [
    "Periosteal / Fibro-Osteoprogenitor",
    "Osteoblast",
    "Osteocyte (Sost+)",
    "Articular / Superficial Chondrocyte",
    "Growth-Plate / Hypertrophic Chondrocyte",
    "CAR / LepR+ BMSC",
    "Vascular Endothelial & Pericyte",
    "Schwann / Glial Niche",
    "Osteoclast & Monocyte/Macrophage",
    "Neutrophil / Granulocyte / Mast",
    "Pro-B / Pre-B & Mature B",
    "T / NK Lymphocyte",
    "Megakaryocyte & Erythroid",
]


def map_to_broad(ct: str) -> str:
    s = str(ct)
    if "Osteocyte (Sost+" in s or "Late Osteoblast / Osteocyte" in s:
        return "Osteocyte (Sost+)"
    if "Periosteal" in s or "Fibro-Stromal" in s or "Subchondral Fibrocartilage" in s:
        return "Periosteal / Fibro-Osteoprogenitor"
    if s.startswith("Osteoblast"):
        return "Osteoblast"
    if "Articular / Superficial" in s:
        return "Articular / Superficial Chondrocyte"
    if "Chondro" in s:
        return "Growth-Plate / Hypertrophic Chondrocyte"
    if "CAR / LepR+" in s:
        return "CAR / LepR+ BMSC"
    if "Endothelial" in s or "Pericyte" in s:
        return "Vascular Endothelial & Pericyte"
    if "Schwann" in s:
        return "Schwann / Glial Niche"
    if "Osteoclast" in s or "Monocyte" in s or "Macrophage" in s or "Plasmacytoid" in s:
        return "Osteoclast & Monocyte/Macrophage"
    if "Neutrophil" in s or "Granulocyte" in s or "GMP" in s or "Mast" in s:
        return "Neutrophil / Granulocyte / Mast"
    if "Pre-B" in s or "B Cell" in s or "Plasma" in s:
        return "Pro-B / Pre-B & Mature B"
    if "T / NK" in s:
        return "T / NK Lymphocyte"
    if "Megakaryocyte" in s or "Erythroid" in s:
        return "Megakaryocyte & Erythroid"
    return "Other"


with open(CACHE / "annotated_5cohorts.pkl", "rb") as f:
    cohorts = pickle.load(f)

for k, ds in cohorts.items():
    ds.obs["broad_lineage"] = ds.obs["cell_type"].map(map_to_broad)

# Save updated pickle with broad_lineage
with open(CACHE / "annotated_5cohorts.pkl", "wb") as f:
    pickle.dump(cohorts, f)

# 1. Build Broad-Lineage Mean Expression & Specificity Matrix for Canonical-33 across:
#    - Integrated RAT Whole-Bone Composite (GSE280407 Whole Femoral Head + GSE343407 H0 Femur + GSE341138 Sham Subchondral [for Osteocyte])
#    - Integrated MOUSE Whole-Bone Composite (GSE128423 Crushed Bone Stroma + GSE325591 Pulverized Bone snRNA [for Osteocyte/Osteoclast/T-NK/B])
c33_mat = pd.read_csv(TAB_DIR / "Canonical33_CellType_ExpressionMatrix_All5Cohorts.csv")
c33_mat["Broad_Lineage"] = c33_mat["Cell_Type"].map(map_to_broad)

c33_sum = pd.read_csv(TAB_DIR / "Canonical33_PerGene_CellOrigin_All5Cohorts.csv")
c33_sum["Primary_Broad"] = c33_sum["Primary_CellType"].map(map_to_broad)

# Compute weighted per-cell linear CP10K across broad lineages within each cohort (max across subclusters of same broad lineage so specialized subtypes aren't diluted)
broad_cohort = (
    c33_mat.groupby(["Cohort", "Species", "Rat_Symbol", "Direction", "Bulk_log2FC", "Broad_Lineage"], as_index=False)
    .agg(
        MaxSubcluster_MeanCP10K=("Mean_CP10K_Linear", "max"),
        MaxSubcluster_Log1pCP10K=("Mean_Log1pCP10K", "max"),
        MaxSubcluster_PctExpr=("Pct_Expressing", "max"),
        Total_Cells_Lineage=("N_Cells", "sum"),
    )
)

# Normalize within each (Cohort, Rat_Symbol) to relative expression [0, 1] for cross-cohort consensus
broad_cohort["Cohort_Gene_Sum"] = broad_cohort.groupby(["Cohort", "Rat_Symbol"])["MaxSubcluster_MeanCP10K"].transform("sum")
broad_cohort["Rel_Share_In_Cohort"] = np.where(
    broad_cohort["Cohort_Gene_Sum"] > 1e-9,
    broad_cohort["MaxSubcluster_MeanCP10K"] / broad_cohort["Cohort_Gene_Sum"],
    0.0,
)

# Attach Total_Pos_Cells from c33_sum so cohorts with <5 positive cells don't distort consensus
pos_lookup = c33_sum.set_index(["Cohort", "Rat_Symbol"])["Total_Pos_Cells"].to_dict()
broad_cohort["Cohort_Total_Pos_Cells"] = [pos_lookup.get((r.Cohort, r.Rat_Symbol), 0) for r in broad_cohort.itertuples()]

broad_cohort.to_csv(TAB_DIR / "Canonical33_BroadLineage_ByCohort.csv", index=False)

# Compute Consensus Origin for each of the 33 Canonical Secretome DEGs
c33_meta = pd.read_csv(TAB_DIR / "Canonical33_Ortholog_Audit.csv").set_index("Ligand_Symbol")
consensus_rows = []
heatmap_rat_rows = []
heatmap_mouse_rows = []

for sym, grp in broad_cohort.groupby("Rat_Symbol"):
    direction = grp["Direction"].iloc[0]
    lfc = float(grp["Bulk_log2FC"].iloc[0])
    qval = float(c33_meta.loc[sym, "BM_OVXE_vs_SC_q"])
    bm_tpm = float(c33_meta.loc[sym, "BM_Mean_TPM"])

    # Valid cohorts with >= 5 positive cells (or >= 3 for very rare Ostn/Igfbp2 in smaller rat cohorts)
    valid = grp[grp["Cohort_Total_Pos_Cells"] >= 5].copy()
    if len(valid) == 0:
        valid = grp[grp["Cohort_Total_Pos_Cells"] >= 1].copy()

    # Rat-specific profile (average Rel_Share across valid Rat cohorts, fallback to all Rat cohorts)
    rat_sub = valid[valid["Species"] == "rat"]
    if len(rat_sub) == 0:
        rat_sub = grp[grp["Species"] == "rat"]
    rat_prof = rat_sub.groupby("Broad_Lineage")["Rel_Share_In_Cohort"].mean().reindex(BROAD_ORDER).fillna(0.0)

    # Mouse-specific profile
    ms_sub = valid[valid["Species"] == "mouse"]
    if len(ms_sub) == 0:
        ms_sub = grp[grp["Species"] == "mouse"]
    ms_prof = ms_sub.groupby("Broad_Lineage")["Rel_Share_In_Cohort"].mean().reindex(BROAD_ORDER).fillna(0.0)

    # Note: In Rat cohorts, Osteocyte (Sost+) is only present in GSE341138, and CAR/LepR+ BMSC is small unless enriched;
    # combine Rat (weight 0.55 when >=5 cells) + Mouse (weight 0.45) on lineages covered, normalized cleanly
    rat_ok = rat_prof.sum() > 0
    ms_ok = ms_prof.sum() > 0
    if rat_ok and ms_ok:
        comb = 0.55 * (rat_prof / max(rat_prof.sum(), 1e-9)) + 0.45 * (ms_prof / max(ms_prof.sum(), 1e-9))
    elif rat_ok:
        comb = rat_prof / max(rat_prof.sum(), 1e-9)
    else:
        comb = ms_prof / max(ms_prof.sum(), 1e-9)

    comb = comb / max(comb.sum(), 1e-9)
    ord_idx = np.argsort(comb.to_numpy())[::-1]
    top1_lin = BROAD_ORDER[ord_idx[0]]
    top2_lin = BROAD_ORDER[ord_idx[1]]
    top1_rat = BROAD_ORDER[int(np.argmax(rat_prof.to_numpy()))] if rat_ok else "Low_Capture_in_Rat_DropSeq"
    top1_ms = BROAD_ORDER[int(np.argmax(ms_prof.to_numpy()))] if ms_ok else "NA"

    # Best Tau across high-coverage cohorts (>=10 pos cells)
    tau_sub = c33_sum[(c33_sum["Rat_Symbol"] == sym) & (c33_sum["Total_Pos_Cells"] >= 10)]["Tau_Specificity"].dropna()
    mean_tau = float(tau_sub.mean()) if len(tau_sub) > 0 else float(c33_sum[c33_sum["Rat_Symbol"] == sym]["Tau_Specificity"].max())

    consensus_rows.append({
        "Gene_Symbol": sym,
        "Direction": direction,
        "Bulk_WholeBone_log2FC": round(lfc, 3),
        "Bulk_WholeBone_FDR_q": qval,
        "Bulk_WholeBone_MeanTPM": round(bm_tpm, 2),
        "Consensus_Primary_Lineage": top1_lin,
        "Consensus_Primary_Share_Pct": round(100.0 * float(comb.iloc[ord_idx[0]]), 1),
        "Consensus_Secondary_Lineage": top2_lin,
        "Consensus_Secondary_Share_Pct": round(100.0 * float(comb.iloc[ord_idx[1]]), 1),
        "Rat_Top1_Lineage": top1_rat,
        "Mouse_Top1_Lineage": top1_ms,
        "Mean_Specificity_Tau": round(mean_tau, 3),
    })

    for bl in BROAD_ORDER:
        heatmap_rat_rows.append({"Gene_Symbol": sym, "Direction": direction, "Bulk_log2FC": lfc, "Broad_Lineage": bl, "Rel_Share": float(rat_prof[bl]), "Comb_Share": float(comb[bl])})
        heatmap_mouse_rows.append({"Gene_Symbol": sym, "Direction": direction, "Bulk_log2FC": lfc, "Broad_Lineage": bl, "Rel_Share": float(ms_prof[bl])})

cons_df = pd.DataFrame(consensus_rows).sort_values(["Direction", "Bulk_WholeBone_log2FC"], ascending=[False, False])
cons_df.to_csv(TAB_DIR / "Canonical33_Consensus_CellOrigin_Master.csv", index=False)
pd.DataFrame(heatmap_rat_rows).to_csv(TAB_DIR / "Canonical33_BroadLineage_RatAndCombined_Matrix.csv", index=False)
pd.DataFrame(heatmap_mouse_rows).to_csv(TAB_DIR / "Canonical33_BroadLineage_Mouse_Matrix.csv", index=False)

print("=== CANONICAL-33 CONSENSUS CELLULAR ORIGIN MASTER TABLE ===")
print(cons_df[["Direction", "Gene_Symbol", "Bulk_WholeBone_log2FC", "Consensus_Primary_Lineage", "Consensus_Primary_Share_Pct", "Rat_Top1_Lineage", "Mouse_Top1_Lineage", "Mean_Specificity_Tau"]].to_string(index=False))

print("\n=== COUNT OF CANONICAL-33 UP vs DOWN BY CONSENSUS PRIMARY LINEAGE ===")
print(cons_df.groupby(["Consensus_Primary_Lineage", "Direction"]).size().unstack(fill_value=0).to_string())

# 2. Also summarize ALL 239 Whole-Bone OVXE DEGs across Broad Lineages (with Fisher Exact Up vs Down enrichment!)
d239 = pd.read_csv(TAB_DIR / "AllOVXE239_PerGene_CellOrigin_All5Cohorts.csv")
d239["Broad_Lineage"] = d239["Primary_CellType"].map(map_to_broad)
# Assign each of 239 DEGs to its Rat Whole-Bone consensus primary lineage (Rat GSE280407 + Rat GSE343407 H0 + Rat GSE341138, backed by Mouse GSE128423/325591 when undetected in Rat)
d239_valid = d239[d239["Total_Pos_Cells"] >= 5].copy()
gene_broad_239 = []
for sym, gdf in d239.groupby("Rat_Symbol"):
    dir_ = gdf["Direction"].iloc[0]
    lfc_ = float(gdf["Bulk_log2FC"].iloc[0])
    v_rat = gdf[(gdf["Species"] == "rat") & (gdf["Total_Pos_Cells"] >= 5)]
    v_ms = gdf[(gdf["Species"] == "mouse") & (gdf["Total_Pos_Cells"] >= 5)]
    # Score each broad lineage by Primary_Share_PerCell_Pct weighted (Rat 0.6, Mouse 0.4)
    scores = {bl: 0.0 for bl in BROAD_ORDER}
    for r in v_rat.itertuples():
        if r.Broad_Lineage in scores:
            scores[r.Broad_Lineage] += 0.6 * float(r.Primary_Share_PerCell_Pct) / max(len(v_rat), 1)
    for r in v_ms.itertuples():
        if r.Broad_Lineage in scores:
            scores[r.Broad_Lineage] += 0.4 * float(r.Primary_Share_PerCell_Pct) / max(len(v_ms), 1)
    best_bl = max(scores.items(), key=lambda kv: kv[1])[0] if max(scores.values()) > 0 else "Unmapped_LOC_or_LowUMI"
    tau_vals = gdf[gdf["Total_Pos_Cells"] >= 5]["Tau_Specificity"].dropna()
    gene_broad_239.append({
        "Gene_Symbol": sym,
        "Direction": dir_,
        "Bulk_log2FC": lfc_,
        "Consensus_Broad_Lineage": best_bl,
        "Mean_Tau": round(float(tau_vals.mean()), 3) if len(tau_vals) > 0 else np.nan,
    })

df239_cons = pd.DataFrame(gene_broad_239)
df239_cons.to_csv(TAB_DIR / "AllOVXE239_Consensus_CellOrigin_Master.csv", index=False)

ct_tab = df239_cons.groupby(["Consensus_Broad_Lineage", "Direction"]).size().unstack(fill_value=0)
for col in ["Up", "Down"]:
    if col not in ct_tab.columns:
        ct_tab[col] = 0
ct_tab["Total"] = ct_tab["Up"] + ct_tab["Down"]
ct_tab["Up_Pct_Within_Lineage"] = (100.0 * ct_tab["Up"] / np.maximum(ct_tab["Total"], 1)).round(1)

# Fisher exact test for Up vs Down skew per lineage (among mapped genes)
mapped_tot_up = int(ct_tab.loc[ct_tab.index != "Unmapped_LOC_or_LowUMI", "Up"].sum())
mapped_tot_dn = int(ct_tab.loc[ct_tab.index != "Unmapped_LOC_or_LowUMI", "Down"].sum())
p_skews, ors = [], []
for lin, row in ct_tab.iterrows():
    if lin == "Unmapped_LOC_or_LowUMI":
        p_skews.append(np.nan)
        ors.append(np.nan)
        continue
    a = int(row["Up"])
    b = int(row["Down"])
    c = mapped_tot_up - a
    d = mapped_tot_dn - b
    or_val, p_val = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
    ors.append(round(float(or_val), 2))
    p_skews.append(float(p_val))
ct_tab["Fisher_UpVsDown_OR"] = ors
ct_tab["Fisher_twosided_p"] = p_skews
ct_tab.to_csv(TAB_DIR / "AllOVXE239_BroadLineage_UpVsDown_FisherTable.csv")

print("\n=== ALL-239 WHOLE-BONE OVXE DEGs BY CONSENSUS BROAD LINEAGE ===")
print(ct_tab.to_string())
