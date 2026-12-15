# -*- coding: utf-8 -*-
r"""
05_pillar5_osteoclast_clastokine_4organ_specificity_pancreas.py
Seals the Final Three Structural Gaps across Whole Bone <-> Osteoclast <-> Muscle <-> vWAT <-> Liver <-> Pancreas:
  5A. Osteoclast Clastokine & Matrix-Release Secretome (Rat-BM-Osteo n=1/group descriptive, KW-0964)
      + Signed NicheNet Alignment onto Whole Bone, TA Muscle (TGF-beta/SMAD!), vWAT, Liver, and Pancreas KEGG.
  5B. Complete Simultaneous 4-Organ Tissue-Specificity Audit (Bone vs TA vs vWAT8 vs Liver11: TPM, Yanai tau,
      2x2 OVXE/SC & OVXE/OVXC LFC & q) across ALL 4 organ secretomes:
        - Canonical-33 Whole-Bone ligands (specifically resolving Igfbp2, Postn, Mmp2, Dlk1, Gdf10, Pappa2)
        - Top TA Myokines
        - Top vWAT Class-1/2 Adipokines
        - Top Liver Hepatokines
  5C. Complete 5-Organ Endocrine Network Matrix:
        - Extend Fig 8f: 4-Organ (Bone + Osteoclast + TA + vWAT + Liver) -> Pancreas/Islet/Diabetes KEGG NicheNet ORA
        - Extend Fig 8b: TA Myokine & vWAT Adipokine Cognate Receptors mapped onto the 5 Whole-Bone scRNA-seq Atlases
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

BASE    = Path(r"D:\HN00222960")
OUT_DIR = BASE / "outputs" / "MultiOrgan_LogicBridge_DeepAnalysis_2026-12-14"
TAB_DIR = OUT_DIR / "tables"
P2_DIR  = BASE / "outputs" / "WholeBone_Secretome_Liver_Pancreas_DeepAnalysis_2026-12-04"
MSA_TAB = BASE / "outputs" / "Muscle_Serum_Adipose_Axis_DeepAnalysis_2026-12-09" / "tables"
OC_PATH = BASE / "outputs" / "Rat_BM_Osteo_OVXE_Reproducibility_2026-11-20" / "tables" / "03_Rat_BM_Osteo_AllGenes_Quantified.csv"
GA_PATH = BASE / "outputs" / "DryLab_Complete_2026-11-18" / "de_qc" / "inputs" / "gene_annotation.csv"
TPM48_P = BASE / "outputs" / "BM_Secretome_Reanalysis_2026-10-28" / "inputs" / "All48_TPM.csv.gz"
UNIPROT_SEC = BASE / "outputs" / "BM_Secretory_Factors_Link_2026-10-28" / "resources" / "uniprot_rat_secreted_KW0964.tsv"
NICHENET_P  = BASE / "outputs" / "BM_Secretory_Factors_Link_2026-10-28" / "resources" / "NicheNet_v2_mouse_top250_targets_rat.csv.gz"
ORTHO_P     = BASE / "outputs" / "BM_Secretory_Factors_Link_2026-10-28" / "resources" / "RGD_rat_mouse_orthologs_1to1.csv"
KEGG_GMT    = BASE / "outputs" / "Liver_Complete_Data_and_Analysis_Package_2026-11-26" / "05_Pathway_Enrichment_GO_KEGG_Reactome_GSEA" / "gene_sets" / "rat_KEGG.gmt"
SCRNA_CACHE = BASE / "outputs" / "WholeBone_scRNAseq_CellOrigin_2026-11-19" / "cache" / "annotated_5cohorts.pkl"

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

# Load reference catalogs
ga    = pd.read_csv(GA_PATH).set_index("Gene_ID")
ortho = pd.read_csv(ORTHO_P)
gid2mouse = dict(zip(ortho["RAT_GENE_NCBI_GENE_ID"].astype(int), ortho["MOUSE_ORTHOLOG_SYMBOL"].astype(str)))
sym2mouse = {}
sym2gid   = {}
for gid, r in ga.iterrows():
    s = str(r["Gene_Symbol"])
    if int(gid) in gid2mouse and s not in sym2mouse:
        sym2mouse[s] = gid2mouse[int(gid)]
    if s not in sym2gid:
        sym2gid[s] = int(gid)
sym2mouse.update({"Scd": "Scd1", "Ero1a": "Ero1l"})

sec = pd.read_csv(UNIPROT_SEC, sep="\t")
sec_syms = set(sec["Gene Names (primary)"].dropna().astype(str).str.strip())
sec_gids = set()
for raw in sec["GeneID"].dropna().astype(str):
    for tok in raw.replace(";", " ").split():
        if tok.isdigit():
            sec_gids.add(int(tok))

nn = pd.read_csv(NICHENET_P)
nn["target_rat_GeneID"] = nn["target_rat_GeneID"].astype(int)
nn_ligs = set(nn["ligand_mouse"].unique())
nn_bg_ids = set(nn["target_rat_GeneID"].unique())

# Load 4-organ harmonized DE tables & TPMs
de_bone = pd.read_csv(TAB_DIR / "01_Full4Organ_DESeq2_edgeR_Bone.csv.gz").set_index("Gene_ID")
de_ta   = pd.read_csv(TAB_DIR / "01_Full4Organ_DESeq2_edgeR_TA.csv.gz").set_index("Gene_ID")
de_vwat = pd.read_csv(TAB_DIR / "01_Full4Organ_DESeq2_edgeR_vWAT.csv.gz").set_index("Gene_ID")
de_liv  = pd.read_csv(TAB_DIR / "01_Full4Organ_DESeq2_edgeR_Liver.csv.gz").set_index("Gene_ID")

tpm48 = pd.read_csv(TPM48_P).set_index("Gene_ID")
s_bone = [c for c in tpm48.columns if c.startswith("Bone-")]
s_ta   = [c for c in tpm48.columns if c.startswith("TA-")]
s_vw8  = [c for c in tpm48.columns if c.startswith("5F2-") and c not in ("5F2-24", "5F2-26", "5F2-211", "5F2-27")]
s_liv_cols = [c for c in tpm48.columns if c.startswith("Liver-") and c not in ("Liver-7", "Liver-8")]
tpm4 = pd.DataFrame({
    "Bone_TPM":  tpm48[s_bone].mean(axis=1),
    "TA_TPM":    tpm48[s_ta].mean(axis=1),
    "vWAT8_TPM": tpm48[s_vw8].mean(axis=1),
    "Liver_TPM": pd.concat([tpm48[s_liv_cols], tpm48[["Liver-7","Liver-8"]].mean(axis=1).rename("L78")], axis=1).mean(axis=1),
})

def lookup_de(ddf: pd.DataFrame, sym: str):
    sub = ddf[ddf["Gene_Symbol"] == sym]
    if len(sub) == 0:
        return None
    if len(sub) > 1:
        sub = sub.sort_values("baseMean", ascending=False)
    return sub.iloc[0]

def lookup_tpm(sym: str):
    sub_g = ga[ga["Gene_Symbol"] == sym].index.tolist()
    sub_g = [g for g in sub_g if g in tpm4.index]
    if not sub_g:
        return (np.nan, np.nan, np.nan, np.nan)
    if len(sub_g) > 1:
        best = max(sub_g, key=lambda g: float(tpm4.loc[g].max()))
    else:
        best = sub_g[0]
    r = tpm4.loc[best]
    return (float(r["Bone_TPM"]), float(r["TA_TPM"]), float(r["vWAT8_TPM"]), float(r["Liver_TPM"]))

# ------------------------------------------------------------------------------
# 5A. OSTEOCLAST CLASTOKINE & MATRIX-RELEASE SECRETOME (Rat-BM-Osteo n=1 descriptive)
#     + SIGNED NICHENET ALIGNMENT ONTO BONE, TA, vWAT, AND LIVER
# ------------------------------------------------------------------------------
print("=== 5A: OSTEOCLAST CLASTOKINE SECRETOME (Rat-BM-Osteo n=1/group descriptive) ===")
oc = pd.read_csv(OC_PATH)
oc["Entrez_Int"] = pd.to_numeric(oc["Entrez_ID"], errors="coerce")
oc["In_KW0964"] = oc["Gene_Symbol"].isin(sec_syms) | oc["Entrez_Int"].isin(sec_gids)
oc["Mouse_Sym"] = oc["Gene_Symbol"].map(lambda s: sym2mouse.get(str(s), str(s)))
oc["In_NicheNet"] = oc["Mouse_Sym"].isin(nn_ligs)

# Canonical clastokines / matrix-liberating factors + all >=2-fold (|mor_lfc|>=1, CPM>=5) secreted factors
CANON_CLASTOKINES = {
    "Ctsk", "Mmp9", "Acp5", "Sema4d", "Cthrc1", "Spp1", "Gpnmb", "Lgals3", "Mif", "Tgfb1",
    "Wnt10b", "Bmp6", "Efnb2", "Pdgfb", "Ccl3", "Ccl4", "Il1rn", "Il6", "Tnf", "Osm",
    "Lcp1", "Mmp14", "Mmp13", "Slit3", "C3", "Lif", "Vegfa", "Hgf", "Igf1", "Sema3a"
}
oc_sec = oc[
    (oc["In_KW0964"] | oc["Gene_Symbol"].isin(CANON_CLASTOKINES)) &
    ((oc["Max_RC"] >= 30) | oc["Gene_Symbol"].isin(CANON_CLASTOKINES))
].copy()
oc_sec["Is_2Fold_OESC"] = (oc_sec["mor_lfc_OVXE_vs_SC"].abs() >= 1.0) & (oc_sec["elig10_OVXE_vs_SC"] == True)
oc_sec["Is_Canon_Clastokine"] = oc_sec["Gene_Symbol"].isin(CANON_CLASTOKINES)
oc_focus = oc_sec[oc_sec["Is_2Fold_OESC"] | oc_sec["Is_Canon_Clastokine"]].copy()
oc_focus = oc_focus.sort_values(["Is_2Fold_OESC", "mor_lfc_OVXE_vs_SC"], ascending=[False, False])
oc_focus[[
    "Gene_Symbol", "Mouse_Sym", "In_KW0964", "In_NicheNet", "Is_Canon_Clastokine", "Is_2Fold_OESC",
    "CPM_SC", "CPM_SE", "CPM_OVXC", "CPM_OVXE",
    "mor_lfc_OVXC_vs_SC", "mor_lfc_SE_vs_SC", "mor_lfc_OVXE_vs_OVXC", "mor_lfc_OVXE_vs_SC", "OVXE_3Way_Extreme_2Fold"
]].to_csv(TAB_DIR / "05a_Osteoclast_Clastokine_Secretome_n1_Descriptive.csv", index=False)

n_oc_2f = int(oc_focus["Is_2Fold_OESC"].sum())
n_oc_up = int((oc_focus["Is_2Fold_OESC"] & (oc_focus["mor_lfc_OVXE_vs_SC"] > 0)).sum())
n_oc_dn = int((oc_focus["Is_2Fold_OESC"] & (oc_focus["mor_lfc_OVXE_vs_SC"] < 0)).sum())
print(f"Osteoclast KW-0964 secreted factors shifting >=2-fold in OVXE/SC (n=1 descriptive): {n_oc_2f} ({n_oc_up} Up / {n_oc_dn} Down)")
print("Key canonical & top >=2-fold clastokines:")
show_oc = oc_focus[oc_focus["Is_Canon_Clastokine"] | (oc_focus["In_NicheNet"] & oc_focus["Is_2Fold_OESC"])].head(28)
print(show_oc[["Gene_Symbol","CPM_SC","CPM_OVXE","mor_lfc_OVXC_vs_SC","mor_lfc_OVXE_vs_OVXC","mor_lfc_OVXE_vs_SC","In_NicheNet"]].to_string(index=False))

# Signed NicheNet of Osteoclast Clastokines (>=2-fold + matrix-liberated Tgfb1!) onto Bone, TA, vWAT, Liver
oc_nn_ligs = oc_focus[(oc_focus["Is_2Fold_OESC"] | oc_focus["Gene_Symbol"].isin(["Tgfb1", "Spp1", "Mmp9", "Sema4d", "Cthrc1", "Pdgfb", "Mif", "Lgals3"])) & oc_focus["In_NicheNet"]].copy()
# Note: Tgfb1 is physically liberated from mineralized bone matrix by hyper-resorptive osteoclasts (Waning Nat Med 2015); flag explicitly!
oc_nn_rows = []
for t_organ, ddf in [("Bone", de_bone), ("TA", de_ta), ("vWAT", de_vwat), ("Liver", de_liv)]:
    tstat = ddf["OVXE_vs_SC_lfc"].dropna()
    for _, r in oc_nn_ligs.iterrows():
        sym = r["Gene_Symbol"]
        msym = r["Mouse_Sym"]
        t_ids = nn.loc[nn["ligand_mouse"] == msym, "target_rat_GeneID"].unique()
        t_in = [g for g in t_ids if g in tstat.index]
        if len(t_in) < 15:
            continue
        in_v = tstat.loc[t_in].to_numpy()
        out_v = tstat.loc[~tstat.index.isin(t_in)].to_numpy()
        u_s, p_two = stats.mannwhitneyu(in_v, out_v, alternative="two-sided")
        rbc = 2.0 * u_s / (len(in_v) * len(out_v)) - 1.0
        # For Tgfb1 matrix release hypothesis, expected sign = +1 (liberated from resorbed bone matrix)
        lfc_oc = float(r["mor_lfc_OVXE_vs_SC"])
        exp_sgn = 1.0 if (sym == "Tgfb1" or lfc_oc >= 0) else -1.0
        n_deg = int((ddf.loc[t_in, "OVXE_vs_SC_q"] < 0.05).sum())
        oc_nn_rows.append({
            "Osteoclast_Ligand": sym, "Mouse_Sym": msym,
            "Mechanism_Tag": "Matrix_Liberated_Resorption_Hypothesis" if sym == "Tgfb1" else ("OC_2Fold_Up" if lfc_oc >= 1 else ("OC_2Fold_Down" if lfc_oc <= -1 else "OC_Canonical")),
            "OC_OESC_lfc_n1": round(lfc_oc, 3), "Expected_Sign": int(exp_sgn),
            "Target_Organ": t_organ, "N_Targets": len(t_in), "N_Target_DEGs": n_deg,
            "Target_Mean_LFC": round(float(in_v.mean()), 4), "Rank_Biserial_r": round(float(rbc), 4),
            "Signed_Concordance_r": round(float(rbc * exp_sgn), 4), "MWU_P": float(p_two),
        })
oc_nn_df = pd.DataFrame(oc_nn_rows)
for to in oc_nn_df["Target_Organ"].unique():
    m = oc_nn_df["Target_Organ"] == to
    oc_nn_df.loc[m, "BH_q"] = bh_fdr(oc_nn_df.loc[m, "MWU_P"])
oc_nn_df = oc_nn_df.sort_values(["Target_Organ", "MWU_P"])
oc_nn_df.to_csv(TAB_DIR / "05b_Osteoclast_Clastokine_SignedNicheNet_4Organs.csv", index=False)
print("\n=== 05b: TOP OSTEOCLAST CLASTOKINE / MATRIX-RELEASE NICHENET HITS ACROSS 4 ORGANS (P < 0.05) ===")
print(oc_nn_df[oc_nn_df["MWU_P"] < 0.05][["Target_Organ","Osteoclast_Ligand","Mechanism_Tag","OC_OESC_lfc_n1","N_Targets","N_Target_DEGs","Target_Mean_LFC","Signed_Concordance_r","MWU_P","BH_q"]].to_string(index=False))

# ------------------------------------------------------------------------------
# 5B. COMPLETE SIMULTANEOUS 4-ORGAN TISSUE-SPECIFICITY AUDIT (Yanai tau + TPM + 2x2 LFC)
#     FOR ALL 4 ORGAN SECRETOMES (Canonical-33 Bone, Top TA, Top vWAT, Top Liver)
# ------------------------------------------------------------------------------
print("\n=== 5B: 4-ORGAN SIMULTANEOUS TISSUE-SPECIFICITY AUDIT (Canonical-33 Bone + Key Multi-Organ Ligands) ===")
c33 = pd.read_csv(P2_DIR / "tables" / "01a_Canonical33_Bone_vs_Liver_TPM_Origin.csv")
ta_top_syms  = ["Wnt16", "Fndc5", "Nppc", "Pla2g2c", "Mstn", "Fstl1", "Sparc", "Tgfb2", "Igf1"]
vw_top_syms  = ["Retn", "Adipoq", "Lep", "Agt", "Mfap4", "Crlf1", "Serpine2", "Ctgf", "Angptl4", "C7", "Slpi", "Spon1", "Igsf10"]
liv_top_syms = ["Ahsg", "Apoe", "Enpp2", "Spp1", "Gdf2", "Nucb2", "Gas6", "Manf", "Prg4", "Fgf21", "Inhba", "Angptl4", "Agt", "Ctgf"]

audit_entries = []
for _, r in c33.iterrows():
    audit_entries.append(("Bone_Canonical33", r["Ligand"]))
for s in ta_top_syms:
    audit_entries.append(("TA_Myokine", s))
for s in vw_top_syms:
    audit_entries.append(("vWAT_Adipokine", s))
for s in liv_top_syms:
    audit_entries.append(("Liver_Hepatokine", s))

spec_rows = []
for src_cat, sym in audit_entries:
    bt, tt, vt, lt = lookup_tpm(sym)
    vec = np.array([bt, tt, vt, lt], dtype=float)
    vec_f = np.nan_to_num(vec, nan=0.0)
    vmax = vec_f.max()
    tau = float(np.sum(1.0 - vec_f / vmax) / 3.0) if vmax > 0 else np.nan
    org_names = ["Bone", "TA", "vWAT8", "Liver"]
    dom_org = org_names[int(np.argmax(vec_f))] if vmax > 0 else "None"
    # Ratio of source organ over max of the other 3 organs
    src_idx = {"Bone_Canonical33": 0, "TA_Myokine": 1, "vWAT_Adipokine": 2, "Liver_Hepatokine": 3}[src_cat]
    other_max = max(vec_f[i] for i in range(4) if i != src_idx)
    src_over_max_other = (vec_f[src_idx] + 0.05) / (other_max + 0.05)
    row = {
        "Secretome_Panel": src_cat, "Gene_Symbol": sym,
        "Bone_TPM": round(bt, 2), "TA_TPM": round(tt, 2), "vWAT8_TPM": round(vt, 2), "Liver_TPM": round(lt, 2),
        "Dominant_Organ_TPM": dom_org, "Yanai_Tau_4Organ": round(tau, 3) if np.isfinite(tau) else np.nan,
        "Source_over_MaxOther_Ratio": round(src_over_max_other, 2),
        "Specificity_Tier": "Strict_OrganExclusive_ge2x" if src_over_max_other >= 2.0 else ("OrganEnriched_ge1x" if src_over_max_other >= 1.0 else "Higher_In_OtherOrgan"),
    }
    for oname, ddf in [("Bone", de_bone), ("TA", de_ta), ("vWAT", de_vwat), ("Liver", de_liv)]:
        dr = lookup_de(ddf, sym)
        row[f"{oname}_OESC_lfc"] = round(float(dr["OVXE_vs_SC_lfc"]), 3) if dr is not None else np.nan
        row[f"{oname}_OESC_q"]   = dr["OVXE_vs_SC_q"] if dr is not None else np.nan
        row[f"{oname}_OEOC_lfc"] = round(float(dr["OVXE_vs_OVXC_lfc"]), 3) if dr is not None else np.nan
    spec_rows.append(row)

spec_df = pd.DataFrame(spec_rows)
spec_df.to_csv(TAB_DIR / "05c_FourOrgan_Simultaneous_Secretome_Specificity_Audit.csv", index=False)

b33 = spec_df[spec_df["Secretome_Panel"] == "Bone_Canonical33"]
print(f"Bone Canonical-33 across ALL 4 organs: Strict_OrganExclusive (>=2x max[TA,vWAT,Liver]) = {(b33['Specificity_Tier']=='Strict_OrganExclusive_ge2x').sum()}/33, OrganEnriched (>=1x) = {(b33['Source_over_MaxOther_Ratio']>=1.0).sum()}/33, Higher_In_OtherOrgan = {(b33['Source_over_MaxOther_Ratio']<1.0).sum()}/33")
print(b33[["Gene_Symbol","Bone_TPM","TA_TPM","vWAT8_TPM","Liver_TPM","Dominant_Organ_TPM","Yanai_Tau_4Organ","Bone_OESC_lfc","TA_OESC_lfc","vWAT_OESC_lfc","Liver_OESC_lfc","Liver_OESC_q"]].to_string(index=False))

# ------------------------------------------------------------------------------
# 5C-1. COMPLETE 5-SOURCE -> PANCREAS / ISLET / DIABETES KEGG NICHENET MATRIX
#       (Bone + Osteoclast + TA + vWAT + Liver -> Pancreas KEGG Pathways!)
# ------------------------------------------------------------------------------
print("\n=== 5C-1: 5-SOURCE (Bone + Osteoclast + TA + vWAT + Liver) -> PANCREAS KEGG NICHENET ORA ===")
target_kegg_names = [
    "Insulin secretion", "Maturity onset diabetes of the young", "Type II diabetes mellitus",
    "Insulin resistance", "Insulin signaling pathway", "Glucagon signaling pathway",
    "Pancreatic secretion", "Sphingolipid metabolism", "Sphingolipid signaling pathway",
    "Tryptophan metabolism", "Cysteine and methionine metabolism", "Glutathione metabolism",
    "Protein processing in endoplasmic reticulum", "PI3K-Akt signaling pathway",
    "FoxO signaling pathway", "AMPK signaling pathway", "TGF-beta signaling pathway",
    "ECM-receptor interaction",
]
kegg_sets = {}
with open(KEGG_GMT, "r", encoding="utf-8") as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3:
            continue
        clean_name = parts[1].strip()
        # Match against target_kegg_names (exact or substring)
        for tk in target_kegg_names:
            if tk.lower() == clean_name.lower() or tk.lower() in clean_name.lower():
                gids = set()
                for tok in parts[2:]:
                    tok = tok.strip()
                    if tok.isdigit():
                        gids.add(int(tok))
                    elif tok in sym2gid:
                        gids.add(sym2gid[tok])
                kegg_sets[tk] = gids & nn_bg_ids

print(f"Loaded {len(kegg_sets)} Rat KEGG Pancreas/Metabolic pathways in NicheNet universe (N={len(nn_bg_ids)})")

PANCREAS_LIGANDS = [
    ("Bone", "Postn"), ("Bone", "Wnt16"), ("Bone", "Dlk1"), ("Bone", "Gdf10"),
    ("Bone", "Igf1"), ("Bone", "Sost"), ("Bone", "Mmp2"), ("Bone", "Mmp3"), ("Bone", "Serpine1"),
    ("Osteoclast", "Tgfb1"), ("Osteoclast", "Mmp9"), ("Osteoclast", "Spp1"), ("Osteoclast", "Sema4d"), ("Osteoclast", "Pdgfb"),
    ("TA_Muscle", "Fndc5"), ("TA_Muscle", "Nppc"), ("TA_Muscle", "Wnt16"), ("TA_Muscle", "Mstn"), ("TA_Muscle", "Fstl1"), ("TA_Muscle", "Sparc"),
    ("vWAT_Adipose", "Adipoq"), ("vWAT_Adipose", "Retn"), ("vWAT_Adipose", "Agt"), ("vWAT_Adipose", "Ctgf"), ("vWAT_Adipose", "Serpine2"), ("vWAT_Adipose", "Angptl4"), ("vWAT_Adipose", "Lep"),
    ("Liver", "Ahsg"), ("Liver", "Apoe"), ("Liver", "Spp1"), ("Liver", "Nucb2"), ("Liver", "Gas6"), ("Liver", "Fgf21"), ("Liver", "Inhba"), ("Liver", "Gdf2"), ("Liver", "Enpp2"), ("Liver", "Agt"),
]

pan_rows = []
N_bg = len(nn_bg_ids)
for src, rsym in PANCREAS_LIGANDS:
    msym = sym2mouse.get(rsym, rsym)
    if msym not in nn_ligs:
        continue
    t_set = set(nn.loc[nn["ligand_mouse"] == msym, "target_rat_GeneID"].unique()) & nn_bg_ids
    n_t = len(t_set)
    if n_t < 20:
        continue
    for pname, pset in kegg_sets.items():
        n_p = len(pset)
        if n_p < 5:
            continue
        k = len(t_set & pset)
        exp = n_t * n_p / N_bg
        fe = k / max(exp, 1e-12)
        # Hypergeometric survival function P(X >= k)
        pval = float(stats.hypergeom.sf(k - 1, N_bg, n_p, n_t)) if k > 0 else 1.0
        pan_rows.append({
            "Source_Organ": src, "Ligand_Rat": rsym, "Ligand_Mouse": msym,
            "KEGG_Pathway": pname, "Overlap_k": k, "N_Ligand_Targets": n_t,
            "N_Pathway_InBG": n_p, "Fold_Enrichment": round(fe, 2), "Hypergeom_P": pval,
        })

pan_df = pd.DataFrame(pan_rows)
pan_df["BH_q_Global"] = bh_fdr(pan_df["Hypergeom_P"])
pan_df = pan_df.sort_values(["BH_q_Global", "Hypergeom_P"])
pan_df.to_csv(TAB_DIR / "05d_FiveSource_to_Pancreas_KEGG_NicheNet_ORA.csv", index=False)
print(f"5-Source -> Pancreas KEGG ORA: total tests m={len(pan_df)}, Global BH q<0.05 hits = {(pan_df['BH_q_Global']<0.05).sum()}")
print("Top TA_Muscle, vWAT_Adipose, and Osteoclast hits (BH q < 0.05):")
print(pan_df[(pan_df["BH_q_Global"] < 0.05) & (pan_df["Source_Organ"].isin(["TA_Muscle", "vWAT_Adipose", "Osteoclast"]))].head(25)[["Source_Organ","Ligand_Rat","KEGG_Pathway","Overlap_k","Fold_Enrichment","Hypergeom_P","BH_q_Global"]].to_string(index=False))

# ------------------------------------------------------------------------------
# 5C-2. BIDIRECTIONAL FEEDBACK: TA MYOKINE & vWAT ADIPOKINE RECEPTORS ON 5 BONE scRNA ATLASES
# ------------------------------------------------------------------------------
print("\n=== 5C-2: TA MYOKINE & vWAT ADIPOKINE RECEPTORS ON 5 WHOLE-BONE scRNA ATLASES ===")
import pandas.core.arrays.string_ as _s
_orig_str_setstate = _s.StringArray.__setstate__
def _patched_str_setstate(self, state):
    if isinstance(state, tuple) and len(state) == 2:
        state = {"_dtype": pd.StringDtype("python"), "_ndarray": state[1]}
    return _orig_str_setstate(self, state)
_s.StringArray.__setstate__ = _patched_str_setstate

with open(SCRNA_CACHE, "rb") as f:
    bone_cohorts_all = pickle.load(f)
bone_cohorts = {k: v for k, v in bone_cohorts_all.items() if "AllOVX" not in k}

BROAD_ORDER = [
    "Periosteal / Fibro-Osteoprogenitor", "Osteoblast", "Osteocyte (Sost+)",
    "Articular / Superficial Chondrocyte", "Growth-Plate / Hypertrophic Chondrocyte",
    "CAR / LepR+ BMSC", "Vascular Endothelial & Pericyte", "Schwann / Glial Niche",
    "Osteoclast & Monocyte/Macrophage", "Neutrophil / Granulocyte / Mast",
    "Pro-B / Pre-B & Mature B", "T / NK Lymphocyte", "Megakaryocyte & Erythroid"
]

PERIPH_TO_BONE_REC = [
    ("vWAT_AdipoQ_HMW_down", "Adipor1"),
    ("vWAT_AdipoQ_HMW_down", "Adipor2"),
    ("vWAT_AdipoQ_HMW_down", "Cdh13"),   # T-cadherin — the specific HMW adiponectin receptor!
    ("vWAT_Retn_up",         "Cap1"),
    ("vWAT_Retn_up",         "Tlr4"),
    ("vWAT_Agt_up",          "Agtr1a"),
    ("vWAT_Serpine2_up",     "Lrp1"),
    ("vWAT_Crlf1_up",        "Cntfr"),
    ("vWAT_Crlf1_up",        "Il6st"),
    ("vWAT_Crlf1_up",        "Lifr"),
    ("vWAT_Angptl4_2ndHit",  "Lpl"),
    ("TA_Fndc5_Irisin_down", "Itgav"),
    ("TA_Fndc5_Irisin_down", "Itgb5"),
    ("TA_Nppc_CNP_down",     "Npr2"),
    ("TA_Nppc_CNP_down",     "Npr3"),
    ("TA_Wnt16_down",        "Fzd1"),
    ("TA_Wnt16_down",        "Lrp5"),
    ("TA_Wnt16_down",        "Lrp6"),
    ("OC_Tgfb1_MatrixRel",   "Tgfbr1"),
    ("OC_Tgfb1_MatrixRel",   "Tgfbr2"),
    ("OC_Sema4d_Clastokine", "Plxnb1"),
]

fb_rows = []
for lig_lbl, rec in PERIPH_TO_BONE_REC:
    lin_vals = {bl: [] for bl in BROAD_ORDER}
    cohorts_det = 0
    for ck, ds in bone_cohorts.items():
        g_arr = np.asarray(ds.genes, dtype=str)
        matches = np.where(np.char.lower(g_arr) == rec.lower())[0]
        if len(matches) == 0:
            continue
        gi = int(matches[0])
        mat = ds.log1p_cp10k if ds.log1p_cp10k is not None else ds.counts
        col = mat[:, gi]
        col = col.toarray().ravel() if hasattr(col, "toarray") else np.asarray(col).ravel()
        if (col > 0).sum() < 5:
            continue
        cohorts_det += 1
        bl_arr = ds.obs["broad_lineage"].to_numpy()
        for bl in BROAD_ORDER:
            m = (bl_arr == bl)
            if m.sum() >= 10:
                lin_vals[bl].append(float(col[m].mean()))
    means = {bl: (float(np.mean(v)) if v else 0.0) for bl, v in lin_vals.items()}
    vec = np.array([means[bl] for bl in BROAD_ORDER])
    vmax = vec.max()
    tau = float(np.sum(1.0 - vec / vmax) / (len(vec) - 1)) if vmax > 0 else np.nan
    top_idx = np.argsort(vec)[::-1]
    top1 = BROAD_ORDER[top_idx[0]] if vmax > 0 else "Not_Detected"
    top2 = BROAD_ORDER[top_idx[1]] if vmax > 0 else ""
    row = {
        "Peripheral_Signal": lig_lbl, "Bone_Receptor": rec, "Cohorts_Detected": cohorts_det,
        "Top1_Bone_Lineage": top1, "Top1_Mean_log1pCP10K": round(means.get(top1, 0.0), 3),
        "Top2_Bone_Lineage": top2, "Yanai_Tau": round(tau, 3) if pd.notna(tau) else np.nan,
    }
    for bl in BROAD_ORDER:
        row[f"Expr_{bl[:14]}"] = round(means[bl], 3)
    fb_rows.append(row)

fb_df = pd.DataFrame(fb_rows).sort_values(["Peripheral_Signal", "Top1_Mean_log1pCP10K"], ascending=[True, False])
fb_df.to_csv(TAB_DIR / "05e_Peripheral_vWAT_TA_OC_Receptors_on_5Bone_scRNA_Atlases.csv", index=False)
print(fb_df[["Peripheral_Signal","Bone_Receptor","Cohorts_Detected","Top1_Bone_Lineage","Top1_Mean_log1pCP10K","Top2_Bone_Lineage","Yanai_Tau"]].to_string(index=False))
