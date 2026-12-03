"""
03b_quantify_wholebone_deg_origins.py
Performs harmonized cell-lineage annotation (with sub-lineage refinement for rare bone
compartments: Osteocytes, Osteoclasts, Hypertrophic Chondrocytes, Schwann cells, T/NK,
Megakaryocytes) and quantifies the cellular origins of Whole-Bone Upregulated vs
Downregulated DEGs across all 5 Rodent Whole-Bone scRNA-seq / snRNA-seq cohorts:

  Primary RAT (Rattus norvegicus) Whole-Bone Dissociated Cohorts:
    1. Rat_GSE280407_WholeFemoralHead (Normal Control intact femoral head minced & digested, n=5,307)
    2. Rat_GSE343407_ProximalFemur (Female SD rat fragmented & trypsin+collagenase II digested femur;
       Baseline Pre-OVX H0 n=9,200+ & full H0/H1/H4 OVX trajectory n=29,489)
    3. Rat_GSE341138_ShamSubchondral (Male SD rat Sham humeral head cartilage + subchondral bone, n=1,540)

  Complementary MOUSE (Mus musculus) Crushed / Pulverized Long-Bone Atlases:
    4. Mouse_GSE128423_CrushedBoneStroma (Baryawno et al., Cell 2019 crushed femur+tibia + marrow stroma, n=17,661)
    5. Mouse_GSE325591_PulverizedBone_snRNA (Young adult C57BL/6 liquid-N2 pulverized femur+tibia snRNA-seq, n=3,993 singlets)
"""
from __future__ import annotations

import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

SCRIPT_DIR = Path(r"D:\HN00222960\outputs\WholeBone_scRNAseq_CellOrigin_2026-11-19\scripts")
sys.path.insert(0, str(SCRIPT_DIR))
from sc_bone_utils import SingleCellDataset, score_gene_module, tau_specificity

BASE = Path(r"D:\HN00222960")
OUT_DIR = BASE / "outputs" / "WholeBone_scRNAseq_CellOrigin_2026-11-19"
CACHE = OUT_DIR / "cache"
TAB_DIR = OUT_DIR / "tables"
TAB_DIR.mkdir(parents=True, exist_ok=True)


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty_like(q)
    out[order] = q
    return out


def get_expr(ds: SingleCellDataset, sym: str) -> np.ndarray:
    u = sym.upper()
    for i, g in enumerate(ds.genes):
        if g.upper() == u:
            return np.asarray(ds.log1p_cp10k[:, i].todense()).ravel()
    return np.zeros(ds.log1p_cp10k.shape[0], dtype=np.float32)


def get_mean_genes(ds: SingleCellDataset, syms: list[str]) -> np.ndarray:
    upper_map = {g.upper(): i for i, g in enumerate(ds.genes)}
    idxs = [upper_map[s.upper()] for s in syms if s.upper() in upper_map]
    if not idxs:
        return np.zeros(ds.log1p_cp10k.shape[0], dtype=np.float32)
    return np.asarray(ds.log1p_cp10k[:, idxs].mean(axis=1)).ravel()


# -------------------------------------------------------------------------
# 1. Load & Harmonize Annotations Across All 5 Rodent Bone Cohorts
# -------------------------------------------------------------------------
print("[1/5] Loading cached cohorts and applying empirically verified lineage + sublineage annotations...")

# --- Cohort 1: Rat_GSE280407_WholeFemoralHead (Normal Control) ---
with open(CACHE / "rat_GSE280407_NC.pkl", "rb") as f:
    ds_280, pcs_280 = pickle.load(f)

map_280 = {
    0: "Neutrophil / Granulocyte",
    2: "Neutrophil / Granulocyte",
    1: "Monocyte / Macrophage",
    3: "Growth-Plate / Hypertrophic Chondrocyte",
    11: "Growth-Plate Chondrocyte (Resting/Prolif)",
    6: "Articular / Superficial Chondrocyte (Prg4+)",
    4: "Periosteal / Fibro-Osteoprogenitor",
    10: "Osteoblast (Bglap+/Ibsp+)",
    8: "Vascular Endothelial & Mural",
    13: "Pro-B / Pre-B Progenitor",
    5: "Mature / Immature B Cell",
    12: "Plasma / Cycling Lymphoid",
    7: "Mast / Basophil",
    9: "Erythroid",
    14: "Erythroid",
    15: "Erythroid",
}
ct_280 = ds_280.obs["cluster"].map(map_280).astype(str).to_numpy()
# Sub-gate rare bone populations cleanly using canonical markers:
t_nk_280 = get_mean_genes(ds_280, ["Cd3d", "Cd3e", "Cd8a", "Cd8b", "Klrd1", "Ccl5"])
oc_280 = get_mean_genes(ds_280, ["Acp5", "Ctsk", "Atp6v0d2", "Ocstamp"])
sch_280 = get_mean_genes(ds_280, ["Plp1", "Mpz", "Sox10", "Gfra2"])
mk_280 = get_mean_genes(ds_280, ["Pf4", "Itga2b", "Gng11"])
bmsc_280 = get_mean_genes(ds_280, ["Lepr", "Cxcl12", "Adipoq", "Ebf3"])

ct_280[(t_nk_280 > 1.0) & (get_mean_genes(ds_280, ["Cd79a", "Col2a1", "Col1a1"]) < 0.5)] = "T / NK Lymphocyte"
ct_280[(oc_280 > 1.5) & (get_expr(ds_280, "Acp5") > 2.0) & (get_expr(ds_280, "Col1a1") < 1.0)] = "Osteoclast (Acp5+/Ctsk+)"
ct_280[(sch_280 > 1.2) & (get_expr(ds_280, "Plp1") > 2.0)] = "Schwann / Glial Niche (Plp1+)"
ct_280[(mk_280 > 1.5) & (get_expr(ds_280, "Pf4") > 2.5)] = "Megakaryocyte (Pf4+)"
ct_280[(bmsc_280 > 1.0) & (get_expr(ds_280, "Lepr") > 1.2) & (get_expr(ds_280, "Col2a1") < 1.0)] = "CAR / LepR+ BMSC"
ds_280.obs["cell_type"] = ct_280

# --- Cohort 2: Rat_GSE343407_ProximalFemur (H0 Pre-OVX, H1 4wk OVX, H4 16wk OVX) ---
with open(CACHE / "rat_GSE343407_Femur.pkl", "rb") as f:
    ds_343, pcs_343 = pickle.load(f)

map_343 = {
    10: "Periosteal / Fibro-Osteoprogenitor",
    9: "Fibro-Stromal / Mesenchymal Progenitor",
    4: "Articular / Superficial Chondrocyte (Prg4+)",
    13: "Growth-Plate Chondrocyte",
    17: "Vascular Endothelial & Pericyte",
    2: "Pro-B / Pre-B Progenitor (Cycling)",
    3: "Pro-B / Pre-B Progenitor",
    5: "Immature / Mature B Cell",
    11: "T / NK Lymphocyte",
    0: "Monocyte / Macrophage",
    12: "Monocyte / Macrophage",
    15: "Monocyte / Macrophage",
    1: "Neutrophil / Granulocyte",
    7: "Neutrophil / Granulocyte",
    14: "Neutrophil / Granulocyte",
    16: "Neutrophil / Granulocyte",
    6: "Myeloid / Megakaryocyte",
    8: "Erythroid",
}
ct_343 = ds_343.obs["cluster"].map(map_343).astype(str).to_numpy()
# Refine Osteoblast, Hypertrophic Chondrocyte, CAR/BMSC, Endothelial vs Pericyte, Osteoclast, T/NK, Schwann
ob_343 = (get_expr(ds_343, "Bglap") > 1.5) | ((get_expr(ds_343, "Ibsp") > 2.5) & (get_expr(ds_343, "Sp7") > 0.8)) | ((get_expr(ds_343, "Dmp1") > 1.5) & (get_expr(ds_343, "Col1a1") > 2.0))
hyp_343 = (ds_343.obs["cluster"].isin([4, 13]).to_numpy()) & ((get_expr(ds_343, "Col10a1") > 2.2) | (get_expr(ds_343, "Ihh") > 1.2))
ec_343 = (get_mean_genes(ds_343, ["Pecam1", "Cdh5", "Emcn", "Vwf", "Sema3g"]) > 0.9) & (get_expr(ds_343, "Ptprc") < 0.8) & (get_expr(ds_343, "Cd79a") < 0.8)
peri_343 = (ds_343.obs["cluster"].to_numpy() == 17) & (~ec_343)
bmsc_343 = (get_expr(ds_343, "Lepr") > 1.5) & (get_mean_genes(ds_343, ["Cxcl12", "Ebf3", "Adipoq", "Pappa2"]) > 0.6) & (get_expr(ds_343, "Ptprc") < 0.8)
oc_343 = (get_expr(ds_343, "Atp6v0d2") > 0.8) | ((get_expr(ds_343, "Acp5") > 2.5) & (get_expr(ds_343, "Ctsk") > 1.8) & (get_expr(ds_343, "Col1a1") < 1.5))
tnk_343 = (get_mean_genes(ds_343, ["Cd3d", "Cd3e", "Cd8a", "Ccl5", "Klrd1"]) > 1.0) & (get_expr(ds_343, "Cd79a") < 0.5)
sch_343 = (get_expr(ds_343, "Plp1") > 1.8) & (get_expr(ds_343, "Ptprc") < 0.8)

ct_343[hyp_343] = "Hypertrophic / Pre-HT Chondrocyte (Col10a1+/Ihh+)"
ct_343[ob_343] = "Osteoblast (Bglap+/Ibsp+/Dmp1+)"
ct_343[bmsc_343] = "CAR / LepR+ BMSC"
ct_343[peri_343] = "Pericyte / Smooth Muscle (Rgs5+/Acta2+)"
ct_343[ec_343] = "Vascular Endothelial (Pecam1+/Vwf+)"
ct_343[oc_343] = "Osteoclast (Acp5+/Ctsk+/Atp6v0d2+)"
ct_343[tnk_343] = "T / NK Lymphocyte"
ct_343[sch_343] = "Schwann / Glial Niche (Plp1+)"
ds_343.obs["cell_type"] = ct_343

# Create Baseline Pre-OVX (H0) subset of Rat GSE343407 as clean steady-state rat femur reference
h0_mask = (ds_343.obs["stage_code"] == "H0").to_numpy()
ds_343_h0 = SingleCellDataset(
    "Rat_GSE343407_ProximalFemur_H0_Baseline",
    "rat",
    ds_343.counts[h0_mask].tocsr(),
    ds_343.genes,
    ds_343.obs.loc[h0_mask].copy(),
    ds_343.log1p_cp10k[h0_mask].tocsr(),
)

# --- Cohort 3: Rat_GSE341138_ShamSubchondral (Sprague-Dawley Sham Cartilage + Subchondral Bone) ---
with open(CACHE / "rat_GSE341138_Sham.pkl", "rb") as f:
    ds_341, _ = pickle.load(f)

map_341 = {
    8: "Osteoblast / Osteocyte-Lineage (Bglap+/Ibsp+)",
    5: "Calcified / Hypertrophic Chondro-Osteogenic",
    0: "Articular / Growth Chondrocyte (Col2a1+/Cytl1+)",
    9: "Subchondral Fibrocartilage / Stromal (Dcn+/Col3a1+)",
    1: "Neutrophil / Granulocyte",
    2: "Neutrophil / Myeloid",
    4: "Macrophage / Osteoclast-Lineage (Lyz2+/Mmp9+)",
    3: "Immature / Mature B Cell",
    7: "Pro-B / Pre-B Progenitor (Ebf1+)",
    6: "Cycling Lymphoid / Pre-B",
    11: "Plasma Cell (Jchain+)",
    10: "Erythroid",
}
ct_341 = ds_341.obs["cluster"].map(map_341).astype(str).to_numpy()
# Sub-gate Sost+ Osteocytes in Rat Sham Subchondral Bone!
ocy_341 = (get_expr(ds_341, "Sost") > 1.5) & ((get_expr(ds_341, "Dmp1") > 0.5) | (get_expr(ds_341, "Ibsp") > 1.0) | (get_expr(ds_341, "Bglap") > 1.0))
ec_341 = (get_expr(ds_341, "Pecam1") > 1.5) & (get_expr(ds_341, "Vwf") > 1.0)
ct_341[ocy_341] = "Osteocyte (Sost+/Dmp1+)"
ct_341[ec_341] = "Vascular Endothelial (Pecam1+/Vwf+)"
ds_341.obs["cell_type"] = ct_341

# --- Cohort 4: Mouse_GSE128423_CrushedBoneStroma (Baryawno Cell 2019 Crushed Femur+Tibia + Stroma) ---
with open(CACHE / "mouse_GSE128423_Stroma.pkl", "rb") as f:
    ds_128, pcs_128 = pickle.load(f)

map_128 = {
    14: "Periosteal / Tendon Fibro-Osteoprogenitor (Postn+/Aspn+)",
    0: "Periosteal / Arteriolar Fibroblast (Dcn+/Ly6a+)",
    4: "Osteoblast (Bglap+/Ibsp+/Alpl+)",
    9: "CAR / LepR+ BMSC (Cxcl12+/Lepr+)",
    7: "Articular / Superficial Chondrocyte (Prg4+/Cytl1+)",
    13: "Growth-Plate Chondrocyte (Col2a1+/Acan+)",
    6: "Arterial Endothelial (Ly6a+/Sox17+/Sema3g+)",
    16: "Metaphyseal Capillary Endothelial (Emcn+/Cdh5+)",
    8: "Sinusoidal Endothelial (Stab2+/Flt4+)",
    2: "Pericyte / Smooth Muscle (Acta2+/Rgs5+)",
    5: "Pro-B / Pre-B Progenitor (Vpreb1+/Ebf1+)",
    1: "Monocyte / Macrophage",
    3: "Neutrophil / Granulocyte",
    15: "Granulocyte Precursor (Mpo+/Elane+)",
    11: "Mast / Basophil",
    10: "Megakaryocyte (Pf4+/Itga2b+)",
    17: "Megakaryocyte (Pf4+/Itga2b+)",
    12: "Erythroid",
}
ct_128 = ds_128.obs["cluster"].map(map_128).astype(str).to_numpy()
# Refine Hypertrophic Chondrocytes (Col10a1+/Ihh+), Schwann (Plp1+/Mpz+), T/NK, Osteocytes/Late OB (Dmp1+/Mepe+)
hyp_128 = (ds_128.obs["cluster"].isin([7, 13]).to_numpy()) & ((get_expr(ds_128, "Col10a1") > 1.5) | (get_expr(ds_128, "Ihh") > 1.0))
sch_128 = (get_expr(ds_128, "Plp1") > 2.0) & (get_mean_genes(ds_128, ["Sox10", "Mpz", "Gfra2", "Gfra3"]) > 0.5)
tnk_128 = (get_mean_genes(ds_128, ["Cd3d", "Cd3e", "Cd8a", "Ccl5", "Nkg7"]) > 1.2) & (get_expr(ds_128, "Cd79a") < 0.5)
ocy_128 = (ds_128.obs["cluster"].to_numpy() == 4) & ((get_expr(ds_128, "Dmp1") > 1.8) | (get_expr(ds_128, "Sost") > 0.5) | (get_expr(ds_128, "Mepe") > 1.0))

ct_128[hyp_128] = "Hypertrophic / Pre-HT Chondrocyte (Col10a1+/Ihh+)"
ct_128[ocy_128] = "Late Osteoblast / Osteocyte (Dmp1+/Mepe+)"
ct_128[sch_128] = "Schwann / Glial Niche (Plp1+)"
ct_128[tnk_128] = "T / NK Lymphocyte"
ds_128.obs["cell_type"] = ct_128

# --- Cohort 5: Mouse_GSE325591_PulverizedBone_snRNA (Liquid-N2 Pulverized Femur+Tibia snRNA-seq) ---
with open(CACHE / "mouse_GSE325591_snRNA.pkl", "rb") as f:
    ds_325, _ = pickle.load(f)

map_325 = {
    10: "Osteocyte (Sost+/Dmp1+/Mepe+)",
    8: "Osteoblast & Periosteal Progenitor (Col1a1+/Ibsp+)",
    15: "CAR / LepR+ BMSC (Cxcl12+/Lepr+)",
    14: "Vascular Endothelial (Cdh5+/Stab2+/Emcn+)",
    17: "Pericyte / Mural Cell (Rgs5+/Notch3+)",
    12: "Macrophage (Mrc1+/C1qa+)",
    5: "Monocyte (Ccr2+/F13a1+)",
    9: "GMP / Myeloblast (Mpo+/Elane+)",
    1: "Neutrophil (S100a8+/Mmp9+)",
    2: "Neutrophil (Ngp+/Camp+)",
    7: "Pro-B / Pre-B Progenitor (Ebf1+/Foxp1+/Pax5+)",
    4: "Mature B Cell (Bank1+/Ms4a1+/Ighm+)",
    13: "T / NK Lymphocyte (Skap1+/Il2rb+/Ccl5+)",
    16: "Plasmacytoid DC (Siglech+/Irf8+)",
    0: "Erythroid",
    3: "Erythroid",
    6: "Erythroid",
    11: "Erythroid",
}
ct_325 = ds_325.obs["cluster"].map(map_325).astype(str).to_numpy()
# Refine Periosteal (Postn+/Col12a1+ vs Bglap+ Osteoblast), Multinucleated Osteoclast (Atp6v0d2+/Ctsk+/Acp5+), Chondrocyte (Col2a1+), Schwann (Plp1+)
peri_ob_325 = (ds_325.obs["cluster"].to_numpy() == 8) & (get_mean_genes(ds_325, ["Postn", "Col12a1", "Aspn", "Dcn"]) > 1.2) & (get_expr(ds_325, "Bglap") < 1.0)
oc_325 = (get_expr(ds_325, "Atp6v0d2") > 1.2) & ((get_expr(ds_325, "Acp5") > 1.2) | (get_expr(ds_325, "Ctsk") > 1.2))
chon_325 = (get_expr(ds_325, "Col2a1") > 2.0) & ((get_expr(ds_325, "Acan") > 0.5) | (get_expr(ds_325, "Sox9") > 1.0))
sch_325 = (get_expr(ds_325, "Plp1") > 2.0)

ct_325[peri_ob_325] = "Periosteal / Fibro-Osteoprogenitor (Postn+/Col12a1+)"
ct_325[oc_325] = "Osteoclast (Atp6v0d2+/Ctsk+/Acp5+)"
ct_325[chon_325] = "Chondrocyte (Col2a1+/Sox9+)"
ct_325[sch_325] = "Schwann / Glial Niche (Plp1+)"
ds_325.obs["cell_type"] = ct_325

for d in [ds_280, ds_343_h0, ds_341, ds_128, ds_325]:
    print(f"  {d.name}: {d.counts.shape[0]} cells across {d.obs['cell_type'].nunique()} populations")

# Save updated annotated cohorts
with open(CACHE / "annotated_5cohorts.pkl", "wb") as f:
    pickle.dump({
        "Rat_GSE280407_WholeFemoralHead": ds_280,
        "Rat_GSE343407_Femur_H0": ds_343_h0,
        "Rat_GSE343407_Femur_AllOVX": ds_343,
        "Rat_GSE341138_ShamSubchondral": ds_341,
        "Mouse_GSE128423_CrushedBoneStroma": ds_128,
        "Mouse_GSE325591_PulverizedBone_snRNA": ds_325,
    }, f)

# -------------------------------------------------------------------------
# 2. Load Target Whole-Bone DEG Sets (Canonical-33 Secretome, All-244 OVXE, OVX-1310)
# -------------------------------------------------------------------------
print("[2/5] Loading Canonical-33 Secretome DEGs, All-244 OVXE DEGs, and OVX-1310 Main DEGs...")
c33 = pd.read_csv(TAB_DIR / "Canonical33_Ortholog_Audit.csv")
d244 = pd.read_csv(TAB_DIR / "WholeBone_OVXE_244_DEGs.csv")
d1310 = pd.read_csv(TAB_DIR / "WholeBone_OVXmain_1310_DEGs.csv")

# Filter out extreme boundary 0-count artifacts (|DESeq2_lfc| >= 19 except verified Igfbp2=-11.84) for module scoring
d244_clean = d244[d244["DESeq2_lfc"].abs() < 18.0].copy()
d1310_clean = d1310[d1310["DESeq2_lfc"].abs() < 18.0].copy()

c33_up_rat = c33[c33["BM_Direction"] == "Increased_in_BM"]["Ligand_Symbol"].tolist()
c33_dn_rat = c33[c33["BM_Direction"] == "Decreased_in_BM"]["Ligand_Symbol"].tolist()
c33_up_mouse = c33[c33["BM_Direction"] == "Increased_in_BM"]["Mouse_Symbol"].tolist()
c33_dn_mouse = c33[c33["BM_Direction"] == "Decreased_in_BM"]["Mouse_Symbol"].tolist()

ovxe_up_rat = d244_clean[d244_clean["Direction"] == "Up"]["Gene_Symbol"].tolist()
ovxe_dn_rat = d244_clean[d244_clean["Direction"] == "Down"]["Gene_Symbol"].tolist()
ovxe_up_mouse = d244_clean[d244_clean["Direction"] == "Up"]["Mouse_Symbol"].tolist()
ovxe_dn_mouse = d244_clean[d244_clean["Direction"] == "Down"]["Mouse_Symbol"].tolist()

ovxm_up_rat = d1310_clean[d1310_clean["Direction"] == "Up"]["Gene_Symbol"].tolist()
ovxm_dn_rat = d1310_clean[d1310_clean["Direction"] == "Down"]["Gene_Symbol"].tolist()

# -------------------------------------------------------------------------
# 3. Module Score & Statistical Enrichment Across Every Cell Population in All 5 Cohorts
# -------------------------------------------------------------------------
print("[3/5] Computing Seurat/Tirosh expression-matched Module Scores & Mann-Whitney enrichment...")

COHORTS_BASELINE = [
    ("Rat_WholeFemoralHead_GSE280407", ds_280),
    ("Rat_ProximalFemur_H0_GSE343407", ds_343_h0),
    ("Rat_ShamSubchondral_GSE341138", ds_341),
    ("Mouse_CrushedBoneStroma_GSE128423", ds_128),
    ("Mouse_PulverizedBone_snRNA_GSE325591", ds_325),
]

module_rows = []
for cname, ds in COHORTS_BASELINE:
    is_rat = ds.species == "rat"
    specs = [
        ("Canonical33_Up20", c33_up_rat if is_rat else c33_up_mouse),
        ("Canonical33_Down13", c33_dn_rat if is_rat else c33_dn_mouse),
        ("AllOVXE_Up117", ovxe_up_rat if is_rat else ovxe_up_mouse),
        ("AllOVXE_Down122", ovxe_dn_rat if is_rat else ovxe_dn_mouse),
        ("OVXMain_Up", ovxm_up_rat),
        ("OVXMain_Down", ovxm_dn_rat),
    ]
    mod_scores = {}
    mod_matched = {}
    for mname, glist in specs:
        sc, matched = score_gene_module(ds, glist, n_bins=24, n_ctrl=50, seed=42)
        ds.obs[f"score_{mname}"] = sc
        mod_scores[mname] = sc
        mod_matched[mname] = len(matched)

    # Also compute net directional scores (Up - Down)
    ds.obs["score_Canonical33_NetUpMinusDown"] = ds.obs["score_Canonical33_Up20"] - ds.obs["score_Canonical33_Down13"]
    ds.obs["score_AllOVXE_NetUpMinusDown"] = ds.obs["score_AllOVXE_Up117"] - ds.obs["score_AllOVXE_Down122"]

    cts = sorted(ds.obs["cell_type"].unique())
    for mname in list(mod_scores.keys()) + ["Canonical33_NetUpMinusDown", "AllOVXE_NetUpMinusDown"]:
        vals = ds.obs[f"score_{mname}"].to_numpy(dtype=float)
        tmp = []
        for ct in cts:
            mask = (ds.obs["cell_type"] == ct).to_numpy()
            if mask.sum() < 5 or (~mask).sum() < 5:
                continue
            v_in = vals[mask]
            v_out = vals[~mask]
            # Two-sided MWU + effect size (Cohen's d and delta mean)
            u_stat, p_two = stats.mannwhitneyu(v_in, v_out, alternative="two-sided")
            _, p_gt = stats.mannwhitneyu(v_in, v_out, alternative="greater")
            sd_pool = np.sqrt(((len(v_in) - 1) * np.var(v_in, ddof=1) + (len(v_out) - 1) * np.var(v_out, ddof=1)) / max(len(vals) - 2, 1))
            cohen_d = float((np.mean(v_in) - np.mean(v_out)) / max(sd_pool, 1e-9))
            tmp.append({
                "Cohort": cname,
                "Species": ds.species,
                "GeneSet": mname,
                "N_Genes_Detected": mod_matched.get(mname, -1),
                "Cell_Type": ct,
                "N_Cells": int(mask.sum()),
                "Cell_Fraction_Pct": round(100.0 * mask.sum() / len(vals), 2),
                "Mean_Score": round(float(np.mean(v_in)), 4),
                "Median_Score": round(float(np.median(v_in)), 4),
                "Delta_vs_Rest": round(float(np.mean(v_in) - np.mean(v_out)), 4),
                "Cohens_d": round(cohen_d, 3),
                "MWU_greater_p": float(p_gt),
                "MWU_twosided_p": float(p_two),
            })
        tdf = pd.DataFrame(tmp)
        if len(tdf) > 0:
            tdf["MWU_greater_q"] = bh_fdr(tdf["MWU_greater_p"].to_numpy())
            tdf["MWU_twosided_q"] = bh_fdr(tdf["MWU_twosided_p"].to_numpy())
            module_rows.append(tdf)

mod_df = pd.concat(module_rows, ignore_index=True)
mod_df.to_csv(TAB_DIR / "CellType_ModuleScore_Enrichment_All5Cohorts.csv", index=False)

# -------------------------------------------------------------------------
# 4. Individual Gene Cellular Origin Atlas (Canonical-33 + All-244 OVXE DEGs)
# -------------------------------------------------------------------------
print("[4/5] Building per-gene Cellular Origin Matrix & Specificity (tau) across Rat & Mouse atlases...")


def compute_gene_celltype_profile(ds: SingleCellDataset, gene_records: list[tuple[str, str, str, float]]) -> pd.DataFrame:
    """
    gene_records: list of (rat_symbol, query_symbol, direction, bulk_lfc)
    Returns tidy table + per-gene summary of top #1 and #2 cell types, % expressing, specificity tau.
    """
    X_log = ds.log1p_cp10k
    X_cnt = ds.counts
    sf = 1e4 / np.maximum(np.asarray(X_cnt.sum(axis=1)).ravel(), 1.0)
    upper_map = {g.upper(): i for i, g in enumerate(ds.genes)}
    cts = [ct for ct in sorted(ds.obs["cell_type"].unique()) if (ds.obs["cell_type"] == ct).sum() >= 5]
    ct_masks = {ct: (ds.obs["cell_type"] == ct).to_numpy() for ct in cts}

    summary_rows = []
    matrix_rows = []
    for rat_sym, q_sym, direction, lfc in gene_records:
        idx = upper_map.get(str(q_sym).upper(), None)
        if idx is None:
            summary_rows.append({
                "Cohort": ds.name, "Species": ds.species, "Rat_Symbol": rat_sym, "Query_Symbol": q_sym,
                "Direction": direction, "Bulk_log2FC": round(lfc, 3), "Detected_in_Atlas": False,
                "Total_Pos_Cells": 0, "Tau_Specificity": np.nan,
                "Primary_CellType": "Not_Annotated_in_Ref", "Primary_MeanLogCP10K": 0.0,
                "Primary_PctExpr": 0.0, "Primary_Share_PerCell_Pct": 0.0,
                "Secondary_CellType": "", "Secondary_MeanLogCP10K": 0.0, "Secondary_PctExpr": 0.0,
            })
            continue

        col_log = np.asarray(X_log[:, idx].todense()).ravel()
        col_cnt = np.asarray(X_cnt[:, idx].todense()).ravel()
        col_cp10k = col_cnt * sf
        tot_pos = int((col_cnt > 0).sum())

        ct_means_log = np.array([float(col_log[ct_masks[ct]].mean()) for ct in cts])
        ct_means_lin = np.array([float(col_cp10k[ct_masks[ct]].mean()) for ct in cts])
        ct_pcts = np.array([float(100.0 * (col_cnt[ct_masks[ct]] > 0).mean()) for ct in cts])
        ct_tot_umis = np.array([float(col_cnt[ct_masks[ct]].sum()) for ct in cts])

        sd_log = float(np.std(ct_means_log))
        z_log = (ct_means_log - float(np.mean(ct_means_log))) / sd_log if sd_log > 1e-9 else np.zeros_like(ct_means_log)

        sum_lin = float(ct_means_lin.sum())
        shares_percell = 100.0 * ct_means_lin / sum_lin if sum_lin > 1e-12 else np.zeros_like(ct_means_lin)
        sum_umi = float(ct_tot_umis.sum())
        shares_bulk_umi = 100.0 * ct_tot_umis / sum_umi if sum_umi > 1e-12 else np.zeros_like(ct_tot_umis)

        tau = tau_specificity(ct_means_lin)
        order = np.argsort(ct_means_lin)[::-1]
        i1 = order[0]
        i2 = order[1] if len(order) > 1 else order[0]

        for k, ct in enumerate(cts):
            matrix_rows.append({
                "Cohort": ds.name, "Species": ds.species, "Rat_Symbol": rat_sym,
                "Direction": direction, "Bulk_log2FC": round(lfc, 3),
                "Cell_Type": ct, "N_Cells": int(ct_masks[ct].sum()),
                "Mean_Log1pCP10K": round(ct_means_log[k], 4),
                "Z_Across_CellTypes": round(float(z_log[k]), 3),
                "Mean_CP10K_Linear": round(ct_means_lin[k], 3),
                "Pct_Expressing": round(ct_pcts[k], 2),
                "Share_PerCell_Pct": round(float(shares_percell[k]), 2),
                "Share_TotalUMI_Pct": round(float(shares_bulk_umi[k]), 2),
            })

        summary_rows.append({
            "Cohort": ds.name, "Species": ds.species, "Rat_Symbol": rat_sym, "Query_Symbol": ds.genes[idx],
            "Direction": direction, "Bulk_log2FC": round(lfc, 3), "Detected_in_Atlas": tot_pos > 0,
            "Total_Pos_Cells": tot_pos, "Tau_Specificity": round(tau, 3),
            "Primary_CellType": cts[i1] if tot_pos > 0 else "Undetected (<5 UMI)",
            "Primary_MeanLogCP10K": round(ct_means_log[i1], 3),
            "Primary_PctExpr": round(ct_pcts[i1], 2),
            "Primary_Share_PerCell_Pct": round(float(shares_percell[i1]), 1),
            "Primary_Share_BulkUMI_Pct": round(float(shares_bulk_umi[i1]), 1),
            "Secondary_CellType": cts[i2] if tot_pos > 0 else "",
            "Secondary_MeanLogCP10K": round(ct_means_log[i2], 3),
            "Secondary_PctExpr": round(ct_pcts[i2], 2),
            "Secondary_Share_PerCell_Pct": round(float(shares_percell[i2]), 1),
        })

    return pd.DataFrame(summary_rows), pd.DataFrame(matrix_rows)


c33_recs_rat = [
    (r.Ligand_Symbol, r.Ligand_Symbol, "Up" if r.BM_Direction == "Increased_in_BM" else "Down", float(r.BM_OVXE_vs_SC_lfc))
    for r in c33.itertuples()
]
c33_recs_mouse = [
    (r.Ligand_Symbol, r.Mouse_Symbol, "Up" if r.BM_Direction == "Increased_in_BM" else "Down", float(r.BM_OVXE_vs_SC_lfc))
    for r in c33.itertuples()
]

c33_sums, c33_mats = [], []
for cname, ds in COHORTS_BASELINE:
    recs = c33_recs_rat if ds.species == "rat" else c33_recs_mouse
    s_df, m_df = compute_gene_celltype_profile(ds, recs)
    c33_sums.append(s_df)
    c33_mats.append(m_df)

c33_sum_all = pd.concat(c33_sums, ignore_index=True)
c33_mat_all = pd.concat(c33_mats, ignore_index=True)
c33_sum_all.to_csv(TAB_DIR / "Canonical33_PerGene_CellOrigin_All5Cohorts.csv", index=False)
c33_mat_all.to_csv(TAB_DIR / "Canonical33_CellType_ExpressionMatrix_All5Cohorts.csv", index=False)

# Also run per-gene origin classification on ALL 239 non-artifact OVXE DEGs across Rat + Mouse!
d244_recs_rat = [(r.Gene_Symbol, r.Gene_Symbol, r.Direction, float(r.DESeq2_lfc)) for r in d244_clean.itertuples()]
d244_recs_mouse = [(r.Gene_Symbol, r.Mouse_Symbol, r.Direction, float(r.DESeq2_lfc)) for r in d244_clean.itertuples()]

d244_sums = []
for cname, ds in COHORTS_BASELINE:
    recs = d244_recs_rat if ds.species == "rat" else d244_recs_mouse
    s_df, _ = compute_gene_celltype_profile(ds, recs)
    d244_sums.append(s_df)

d244_sum_all = pd.concat(d244_sums, ignore_index=True)
d244_sum_all.to_csv(TAB_DIR / "AllOVXE239_PerGene_CellOrigin_All5Cohorts.csv", index=False)

# -------------------------------------------------------------------------
# 5. Dynamic In-Vivo OVX Trajectory Check in Female SD Rat Femur (GSE343407: H0 -> H1 -> H4)
# -------------------------------------------------------------------------
print("[5/5] Quantifying in-vivo OVX cellular proportion & module dynamics in Female SD Rat Femur (GSE343407)...")
ovx_comp = (
    ds_343.obs.groupby(["stage_code", "condition", "cell_type"])
    .size()
    .unstack(fill_value=0)
)
ovx_pct = ovx_comp.div(ovx_comp.sum(axis=1), axis=0) * 100.0
ovx_pct.to_csv(TAB_DIR / "Rat_GSE343407_OVX_CellProportion_Dynamics.csv")

print("\n=== SUMMARY: Canonical-33 Net (Up20 - Down13) Score Top & Bottom Cell Types ===")
for cname in mod_df["Cohort"].unique():
    sub = mod_df[(mod_df["Cohort"] == cname) & (mod_df["GeneSet"] == "Canonical33_NetUpMinusDown")].sort_values("Cohens_d", ascending=False)
    top3 = [(r.Cell_Type, r.Cohens_d, f"q={r.MWU_twosided_q:.2e}") for r in sub.head(3).itertuples()]
    bot3 = [(r.Cell_Type, r.Cohens_d, f"q={r.MWU_twosided_q:.2e}") for r in sub.tail(3).itertuples()]
    print(f"  [{cname}]")
    print(f"    UP-enriched  : {top3}")
    print(f"    DOWN-enriched: {bot3}")

print("\n=== SUMMARY: All-OVXE (Up117 - Down122) Score Top & Bottom Cell Types ===")
for cname in mod_df["Cohort"].unique():
    sub = mod_df[(mod_df["Cohort"] == cname) & (mod_df["GeneSet"] == "AllOVXE_NetUpMinusDown")].sort_values("Cohens_d", ascending=False)
    top3 = [(r.Cell_Type, r.Cohens_d, f"q={r.MWU_twosided_q:.2e}") for r in sub.head(3).itertuples()]
    bot3 = [(r.Cell_Type, r.Cohens_d, f"q={r.MWU_twosided_q:.2e}") for r in sub.tail(3).itertuples()]
    print(f"  [{cname}]")
    print(f"    UP-enriched  : {top3}")
    print(f"    DOWN-enriched: {bot3}")
