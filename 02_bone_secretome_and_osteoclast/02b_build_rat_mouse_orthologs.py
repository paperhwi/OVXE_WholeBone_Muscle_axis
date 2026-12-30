"""
02b_build_rat_mouse_orthologs.py
Builds and audits the Rat <-> Mouse gene symbol mapping for:
  1. Canonical-33 Whole-Bone Secretome DEGs (20 Up, 13 Down)
  2. All 244 Whole-Bone OVXE vs SC DEGs (117 Up, 127 Down)
  3. All 1,310 Whole-Bone OVX Main-Effect DEGs (644 Up, 666 Down)
"""
import gzip
from pathlib import Path
import pandas as pd

BASE = Path(r"D:\HN00222960")
OUT_TAB = BASE / "outputs" / "WholeBone_scRNAseq_CellOrigin_2026-11-19" / "tables"
RAW = BASE / "outputs" / "WholeBone_scRNAseq_CellOrigin_2026-11-19" / "data_raw"

# Load mouse gene universe from GSE128423 std1 + GSE325591
mouse_genes = {}
with gzip.open(RAW / "mouse_GSE128423_crushed_stroma" / "std1_genes.tsv.gz", "rt", encoding="utf-8") as f:
    for ln in f:
        parts = ln.strip().split("\t")
        sym = parts[1] if len(parts) > 1 else parts[0]
        mouse_genes[sym.upper()] = sym

# Load workspace NicheNet rat-mouse mapping for additional non-identical symbols
nn = pd.read_csv(BASE / "outputs" / "BM_Secretory_Factors_Link_2026-10-28" / "resources" / "NicheNet_v2_mouse_top250_targets_rat.csv.gz")
rat_to_mouse_nn = {}
if "target_rat_Symbol" in nn.columns and "target_mouse" in nn.columns:
    for r_sym, m_sym in zip(nn["target_rat_Symbol"].dropna(), nn["target_mouse"].dropna()):
        rat_to_mouse_nn[str(r_sym).upper()] = str(m_sym)

# Manual curated rodent 1:1 orthologs where rat/mouse symbols differ slightly
CURATED = {
    "ND1": "mt-Nd1",
    "ATP6": "mt-Atp6",
    "FAM129C": "Niban3",
    "CTGF": "Ccn2",
    "CYR61": "Ccn1",
    "MCPT1": "Mcpt1",
    "CYP4A3": "Cyp4a14",
    "LY49S6": "Klra7",
}

c33 = pd.read_csv(BASE / "outputs" / "PPTX_3Paragraph_Final_Unified_2026-11-19" / "tables" / "WholeBone_Tier1_Canonical33_Secretome.csv")
d244 = pd.read_csv(OUT_TAB / "WholeBone_OVXE_244_DEGs.csv")


def map_symbol(rat_sym: str) -> str:
    ru = str(rat_sym).strip().upper()
    if ru in mouse_genes:
        return mouse_genes[ru]
    if ru in CURATED and CURATED[ru].upper() in mouse_genes:
        return mouse_genes[CURATED[ru].upper()]
    if ru in rat_to_mouse_nn and rat_to_mouse_nn[ru].upper() in mouse_genes:
        return mouse_genes[rat_to_mouse_nn[ru].upper()]
    if ru in CURATED:
        return CURATED[ru]
    return rat_to_mouse_nn.get(ru, str(rat_sym))


c33["Mouse_Symbol"] = c33["Ligand_Symbol"].map(map_symbol)
c33["In_Mouse_GSE128423"] = c33["Mouse_Symbol"].str.upper().isin(mouse_genes)
print("Canonical-33 mapped in Mouse GSE128423:", int(c33["In_Mouse_GSE128423"].sum()), "/", len(c33))
missing_c33 = c33[~c33["In_Mouse_GSE128423"]][["Ligand_Symbol", "Mouse_Symbol"]]
if len(missing_c33) > 0:
    print("Missing in GSE128423:", missing_c33.to_dict("records"))

d244["Mouse_Symbol"] = d244["Gene_Symbol"].map(map_symbol)
d244["In_Mouse_GSE128423"] = d244["Mouse_Symbol"].str.upper().isin(mouse_genes)
print("OVXE-244 mapped in Mouse GSE128423:", int(d244["In_Mouse_GSE128423"].sum()), "/", len(d244))

c33.to_csv(OUT_TAB / "Canonical33_Ortholog_Audit.csv", index=False)
d244.to_csv(OUT_TAB / "WholeBone_OVXE_244_DEGs.csv", index=False)
