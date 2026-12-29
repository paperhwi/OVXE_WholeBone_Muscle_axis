from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

BASE = Path(r"D:\HN00222960\outputs\JCSM_Manuscript_2026-12-10\JCSM_Audited_Final_2026-12-29\additional_analyses_2026-12-29")
DE_DIR = BASE / "public_liver_timecourse/de_results"
OUT_TBL = BASE / "tables"
OUT_TBL.mkdir(parents=True, exist_ok=True)

# Load our primary 6-wk Liver n=11 DESeq2
our = pd.read_csv(BASE / "deseq2_stats/Liver_n11_primary_4contrasts_DESeq2.csv")
our["Gene_U"] = our["Gene_Symbol"].astype(str).str.upper()

def load_our(contrast):
    sub = our[our["Contrast"] == contrast].drop_duplicates("Gene_U").set_index("Gene_U")
    return sub[["log2FoldChange", "stat", "pvalue", "padj"]].copy()

our_oesc = load_our("OVXE_vs_SC")
our_sesc = load_our("SE_vs_SC")
our_oeoc = load_our("OVXE_vs_OVXC")
our_ocsc = load_our("OVXC_vs_SC")

# Load Willis 2026 (34-40 wk Female mouse)
wdf = pd.read_excel(
    r"D:\HN00222960\outputs\JCSM_Manuscript_2026-12-10\analysis_logic_2026-12-14\Willis_2026_DataS1.xlsx",
    sheet_name="Fig2A-B", skiprows=1
).iloc[:, :5].copy()
wdf.columns = ["ensembl", "Gene", "log2FoldChange", "stat", "padj"]
wdf = wdf.dropna(subset=["Gene", "log2FoldChange"]).copy()
wdf["Gene_U"] = wdf["Gene"].astype(str).str.upper()
wdf["pvalue"] = np.nan
wdf = wdf.drop_duplicates("Gene_U").set_index("Gene_U")[["log2FoldChange", "stat", "pvalue", "padj"]]

def load_ext(fname):
    df = pd.read_csv(DE_DIR / fname)
    df["Gene_U"] = df["Gene"].astype(str).str.upper()
    return df.drop_duplicates("Gene_U").set_index("Gene_U")[["log2FoldChange", "stat", "pvalue", "padj"]]

cohorts = [
    ("10d_NIAAA_M",  "10d+binge (GSE346368, M mouse)",       load_ext("DE_10d_NIAAA_GSE346368.csv")),
    ("10d_NIAAA_F",  "10d+binge (GSE280478, F mouse*)",      load_ext("DE_10d_FemaleWT_GSE280478.csv")),
    ("3wk_LDC_F",    "3 wk LDC (GSE221713, F mouse)",        load_ext("DE_3wk_Female_GSE221713.csv")),
    ("5wk_LDC_Rat",  "5 wk LDC (GSE33785, M rat)",           load_ext("DE_5wk_Rat_GSE33785.csv")),
    ("6wk_Our_SE",   "6 wk LDC (Ours SE/SC, F rat)",         our_sesc),
    ("6wk_Our_OVXE", "6 wk LDC (Ours OVXE/SC, F rat)",       our_oesc),
    ("8wk_LDC_F",    "8 wk 5% EtOH (GSE239714, F mouse)",    load_ext("DE_8wk_FemaleWT_GSE239714.csv")),
    ("16wk_WDA_M",   "16 wk WDA (GSE269058, M mouse)",       load_ext("DE_16wk_WDA_GSE269058.csv")),
    ("34wk_EtOH_F",  "34–40 wk 20% EtOH (Willis2026, F)",    wdf),
]

print("=== 1. CONCORDANCE OF OUR 6-WK OVXE/SC LIVER DEGs (1,568 DEGs) ACROSS TIMEPOINTS ===")
our_degs = our_oesc[our_oesc["padj"] < 0.05]
conc_rows = []
for cid, lbl, dfc in cohorts:
    m_all = our_oesc.join(dfc, lsuffix="_our", rsuffix="_ext", how="inner").dropna(subset=["log2FoldChange_our", "log2FoldChange_ext"])
    m_deg = our_degs.join(dfc, lsuffix="_our", rsuffix="_ext", how="inner").dropna(subset=["log2FoldChange_our", "log2FoldChange_ext"])
    m_dual = m_deg[m_deg["padj_ext"] < 0.05]
    rho_all, p_all = spearmanr(m_all["log2FoldChange_our"], m_all["log2FoldChange_ext"])
    rho_deg, p_deg = spearmanr(m_deg["log2FoldChange_our"], m_deg["log2FoldChange_ext"])
    agree_deg = (np.sign(m_deg["log2FoldChange_our"]) == np.sign(m_deg["log2FoldChange_ext"])).mean()
    agree_dual = (np.sign(m_dual["log2FoldChange_our"]) == np.sign(m_dual["log2FoldChange_ext"])).mean() if len(m_dual) else np.nan
    conc_rows.append({
        "Cohort": cid, "Label": lbl, "n_shared_all": len(m_all),
        "rho_all": rho_all, "P_all": p_all,
        "n_our_DEGs_found": len(m_deg), "rho_our_DEGs": rho_deg, "P_deg": p_deg,
        "sign_agree_our_DEGs": agree_deg, "n_dual_FDR05": len(m_dual), "sign_agree_dual": agree_dual
    })
conc_df = pd.DataFrame(conc_rows)
print(conc_df.round(4).to_string(index=False))
conc_df.to_csv(OUT_TBL / "09a_Liver_CrossDuration_Concordance.csv", index=False)

print("\n=== 2. MODULE-LEVEL MEAN LOG2FC TRAJECTORIES ACROSS TIMEPOINTS ===")
modules = {
    "Periportal Nitrogen / Urea":     ["SDS", "GPT", "GLS2", "ASS1", "ASL", "CPS1", "ARG1", "RHBG"],
    "Early ECM & Integrin Priming":   ["COL1A1", "COL3A1", "COL6A1", "MMP2", "SPP1", "DES", "TGFB3", "ITGA8", "ITGA6", "PXN"],
    "Late Overt Fibrosis / Myofib.":  ["ACTA2", "TIMP1", "LOX", "LOXL2", "TGFB1", "PDGFRB", "CTGF", "FN1", "ITGB1", "ITGAV", "COL1A2"],
    "De Novo Lipogenesis":            ["SREBF1", "FASN", "ACACA", "ELOVL6", "SCD"],
    "Mito FAO / Carnitine":           ["CRAT", "CPT2", "PDK4", "HADHB", "CPT1A", "CD36"],
    "GH-STAT5 / PRMT6 Endocrine":     ["LIFR", "GHR", "SOCS2", "PRMT6", "NUCB2", "A1BG"],
    "NRF2 Antioxidant / Detox":       ["NFE2L2", "NQO1", "HMOX1", "GCLC", "GCLM", "TXNRD1", "GSTM1"],
    "Acute Endotoxin / Inflamm.":     ["CD14", "TLR4", "LBP", "TNF", "IL1B", "CCL2", "CXCL1"],
}
mod_rows = []
for mname, glist in modules.items():
    row = {"Module": mname, "n_genes": len(glist)}
    for cid, _, dfc in cohorts:
        vals = [dfc.loc[g, "log2FoldChange"] for g in glist if g in dfc.index and pd.notna(dfc.loc[g, "log2FoldChange"])]
        row[cid] = np.mean(vals) if vals else np.nan
        row[cid + "_n"] = len(vals)
    mod_rows.append(row)
mod_df = pd.DataFrame(mod_rows)
show_cols = ["Module"] + [c[0] for c in cohorts]
print(mod_df[show_cols].round(3).to_string(index=False))
mod_df.to_csv(OUT_TBL / "09b_Liver_CrossDuration_ModuleTrajectories.csv", index=False)

print("\n=== 3. KEY GENE-BY-GENE LOG2FC MATRIX ACROSS TIMEPOINTS ===")
key_genes = [
    # Periportal nitrogen
    "SDS", "GPT", "GLS2", "ASS1", "ASL", "RHBG",
    # Early ECM / Stellate / Integrin (Our 6-wk DEGs)
    "SPP1", "COL1A1", "COL3A1", "COL6A1", "MMP2", "DES", "TGFB3", "ITGA8", "ITGA6", "PXN",
    # Late overt fibrosis markers (Not yet sig at 6 wk)
    "ACTA2", "TIMP1", "LOXL2", "TGFB1", "CCL2",
    # Lipogenesis & FAO
    "SREBF1", "FASN", "CD36", "CRAT", "CPT2", "PDK4", "FGF21",
    # Endocrine / GH-STAT5 / PRMT6 / Hepatokines
    "LIFR", "GHR", "SOCS2", "PRMT6", "ESR1", "AHSG", "NUCB2", "A1BG",
    # Early protective / Endotoxin
    "CD14", "NR1I2", "NFE2L2", "NQO1", "HMOX1", "BHMT", "CYP2E1",
]
g_rows = []
for g in key_genes:
    r = {"Gene": g}
    for cid, _, dfc in cohorts:
        r[cid + "_LFC"] = dfc.loc[g, "log2FoldChange"] if g in dfc.index else np.nan
        r[cid + "_q"]   = dfc.loc[g, "padj"] if g in dfc.index else np.nan
    g_rows.append(r)
gdf = pd.DataFrame(g_rows)
gdf.to_csv(OUT_TBL / "09c_Liver_CrossDuration_KeyGenes.csv", index=False)
lfc_cols = ["Gene"] + [c[0] + "_LFC" for c in cohorts]
pd.set_option("display.width", 220)
pd.set_option("display.max_columns", 20)
print(gdf[lfc_cols].round(2).to_string(index=False))
