import os
import pandas as pd
import numpy as np
from scipy import stats

OUT = r"D:\HN00222960\outputs\R21FNQ0722_40Tissue_Alignment_Quant_SNP_2026-12-01"
m = pd.read_csv(os.path.join(OUT, "tables", "01_R21FNQ0722_40Sample_Alignment_Quant_SNP_Master.csv"))
pur = pd.read_csv(os.path.join(OUT, "tables", "03_Tissue_Marker_Purity_Audit.csv"))
l2 = pd.read_csv(os.path.join(OUT, "quantification", "R21FNQ0722_40samples_log2CPM.tsv"), sep="\t")
raw = pd.read_csv(os.path.join(OUT, "quantification", "R21FNQ0722_40samples_Raw_Counts.tsv"), sep="\t")
dsq = pd.read_csv(os.path.join(OUT, "quantification", "R21FNQ0722_40samples_PerTissue_DESeq2_NormCounts.tsv"), sep="\t", dtype={"Gene_ID": str})

print("=== 1. ALL 40 SAMPLES TISSUE MARKER PURITY & CONTAMINATION CHECK ===")
pm = m[["Standard_Sample_ID", "Tissue_Code", "Group_Code", "Run_ID", "RIN", "ProteinCoding_Detected_GE10"]].merge(pur, on="Standard_Sample_ID")
pcols = ["Standard_Sample_ID", "ProteinCoding_Detected_GE10", "Marker_Liver", "Marker_WAT_Adipocyte",
         "Marker_BAT_Thermogenic", "Marker_Pancreas_Exocrine", "Marker_Muscle_General",
         "Marker_Muscle_Slow_Soleus", "Marker_Lymphoid_Contam", "Marker_Urothelium_Contam"]
print(pm[pcols].to_string(index=False))

print("\n=== 2. CANONICAL chrY GENE COUNTS ACROSS ALL 40 SAMPLES (Confirm Female Sex) ===")
y_genes = raw[raw["GTF_Chrom"] == "chrY"]
sids = m["Standard_Sample_ID"].tolist()
y_sums = y_genes[sids].sum(axis=0)
print("Total annotated chrY genes:", len(y_genes), "| Max assigned chrY gene count in any sample:", int(y_sums.max()))
print("Top 8 samples by chrY gene counts:", y_sums.sort_values(ascending=False).head(8).to_dict())
if y_sums.max() > 0:
    print(y_genes[y_genes[sids].sum(axis=1) > 0][["Gene_ID", "Gene_Symbol", "SC_390_Gastroc", "SE_397_Femoral", "SE_397_TA", "SC_390_Liver", "OVXC_401_TA"]].to_string(index=False))

print("\n=== 3. Dbp/Arntl/Per2/Nr1d1/Ucp1/Retn IN R21 Fat vs Macrogen 5F2-27 (which matched Rat#397 40/40 SNPs!) ===")
mac = pd.read_csv(r"D:\HN00222960\Macrogen n=3\result_RNAseq\Expression_profile\StringTie\Expression_Profile.rn6.gene.txt", sep="\t", dtype={"Gene_ID": str})
for g in ["Dbp", "Arntl", "Per2", "Nr1d1", "Ucp1", "Retn", "Lep", "Adipoq"]:
    r_row = l2[l2["Gene_Symbol"] == g]
    m_row = mac[mac["Gene_Symbol"] == g]
    if len(r_row):
        rr = r_row.iloc[0]
        s_r21 = f"SC={rr['SC_390_Fat']:.2f}, SE={rr['SE_397_Fat']:.2f}, OVXC={rr['OVXC_401_Fat']:.2f}, OVXE={rr['OVXE_399_Fat']:.2f}"
        s_mac = ""
        if len(m_row):
            mr = m_row.iloc[0]
            # Compute log2(CPM+1) for 5F2-27 and 5F2-25 (SE) and 5F2-28 (OVXC)
            c27 = pd.to_numeric(mr["5F2-27_Read_Count"], errors="coerce")
            c25 = pd.to_numeric(mr["5F2-25_Read_Count"], errors="coerce")
            c28 = pd.to_numeric(mr["5F2-28_Read_Count"], errors="coerce")
            s_mac = f" | Mac_RC: 5F2-25(SE)={c25:.0f}, 5F2-27(OVXC-1/Rat397!)={c27:.0f}, 5F2-28(OVXC-2)={c28:.0f}"
        print(f"  {g:7s}: R21_Fat({s_r21}){s_mac}")

print("\n=== 4. MACROGEN LIVER CONTRASTS vs R21 LIVER SAMPLES (Check OVXE_399_Liver=Rat397 & SE_397_Liver=Mix) ===")
sc_cols = ["Liver-1_Read_Count", "Liver-2_Read_Count", "Liver-3_Read_Count"]
for grp_m, cols_m in [
    ("Mac_SE_vs_SC",   ["Liver-4_Read_Count", "Liver-5_Read_Count", "Liver-6_Read_Count"]),
    ("Mac_OVXC_vs_SC", ["Liver-7_Read_Count", "Liver-8_Read_Count", "Liver-9_Read_Count"]),
    ("Mac_OVXE_vs_SC", ["Liver-10_Read_Count", "Liver-11_Read_Count", "Liver-12_Read_Count"]),
]:
    mm = mac[["Gene_ID"] + sc_cols + cols_m].copy()
    for c in sc_cols + cols_m:
        mm[c] = pd.to_numeric(mm[c], errors="coerce").fillna(0.0)
        mm[c + "_cpm"] = mm[c] / max(mm[c].sum(), 1.0) * 1e6
    mm["sc"] = mm[[c + "_cpm" for c in sc_cols]].mean(axis=1)
    mm["te"] = mm[[c + "_cpm" for c in cols_m]].mean(axis=1)
    mm["mac_lfc"] = np.log2((mm["te"] + 0.5) / (mm["sc"] + 0.5))
    mg = dsq[["Gene_ID", "SC_390_Liver", "SE_397_Liver", "OVXC_401_Liver", "OVXE_399_Liver"]].merge(mm[["Gene_ID", "mac_lfc", "sc", "te"]], on="Gene_ID")
    mg = mg[(mg["SC_390_Liver"] >= 10) & (mg["OVXE_399_Liver"] >= 10) & (mg["sc"] + mg["te"] >= 20)]
    res = []
    for r21_col in ["SE_397_Liver", "OVXC_401_Liver", "OVXE_399_Liver"]:
        lfc_r = np.log2((mg[r21_col] + 0.5) / (mg["SC_390_Liver"] + 0.5))
        rho, _ = stats.spearmanr(lfc_r, mg["mac_lfc"])
        res.append(f"{r21_col}={rho:+.4f}")
    print(f"  {grp_m:15s}: " + " | ".join(res))

print("\n=== 5. ALSO CHECK MACROGEN LIVER OVXE/SC STRONG DEGs (|LFC|>=1) AGAINST R21 LIVER SAMPLES ===")
mm = mac[["Gene_ID", "Gene_Symbol"] + sc_cols + ["Liver-10_Read_Count", "Liver-11_Read_Count", "Liver-12_Read_Count"]].copy()
for c in sc_cols + ["Liver-10_Read_Count", "Liver-11_Read_Count", "Liver-12_Read_Count"]:
    mm[c] = pd.to_numeric(mm[c], errors="coerce").fillna(0.0)
    mm[c + "_cpm"] = mm[c] / max(mm[c].sum(), 1.0) * 1e6
mm["sc"] = mm[[c + "_cpm" for c in sc_cols]].mean(axis=1)
mm["oe"] = mm[[c + "_cpm" for c in ["Liver-10_Read_Count", "Liver-11_Read_Count", "Liver-12_Read_Count"]]].mean(axis=1)
mm["mac_lfc"] = np.log2((mm["oe"] + 0.5) / (mm["sc"] + 0.5))
mg = dsq[["Gene_ID", "Gene_Symbol", "SC_390_Liver", "SE_397_Liver", "OVXC_401_Liver", "OVXE_399_Liver"]].merge(mm[["Gene_ID", "mac_lfc", "sc", "oe"]], on="Gene_ID")
strong = mg[(mg["mac_lfc"].abs() >= 1.0) & (mg["SC_390_Liver"] >= 10) & (mg["OVXC_401_Liver"] >= 10) & (mg["SE_397_Liver"] >= 10) & (mg["OVXE_399_Liver"] >= 10)]
for r21_col in ["SE_397_Liver", "OVXC_401_Liver", "OVXE_399_Liver"]:
    lfc_r = np.log2((strong[r21_col] + 0.5) / (strong["SC_390_Liver"] + 0.5))
    rho, p = stats.spearmanr(lfc_r, strong["mac_lfc"])
    sa = (np.sign(lfc_r) == np.sign(strong["mac_lfc"])).mean() * 100
    print(f"  Mac_OVXE_2Fold (n={len(strong)}) vs R21 {r21_col:15s}/SC_390: rho={rho:+.4f} (p={p:.2e}), sign_agree={sa:.1f}%")
for g in ["Sds", "Gpt", "Gls2", "Lifr", "A1bg", "Prlr", "Cyp2c12", "Igf1"]:
    rr = mg[mg["Gene_Symbol"] == g]
    if len(rr):
        r = rr.iloc[0]
        print(f"  Key Liver Gene {g:8s}: Mac_OVXE/SC={r['mac_lfc']:+.2f} | R21 Norm: SC={r['SC_390_Liver']:.1f}, SE(mix)={r['SE_397_Liver']:.1f}, OVXC={r['OVXC_401_Liver']:.1f}, OVXE_lbl(Rat397!)={r['OVXE_399_Liver']:.1f}")
