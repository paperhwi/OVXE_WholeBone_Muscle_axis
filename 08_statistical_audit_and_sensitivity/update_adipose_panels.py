
"""Update Fig. 6 to use the SNP-filtered vWAT fit in the same panels as the text."""
from pathlib import Path
import pandas as pd
import numpy as np

REV = Path(__file__).resolve().parents[1]
OUT = REV / "supplementary"
ROOT = REV.parents[1]
STATS = ROOT / "Muscle_Serum_Adipose_Axis_DeepAnalysis_2026-12-09" / "tables"
META = ROOT / "MultiOmics_Metabolome_MultiOrgan_3Cohort_Meta_2026-12-01" / "tables"
ann = pd.read_csv(ROOT / "DryLab_Complete_2026-11-18/de_qc/inputs/gene_annotation.csv")
v8 = pd.read_csv(STATS / "01_DESeq2_edgeR_vWAT_clean_n8.csv.gz").query("contrast == 'OVXE_vs_SC'")
v8 = v8.merge(ann[["Gene_ID","Gene_Symbol"]],on="Gene_ID").sort_values("baseMean",ascending=False)
v8_de = v8.set_index("Gene_ID")
v8 = v8.drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")["DESeq2_lfc"]
depot = pd.read_csv(META / "09_Clean_Adipose_Depot_Comparison_eWAT_iWAT_BAT.csv")
depot["Mac_CleanWAT_OVXE"] = depot.Gene.map(v8)
print("Genes without an eligible vWAT contrast:", depot.loc[depot.Mac_CleanWAT_OVXE.isna(),"Gene"].tolist())
depot.to_csv(OUT / "Fig6a_adipose_profiles_n8.csv",index=False)
meta = pd.read_csv(META / "12_ThreeCohort_8Compartment_Systemic_MetaGenes.csv")
genes = ["Lama3","Aebp1","Cthrc1","Serpine1","Pnrc1","Slc22a5","Lipg","Rnf212","Wnt16"]
meta = meta.set_index("Gene_Symbol").loc[genes].copy()
meta["Mac_CleanWAT_OVXE"] = meta.index.map(v8)
cols = meta.columns[:8]
meta["N_Valid"] = meta[cols].notna().sum(axis=1)
meta["N_Up_gt025"] = meta[cols].gt(.25).sum(axis=1)
meta["N_Dn_lt025"] = meta[cols].lt(-.25).sum(axis=1)
meta["Mean_l2FC_8Comp"] = meta[cols].mean(axis=1)
meta["Max_Dir_Agree"] = meta[["N_Up_gt025","N_Dn_lt025"]].max(axis=1)
meta.to_csv(OUT / "Fig6d_cross_compartment_profiles_n8.csv")
r21_path = ROOT / "R21FNQ0722_40Tissue_Alignment_Quant_SNP_2026-12-01/quantification/R21FNQ0722_40samples_Raw_Counts.tsv"
r21 = pd.read_csv(r21_path,sep="\t").query("GTF_Chrom != 'chrM' and gene_biotype == 'protein_coding'").set_index("Gene_ID")
clock = {"Arntl","Clock","Npas2","Per1","Per2","Per3","Cry1","Cry2","Nr1d1","Nr1d2",
         "Dbp","Tef","Hlf","Ciart","Nfil3","Rora","Rorc","Bhlhe40","Bhlhe41"}
stats = []
sources = []
for tissue in ("iWAT","BAT"):
    pair = [f"SC_390_{tissue}",f"OVXE_399_{tissue}"]
    samples = pair if tissue=="BAT" else pair+[f"OVXC_401_{tissue}"]
    counts = r21[samples]
    positive = counts[counts.gt(0).all(axis=1)]
    gm = np.exp(np.log(positive).mean(axis=1))
    eligible = gm.ge(10)
    sf = positive[eligible].div(gm[eligible],axis=0).median()
    sf /= np.exp(np.log(sf).mean())
    log2 = np.log2(counts.div(sf,axis=1)+1)
    change = (log2[pair[1]]-log2[pair[0]]).rename("R21_log2FC")
    de = v8_de[v8_de.DESeq2_q.lt(.05) & ~v8_de.Gene_Symbol.isin(clock)]
    valid = de[["Gene_Symbol","DESeq2_lfc"]].join(change).dropna()
    valid = valid.loc[valid.index.intersection(counts[counts[pair].max(axis=1).ge(10)].index)]
    valid["Comparison"] = f"R21_{tissue}_OVXE"
    sources.append(valid)
    stats.append({"Comparison":f"R21_{tissue}_OVXE","N_genes":len(valid),
                  "Spearman_r":valid.DESeq2_lfc.corr(valid.R21_log2FC,method="spearman")})
pd.concat(sources).to_csv(OUT / "Fig6a_gene_rank_source_n8.csv")
pd.DataFrame(stats).to_csv(OUT / "Fig6a_gene_rank_concordance_n8.csv",index=False)
print(stats)
print(meta[["Mac_CleanWAT_OVXE","N_Up_gt025","N_Dn_lt025"]].to_string())

