from pathlib import Path
import csv
import gzip

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "inputs"
RESULT = ROOT / "results"
TABLES = ROOT.parent / "tables"
WORKSPACE = ROOT.parents[2]
NCBI = WORKSPACE / "outputs/OVX_Aging_Senescence_2026-10-21/sources"

MUSCLE = "Postn Sfrp2 Col6a6 Fap Pdgfra Tnmd Scx Itgav Itgb3 Itgb5 Notch1 Notch2 Notch3 Insr Igf1r Tgfbr1 Tgfbr2 Lrp5 Lrp6".split()
DNL = "Fasn Acaca Acly Scd Scd2 Elovl6 Srebf1 Mlxipl".split()
GR = "Fkbp5 Tsc22d3 Zbtb16 Klf15 Ddit4 Agt Pik3r1 Sgk1 Nr3c1".split()
ADIPOSE = DNL + GR + "Retn Adipoq Pparg".split()
PANCREAS = "ADIPOR1 ADIPOR2 CAP1 INSR IGF1R ITGAV ITGB5 TGFBR1 TGFBR2 NPR2 AXL".split()

def geo_metadata(accession):
    out = {}
    with gzip.open(INPUT / f"{accession}_series_matrix.txt.gz", "rt", errors="replace") as source:
        for line in source:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!Sample_"):
                continue
            field, *values = next(csv.reader([line], delimiter="\t"))
            if field == "!Sample_characteristics_ch1":
                key = values[0].partition(":")[0].lower()
                out[key] = [entry.partition(":")[2].strip() for entry in values]
            elif field in ["!Sample_title", "!Sample_geo_accession"]:
                out[field.removeprefix("!Sample_")] = values
    return pd.DataFrame(out)

def human_info():
    info = pd.read_table(NCBI / "Homo_sapiens.gene_info.gz", usecols=["GeneID", "Symbol", "dbXrefs"])
    info["ensembl"] = info.dbXrefs.str.extract(r"Ensembl:(ENSG\d+)")
    return info

def orthology():
    path = RESULT / "ncbi_rat_human_one_to_one.csv"
    if path.exists():
        return pd.read_csv(path)
    cols = ["rat_taxon", "rat_gene_id", "relationship", "human_taxon", "human_gene_id"]
    matches = []
    for chunk in pd.read_table(NCBI / "gene_orthologs.gz", header=0, names=cols, chunksize=500_000):
        matches.append(chunk.loc[(chunk.rat_taxon == 10116) & (chunk.human_taxon == 9606), ["rat_gene_id", "human_gene_id"]])
        swap = chunk.loc[(chunk.rat_taxon == 9606) & (chunk.human_taxon == 10116), ["human_gene_id", "rat_gene_id"]].copy()
        swap.columns = ["rat_gene_id", "human_gene_id"]
        matches.append(swap)
    pairs = pd.concat(matches, ignore_index=True).drop_duplicates()
    pairs = pairs.loc[~pairs.rat_gene_id.duplicated(keep=False) & ~pairs.human_gene_id.duplicated(keep=False)]
    rat = pd.read_table(INPUT / "Rattus_norvegicus.gene_info.gz", usecols=["GeneID", "Symbol"]).rename(columns={"GeneID":"rat_gene_id", "Symbol":"rat_symbol"})
    human = human_info().rename(columns={"GeneID":"human_gene_id","Symbol":"human_symbol"})
    pairs = pairs.merge(rat, validate="1:1").merge(human.drop(columns="dbXrefs"), validate="1:1")
    pairs.to_csv(path,index=False)
    return pairs
