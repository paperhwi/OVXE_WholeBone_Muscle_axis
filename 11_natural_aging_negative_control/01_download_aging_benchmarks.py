# -*- coding: utf-8 -*-
"""
01_download_aging_benchmarks.py
Downloads:
  1. GSE132040 (Schaum et al., Nature 2020 - Tabula Muris Senis Bulk RNA-seq:
     Bone, Limb_Muscle, Liver, GAT, SCAT, BAT across lifespan 1-27 mo in Female & Male mice)
  2. GSE53960 (Yu et al., Nat Commun 2014 - Rat BodyMap: filelist + series matrix check
     for Female F344 rat 21 wk vs 104 wk Muscle & Liver)
  3. Official MSigDB / GSEA JSON gene sets for SAUL_SEN_MAYO (125 genes),
     FRIDMAN_SENESCENCE_UP, REACTOME_CELLULAR_SENESCENCE, REACTOME_SASP, etc.
"""
from __future__ import annotations

import json
import urllib.request
from pathlib import Path

BASE = Path(r"D:\HN00222960\outputs\OVXE_Accelerated_Aging_Audit_2026-12-09")
DATA = BASE / "data_public"
DATA.mkdir(parents=True, exist_ok=True)


def fetch(url: str, dest: Path):
    if dest.exists() and dest.stat().st_size > 100:
        print(f"Cached: {dest.name} ({dest.stat().st_size:,} bytes)")
        return
    print(f"Downloading: {url}")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=120) as r, open(dest, "wb") as f:
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            f.write(chunk)
    print(f"  Saved: {dest.name} ({dest.stat().st_size:,} bytes)")


# 1. GSE132040 Tabula Muris Senis Bulk RNA-seq
fetch(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132040/suppl/GSE132040_MACA_Bulk_metadata.csv.gz",
    DATA / "GSE132040_MACA_Bulk_metadata.csv.gz",
)
fetch(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132040/suppl/GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz",
    DATA / "GSE132040_counts.csv.gz",
)

# 2. GSE53960 Rat BodyMap filelist & series matrix (let's check structure first)
fetch(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53960/suppl/filelist.txt",
    DATA / "GSE53960_filelist.txt",
)

# 3. Official MSigDB JSON gene sets (mouse / human exact curated sets)
MSIG_SETS = [
    ("SAUL_SEN_MAYO", "https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp?geneSetName=SAUL_SEN_MAYO&fileType=json"),
    ("FRIDMAN_SENESCENCE_UP", "https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp?geneSetName=FRIDMAN_SENESCENCE_UP&fileType=json"),
    ("FRIDMAN_SENESCENCE_DN", "https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp?geneSetName=FRIDMAN_SENESCENCE_DN&fileType=json"),
    ("REACTOME_CELLULAR_SENESCENCE", "https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp?geneSetName=REACTOME_CELLULAR_SENESCENCE&fileType=json"),
    ("REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP", "https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp?geneSetName=REACTOME_SENESCENCE_ASSOCIATED_SECRETORY_PHENOTYPE_SASP&fileType=json"),
    ("REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE", "https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp?geneSetName=REACTOME_OXIDATIVE_STRESS_INDUCED_SENESCENCE&fileType=json"),
    ("REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE", "https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp?geneSetName=REACTOME_DNA_DAMAGE_TELOMERE_STRESS_INDUCED_SENESCENCE&fileType=json"),
    ("GOBP_CELLULAR_SENESCENCE", "https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp?geneSetName=GOBP_CELLULAR_SENESCENCE&fileType=json"),
    ("GOBP_AGING", "https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp?geneSetName=GOBP_AGING&fileType=json"),
    ("WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER", "https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp?geneSetName=WP_SENESCENCE_AND_AUTOPHAGY_IN_CANCER&fileType=json"),
]

msig_out = {}
for name, url in MSIG_SETS:
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=20) as r:
            obj = json.loads(r.read().decode("utf-8"))
        syms = obj[name]["geneSymbols"]
        msig_out[name] = syms
        print(f"MSigDB {name}: {len(syms)} genes")
    except Exception as e:
        print(f"MSigDB {name} ERR: {e}")

with open(DATA / "msigdb_senescence_sets.json", "w", encoding="utf-8") as f:
    json.dump(msig_out, f, indent=2)
print("Done.")
