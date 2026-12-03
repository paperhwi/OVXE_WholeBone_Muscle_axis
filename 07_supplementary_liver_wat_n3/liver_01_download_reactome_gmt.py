"""Download official Reactome NCBI Entrez Gene ID -> Reactome Pathway mapping for Rattus norvegicus
and construct rat_Reactome.gmt (pathway size 5..1500 genes).
"""
import collections
import os
import urllib.request

OUT_DIR = r"d:\HN00222960\outputs\Liver_Complete_Data_and_Analysis_Package_2026-11-26\05_Pathway_Enrichment_GO_KEGG_Reactome_GSEA\gene_sets"
os.makedirs(OUT_DIR, exist_ok=True)
RAW_PATH = os.path.join(OUT_DIR, "NCBI2Reactome_All_Levels_Rattus_norvegicus.tsv")
GMT_PATH = os.path.join(OUT_DIR, "rat_Reactome.gmt")

URL = "https://reactome.org/download/current/NCBI2Reactome_All_Levels.txt"
req = urllib.request.Request(URL, headers={"User-Agent": "Mozilla/5.0"})
pathways = collections.defaultdict(set)
pathway_names = {}
rows = []

with urllib.request.urlopen(req, timeout=60) as resp:
    for raw_line in resp:
        line = raw_line.decode("utf-8", errors="replace").rstrip("\r\n")
        parts = line.split("\t")
        if len(parts) >= 6 and parts[5] == "Rattus norvegicus":
            gene_id, r_id, url_p, name, evidence, species = parts[:6]
            if gene_id.isdigit():
                pathways[r_id].add(gene_id)
                pathway_names[r_id] = name
                rows.append(line)

with open(RAW_PATH, "w", encoding="utf-8") as f:
    f.write("NCBI_Gene_ID\tReactome_ID\tURL\tPathway_Name\tEvidence\tSpecies\n")
    for r in rows:
        f.write(r + "\n")

n_written = 0
with open(GMT_PATH, "w", encoding="utf-8") as f:
    for r_id in sorted(pathways.keys()):
        genes = sorted(pathways[r_id], key=int)
        if 5 <= len(genes) <= 1500:
            f.write(f"{r_id}\t{pathway_names[r_id]}\t" + "\t".join(genes) + "\n")
            n_written += 1

print(f"Reactome rat rows: {len(rows)}, unique pathways: {len(pathways)}, GMT sets (5-1500): {n_written}")
