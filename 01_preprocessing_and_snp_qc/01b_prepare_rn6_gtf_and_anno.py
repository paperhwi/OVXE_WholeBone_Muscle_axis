import os, re
import pandas as pd

SRC_GTF = r"D:\HN00222960\Macrogen n=3\result_RNAseq\Expression_profile\StringTie\StringTie_result\Liver-1\Liver-1.gtf"
SRC_EXPR = r"D:\HN00222960\Macrogen n=3\result_RNAseq\Expression_profile\StringTie\Expression_Profile.rn6.gene.txt"
SRC_ABUND = r"D:\HN00222960\Macrogen n=3\result_RNAseq\Expression_profile\StringTie\StringTie_result\Liver-1\Liver-1.gene_abund.anno.tab"
OUT_ROOT = r"D:\HN00222960\outputs\R21FNQ0722_40Tissue_Alignment_Quant_SNP_2026-12-01"
REF_OUT = os.path.join(OUT_ROOT, "reference")
os.makedirs(REF_OUT, exist_ok=True)

# 1. Extract clean rn6_NCBI_106 reference GTF (matching Macrogen 100% 1-to-1)
clean_gtf = os.path.join(REF_OUT, "rn6_NCBI_106_clean.gtf")
re_gid = re.compile(r'gene_id "([^"]+)"')
re_tid = re.compile(r'transcript_id "([^"]+)"')
re_exn = re.compile(r'exon_number "([^"]+)"')

n_tx, n_ex = 0, 0
gene_coords = {}
tx_exons = {}
with open(SRC_GTF, "r", encoding="utf-8") as fin, open(clean_gtf, "w", encoding="utf-8", newline="\n") as fout:
    fout.write("# Clean reference GTF extracted from Macrogen rn6_NCBI_106 (37,991 Entrez Gene IDs)\n")
    for line in fin:
        if line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 9:
            continue
        chrom, src, feat, start, end, score, strand, frame, attr = parts
        if feat not in ("transcript", "exon"):
            continue
        m_g = re_gid.search(attr)
        m_t = re_tid.search(attr)
        if not m_g or not m_t:
            continue
        gid = m_g.group(1)
        tid = m_t.group(1)
        s_i, e_i = int(start), int(end)
        if feat == "transcript":
            n_tx += 1
            new_attr = f'gene_id "{gid}"; transcript_id "{tid}";'
            if gid not in gene_coords:
                gene_coords[gid] = [chrom, strand, s_i, e_i]
            else:
                gene_coords[gid][2] = min(gene_coords[gid][2], s_i)
                gene_coords[gid][3] = max(gene_coords[gid][3], e_i)
        else:
            n_ex += 1
            m_e = re_exn.search(attr)
            ex_str = f' exon_number "{m_e.group(1)}";' if m_e else ""
            new_attr = f'gene_id "{gid}"; transcript_id "{tid}";{ex_str}'
            tx_exons.setdefault((chrom, strand, tid), []).append((s_i, e_i))
        fout.write("\t".join([chrom, "NCBI_106", feat, start, end, ".", strand, ".", new_attr]) + "\n")

# 2. Extract HISAT2 known splice-sites file directly from clean GTF (0-based left_end-1, right_start-1)
ss_path = os.path.join(REF_OUT, "rn6_NCBI_106_splicesites.txt")
splices = set()
for (chrom, strand, tid), exs in tx_exons.items():
    if len(exs) < 2:
        continue
    exs_sorted = sorted(exs)
    for idx in range(len(exs_sorted) - 1):
        left_end = exs_sorted[idx][1] - 1      # 0-based last base of upstream exon
        right_start = exs_sorted[idx + 1][0] - 1  # 0-based first base of downstream exon
        if right_start > left_end:
            splices.add((chrom, left_end, right_start, strand))

with open(ss_path, "w", encoding="utf-8", newline="\n") as fs:
    for chrom, le, rs, st in sorted(splices):
        fs.write(f"{chrom}\t{le}\t{rs}\t{st}\n")

# 3. Build complete 37,991-gene annotation lookup (Gene_ID -> Symbol, Biotype, Description, RGD, Chrom, Strand)
expr_anno = pd.read_csv(
    SRC_EXPR, sep="\t",
    usecols=["Gene_ID", "Transcript_ID", "Gene_Symbol", "Description", "gene_biotype", "Protein_ID", "RGD"],
    dtype=str
).drop_duplicates("Gene_ID")

abund = pd.read_csv(SRC_ABUND, sep="\t", usecols=["Gene ID", "Gene Name", "Reference", "Strand", "Start", "End"], dtype=str)
abund = abund.drop_duplicates("Gene ID").rename(columns={"Gene ID": "Gene_ID", "Gene Name": "Abund_Symbol", "Reference": "Chrom"})

gtf_df = pd.DataFrame([
    {"Gene_ID": gid, "GTF_Chrom": v[0], "GTF_Strand": v[1], "GTF_Start": v[2], "GTF_End": v[3]}
    for gid, v in gene_coords.items()
])

anno = gtf_df.merge(expr_anno, on="Gene_ID", how="left").merge(abund[["Gene_ID", "Abund_Symbol"]], on="Gene_ID", how="left")
anno["Gene_Symbol"] = anno["Gene_Symbol"].fillna(anno["Abund_Symbol"]).fillna(anno["Gene_ID"])
anno.loc[anno["Gene_Symbol"].isin(["-", "", "nan"]), "Gene_Symbol"] = anno.loc[anno["Gene_Symbol"].isin(["-", "", "nan"]), "Gene_ID"]
anno["gene_biotype"] = anno["gene_biotype"].fillna("unknown")
anno["Description"] = anno["Description"].fillna("")
anno = anno[["Gene_ID", "Gene_Symbol", "gene_biotype", "GTF_Chrom", "GTF_Start", "GTF_End", "GTF_Strand", "RGD", "Description"]]
anno.to_csv(os.path.join(REF_OUT, "rn6_NCBI_106_gene_annotation.tsv"), sep="\t", index=False, encoding="utf-8")

print(f"Wrote clean GTF: {n_tx:,} transcripts, {n_ex:,} exons, {len(gene_coords):,} unique genes -> {clean_gtf}")
print(f"Wrote known splice sites: {len(splices):,} unique junctions -> {ss_path}")
print(f"Wrote gene annotation: {len(anno):,} genes, biotype breakdown:")
print(anno["gene_biotype"].value_counts().head(12).to_string())
