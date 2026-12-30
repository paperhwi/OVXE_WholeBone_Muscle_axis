#!/usr/bin/env python3
"""
03_germline_snp_identity_audit.py
Comprehensive 3'-UTR/Exonic Germline SNP Identity & Chimerism Audit across:
  - All 40 R21FNQ0722 Rat Tissue QuantSeq BAMs (local NVMe)
  - All 4 Rat-BM-Osteo QuantSeq BAMs (local NVMe)
  - All 48 Macrogen n=3 Bulk RNA-seq BAMs (/mnt/d)
Total = 92 BAM libraries on unified UCSC rn6 coordinates.
"""
import os, sys, subprocess, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
import pysam

ENV_BIN = os.path.expanduser("~/miniconda3/envs/quantseq_qc/bin")
REF_FA = os.path.expanduser("~/ref/rn6/rn6.fa")
LOCAL_WORK = os.path.expanduser("~/work_r21fnq0722")
LOCAL_BAM_DIR = os.path.join(LOCAL_WORK, "bam")
LOCAL_OSTEO_BAM = os.path.join(LOCAL_WORK, "bam_osteoclast")

QC_OUT = "/mnt/d/HN00222960/outputs/R21FNQ0722_40Tissue_FASTQ_QC_2026-12-01"
ALIGN_OUT = "/mnt/d/HN00222960/outputs/R21FNQ0722_40Tissue_Alignment_Quant_SNP_2026-12-01"
MACROGEN_BAM_ROOT = "/mnt/d/HN00222960/Macrogen n=3/BAM_files"
MACROGEN_CW = "/mnt/d/HN00222960/outputs/BM_First_Cumulative_Hypothesis_2026-11-13/tables/Genetic_Animal_Crosswalk_48libs.csv"

TAB_DIR = os.path.join(ALIGN_OUT, "tables")
SNP_DIR = os.path.join(ALIGN_OUT, "snp_audit")
os.makedirs(SNP_DIR, exist_ok=True)
os.makedirs(TAB_DIR, exist_ok=True)

AUTOSOMES = [f"chr{i}" for i in range(1, 21)]
BASE_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}

def call_chrom_vcf(args):
    chrom, chrom_bed, bam_list_file, out_vcf = args
    if not os.path.exists(chrom_bed) or os.path.getsize(chrom_bed) == 0:
        return None
    cmd = (
        f"set -o pipefail; "
        f"{ENV_BIN}/bcftools mpileup -f {REF_FA} -R {chrom_bed} "
        f"-q 20 -Q 25 -d 500 --skip-indels -a FORMAT/AD,FORMAT/DP "
        f"-b {bam_list_file} -Ou | "
        f"{ENV_BIN}/bcftools call -mv -Ou | "
        f"{ENV_BIN}/bcftools view -v snps -m2 -M2 -i 'QUAL>=30' -Oz -o {out_vcf} && "
        f"{ENV_BIN}/bcftools index -f {out_vcf}"
    )
    res = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"bcftools failed on {chrom} (rc={res.returncode}): {res.stderr[:800]}")
    return out_vcf

def genotype_single_bam_pysam(args):
    sid, bam_path, loci = args
    # loci: list of (chrom, pos0, ref_b, alt_b)
    n = len(loci)
    gts = np.full(n, -1, dtype=np.int8)
    bafs = np.full(n, np.nan, dtype=np.float32)
    dps = np.zeros(n, dtype=np.int32)
    third_fracs = np.full(n, np.nan, dtype=np.float32)

    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for i, (chrom, pos0, ref_b, alt_b) in enumerate(loci):
            counts = [0, 0, 0, 0]
            try:
                for pcol in bam.pileup(chrom, pos0, pos0 + 1, truncate=True,
                                       min_base_quality=25, min_mapping_quality=20,
                                       max_depth=2000, stepper="nofilter", ignore_overlaps=False):
                    if pcol.reference_pos != pos0:
                        continue
                    for pread in pcol.pileups:
                        if pread.is_del or pread.is_refskip:
                            continue
                        aln = pread.alignment
                        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                            continue
                        b = aln.query_sequence[pread.query_position].upper()
                        idx = BASE_IDX.get(b)
                        if idx is not None:
                            counts[idx] += 1
            except ValueError:
                continue

            tot = sum(counts)
            dps[i] = tot
            if tot < 10:
                continue
            r_cnt = counts[BASE_IDX[ref_b]]
            a_cnt = counts[BASE_IDX[alt_b]]
            bi_tot = r_cnt + a_cnt
            third = (tot - bi_tot) / tot
            third_fracs[i] = third
            if bi_tot < 10 or third > 0.03:
                continue
            baf = a_cnt / bi_tot
            bafs[i] = baf
            if bi_tot >= 15:
                if baf <= 0.05:
                    gts[i] = 0
                elif 0.25 <= baf <= 0.75:
                    gts[i] = 1
                elif baf >= 0.95:
                    gts[i] = 2
    return sid, gts, bafs, dps, third_fracs

def compute_pairwise(gt_mat, baf_mat, min_shared=10):
    n = gt_mat.shape[0]
    conc = np.full((n, n), np.nan)
    ibs = np.full((n, n), np.nan)
    shared = np.zeros((n, n), dtype=int)
    baf_r = np.full((n, n), np.nan)
    for i in range(n):
        for j in range(i, n):
            mask = (gt_mat[i] >= 0) & (gt_mat[j] >= 0)
            k = int(mask.sum())
            shared[i, j] = shared[j, i] = k
            if k >= min_shared:
                g1, g2 = gt_mat[i, mask], gt_mat[j, mask]
                c = float((g1 == g2).mean())
                ib = float((2.0 - np.abs(g1 - g2)).mean() / 2.0)
                conc[i, j] = conc[j, i] = c
                ibs[i, j] = ibs[j, i] = ib
            bmask = np.isfinite(baf_mat[i]) & np.isfinite(baf_mat[j])
            if bmask.sum() >= min_shared:
                b1, b2 = baf_mat[i, bmask], baf_mat[j, bmask]
                if np.std(b1) > 1e-6 and np.std(b2) > 1e-6:
                    r = float(np.corrcoef(b1, b2)[0, 1])
                    baf_r[i, j] = baf_r[j, i] = r
    return conc, ibs, shared, baf_r

def main():
    t0 = time.time()
    ss = pd.read_csv(os.path.join(QC_OUT, "tables/samplesheet_alignment_ready.tsv"), sep="\t")
    anno = pd.read_csv(os.path.join(ALIGN_OUT, "reference/rn6_NCBI_106_gene_annotation.tsv"), sep="\t", dtype={"Gene_ID": str})
    fc = pd.read_csv(os.path.join(ALIGN_OUT, "quantification/featureCounts_s1_forward_raw.txt"), sep="\t", comment="#")
    fc["Geneid"] = fc["Geneid"].astype(str)

    # Rename BAM columns in featureCounts to Standard_Sample_ID
    bam_cols = list(fc.columns[6:])
    rename_map = {c: os.path.basename(c).replace(".sorted.bam", "") for c in bam_cols}
    fc = fc.rename(columns=rename_map)
    tissue_sids = ss["Standard_Sample_ID"].tolist()
    non_panc_sids = ss[ss["Tissue_Code"] != "Pancreas"]["Standard_Sample_ID"].tolist()

    # 1. Select high-depth broadly expressed autosomal protein-coding genes (count >= 60 in >= 32/36 non-pancreas tissues)
    cnt_np = fc[non_panc_sids].values
    n_det = (cnt_np >= 60).sum(axis=1)
    expr_genes = set(fc.loc[n_det >= 32, "Geneid"].tolist())
    pc_auto = anno[(anno["Gene_ID"].isin(expr_genes)) &
                   (anno["gene_biotype"] == "protein_coding") &
                   (anno["GTF_Chrom"].isin(AUTOSOMES))].copy()
    print(f"High-depth broadly expressed autosomal protein-coding genes (>=60 reads in >=32/36 non-pancreas tissues): {len(pc_auto)}", flush=True)

    # Build 3'-end 1,500 bp BED regions for each gene (QuantSeq 3' reads sit within terminal 1.5 kb)
    bed_rows = []
    gene_lookup = {}
    for _, r in pc_auto.iterrows():
        chrom = r["GTF_Chrom"]
        st, en, strand = int(r["GTF_Start"]), int(r["GTF_End"]), r["GTF_Strand"]
        if strand == "+":
            b0 = max(0, en - 1500)
            b1 = en + 150
        else:
            b0 = max(0, st - 150)
            b1 = st + 1500
        bed_rows.append((chrom, b0, b1, r["Gene_ID"], r["Gene_Symbol"]))
        gene_lookup.setdefault(chrom, []).append((b0, b1, r["Gene_ID"], r["Gene_Symbol"]))

    bed_rows.sort(key=lambda x: (x[0], x[1]))
    # Merge overlapping intervals and emit per-chromosome BED files for bcftools -R
    merged = []
    for c, b0, b1, _, _ in bed_rows:
        if merged and merged[-1][0] == c and b0 <= merged[-1][2]:
            merged[-1] = (c, merged[-1][1], max(merged[-1][2], b1))
        else:
            merged.append((c, b0, b1))

    bed_dir = os.path.join(LOCAL_WORK, "chrom_beds")
    os.makedirs(bed_dir, exist_ok=True)
    for c in AUTOSOMES:
        c_rows = [m for m in merged if m[0] == c]
        with open(os.path.join(bed_dir, f"{c}.bed"), "w") as fb:
            for ch, b0, b1 in c_rows:
                fb.write(f"{ch}\t{b0}\t{b1}\n")
    tot_mb = sum(b1 - b0 for _, b0, b1 in merged) / 1e6
    print(f"Merged 3'-end discovery regions: {len(merged)} intervals, {tot_mb:.2f} Mb across 20 autosomes", flush=True)

    # 2. Prepare 44 QuantSeq BAM list (40 tissues + 4 osteoclasts on local NVMe)
    osteo_sids = ["Osteoclast_SC", "Osteoclast_SE", "Osteoclast_OVXC", "Osteoclast_OVXE"]
    q44_sids = tissue_sids + osteo_sids
    q44_bams = [os.path.join(LOCAL_BAM_DIR, f"{s}.sorted.bam") for s in tissue_sids] + \
               [os.path.join(LOCAL_OSTEO_BAM, f"{s}.sorted.bam") for s in osteo_sids]
    bam_list_file = os.path.join(LOCAL_WORK, "quantseq44_bams.txt")
    with open(bam_list_file, "w") as f:
        for bp in q44_bams:
            assert os.path.exists(bp), f"Missing BAM: {bp}"
            f.write(bp + "\n")

    # 3. Parallel bcftools mpileup + call across 20 autosomes (8 workers)
    vcf_dir = os.path.join(LOCAL_WORK, "chrom_vcfs")
    os.makedirs(vcf_dir, exist_ok=True)
    jobs = [(c, os.path.join(bed_dir, f"{c}.bed"), bam_list_file, os.path.join(vcf_dir, f"{c}.vcf.gz")) for c in AUTOSOMES]
    print(f"Running parallel bcftools mpileup/call across 44 QuantSeq BAMs (20 autosomes, 8 workers)...", flush=True)
    t_vcf = time.time()
    with ProcessPoolExecutor(max_workers=8) as ex:
        vcf_files = [v for v in ex.map(call_chrom_vcf, jobs) if v is not None]
    merged_vcf = os.path.join(LOCAL_WORK, "quantseq44_3utr_snps.vcf.gz")
    subprocess.run(
        f"{ENV_BIN}/bcftools concat -Oz -o {merged_vcf} {' '.join(vcf_files)} && {ENV_BIN}/bcftools index -f {merged_vcf}",
        shell=True, check=True
    )
    print(f"bcftools discovery done in {time.time() - t_vcf:.1f}s", flush=True)

    # 4. Curate high-confidence, independent, polymorphic autosomal germline SNP panel
    cand_snps = []
    with pysam.VariantFile(merged_vcf) as vf:
        for rec in vf:
            if len(rec.ref) != 1 or len(rec.alts) != 1 or len(rec.alts[0]) != 1:
                continue
            ref_b, alt_b = rec.ref.upper(), rec.alts[0].upper()
            if ref_b not in BASE_IDX or alt_b not in BASE_IDX:
                continue
            # Extract per-sample AD across 44 samples
            gts = np.full(len(q44_sids), -1, dtype=np.int8)
            bafs = np.full(len(q44_sids), np.nan, dtype=np.float32)
            dps = np.zeros(len(q44_sids), dtype=np.int32)
            ambig = 0
            tested_dp15 = 0
            for idx_s, s_key in enumerate(vf.header.samples):
                ad = rec.samples[s_key].get("AD")
                if not ad or len(ad) < 2 or ad[0] is None or ad[1] is None:
                    continue
                r_c, a_c = int(ad[0]), int(ad[1])
                dp = r_c + a_c
                dps[idx_s] = dp
                if dp >= 15:
                    tested_dp15 += 1
                    baf = a_c / dp
                    bafs[idx_s] = baf
                    if baf <= 0.05: gts[idx_s] = 0
                    elif 0.25 <= baf <= 0.75: gts[idx_s] = 1
                    elif baf >= 0.95: gts[idx_s] = 2
                    else: ambig += 1

            # Evaluate call rate on 36 non-pancreas tissues (indices 0..39 excluding Pancreas)
            np_idx = [i for i, s in enumerate(tissue_sids) if not s.endswith("_Pancreas")]
            np_called = int((gts[np_idx] >= 0).sum())
            all40_called = int((gts[:40] >= 0).sum())
            np_call_rate = np_called / len(np_idx)
            ambig_rate = ambig / max(tested_dp15, 1)

            if np_call_rate < 0.85 or ambig_rate > 0.08:
                continue
            # Require true polymorphism across the 44 QuantSeq libraries (>=2 GT classes each with >=6 calls)
            vc = {g: int((gts[:40] == g).sum()) for g in (0, 1, 2)}
            active_classes = sum(1 for v in vc.values() if v >= 6)
            if active_classes < 2:
                continue
            # Find gene annotation
            pos0 = rec.pos - 1
            gid, gsym = "NA", "NA"
            for b0, b1, gi, gs in gene_lookup.get(rec.chrom, []):
                if b0 <= pos0 <= b1:
                    gid, gsym = gi, gs
                    break
            is_ag_tc = (ref_b, alt_b) in (("A", "G"), ("G", "A"), ("T", "C"), ("C", "T"))
            med_dp = float(np.median(dps[np_idx]))
            cand_snps.append({
                "chrom": rec.chrom, "pos1": rec.pos, "pos0": pos0,
                "ref": ref_b, "alt": alt_b, "gene_id": gid, "gene_symbol": gsym,
                "is_transition": is_ag_tc, "np_call_rate": round(np_call_rate, 4),
                "all40_called": all40_called, "median_dp_np36": round(med_dp, 1),
                "ambig_rate": round(ambig_rate, 4),
                "n_gt0": vc[0], "n_gt1": vc[1], "n_gt2": vc[2],
                "gts": gts, "bafs": bafs, "dps": dps,
            })

    print(f"Candidate high-depth polymorphic 3'-UTR SNPs before LD pruning: {len(cand_snps)}", flush=True)
    # Sort by (all40_called, np_call_rate, -ambig_rate, median_dp_np36) and LD-prune: 1 per gene & >=250 kb apart
    cand_snps.sort(key=lambda d: (d["all40_called"], d["np_call_rate"], -d["ambig_rate"], d["median_dp_np36"]), reverse=True)
    selected = []
    seen_genes = set()
    kept_pos_by_chr = {}
    for d in cand_snps:
        if d["gene_id"] != "NA" and d["gene_id"] in seen_genes:
            continue
        prev = kept_pos_by_chr.get(d["chrom"], [])
        if any(abs(d["pos0"] - p) < 250_000 for p in prev):
            continue
        selected.append(d)
        if d["gene_id"] != "NA":
            seen_genes.add(d["gene_id"])
        kept_pos_by_chr.setdefault(d["chrom"], []).append(d["pos0"])
        if len(selected) >= 120:
            break

    selected.sort(key=lambda d: (AUTOSOMES.index(d["chrom"]), d["pos0"]))
    print(f"Selected independent autosomal 3'-UTR germline SNP panel: {len(selected)} SNPs across {len(set(d['chrom'] for d in selected))} autosomes", flush=True)
    assert len(selected) >= 15, f"Too few SNPs discovered ({len(selected)})!"

    # 5. Re-genotype ALL 44 QuantSeq BAMs + ALL 48 Macrogen BAMs identically via pysam (exact uniform Q>=25, MAPQ>=20 pileup!)
    loci = [(d["chrom"], d["pos0"], d["ref"], d["alt"]) for d in selected]
    mcw = pd.read_csv(MACROGEN_CW)
    mac_sids = mcw["Sample_ID"].tolist()
    mac_bams = [os.path.join(MACROGEN_BAM_ROOT, s, f"{s}_sorted.bam") for s in mac_sids]

    all92_jobs = [(s, bp, loci) for s, bp in zip(q44_sids, q44_bams)] + \
                 [(s, bp, loci) for s, bp in zip(mac_sids, mac_bams)]
    print(f"Uniform pysam pileup genotyping across all 92 BAMs (40 Tissues + 4 Osteoclasts + 48 Macrogen) at {len(loci)} loci...", flush=True)
    t_gen = time.time()
    # Run 44 NVMe BAMs with 12 workers, then 48 USB-HDD Macrogen BAMs with 2 workers (zero HDD thrashing!)
    with ProcessPoolExecutor(max_workers=12) as ex:
        res_q44 = list(ex.map(genotype_single_bam_pysam, all92_jobs[:44]))
    print(f"  44 QuantSeq NVMe BAMs genotyped in {time.time() - t_gen:.1f}s", flush=True)
    t_mac = time.time()
    with ProcessPoolExecutor(max_workers=2) as ex:
        res_mac = list(ex.map(genotype_single_bam_pysam, all92_jobs[44:]))
    print(f"  48 Macrogen BAMs genotyped in {time.time() - t_mac:.1f}s", flush=True)

    all_res = res_q44 + res_mac
    all92_sids = [r[0] for r in all_res]
    gt92 = np.vstack([r[1] for r in all_res])
    baf92 = np.vstack([r[2] for r in all_res])
    dp92 = np.vstack([r[3] for r in all_res])

    # Save curated SNP panel + genotypes
    snp_panel_rows = []
    for k, d in enumerate(selected):
        row = {
            "SNP_ID": f"{d['chrom']}:{d['pos1']}_{d['ref']}>{d['alt']}",
            "Chrom": d["chrom"], "Pos1": d["pos1"], "Pos0": d["pos0"],
            "Ref": d["ref"], "Alt": d["alt"],
            "Gene_ID": d["gene_id"], "Gene_Symbol": d["gene_symbol"],
            "CallRate_R21_40": round(float((gt92[:40, k] >= 0).mean()), 4),
            "CallRate_Macrogen_48": round(float((gt92[44:, k] >= 0).mean()), 4),
            "MedianDP_R21_40": round(float(np.median(dp92[:40, k])), 1),
            "MedianDP_Macrogen_48": round(float(np.median(dp92[44:, k])), 1),
        }
        for i_s, sid in enumerate(all92_sids):
            row[f"{sid}_GT"] = int(gt92[i_s, k])
        snp_panel_rows.append(row)
    snp_panel_df = pd.DataFrame(snp_panel_rows)
    snp_panel_df.to_csv(os.path.join(SNP_DIR, "Curated_3UTR_Germline_SNP_Panel_92BAMs.csv"), index=False)

    # 6. Compute full 92x92 concordance, IBS, shared SNPs, BAF r
    conc92, ibs92, sh92, bafr92 = compute_pairwise(gt92, baf92, min_shared=10)

    # Export 40x40 R21FNQ0722 Tissue matrices
    pd.DataFrame(conc92[:40, :40], index=tissue_sids, columns=tissue_sids).round(4).to_csv(os.path.join(SNP_DIR, "R21FNQ0722_40x40_GT_Concordance.csv"))
    pd.DataFrame(bafr92[:40, :40], index=tissue_sids, columns=tissue_sids).round(4).to_csv(os.path.join(SNP_DIR, "R21FNQ0722_40x40_BAF_Correlation.csv"))
    pd.DataFrame(sh92[:40, :40],   index=tissue_sids, columns=tissue_sids).to_csv(os.path.join(SNP_DIR, "R21FNQ0722_40x40_Shared_SNPs.csv"))

    # Export 44x44 QuantSeq matrices (40 tissues + 4 Osteoclasts)
    pd.DataFrame(conc92[:44, :44], index=q44_sids, columns=q44_sids).round(4).to_csv(os.path.join(SNP_DIR, "QuantSeq44_GT_Concordance.csv"))
    pd.DataFrame(bafr92[:44, :44], index=q44_sids, columns=q44_sids).round(4).to_csv(os.path.join(SNP_DIR, "QuantSeq44_BAF_Correlation.csv"))

    # 7. Per-sample identity & chimerism audit for all 40 R21FNQ0722 tissue samples
    rat_of = dict(zip(ss["Standard_Sample_ID"], ss["Rat_ID"].astype(str)))
    grp_of = dict(zip(ss["Standard_Sample_ID"], ss["Group_Code"]))
    tis_of = dict(zip(ss["Standard_Sample_ID"], ss["Tissue_Code"]))

    # Also read chrX / chrY mapped reads from idxstats
    sex_stats = {}
    for s in q44_sids:
        idxp = os.path.join(ALIGN_OUT, "logs", f"{s}.idxstats.txt")
        cx, cy, ctot = 0, 0, 0
        with open(idxp) as fi:
            for ln in fi:
                p = ln.strip().split("\t")
                if len(p) >= 3 and p[0] != "*":
                    m = int(p[2])
                    ctot += m
                    if p[0] == "chrX": cx = m
                    elif p[0] == "chrY": cy = m
        sex_stats[s] = (cx, cy, ctot, round(cx / max(ctot, 1) * 100.0, 3), round(cy / max(ctot, 1) * 1e6, 2))

    # Map Macrogen samples to their 15 Genetic_Rat_IDs
    mac_rat_map = dict(zip(mcw["Sample_ID"], mcw["Genetic_Rat_ID"]))

    audit_rows = []
    for i, sid in enumerate(tissue_sids):
        my_rat = rat_of[sid]
        same_idx = [j for j in range(40) if j != i and rat_of[tissue_sids[j]] == my_rat]
        diff_idx = [j for j in range(40) if rat_of[tissue_sids[j]] != my_rat]

        same_concs = [conc92[i, j] for j in same_idx if np.isfinite(conc92[i, j])]
        diff_concs = [(conc92[i, j], tissue_sids[j]) for j in diff_idx if np.isfinite(conc92[i, j])]
        same_bafrs = [bafr92[i, j] for j in same_idx if np.isfinite(bafr92[i, j])]
        diff_bafrs = [bafr92[i, j] for j in diff_idx if np.isfinite(bafr92[i, j])]

        best_diff_c, best_diff_s = max(diff_concs, key=lambda x: x[0]) if diff_concs else (np.nan, "NA")
        min_same_c = min(same_concs) if same_concs else np.nan
        med_same_c = float(np.median(same_concs)) if same_concs else np.nan

        # Chimerism check: fraction of DP>=20 sites with skewed intermediate BAF (0.08-0.22 or 0.78-0.92)
        dp_i = dp92[i]
        baf_i = baf92[i]
        dp20_mask = (dp_i >= 20) & np.isfinite(baf_i)
        skew_mask = dp20_mask & (((baf_i >= 0.08) & (baf_i <= 0.22)) | ((baf_i >= 0.78) & (baf_i <= 0.92)))
        skew_pct = round(float(skew_mask.sum()) / max(int(dp20_mask.sum()), 1) * 100.0, 2)

        # Best match among 4 Osteoclasts
        ost_matches = [(conc92[i, 40 + k], int(sh92[i, 40 + k]), osteo_sids[k]) for k in range(4) if np.isfinite(conc92[i, 40 + k])]
        best_ost_c, best_ost_n, best_ost_s = max(ost_matches, key=lambda x: x[0]) if ost_matches else (np.nan, 0, "NA")

        # Best match among 48 Macrogen BAMs
        mac_matches = [(conc92[i, 44 + k], int(sh92[i, 44 + k]), mac_sids[k], mac_rat_map[mac_sids[k]]) for k in range(48) if np.isfinite(conc92[i, 44 + k])]
        best_mac_c, best_mac_n, best_mac_s, best_mac_rat = max(mac_matches, key=lambda x: x[0]) if mac_matches else (np.nan, 0, "NA", "NA")

        # Identity verdict
        if np.isfinite(min_same_c) and min_same_c >= 0.92 and best_diff_c <= 0.85:
            verdict = "VERIFIED_PURE_MATCH"
        elif np.isfinite(med_same_c) and med_same_c >= 0.90 and best_diff_c <= 0.85:
            verdict = "VERIFIED_MATCH_LOW_DEPTH_PAIR"
        else:
            verdict = "CHECK_ANOMALY"

        cx, cy, ctot, cx_pct, cy_rpm = sex_stats[sid]
        audit_rows.append({
            "Standard_Sample_ID": sid,
            "Group_Code": grp_of[sid],
            "Labeled_Rat_ID": my_rat,
            "Tissue_Code": tis_of[sid],
            "SNPs_Called_of_Panel": int((gt92[i] >= 0).sum()),
            "Panel_Size": len(loci),
            "Min_SameRat_GT_Concordance": round(min_same_c, 4) if np.isfinite(min_same_c) else np.nan,
            "Median_SameRat_GT_Concordance": round(med_same_c, 4) if np.isfinite(med_same_c) else np.nan,
            "Max_DiffRat_GT_Concordance": round(best_diff_c, 4) if np.isfinite(best_diff_c) else np.nan,
            "Closest_DiffRat_Sample": best_diff_s,
            "Min_SameRat_BAF_r": round(min(same_bafrs), 4) if same_bafrs else np.nan,
            "Max_DiffRat_BAF_r": round(max(diff_bafrs), 4) if diff_bafrs else np.nan,
            "Skewed_BAF_Pct_DP20": skew_pct,
            "Best_Osteoclast_Match": best_ost_s,
            "Best_Osteoclast_GT_Conc": round(best_ost_c, 4) if np.isfinite(best_ost_c) else np.nan,
            "Best_Osteoclast_Shared_SNPs": best_ost_n,
            "Best_Macrogen_Sample": best_mac_s,
            "Best_Macrogen_Genetic_Rat": best_mac_rat,
            "Best_Macrogen_GT_Conc": round(best_mac_c, 4) if np.isfinite(best_mac_c) else np.nan,
            "Best_Macrogen_Shared_SNPs": best_mac_n,
            "chrX_Pct_Mapped": cx_pct,
            "chrY_Reads_Per_Million": cy_rpm,
            "Sex_Call": "Female" if cy_rpm < 500 else "Check_Male",
            "SNP_Identity_Verdict": verdict,
        })

    audit_df = pd.DataFrame(audit_rows)
    audit_df.to_csv(os.path.join(SNP_DIR, "R21FNQ0722_40Sample_SNP_Identity_Audit.csv"), index=False, encoding="utf-8-sig")

    # 8. Cross-Cohort Summary Table: 4 R21FNQ0722 Rats + 4 Osteoclasts vs 15 Macrogen Genetic Rat Clusters
    # Build consensus diploid GT per rat cluster across tissues
    r21_rats = [("R21_SC_390", [i for i, s in enumerate(tissue_sids) if rat_of[s] == "390"]),
                ("R21_SE_397", [i for i, s in enumerate(tissue_sids) if rat_of[s] == "397"]),
                ("R21_OVXC_401", [i for i, s in enumerate(tissue_sids) if rat_of[s] == "401"]),
                ("R21_OVXE_399", [i for i, s in enumerate(tissue_sids) if rat_of[s] == "399"])]
    ost_rats = [(osteo_sids[k], [40 + k]) for k in range(4)]
    mac_clusters = []
    for gr_id, sub in mcw.groupby("Genetic_Rat_ID"):
        idxs = [44 + mac_sids.index(s) for s in sub["Sample_ID"].tolist()]
        mac_clusters.append((gr_id, idxs))
    mac_clusters.sort(key=lambda x: x[0])

    def consensus_gt(indices):
        sub_gt = gt92[indices]
        cgt = np.full(len(loci), -1, dtype=np.int8)
        for k in range(len(loci)):
            vals = sub_gt[:, k]
            vals = vals[vals >= 0]
            if len(vals) == 0:
                continue
            uniq, cnts = np.unique(vals, return_counts=True)
            best = uniq[np.argmax(cnts)]
            if cnts.max() / len(vals) >= 0.70:
                cgt[k] = best
        return cgt

    all_clusters = r21_rats + ost_rats + mac_clusters
    cl_names = [c[0] for c in all_clusters]
    cl_gt = np.vstack([consensus_gt(c[1]) for c in all_clusters])
    cl_baf = np.vstack([np.nanmean(baf92[c[1]], axis=0) for c in all_clusters])
    c_conc, c_ibs, c_sh, c_bafr = compute_pairwise(cl_gt, cl_baf, min_shared=15)

    pd.DataFrame(c_conc, index=cl_names, columns=cl_names).round(4).to_csv(os.path.join(SNP_DIR, "CrossCohort_23RatClusters_GT_Concordance.csv"))
    pd.DataFrame(c_sh, index=cl_names, columns=cl_names).to_csv(os.path.join(SNP_DIR, "CrossCohort_23RatClusters_Shared_SNPs.csv"))

    # Print crisp summary
    print("\n================ SNP IDENTITY AUDIT SUMMARY ================", flush=True)
    print(f"Panel size: {len(loci)} independent autosomal 3'-UTR SNPs across {len(set(d['chrom'] for d in selected))} chromosomes", flush=True)
    print("\nVerdict counts (40 R21FNQ0722 tissue samples):")
    print(audit_df["SNP_Identity_Verdict"].value_counts().to_string())
    print("\nWithin-Rat vs Between-Rat GT Concordance (40 R21FNQ0722 tissues):")
    same_vals, diff_vals = [], []
    for i in range(40):
        for j in range(i + 1, 40):
            if np.isfinite(conc92[i, j]):
                if rat_of[tissue_sids[i]] == rat_of[tissue_sids[j]]:
                    same_vals.append(conc92[i, j])
                else:
                    diff_vals.append(conc92[i, j])
    print(f"  Same-rat pairs ({len(same_vals)}): min={min(same_vals):.4f}, median={np.median(same_vals):.4f}, max={max(same_vals):.4f}")
    print(f"  Diff-rat pairs ({len(diff_vals)}): min={min(diff_vals):.4f}, median={np.median(diff_vals):.4f}, max={max(diff_vals):.4f}")

    print("\nCross-Cohort Best Matches (R21FNQ0722 4 Rats & Osteoclast 4 Rats vs All 23 Clusters):")
    for idx_q in range(8):
        qname = cl_names[idx_q]
        others = [(c_conc[idx_q, j], int(c_sh[idx_q, j]), cl_names[j]) for j in range(len(cl_names)) if j != idx_q and np.isfinite(c_conc[idx_q, j])]
        others.sort(reverse=True)
        top3 = ", ".join(f"{nm}={cv:.4f} ({n} SNPs)" for cv, n, nm in others[:3])
        print(f"  {qname:16s} -> {top3}")

    print(f"\nSex QC (40 tissues): chrX%={audit_df['chrX_Pct_Mapped'].min():.2f}-{audit_df['chrX_Pct_Mapped'].max():.2f}%, chrY_RPM={audit_df['chrY_Reads_Per_Million'].min():.1f}-{audit_df['chrY_Reads_Per_Million'].max():.1f}")
    print(f"Total SNP audit runtime: {time.time() - t0:.1f}s", flush=True)

if __name__ == "__main__":
    main()
