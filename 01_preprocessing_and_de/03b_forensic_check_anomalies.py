#!/usr/bin/env python3
"""
03b_forensic_check_anomalies.py
Read-level opposite-homozygote deconvolution of:
  1) OVXE_399_Liver (399_L_1) vs SE_397_Liver (397_L_1) swap / chimeric mixture
  2) SE_397_Femoral, SE_397_EDL, SE_397_TA, OVXC_401_TA skewed-BAF investigation
  3) All 4 Pancreas samples at relaxed DP>=5
  4) Investigation of chrY_RPM elevation in Run 402 samples (#25-#30: SC_390_Gastroc, SE_397 muscles)
  5) Full Macrogen 5F2-27 (Rat_OVXC_02) <-> R21_SE_397 40/40 SNP verification
"""
import os
import numpy as np
import pandas as pd
import pysam

ALIGN_OUT = "/mnt/d/HN00222960/outputs/R21FNQ0722_40Tissue_Alignment_Quant_SNP_2026-12-01"
LOCAL_BAM = os.path.expanduser("~/work_r21fnq0722/bam")
panel = pd.read_csv(f"{ALIGN_OUT}/snp_audit/Curated_3UTR_Germline_SNP_Panel_92BAMs.csv")
BASE_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}

def get_ad_all(sid, loci):
    bam_p = os.path.join(LOCAL_BAM, f"{sid}.sorted.bam")
    out = []
    with pysam.AlignmentFile(bam_p, "rb") as bam:
        for chrom, pos0, rb, ab in loci:
            c = [0, 0, 0, 0]
            for pcol in bam.pileup(chrom, pos0, pos0 + 1, truncate=True,
                                   min_base_quality=25, min_mapping_quality=20,
                                   max_depth=2000, stepper="nofilter", ignore_overlaps=False):
                if pcol.reference_pos != pos0:
                    continue
                for pr in pcol.pileups:
                    if pr.is_del or pr.is_refskip:
                        continue
                    aln = pr.alignment
                    if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                        continue
                    idx = BASE_IDX.get(aln.query_sequence[pr.query_position].upper())
                    if idx is not None:
                        c[idx] += 1
            out.append((c[BASE_IDX[rb]], c[BASE_IDX[ab]]))
    return out

loci = list(zip(panel["Chrom"], panel["Pos0"], panel["Ref"], panel["Alt"]))

# Pure consensus GT of each of the 4 rats from their clean adipose tissues (Fat + iWAT + BAT)
pure_gt = {}
for rlbl, pref in [("390_SC", "SC_390"), ("397_SE", "SE_397"), ("401_OVXC", "OVXC_401"), ("399_OVXE", "OVXE_399")]:
    arr = []
    for k in range(len(panel)):
        vs = [int(panel.loc[k, f"{pref}_{t}_GT"]) for t in ["Fat", "iWAT", "BAT"] if int(panel.loc[k, f"{pref}_{t}_GT"]) >= 0]
        arr.append(vs[0] if len(vs) >= 2 and len(set(vs)) == 1 else -1)
    pure_gt[rlbl] = arr

# 1. Pancreas identity check at DP>=5
print("=== 1. PANCREAS IDENTITY CHECK (DP >= 5) ===")
for ps in ["SC_390_Pancreas", "SE_397_Pancreas", "OVXC_401_Pancreas", "OVXE_399_Pancreas"]:
    ads = get_ad_all(ps, loci)
    parts = []
    for rlbl in ["390_SC", "397_SE", "401_OVXC", "399_OVXE"]:
        m, tot = 0, 0
        for k, (rc, ac) in enumerate(ads):
            dp = rc + ac
            g = pure_gt[rlbl][k]
            if dp < 5 or g < 0:
                continue
            baf = ac / dp
            pgt = 0 if baf <= 0.05 else (2 if baf >= 0.95 else (1 if 0.20 <= baf <= 0.80 else -1))
            if pgt >= 0:
                tot += 1
                if pgt == g:
                    m += 1
        parts.append(f"{rlbl}={m}/{tot}({m/max(tot,1)*100:.0f}%)")
    print(f"  {ps:18s}: " + " | ".join(parts))

# 2. Forensic Opposite-Homozygote Mixture Deconvolution (Rat397 vs Rat399, and ALL 4 rats)
print("\n=== 2. OPPOSITE-HOMOZYGOTE PROOF: SE_397_Liver & OVXE_399_Liver (Rat#397 vs Rat#399) ===")
opp_397_399 = []
for k in range(len(panel)):
    g397, g399 = pure_gt["397_SE"][k], pure_gt["399_OVXE"][k]
    if g397 in (0, 2) and g399 in (0, 2) and g397 != g399:
        opp_397_399.append((k, g397, g399, panel.loc[k, "SNP_ID"], panel.loc[k, "Gene_Symbol"]))
print(f"Opposite-homozygote loci between pure Rat#397 and pure Rat#399: {len(opp_397_399)}")

targets = [
    "SE_397_Liver", "OVXE_399_Liver",
    "SE_397_Fat", "OVXE_399_Fat",
    "SE_397_Femoral", "SE_397_Soleus", "SE_397_EDL", "SE_397_TA", "SE_397_Gastroc",
    "OVXC_401_TA", "OVXE_399_Gastroc", "SC_390_Gastroc"
]
ad_cache = {s: get_ad_all(s, loci) for s in targets}

for s in targets:
    f399_list = []
    rows_loc = []
    for k, g397, g399, snp_id, gsym in opp_397_399:
        rc, ac = ad_cache[s][k]
        dp = rc + ac
        if dp >= 15:
            c399 = ac if g399 == 2 else rc
            f399 = c399 / dp
            f399_list.append(f399)
            rows_loc.append(f"{gsym}[{c399}/{dp}={f399*100:.0f}%]")
    print(f"  {s:18s} | n={len(f399_list):2d} | Rat399_allele_mean={np.mean(f399_list)*100:5.1f}% (med {np.median(f399_list)*100:5.1f}%, IQR {np.percentile(f399_list,25)*100:.1f}-{np.percentile(f399_list,75)*100:.1f}%)")
    if s in ("SE_397_Liver", "OVXE_399_Liver"):
        print("     -> " + ", ".join(rows_loc))

# 3. For SE_397_Femoral, SE_397_EDL, SE_397_TA, OVXC_401_TA, SE_397_Liver:
#    Check EVERY rat's unique diagnostic homozygous allele (where Rat X = A/A and Labeled Rat = B/B)!
print("\n=== 3. PAIRWISE FOREIGN-ALLELE LEAKAGE FROM EACH OF THE OTHER 3 RATS (at opposite homozygotes vs labeled rat) ===")
rat_of_sample = {s: ("390_SC" if s.startswith("SC_390") else ("397_SE" if s.startswith("SE_397") else ("401_OVXC" if s.startswith("OVXC_401") else "399_OVXE"))) for s in targets}
forensic_rows = []
for s in targets:
    my_r = rat_of_sample[s]
    parts = []
    row = {"Sample": s, "Labeled_Rat": my_r}
    for other_r in ["390_SC", "397_SE", "401_OVXC", "399_OVXE"]:
        if other_r == my_r:
            continue
        # Sites where my_r is hom (0 or 2) and other_r is opposite hom (2 or 0)
        leaks = []
        for k in range(len(panel)):
            gm, go = pure_gt[my_r][k], pure_gt[other_r][k]
            if gm in (0, 2) and go in (0, 2) and gm != go:
                rc, ac = ad_cache[s][k]
                dp = rc + ac
                if dp >= 15:
                    c_other = ac if go == 2 else rc
                    leaks.append(c_other / dp)
        val = np.mean(leaks) * 100.0 if leaks else np.nan
        parts.append(f"from_{other_r}={val:5.2f}%(n={len(leaks)})")
        row[f"ForeignAllele_from_{other_r}_Pct"] = round(val, 2)
    print(f"  {s:18s} (lbl={my_r:8s}): " + " | ".join(parts))
    forensic_rows.append(row)

# 4. Also check EXACT non-reference/foreign alleles in SE_397_EDL & SE_397_TA at ALL 46 loci where SE_397 pure is homozygous!
print("\n=== 4. INSPECT SKEWED-BAF LOCI IN SE_397_EDL, SE_397_TA, SE_397_Femoral, SE_397_Liver ===")
for s in ["SE_397_Liver", "SE_397_Femoral", "SE_397_EDL", "SE_397_TA", "OVXC_401_TA"]:
    my_r = rat_of_sample[s]
    skew_list = []
    for k in range(len(panel)):
        rc, ac = ad_cache[s][k]
        dp = rc + ac
        if dp < 15: continue
        baf = ac / dp
        if (0.05 < baf < 0.25) or (0.75 < baf < 0.95):
            g_str = f"390:{pure_gt['390_SC'][k]}/397:{pure_gt['397_SE'][k]}/401:{pure_gt['401_OVXC'][k]}/399:{pure_gt['399_OVXE'][k]}"
            skew_list.append(f"{panel.loc[k,'Gene_Symbol']}({rc}:{ac}, BAF={baf:.2f}, GTs={g_str})")
    print(f"  {s} skewed loci ({len(skew_list)}):")
    for x in skew_list[:10]:
        print("    ", x)

# 5. Inspect WHAT reads mapped to chrY in SC_390_Gastroc and SE_397_Femoral vs SC_390_Femoral
print("\n=== 5. INSPECT chrY MAPPED LOCATIONS (Run 402 high chrY_RPM check) ===")
for s in ["SC_390_Femoral", "SC_390_Gastroc", "SE_397_Femoral", "SE_397_TA", "OVXC_401_TA"]:
    bam_p = os.path.join(LOCAL_BAM, f"{s}.sorted.bam")
    bins = {}
    tot_y = 0
    uniq_y = 0
    with pysam.AlignmentFile(bam_p, "rb") as bam:
        for aln in bam.fetch("chrY"):
            tot_y += 1
            if aln.mapping_quality >= 20:
                uniq_y += 1
                b = aln.reference_start // 50000
                bins[b] = bins.get(b, 0) + 1
    top_bins = sorted(bins.items(), key=lambda x: -x[1])[:5]
    print(f"  {s:16s}: total_chrY={tot_y:5d}, MAPQ>=20={uniq_y:5d} | top 50kb bins: {[(b*50, c) for b, c in top_bins]}")

pd.DataFrame(forensic_rows).to_csv(f"{ALIGN_OUT}/snp_audit/Forensic_Mixture_Deconvolution_Summary.csv", index=False)
print("\nSaved forensic deconvolution summary.")
