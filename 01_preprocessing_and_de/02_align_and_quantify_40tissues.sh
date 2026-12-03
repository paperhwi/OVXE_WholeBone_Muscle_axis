#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# R21FNQ0722 (Rat 40 Tissues) + Rat-BM-Osteo (4 Osteoclasts for Cross-Cohort SNP)
# High-Throughput Memory-Mapped Parallel HISAT2 Alignment (--mm, 2 concurrent x 7 threads)
# to UCSC rn6 (NCBI_106) + featureCounts (-s 1 forward & -s 2 reverse strand check)
# ==============================================================================

ENV_BIN="$HOME/miniconda3/envs/quantseq_qc/bin"
export PATH="$ENV_BIN:$PATH"

QC_OUT="/mnt/d/HN00222960/outputs/R21FNQ0722_40Tissue_FASTQ_QC_2026-12-01"
ALIGN_OUT="/mnt/d/HN00222960/outputs/R21FNQ0722_40Tissue_Alignment_Quant_SNP_2026-12-01"
OSTEO_RAW_DIR="/mnt/d/HN00222960/Osteoclast bulk raw/R21KHP1825"

SAMPLESHEET="$QC_OUT/tables/samplesheet_alignment_ready.tsv"
REF_DIR="$HOME/ref/rn6"
HISAT2_IDX="$REF_DIR/hisat2_index/rn6/genome"
LOCAL_WORK="$HOME/work_r21fnq0722"
LOCAL_BAM_DIR="$LOCAL_WORK/bam"
LOCAL_OSTEO_BAM="$LOCAL_WORK/bam_osteoclast"
LOCAL_FQ_DIR="$LOCAL_WORK/tmp_fq"

OUT_BAM_DIR="$ALIGN_OUT/bam"
OUT_OSTEO_BAM="$ALIGN_OUT/bam_osteoclast"
OUT_LOG_DIR="$ALIGN_OUT/logs"
OUT_QUANT_DIR="$ALIGN_OUT/quantification"
OUT_TAB_DIR="$ALIGN_OUT/tables"

mkdir -p "$LOCAL_BAM_DIR" "$LOCAL_OSTEO_BAM" "$LOCAL_FQ_DIR" \
         "$OUT_BAM_DIR" "$OUT_OSTEO_BAM" "$OUT_LOG_DIR" "$OUT_QUANT_DIR" "$OUT_TAB_DIR"

# Clean any partial sort temp files from interrupted run
rm -f "$LOCAL_WORK"/sort_*.bam "$LOCAL_WORK"/batch_* "$LOCAL_WORK"/need_b*.tsv

LOCAL_GTF="$REF_DIR/rn6_NCBI_106_clean.gtf"
LOCAL_SS="$REF_DIR/rn6_NCBI_106_splicesites.txt"
cp "$ALIGN_OUT/reference/rn6_NCBI_106_clean.gtf" "$LOCAL_GTF"
cp "$ALIGN_OUT/reference/rn6_NCBI_106_splicesites.txt" "$LOCAL_SS"

# Extract 40-sample job list
python3 - "$SAMPLESHEET" << 'PY' > "$LOCAL_WORK/align_jobs.tsv"
import csv, sys
with open(sys.argv[1], newline="", encoding="utf-8") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        print(f"{r['Standard_Sample_ID']}\t{r['Clean_FASTQ_WSL']}")
PY

# Filter to pending samples (verify BAM + BAI + flagstat + summary all exist & non-empty)
: > "$LOCAL_WORK/pending_align.tsv"
DONE_CNT=0
while IFS=$'\t' read -r SID FQ_WSL; do
  if [ -s "$LOCAL_BAM_DIR/${SID}.sorted.bam" ] && [ -s "$LOCAL_BAM_DIR/${SID}.sorted.bam.bai" ] && \
     [ -s "$OUT_LOG_DIR/${SID}.hisat2_summary.txt" ] && [ -s "$OUT_LOG_DIR/${SID}.idxstats.txt" ]; then
    DONE_CNT=$((DONE_CNT + 1))
  else
    rm -f "$LOCAL_BAM_DIR/${SID}.sorted.bam" "$LOCAL_BAM_DIR/${SID}.sorted.bam.bai"
    echo -e "${SID}\t${FQ_WSL}" >> "$LOCAL_WORK/pending_align.tsv"
  fi
done < "$LOCAL_WORK/align_jobs.tsv"

N_PEND=$(wc -l < "$LOCAL_WORK/pending_align.tsv")
T_START=$(date +%s)
echo "=== HISAT2 Parallel (--mm, 2 workers x 7 threads): $DONE_CNT already done, $N_PEND pending at $(date) ==="

export HISAT2_IDX LOCAL_SS LOCAL_BAM_DIR LOCAL_FQ_DIR LOCAL_WORK OUT_LOG_DIR PATH

if [ "$N_PEND" -gt 0 ]; then
  split -l 8 -d "$LOCAL_WORK/pending_align.tsv" "$LOCAL_WORK/batch_"
  N_BATCH=$(ls "$LOCAL_WORK"/batch_* | wc -l)
  B_IDX=0

  for BFILE in "$LOCAL_WORK"/batch_*; do
    B_IDX=$((B_IDX + 1))
    BT0=$(date +%s)
    BN=$(wc -l < "$BFILE")

    echo ">>> [Batch $B_IDX/$N_BATCH] Staging $BN clean FASTQs sequentially -> NVMe ($(date +%H:%M:%S))"
    T_CP=$(date +%s)
    while IFS=$'\t' read -r SID FQ_WSL; do
      if [ ! -s "$LOCAL_FQ_DIR/${SID}.clean.fastq.gz" ]; then
        cp "$FQ_WSL" "$LOCAL_FQ_DIR/${SID}.clean.fastq.gz"
      fi
    done < "$BFILE"
    echo "    Stage-in done in $(($(date +%s) - T_CP))s"

    echo ">>> [Batch $B_IDX/$N_BATCH] Aligning $BN samples (2 concurrent hisat2 --mm -p 7)..."
    cut -f1 "$BFILE" | xargs -P 2 -n 1 bash -c '
      SID="$1"
      ST0=$(date +%s)
      LBAM="$LOCAL_BAM_DIR/${SID}.sorted.bam"
      hisat2 \
        --mm \
        -p 7 \
        -x "$HISAT2_IDX" \
        --known-splicesite-infile "$LOCAL_SS" \
        --rna-strandness F \
        --dta \
        --new-summary \
        --summary-file "$OUT_LOG_DIR/${SID}.hisat2_summary.txt" \
        -U "$LOCAL_FQ_DIR/${SID}.clean.fastq.gz" \
        2> "$OUT_LOG_DIR/${SID}.hisat2.stderr.log" \
      | samtools sort -@ 2 -m 512M -T "$LOCAL_WORK/sort_${SID}" -o "$LBAM" -

      samtools index -@ 4 "$LBAM"
      samtools flagstat -@ 4 "$LBAM" > "$OUT_LOG_DIR/${SID}.flagstat.txt"
      samtools idxstats "$LBAM" > "$OUT_LOG_DIR/${SID}.idxstats.txt"
      rm -f "$LOCAL_FQ_DIR/${SID}.clean.fastq.gz"
      OVERALL=$(grep "Overall alignment rate:" "$OUT_LOG_DIR/${SID}.hisat2_summary.txt" | awk "{print \$4}")
      echo "    ALIGNED $SID | rate=$OVERALL | $(($(date +%s) - ST0))s"
    ' _

    echo "<<< [Batch $B_IDX/$N_BATCH] COMPLETE ($BN samples) in $(($(date +%s) - BT0))s (cum $(($(date +%s) - T_START))s)"
  done
fi

echo "=== Aligning 4 Rat-BM-Osteo QuantSeq FASTQs for Cross-Cohort SNP Linkage ==="
for GRP in SC SE OVXC OVXE; do
  if [ ! -s "$LOCAL_OSTEO_BAM/Osteoclast_${GRP}.sorted.bam.bai" ]; then
    cp "$OSTEO_RAW_DIR/${GRP}.fastq.gz" "$LOCAL_FQ_DIR/Osteo_${GRP}_raw.fastq.gz"
  fi
done
export LOCAL_OSTEO_BAM
printf "SC\nSE\nOVXC\nOVXE\n" | xargs -P 2 -n 1 bash -c '
  GRP="$1"
  OBAM="$LOCAL_OSTEO_BAM/Osteoclast_${GRP}.sorted.bam"
  if [ -s "$OBAM" ] && [ -s "${OBAM}.bai" ] && [ -s "$OUT_LOG_DIR/Osteoclast_${GRP}.idxstats.txt" ]; then
    echo "  [SKIP Osteoclast_${GRP}]"
    exit 0
  fi
  OT0=$(date +%s)
  fastp \
    -i "$LOCAL_FQ_DIR/Osteo_${GRP}_raw.fastq.gz" \
    -o "$LOCAL_FQ_DIR/Osteo_${GRP}_clean.fastq.gz" \
    --adapter_sequence AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
    --trim_poly_g --poly_g_min_len 10 \
    --trim_poly_x --poly_x_min_len 10 \
    --cut_right --cut_right_window_size 4 --cut_right_mean_quality 20 \
    --qualified_quality_phred 20 --unqualified_percent_limit 40 \
    --n_base_limit 5 --length_required 25 --compression 1 --thread 6 \
    --json "$OUT_LOG_DIR/Osteoclast_${GRP}.fastp.json" \
    --html "$OUT_LOG_DIR/Osteoclast_${GRP}.fastp.html" \
    > "$OUT_LOG_DIR/Osteoclast_${GRP}.fastp.log" 2>&1
  rm -f "$LOCAL_FQ_DIR/Osteo_${GRP}_raw.fastq.gz"

  hisat2 \
    --mm \
    -p 7 \
    -x "$HISAT2_IDX" \
    --known-splicesite-infile "$LOCAL_SS" \
    --rna-strandness F \
    --dta \
    --new-summary \
    --summary-file "$OUT_LOG_DIR/Osteoclast_${GRP}.hisat2_summary.txt" \
    -U "$LOCAL_FQ_DIR/Osteo_${GRP}_clean.fastq.gz" \
    2> "$OUT_LOG_DIR/Osteoclast_${GRP}.hisat2.stderr.log" \
  | samtools sort -@ 2 -m 512M -T "$LOCAL_WORK/sort_Osteo_${GRP}" -o "$OBAM" -

  samtools index -@ 4 "$OBAM"
  samtools flagstat -@ 4 "$OBAM" > "$OUT_LOG_DIR/Osteoclast_${GRP}.flagstat.txt"
  samtools idxstats "$OBAM" > "$OUT_LOG_DIR/Osteoclast_${GRP}.idxstats.txt"
  rm -f "$LOCAL_FQ_DIR/Osteo_${GRP}_clean.fastq.gz"
  OVERALL=$(grep "Overall alignment rate:" "$OUT_LOG_DIR/Osteoclast_${GRP}.hisat2_summary.txt" | awk "{print \$4}")
  echo "    ALIGNED Osteoclast_${GRP} | rate=$OVERALL | $(($(date +%s) - OT0))s"
' _

mapfile -t BAM_LIST < <(awk -F'\t' -v d="$LOCAL_BAM_DIR" '{print d "/" $1 ".sorted.bam"}' "$LOCAL_WORK/align_jobs.tsv")
echo "=== Running featureCounts (-s 1 forward + -s 2 reverse strand check) on ${#BAM_LIST[@]} local NVMe BAMs ==="
T_FC=$(date +%s)
featureCounts -T 16 -t exon -g gene_id -s 1 \
  -a "$LOCAL_GTF" \
  -o "$OUT_QUANT_DIR/featureCounts_s1_forward_raw.txt" \
  "${BAM_LIST[@]}" \
  > "$OUT_LOG_DIR/featureCounts_s1.log" 2>&1

featureCounts -T 16 -t exon -g gene_id -s 2 \
  -a "$LOCAL_GTF" \
  -o "$OUT_QUANT_DIR/featureCounts_s2_reverse_qc.txt" \
  "${BAM_LIST[@]}" \
  > "$OUT_LOG_DIR/featureCounts_s2.log" 2>&1

featureCounts -T 16 -t exon -g gene_id -s 1 \
  -a "$LOCAL_GTF" \
  -o "$OUT_QUANT_DIR/featureCounts_osteoclast4_s1_forward_raw.txt" \
  "$LOCAL_OSTEO_BAM/Osteoclast_SC.sorted.bam" \
  "$LOCAL_OSTEO_BAM/Osteoclast_SE.sorted.bam" \
  "$LOCAL_OSTEO_BAM/Osteoclast_OVXC.sorted.bam" \
  "$LOCAL_OSTEO_BAM/Osteoclast_OVXE.sorted.bam" \
  > "$OUT_LOG_DIR/featureCounts_osteoclast4.log" 2>&1
echo "    featureCounts finished in $(($(date +%s) - T_FC))s"

echo "=== Running 92-BAM Germline SNP Identity Audit directly on local NVMe BAMs ==="
python3 "/mnt/d/HN00222960/outputs/R21FNQ0722_40Tissue_Alignment_Quant_SNP_2026-12-01/scripts/03_germline_snp_identity_audit.py"

echo "=== Archiving 40 Tissue BAMs + 4 Osteoclast BAMs sequentially to /mnt/d ==="
T_ARCH=$(date +%s)
while IFS=$'\t' read -r SID FQ_WSL; do
  if [ ! -s "$OUT_BAM_DIR/${SID}.sorted.bam" ]; then
    cp "$LOCAL_BAM_DIR/${SID}.sorted.bam" "$OUT_BAM_DIR/${SID}.sorted.bam"
    cp "$LOCAL_BAM_DIR/${SID}.sorted.bam.bai" "$OUT_BAM_DIR/${SID}.sorted.bam.bai"
  fi
done < "$LOCAL_WORK/align_jobs.tsv"

for GRP in SC SE OVXC OVXE; do
  if [ ! -s "$OUT_OSTEO_BAM/Osteoclast_${GRP}.sorted.bam" ]; then
    cp "$LOCAL_OSTEO_BAM/Osteoclast_${GRP}.sorted.bam" "$OUT_OSTEO_BAM/Osteoclast_${GRP}.sorted.bam"
    cp "$LOCAL_OSTEO_BAM/Osteoclast_${GRP}.sorted.bam.bai" "$OUT_OSTEO_BAM/Osteoclast_${GRP}.sorted.bam.bai"
  fi
done
echo "    Archive done in $(($(date +%s) - T_ARCH))s"
echo "=== FULL ALIGN + QUANT + 92-BAM SNP PIPELINE COMPLETE in $(($(date +%s) - T_START))s at $(date) ==="
