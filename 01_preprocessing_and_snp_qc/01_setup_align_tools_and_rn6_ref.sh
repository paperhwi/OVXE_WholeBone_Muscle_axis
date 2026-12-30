#!/usr/bin/env bash
set -euo pipefail

ENV_BIN="$HOME/miniconda3/envs/quantseq_qc/bin"
export PATH="$ENV_BIN:$PATH"
DL_PY="/mnt/d/HN00222960/outputs/R21FNQ0722_40Tissue_Alignment_Quant_SNP_2026-12-01/scripts/fast_download.py"
REF_DIR="$HOME/ref/rn6"
mkdir -p "$REF_DIR"
cd "$REF_DIR"

echo "=== Verifying installed tools ==="
"$ENV_BIN/hisat2" --version | head -n 2
"$ENV_BIN/featureCounts" -v 2>&1 | head -n 2
"$ENV_BIN/samtools" --version | head -n 2
"$ENV_BIN/bcftools" --version | head -n 2
"$ENV_BIN/python3" -c "import pysam; print('pysam:', pysam.__version__)"

echo "=== 1. Parallel download of prebuilt HISAT2 rn6 index (16 streams) ==="
if [ ! -f "$REF_DIR/hisat2_index/rn6/genome.1.ht2" ] && [ ! -f "$REF_DIR/hisat2_index/genome.1.ht2" ]; then
  rm -f rn6_genome.tar.gz
  "$ENV_BIN/python3" "$DL_PY" "https://genome-idx.s3.amazonaws.com/hisat/rn6_genome.tar.gz" "$REF_DIR/rn6_genome.tar.gz" 16
  mkdir -p hisat2_index
  tar -xzf rn6_genome.tar.gz -C hisat2_index
  rm -f rn6_genome.tar.gz
fi

IDX_PREFIX=$(find "$REF_DIR/hisat2_index" -name "*.1.ht2" | head -n 1 | sed 's/\.1\.ht2$//')
echo "Detected HISAT2 index prefix: $IDX_PREFIX"
echo "=== First 25 contigs in HISAT2 rn6 index ==="
"$ENV_BIN/hisat2-inspect" -n "$IDX_PREFIX" | head -n 25

echo "=== 2. Parallel download of UCSC rn6.fa.gz (16 streams) ==="
if [ ! -f "$REF_DIR/rn6.fa" ]; then
  rm -f rn6.fa.gz
  "$ENV_BIN/python3" "$DL_PY" "https://hgdownload.soe.ucsc.edu/goldenPath/rn6/bigZips/rn6.fa.gz" "$REF_DIR/rn6.fa.gz" 16
  "$ENV_BIN/pigz" -dc "$REF_DIR/rn6.fa.gz" > "$REF_DIR/rn6.fa"
  rm -f "$REF_DIR/rn6.fa.gz"
  "$ENV_BIN/samtools" faidx "$REF_DIR/rn6.fa"
fi

echo "=== First 25 contigs in rn6.fa.fai ==="
head -n 25 "$REF_DIR/rn6.fa.fai"
echo "=== REF_SETUP_COMPLETE ==="
