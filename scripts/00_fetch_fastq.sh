#!/usr/bin/env bash
# Download the first N read pairs of each SRA run in config/samples.tsv.
# fastq-dump -X streams only the reads it needs, so we never download the full
# multi-GB run. (These are the first N reads, not a random sample -- fine for a
# pipeline demonstration; use the full run for real quantification.)
set -euo pipefail

SAMPLES=${1:-config/samples.tsv}
N=${N_READS:-2000000}
OUT=data/raw
TMP=data/tmp
mkdir -p "$OUT" "$TMP"

grep -v '^#' "$SAMPLES" | tail -n +2 | while IFS=$'\t' read -r sample condition patient srr; do
  [[ -z "${sample:-}" ]] && continue
  if [[ -s "$OUT/${sample}_R1.fastq.gz" ]]; then
    echo "[skip] $sample (already downloaded)"; continue
  fi
  echo "[fetch] $sample <- $srr (first $N read pairs)"
  fastq-dump --split-files -X "$N" -O "$TMP" "$srr"
  gzip -c "$TMP/${srr}_1.fastq" > "$OUT/${sample}_R1.fastq.gz"
  gzip -c "$TMP/${srr}_2.fastq" > "$OUT/${sample}_R2.fastq.gz"
  rm -f "$TMP/${srr}"_*.fastq
done

# Transcriptome reference for Salmon (downloaded once)
mkdir -p resources
if [[ ! -s resources/gencode.transcripts.fa.gz ]]; then
  echo "[fetch] GENCODE human transcriptome"
  wget -q --show-progress -O resources/gencode.transcripts.fa.gz \
    https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.transcripts.fa.gz
fi
echo "done"
