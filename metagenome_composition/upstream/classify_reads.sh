#!/usr/bin/env bash
# Turns paired-end Illumina WGS FASTQs into the per-sample taxonomic reports
# that metagenome_composition.Rmd reads.
#
#   reads (FASTQ)  --fastp-->  trimmed reads  --kraken2-->  .kreport  --bracken-->  .breport
#
# Requirements: fastp, kraken2, bracken, and a Kraken2 database
# (prebuilt ones: https://benlangmead.github.io/aws-indexes/k2).
#
# Usage:
#   bash classify_reads.sh <fastq_dir> <kraken2_db_dir> <out_dir> [threads] [read_length]
#
# Expects files named <sample>_R1*.fastq.gz and <sample>_R2*.fastq.gz.
# Point DATA_DIR in the .Rmd at <out_dir>/reports (Kraken2) or <out_dir>/bracken
# (Bracken species-level re-estimates).
set -euo pipefail

FASTQ_DIR=${1:?fastq_dir required}
DB=${2:?kraken2 database directory required}
OUT=${3:?output directory required}
THREADS=${4:-8}
READ_LEN=${5:-150}

mkdir -p "$OUT"/trimmed "$OUT"/reports "$OUT"/bracken "$OUT"/logs

for R1 in "$FASTQ_DIR"/*_R1*.fastq.gz; do
  R2=${R1/_R1/_R2}
  SAMPLE=$(basename "$R1" | sed -E 's/_R1.*//')
  echo ">> $SAMPLE"

  fastp -i "$R1" -I "$R2" \
        -o "$OUT/trimmed/${SAMPLE}_R1.fastq.gz" -O "$OUT/trimmed/${SAMPLE}_R2.fastq.gz" \
        --detect_adapter_for_pe -w "$THREADS" \
        -h "$OUT/logs/${SAMPLE}_fastp.html" -j "$OUT/logs/${SAMPLE}_fastp.json"

  kraken2 --db "$DB" --threads "$THREADS" --paired --gzip-compressed \
          --report "$OUT/reports/${SAMPLE}.kreport" --output /dev/null \
          "$OUT/trimmed/${SAMPLE}_R1.fastq.gz" "$OUT/trimmed/${SAMPLE}_R2.fastq.gz"

  # Bracken re-estimates abundance at one level (S = species). Its -w report has the
  # same format as a Kraken2 report, so the .Rmd reads either one.
  bracken -d "$DB" -i "$OUT/reports/${SAMPLE}.kreport" -r "$READ_LEN" -l S -t 10 \
          -o "$OUT/logs/${SAMPLE}.bracken" -w "$OUT/bracken/${SAMPLE}.breport" || \
    echo "   bracken skipped for $SAMPLE (missing database kmer distribution?)"
done

echo "Done. Reports in $OUT/reports and $OUT/bracken"
