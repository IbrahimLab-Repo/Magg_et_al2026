#!/usr/bin/env bash
#
# bigwig_from_replicates.sh
#
# For a folder containing replicate BAMs named "*_SYNmerged.bam"
# (e.g. from subsample_and_merge.sh), this script:
#   1. Indexes each BAM if not already indexed
#   2. Converts each to a CPM-normalized, blacklist-filtered bigWig
#      using deepTools bamCoverage (suited for Cut&Tag / ChIP-seq),
#      with paired-end reads extended to full fragment length
#      (--extendReads, using the read pair's insert size from the BAM)
#   3. Averages all resulting bigWigs into one mean bigWig using
#      deepTools bigwigAverage
#
# Usage:
#   ./bigwig_from_replicates.sh /path/to/folder /path/to/blacklist.bed \
#       output_prefix [binSize] [threads]
#
# Example:
#   ./bigwig_from_replicates.sh ./bams ./blacklist.bed sampleX 5 4
#
# This will look for *_SYNmerged.bam files in ./bams, convert each to
# a CPM-normalized bigWig excluding blacklist regions, and produce:
#   ./bams/<basename>.bw          (one per replicate)
#   ./bams/sampleX_mean.bw        (average across all replicates)
#
# Requires: samtools, deepTools (bamCoverage, bigwigAverage) on PATH

set -euo pipefail

# ---- Input arguments ----
FOLDER="${1:?Usage: $0 /path/to/folder /path/to/blacklist.bed output_prefix [binSize] [threads]}"
BLACKLIST="${2:?Missing blacklist .bed file}"
OUT_PREFIX="${3:?Missing output_prefix}"
BIN_SIZE="${4:-1}"       # bin size for bamCoverage, default 1
THREADS="${5:-4}"        # threads, default 4

if [ ! -f "$BLACKLIST" ]; then
    echo "ERROR: blacklist file not found: ${BLACKLIST}"
    exit 1
fi

# ---- Logging ----
LOG_FILE="${FOLDER}/bigwig_from_replicates_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$LOG_FILE") 2>&1

echo "=================================================="
echo "bigwig_from_replicates.sh run started: $(date)"
echo "Folder:     ${FOLDER}"
echo "Blacklist:  ${BLACKLIST}"
echo "Out prefix: ${OUT_PREFIX}"
echo "Bin size:   ${BIN_SIZE}"
echo "Threads:    ${THREADS}"
echo "Log file:   ${LOG_FILE}"
echo "=================================================="

shopt -s nullglob
REPLICATE_BAMS=("$FOLDER"/*_SYNmerged.bam)

if [ ${#REPLICATE_BAMS[@]} -eq 0 ]; then
    echo "No '*_SYNmerged.bam' files found in ${FOLDER}"
    exit 1
fi

echo ">>> Found ${#REPLICATE_BAMS[@]} replicate BAM(s):"
for B in "${REPLICATE_BAMS[@]}"; do
    echo "    - $(basename "$B")"
done

BIGWIGS=()

for BAM in "${REPLICATE_BAMS[@]}"; do
    FNAME=$(basename "$BAM")
    SAMPLE="${FNAME%.bam}"
    BW="${FOLDER}/${SAMPLE}.bw"

    echo "=================================================="
    echo ">>> Processing replicate: ${FNAME}"
    echo "=================================================="

    # Make sure BAM is indexed
    [ -f "${BAM}.bai" ] || samtools index "$BAM"

    echo ">>> Running bamCoverage (CPM normalization, blacklist applied, reads extended to fragment length)"
    bamCoverage \
        -b "$BAM" \
        -o "$BW" \
        --normalizeUsing CPM \
        --blackListFileName "$BLACKLIST" \
        --binSize "$BIN_SIZE" \
        --extendReads \
        -p "$THREADS"

    echo ">>> Done: ${BW}"
    BIGWIGS+=("$BW")
done

MEAN_BW="${FOLDER}/${OUT_PREFIX}_mean.bw"

echo "=================================================="
echo ">>> Averaging ${#BIGWIGS[@]} bigWig(s) into mean track"
echo "=================================================="
echo "Inputs:"
for BW in "${BIGWIGS[@]}"; do
    echo "    - $(basename "$BW")"
done

/var/pkg/python-3.14.6-2/bin/bigwigAverage \
    -b "${BIGWIGS[@]}" \
    -o "$MEAN_BW" \
    --binSize "$BIN_SIZE" \
    -p "$THREADS"

echo ">>> Done: ${MEAN_BW}"
echo ""
echo "All replicates processed."
echo "Run finished: $(date)"
echo "Log written to: ${LOG_FILE}"
