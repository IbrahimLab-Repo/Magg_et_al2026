#!/usr/bin/env bash
#
# subsample_and_merge.sh
#
# For every sample in a folder, finds a pair of BAM files:
#   <basename>[._]unassigned[_sorted].bam   (subsampled, e.g. 50% of reads)
#   <basename>[._]genome1[_sorted].bam      (kept in full)
# and merges them into:
#   <basename>_SYNmerged.bam  (+ .bai)
#
# Naming is matched flexibly via regex, so any of these work and pair
# correctly as long as both files share the same basename:
#   sample1.unassigned_sorted.bam  + sample1.genome1_sorted.bam
#   sample1_unassigned.bam         + sample1_genome1.bam
#   sample1.unassigned.bam         + sample1.genome1_sorted.bam
#   (etc. - separator can be "." or "_", "_sorted" is optional)
#
# Each input's BAM header is checked for coordinate sort order (SO:coordinate).
# If it's already sorted, it's used as-is (no wasted work) - filtering a
# sorted BAM with `samtools view -s` preserves sort order, so the
# subsampled output stays sorted too. If an input is NOT sorted, it's
# automatically sorted into a temporary "*.tmpsorted.bam" file first,
# which is deleted again once that sample's merge is complete.
#
# All intermediate files are deleted after each pair is merged.
#
# A timestamped log file (subsample_and_merge_YYYYMMDD_HHMMSS.log) is
# written to the target folder, capturing everything printed to screen.
#
# Usage:
#   ./subsample_and_merge.sh /path/to/folder [seed] [fraction] [threads]
#
# Example:
#   ./subsample_and_merge.sh ./bams 42 0.5 4
#
# Requires: samtools (on PATH), bash 4+ (associative arrays)

set -euo pipefail

# ---- Input arguments ----
FOLDER="${1:?Usage: $0 /path/to/folder [seed] [fraction] [threads]}"
SEED="${2:-42}"          # random seed, default 42
FRACTION="${3:-0.5}"     # fraction of reads to keep from the "unassigned" file, default 0.5
THREADS="${4:-4}"        # threads, default 4

# ---- Logging ----
# All output (stdout + stderr) is shown on screen AND appended to a
# timestamped log file in the target folder.
LOG_FILE="${FOLDER}/subsample_and_merge_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$LOG_FILE") 2>&1

echo "=================================================="
echo "subsample_and_merge.sh run started: $(date)"
echo "Folder:   ${FOLDER}"
echo "Seed:     ${SEED}"
echo "Fraction: ${FRACTION}"
echo "Threads:  ${THREADS}"
echo "Log file: ${LOG_FILE}"
echo "=================================================="

# Regex: basename, then "." or "_", then "unassigned"/"genome1",
# then optional "_sorted", then ".bam"
UNASSIGNED_REGEX='^(.*)[._]unassigned(_sorted)?\.bam$'
GENOME1_REGEX='^(.*)[._]genome1(_sorted)?\.bam$'

# samtools -s expects SEED.FRACTION as one string, e.g. 42.5 for 50%
FRAC_STR=$(echo "$FRACTION" | sed 's/^0\.//')
SUBSAMPLE_ARG="${SEED}.${FRAC_STR}"

# ---- Helpers ----

# Returns 0 (true) if the BAM header declares coordinate sort order
is_coord_sorted() {
    local bam="$1"
    samtools view -H "$bam" | grep -q "^@HD.*SO:coordinate"
}

# Makes sure a BAM is coordinate-sorted before use.
# If it already is, the original path is used unchanged.
# If not, it's sorted into a new "<name>.tmpsorted.bam" file.
# Usage: ensure_sorted <input_bam> <outvar_for_path> <outvar_for_istemp>
ensure_sorted() {
    local in_bam="$1"
    local __path_var="$2"
    local __istemp_var="$3"

    if is_coord_sorted "$in_bam"; then
        printf -v "$__path_var" '%s' "$in_bam"
        printf -v "$__istemp_var" '%s' "0"
    else
        local sorted_bam="${in_bam%.bam}.tmpsorted.bam"
        echo "    Not coordinate-sorted, sorting first: $(basename "$in_bam")"
        samtools sort -@ "$THREADS" -o "$sorted_bam" "$in_bam"
        printf -v "$__path_var" '%s' "$sorted_bam"
        printf -v "$__istemp_var" '%s' "1"
    fi
}

shopt -s nullglob
declare -A UNASSIGNED_MAP
declare -A GENOME1_MAP

for BAM in "$FOLDER"/*.bam; do
    FNAME=$(basename "$BAM")
    if [[ "$FNAME" =~ $UNASSIGNED_REGEX ]]; then
        UNASSIGNED_MAP["${BASH_REMATCH[1]}"]="$BAM"
    elif [[ "$FNAME" =~ $GENOME1_REGEX ]]; then
        GENOME1_MAP["${BASH_REMATCH[1]}"]="$BAM"
    fi
done

if [ ${#UNASSIGNED_MAP[@]} -eq 0 ]; then
    echo "No '*unassigned*.bam' files found in ${FOLDER}"
    exit 1
fi

for SAMPLE in "${!UNASSIGNED_MAP[@]}"; do
    UNASSIGNED_BAM="${UNASSIGNED_MAP[$SAMPLE]}"
    GENOME1_BAM="${GENOME1_MAP[$SAMPLE]:-}"

    if [ -z "$GENOME1_BAM" ]; then
        echo ">>> Skipping ${SAMPLE}: no matching genome1 file found"
        continue
    fi

    echo "=================================================="
    echo ">>> Processing sample: ${SAMPLE}"
    echo "    Unassigned (subsample ${FRACTION}): ${UNASSIGNED_BAM}"
    echo "    Genome1 (full):                     ${GENOME1_BAM}"
    echo "=================================================="

    SUB_BAM="${FOLDER}/${SAMPLE}.unassigned_sub.bam"
    MERGED_BAM="${FOLDER}/${SAMPLE}_SYNmerged.bam"

    echo ">>> Checking sort order"
    ensure_sorted "$UNASSIGNED_BAM" UNASSIGNED_USE UNASSIGNED_ISTEMP
    ensure_sorted "$GENOME1_BAM" GENOME1_USE GENOME1_ISTEMP

    # Make sure inputs are indexed (needed for samtools view -s / merge)
    [ -f "${UNASSIGNED_USE}.bai" ] || samtools index "$UNASSIGNED_USE"
    [ -f "${GENOME1_USE}.bai" ] || samtools index "$GENOME1_USE"

    echo ">>> Subsampling ${FRACTION} of reads from unassigned file (seed=${SEED})"
    samtools view -@ "$THREADS" -b -s "$SUBSAMPLE_ARG" "$UNASSIGNED_USE" > "$SUB_BAM"
    samtools index "$SUB_BAM"

    echo ">>> Merging subsampled unassigned with full genome1"
    samtools merge -f -@ "$THREADS" "$MERGED_BAM" "$SUB_BAM" "$GENOME1_USE"
    samtools index "$MERGED_BAM"

    echo ">>> Cleaning up intermediate files"
    rm -f "$SUB_BAM" "${SUB_BAM}.bai"
    if [ "$UNASSIGNED_ISTEMP" = "1" ]; then
        rm -f "$UNASSIGNED_USE" "${UNASSIGNED_USE}.bai"
    fi
    if [ "$GENOME1_ISTEMP" = "1" ]; then
        rm -f "$GENOME1_USE" "${GENOME1_USE}.bai"
    fi

    echo ">>> Read count summary for ${SAMPLE}:"
    echo -n "    Unassigned (original): "; samtools view -c "$UNASSIGNED_BAM"
    echo -n "    Genome1 (full):        "; samtools view -c "$GENOME1_BAM"
    echo -n "    Merged total:          "; samtools view -c "$MERGED_BAM"
    echo ">>> Done: ${MERGED_BAM}"
    echo ""
done

echo "All samples processed."
echo "Run finished: $(date)"
echo "Log written to: ${LOG_FILE}"
