#!/usr/bin/env bash
#
####################################################################################################################################################################
#### SynSNPsplit - STEP 04
#### 04_merge_synthetic_allele.sh
#### Script based on step05_subsample_and_merge_DMI20260827.sh by Daniel Ibrahim modified by Sílvia Carvalho (original kept in archive/).
####
#### SCRIPT AIM:
#### Reconstructs a synthetic allele alignment for every sample in the sample sheet:
####   <sample>_SYNmerged.bam = all genome1 (synthetic) reads + a random fraction of the unassigned reads
####
#### The fraction is set per sample in the sample sheet column "unassigned_fraction"; samples with an empty field use the default (-f, 0.5 unless changed). 
#### A different value can be given for a sample whose synthetic allele is expected to make up a different share of the unassigned reads (e.g. a different copy number of the synthetic and endogenous alleles).
####
#### Subsampling uses samtools view -s SEED.FRACTION, which selects reads by a hash of the read name, so both mates of a pair are
#### kept or dropped together and the result is reproducible for a given seed.
#### Fraction 1 keeps all unassigned reads, fraction 0 keeps genome1 reads only.
####
#### Usage:
####   04_merge_synthetic_allele.sh -d SNPsplit_dir -s samples.tsv -o outdir [-f default_fraction] [-S seed] [-t threads] [-O]
####
####   -d  SNPsplit folder from steps 02/03
####   -s  sample sheet (sample, condition, r1, r2, [unassigned_fraction])
####   -o  output folder for the merged BAMs
####   -f  fraction of unassigned reads for samples without their own value (default 0.5)
####   -S  random seed                                                        (default 42)
####   -t  threads                                                            (default 4)
####   -O  overwrite existing merged BAMs                                     (default: skip samples already done)
####  Any of -d/-s/-o that is not given is asked for interactively.
#### 
####
#### Inputs (genome1 / unassigned BAMs written by step 03):
####   <SNPsplit_dir>/<sample>/snpsplit_flag_sort/<sample>_sorted.genome1_sorted.bam
####   <SNPsplit_dir>/<sample>/snpsplit_flag_sort/<sample>_sorted.unassigned_sorted.bam
####
#### Outputs (in the output directory, -o):
####   <sample>_SYNmerged.bam (+ .bai)          genome1 reads + subsampled unassigned reads
####   merge_summary.tsv                        sample, condition, fraction, samtools -s value, read counts
####   SynSNPsplit_04_report_<date>.txt      everything printed to the terminal during the run
####
#### Requires: samtools, bash 4+ - lib/sample_sheet.sh must be in a lib/ folder next to this script.
####################################################################################################################################################################


#### 0. Settings and command-line options

# 0.1 Stop on the first error, on unset variables and on failures inside pipes
set -euo pipefail

# 0.2 Load read_sample_sheet() from lib/sample_sheet.sh (shared with step 05)
source "$(dirname "$0")/lib/sample_sheet.sh"

# 0.3 Defaults (inputs empty = not given yet; changed with -f / -S / -t / -O)
SNP_DIR=""; SHEET=""; OUTDIR=""
DEFAULT_FRACTION=0.5; SEED=42; THREADS=4; OVERWRITE=0

# 0.4 Help text (-h): prints the header comment block above
usage() { awk 'NR > 1 && !/^#/ { exit } NR > 1' "$0" | sed 's/^#\{1,\} \{0,1\}//'; exit 1; }

# 0.5 Read the command-line flags (-d, -s and -o are asked for below)
while getopts "d:s:o:f:S:t:Oh" opt; do
  case "$opt" in
    d) SNP_DIR="$OPTARG" ;;
    s) SHEET="$OPTARG" ;;
    o) OUTDIR="$OPTARG" ;;
    f) DEFAULT_FRACTION="$OPTARG" ;;
    S) SEED="$OPTARG" ;;
    t) THREADS="$OPTARG" ;;
    O) OVERWRITE=1 ;;
    *) usage ;;
  esac
done

# 0.6 Ask for any of -d / -s / -o that were not given
[ -n "$SNP_DIR" ] || read -rp "Enter path to the SNPsplit folder from steps 02/03: " SNP_DIR || true
[ -n "$SHEET" ]   || read -rp "Enter path to the sample sheet (samples.tsv): " SHEET || true
[ -n "$OUTDIR" ]  || read -rp "Enter output folder for the merged BAMs: " OUTDIR || true
[ -n "$SNP_DIR" ] && [ -n "$SHEET" ] && [ -n "$OUTDIR" ] || usage


#### 1. Setup: checks, log and sample list

# 1.1 Check the inputs, the seed and samtools before starting
[ -d "$SNP_DIR" ] || { echo "ERROR: not a directory: $SNP_DIR" >&2; exit 1; }
[ -f "$SHEET" ]   || { echo "ERROR: sample sheet not found: $SHEET" >&2; exit 1; }
[[ "$SEED" =~ ^[0-9]+$ ]] || { echo "ERROR: seed must be a whole number: $SEED" >&2; exit 1; }
command -v samtools >/dev/null || { echo "ERROR: samtools not found on PATH" >&2; exit 1; }


# 1.2 check_fraction <value>: converts a fraction to the digits samtools -s needs ("5" for 0.5, "25" for 0.25), "ALL" for 1, "NONE" for 0; fails if not between 0 and 1
check_fraction() {
  awk -v f="$1" 'BEGIN {
    if (f !~ /^([0-9]*\.)?[0-9]+$/ || f + 0 > 1) exit 1
    if (f + 0 == 1) { print "ALL"; exit }
    if (f + 0 == 0) { print "NONE"; exit }
    s = sprintf("%.6f", f); sub(/^0\./, "", s); sub(/0+$/, "", s); print s
  }'
}

# 1.3 Check the default fraction (-f)
check_fraction "$DEFAULT_FRACTION" >/dev/null || { echo "ERROR: default fraction must be between 0 and 1: $DEFAULT_FRACTION" >&2; exit 1; }

# 1.4 Create the output folder and copy everything printed from here on into a dated log
mkdir -p "$OUTDIR"
LOG_FILE="${OUTDIR}/SynSNPsplit_04_report_$(date +%Y%m%d_%H%M%S).txt"
exec > >(tee -a "$LOG_FILE") 2>&1

# 1.5 Read the sample sheet (one line per sample: sample, condition, fraction; "-" = no fraction given)
SAMPLES="$(read_sample_sheet "$SHEET")"
[ -n "$SAMPLES" ] || { echo "ERROR: no samples in $SHEET"; exit 1; }

# 1.6 Write the run settings to the report
echo "=================================================="
echo "04_merge_synthetic_allele.sh run started: $(date)"
echo "SNPsplit dir:     ${SNP_DIR}"
echo "Sample sheet:     ${SHEET}"
echo "Output dir:       ${OUTDIR}"
echo "Default fraction: ${DEFAULT_FRACTION}"
echo "Seed:             ${SEED}"
echo "Threads:          ${THREADS}"
echo "samtools:         $(samtools --version | head -1)"
echo "=================================================="

# 1.7 Start the summary table (only if it does not exist yet, so earlier runs are kept)
SUMMARY="${OUTDIR}/merge_summary.tsv"
[ -f "$SUMMARY" ] || printf 'sample\tcondition\tunassigned_fraction\tsamtools_s\tunassigned_reads\tgenome1_reads\tmerged_reads\n' > "$SUMMARY"


#### 2. Loop over the samples
n_ok=0; n_skip=0
while IFS=$'\t' read -r SAMPLE CONDITION FRACTION; do

  # 2.1 Use the default fraction if the sample has none, then check it
  if [ "$FRACTION" = "-" ]; then FRACTION="$DEFAULT_FRACTION"; fi
  if ! FRAC_DIGITS=$(check_fraction "$FRACTION"); then
    echo "ERROR: ${SAMPLE}: unassigned_fraction must be between 0 and 1 (got '${FRACTION}')"; exit 1
  fi

  # 2.2 Input (step 03) and output file names for this sample
  IN_DIR="${SNP_DIR}/${SAMPLE}/snpsplit_flag_sort"
  GENOME1_BAM="${IN_DIR}/${SAMPLE}_sorted.genome1_sorted.bam"
  UNASSIGNED_BAM="${IN_DIR}/${SAMPLE}_sorted.unassigned_sorted.bam"
  MERGED_BAM="${OUTDIR}/${SAMPLE}_SYNmerged.bam"
  SUB_BAM="${OUTDIR}/${SAMPLE}.unassigned_sub.bam"

  # 2.3 Stop if the step 03 BAMs are missing
  for f in "$GENOME1_BAM" "$UNASSIGNED_BAM"; do
    [ -f "$f" ] || { echo "ERROR: ${SAMPLE}: missing $f (did step 03 finish for this sample?)"; exit 1; }
  done

  # 2.4 Skip samples already merged (unless -O)
  if [ -f "${MERGED_BAM}.bai" ] && [ "$OVERWRITE" = 0 ]; then
    echo ">>> Skipping ${SAMPLE}: ${MERGED_BAM} exists (use -O to overwrite)"
    n_skip=$((n_skip + 1)); continue
  fi

  echo "=================================================="
  echo ">>> ${SAMPLE}  (condition: ${CONDITION})"
  echo "    genome1 (all reads):          $(basename "$GENOME1_BAM")"
  echo "    unassigned (fraction ${FRACTION}): $(basename "$UNASSIGNED_BAM")"
  echo "=================================================="

  # 2.5 Index the input BAMs if needed
  [ -f "${GENOME1_BAM}.bai" ]    || samtools index "$GENOME1_BAM"
  [ -f "${UNASSIGNED_BAM}.bai" ] || samtools index "$UNASSIGNED_BAM"

  # 2.6 Build the merged BAM
  #     fraction 1: genome1 + all unassigned reads
  #     fraction 0: genome1 reads only
  #     otherwise:  subsample the unassigned reads (samtools view -s SEED.FRACTION), merge with genome1, delete the temporary subsample

  case "$FRAC_DIGITS" in
    ALL)
      S_ARG="all"
      samtools merge -f -@ "$THREADS" "$MERGED_BAM" "$UNASSIGNED_BAM" "$GENOME1_BAM" ;;
    NONE)
      S_ARG="none"
      samtools view -@ "$THREADS" -b -o "$MERGED_BAM" "$GENOME1_BAM" ;;
    *)
      S_ARG="${SEED}.${FRAC_DIGITS}"
      echo ">>> samtools view -s ${S_ARG}"
      samtools view -@ "$THREADS" -b -s "$S_ARG" -o "$SUB_BAM" "$UNASSIGNED_BAM"
      samtools merge -f -@ "$THREADS" "$MERGED_BAM" "$SUB_BAM" "$GENOME1_BAM"
      rm -f "$SUB_BAM" ;;
  esac

  # 2.7 Index the merged BAM
  samtools index "$MERGED_BAM"

  # 2.8 Count the reads (alignments) in the inputs and in the merged BAM
  N_UN=$(samtools view -c "$UNASSIGNED_BAM")
  N_G1=$(samtools view -c "$GENOME1_BAM")
  N_M=$(samtools view -c "$MERGED_BAM")
  echo "    reads (alignments): unassigned ${N_UN}, genome1 ${N_G1}, merged ${N_M}"

  # 2.9 Write the sample's line to the summary table (replacing any line from an earlier run)
  awk -F'\t' -v s="$SAMPLE" '$1 != s' "$SUMMARY" > "${SUMMARY}.tmp" && mv "${SUMMARY}.tmp" "$SUMMARY"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$SAMPLE" "$CONDITION" "$FRACTION" "$S_ARG" "$N_UN" "$N_G1" "$N_M" >> "$SUMMARY"
  echo ">>> Done: ${MERGED_BAM}"
  n_ok=$((n_ok + 1))
done <<< "$SAMPLES"

#### 3. Print the summary to the terminal (and the log)
echo ""
echo "Merged: ${n_ok}   skipped (already done): ${n_skip}"
echo "Summary: ${SUMMARY}"
echo "Run finished: $(date)"
