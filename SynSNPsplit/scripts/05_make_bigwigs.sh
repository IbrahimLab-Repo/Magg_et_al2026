#!/usr/bin/env bash
#
####################################################################################################################################################################
#### SynSNPsplit - STEP 05
#### 05_make_bigwigs.sh
#### Script based on step06_bigwig_from_replicates_DMI20260827.sh by Daniel Ibrahim modified by Sílvia Carvalho (original kept in archive/).
####
#### SCRIPT AIM:
#### Makes signal tracks for figures from the merged synthetic allele BAMs of step 04 (<sample>_SYNmerged.bam):
####   1. one CPM-normalised bigWig per sample (deepTools bamCoverage), blacklist-filtered if a blacklist is given;
####      paired-end reads are extended to the full fragment (--extendReads, using the insert size stored in the BAM)
####   2. one mean bigWig per condition (deepTools bigwigAverage).
####      Replicates are defined by the "condition" column of the sample sheet: all samples with the same condition are averaged.
####
#### Usage:
####   06_make_bigwigs.sh -s samples.tsv -b merged_bam_dir -o outdir [-l blacklist.bed | -l none] [-w binSize] [-t threads] [-O]
####
####   -s  sample sheet (sample, condition, r1, r2, [unassigned_fraction])
####   -b  folder with <sample>_SYNmerged.bam from step 04
####   -l  blacklist BED (regions excluded from the tracks, eg. repetitive regions, must use the construct's sequence name and coordinates)
####       (not given: asked for, press Enter for none; "-l none": no blacklist, no question)
####   -o  output folder for the bigWigs
####   -w  bin size in bp                           (default 5, as used for the figures)
####   -t  threads                                  (default 4)
####   -O  overwrite existing per-sample bigWigs    (default: reuse them)
####   Any of -s/-b/-o that is not given is asked for interactively.
####
#### Inputs:
####   <merged_bam_dir>/<sample>_SYNmerged.bam      from step 04 (indexed here if no .bai exists)
####
#### Outputs (in the output directory, -o):
####   <sample>.bw                    one per sample
####   <condition>_mean.bw            mean of all samples of that condition
####   make_bigwigs_<date>.log        everything printed to the terminal during the run
####   SynSNPsplit_05_report_<date>.txt    everything printed to the terminal during the run
####
#### Note: CPM is computed on locus-only BAMs, so the tracks compare merged signal profile shape between samples, not absolute level.
####
#### Requires: samtools, deepTools >= 3.5.2 (bamCoverage, bigwigAverage), bash 4+ - lib/sample_sheet.sh must be in a lib/ folder next to this script.
####################################################################################################################################################################


#### 0. Settings and command-line options

# 0.1 Stop on the first error, on unset variables and on failures inside pipes
set -euo pipefail

# 0.2 Load read_sample_sheet() from lib/sample_sheet.sh (shared with step 04)
source "$(dirname "$0")/lib/sample_sheet.sh"

# 0.3 Defaults (inputs empty = not given yet; changed with -w / -t / -O)
SHEET=""; BAM_DIR=""; BLACKLIST=""; OUTDIR=""
BIN_SIZE=5; THREADS=4; OVERWRITE=0

# 0.4 Help text (-h): prints the header comment block above
usage() { awk 'NR > 1 && !/^#/ { exit } NR > 1' "$0" | sed 's/^#\{1,\} \{0,1\}//'; exit 1; }

# 0.5 Read the command-line flags (-s, -b, -l and -o are asked for below)
while getopts "s:b:l:o:w:t:Oh" opt; do
  case "$opt" in
    s) SHEET="$OPTARG" ;;
    b) BAM_DIR="$OPTARG" ;;
    l) BLACKLIST="$OPTARG" ;;
    o) OUTDIR="$OPTARG" ;;
    w) BIN_SIZE="$OPTARG" ;;
    t) THREADS="$OPTARG" ;;
    O) OVERWRITE=1 ;;
    *) usage ;;
  esac
done

# 0.6 Ask for any of -s / -b / -o that were not given
[ -n "$SHEET" ]   || read -rp "Enter path to the sample sheet (samples.tsv): " SHEET || true
[ -n "$BAM_DIR" ] || read -rp "Enter path to the folder with the merged BAMs from step 04: " BAM_DIR || true
[ -n "$OUTDIR" ]  || read -rp "Enter output folder for the bigWigs: " OUTDIR || true
[ -n "$SHEET" ] && [ -n "$BAM_DIR" ] && [ -n "$OUTDIR" ] || usage


#### 1. Setup: blacklist choice, checks, log and sample list

# 1.1 Blacklist: ask if -l was not given (press Enter = no blacklist); "-l none" = no blacklist, without asking
if [ -z "$BLACKLIST" ]; then
  read -rp "Enter path to blacklist BED or press Enter to run without a blacklist: " BLACKLIST || true
fi
if [ "$BLACKLIST" = "none" ]; then BLACKLIST=""; fi

# 1.2 Check the inputs and the tools before starting (the blacklist only if one was given)
[ -f "$SHEET" ]     || { echo "ERROR: sample sheet not found: $SHEET" >&2; exit 1; }
[ -d "$BAM_DIR" ]   || { echo "ERROR: not a directory: $BAM_DIR" >&2; exit 1; }
[ -z "$BLACKLIST" ] || [ -f "$BLACKLIST" ] || { echo "ERROR: blacklist file not found: $BLACKLIST" >&2; exit 1; }
for tool in samtools bamCoverage bigwigAverage; do
  command -v "$tool" >/dev/null || { echo "ERROR: '$tool' not found on PATH (deepTools >= 3.5.2 needed)" >&2; exit 1; }
done

# 1.3 bamCoverage option for the blacklist (empty if no blacklist)
BL_ARGS=()
if [ -n "$BLACKLIST" ]; then BL_ARGS=(--blackListFileName "$BLACKLIST"); fi

# 1.4 Create the output folder and copy everything printed from here on into a dated report
mkdir -p "$OUTDIR"
LOG_FILE="${OUTDIR}/SynSNPsplit_05_report_$(date +%Y%m%d_%H%M%S).txt"
exec > >(tee -a "$LOG_FILE") 2>&1

# 1.5 Read the sample sheet (one line per sample: sample, condition, fraction; "-" = empty field)
SAMPLES="$(read_sample_sheet "$SHEET")"
[ -n "$SAMPLES" ] || { echo "ERROR: no samples in $SHEET"; exit 1; }

# 1.6 Write the run settings to the report
echo "=================================================="
echo "05_make_bigwigs.sh run started: $(date)"
echo "Sample sheet: ${SHEET}"
echo "BAM dir:      ${BAM_DIR}"
echo "Blacklist:    ${BLACKLIST:-none}"
echo "Output dir:   ${OUTDIR}"
echo "Bin size:     ${BIN_SIZE}"
echo "Threads:      ${THREADS}"
echo "deepTools:    $(bamCoverage --version 2>&1)"
echo "=================================================="


#### 2. One bigWig per sample (bamCoverage)

# 2.1 Lists used to group the bigWigs by condition for section 3
declare -A COND_BWS     # condition -> space-separated list of bigWigs
COND_ORDER=()           # conditions in the order they appear in the sample sheet

while IFS=$'\t' read -r SAMPLE CONDITION FRACTION; do
  # 2.2 Every sample needs a condition (it decides which replicates are averaged)
  if [ "$CONDITION" = "-" ]; then
    echo "ERROR: ${SAMPLE} has no condition in the sample sheet"; exit 1
  fi

  # 2.3 Input (step 04) and output file names; stop if the merged BAM is missing
  BAM="${BAM_DIR}/${SAMPLE}_SYNmerged.bam"
  BW="${OUTDIR}/${SAMPLE}.bw"
  [ -f "$BAM" ] || { echo "ERROR: ${SAMPLE}: missing $BAM (did step 04 finish?)"; exit 1; }

  # 2.4 Reuse an existing bigWig (unless -O); otherwise index the BAM if needed and run bamCoverage (CPM normalisation, blacklist regions removed if a blacklist was given, reads extended to the fragment length)
  if [ -f "$BW" ] && [ "$OVERWRITE" = 0 ]; then
    echo ">>> ${SAMPLE}: using existing $(basename "$BW") (use -O to overwrite)"
  else
    echo ">>> ${SAMPLE} (${CONDITION}): bamCoverage (CPM, blacklist: ${BLACKLIST:-none}, extended reads, bin ${BIN_SIZE})"
    [ -f "${BAM}.bai" ] || samtools index "$BAM"
    bamCoverage \
      -b "$BAM" \
      -o "$BW" \
      --normalizeUsing CPM \
      ${BL_ARGS[@]+"${BL_ARGS[@]}"} \
      --binSize "$BIN_SIZE" \
      --extendReads \
      -p "$THREADS"
  fi

  # 2.5 Add the bigWig to the list of its condition
  if [ -z "${COND_BWS[$CONDITION]:-}" ]; then COND_ORDER+=("$CONDITION"); fi
  COND_BWS["$CONDITION"]="${COND_BWS[$CONDITION]:-} $BW"
done <<< "$SAMPLES"


#### 3. One mean bigWig per condition (bigwigAverage)
echo "=================================================="
echo ">>> Mean tracks per condition"
echo "=================================================="
for CONDITION in "${COND_ORDER[@]}"; do

  # 3.1 The bigWigs of this condition and the name of the mean track
  read -r -a BWS <<< "${COND_BWS[$CONDITION]}"
  MEAN_BW="${OUTDIR}/${CONDITION}_mean.bw"
  echo ">>> ${CONDITION}: averaging ${#BWS[@]} replicate(s): $(for b in "${BWS[@]}"; do printf '%s ' "$(basename "$b")"; done)"
  [ "${#BWS[@]}" -gt 1 ] || echo "    NOTE: only one replicate - the mean track equals that sample"

  # 3.2 Average the replicates
  bigwigAverage -b "${BWS[@]}" -o "$MEAN_BW" --binSize "$BIN_SIZE" -p "$THREADS"
  echo "    Done: ${MEAN_BW}"
done

#### 4. Print the end of the run to the terminal (and the log)
echo ""
echo "Run finished: $(date)"
echo "Log written to: ${LOG_FILE}"