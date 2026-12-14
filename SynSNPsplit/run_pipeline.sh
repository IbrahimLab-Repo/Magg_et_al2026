#!/usr/bin/env bash
#
####################################################################################################################################################################
#### SynSNPsplit - RUN ALL STEPS
#### run_pipeline.sh
#### Written by Sílvia Carvalho (step 01-03, revised step 04-05) and Daniel Ibrahim (step 04-05).
####
#### SCRIPT AIM:
#### Runs all or selected steps of the SynSNPsplit pipeline (01-05) in one go, with all paths and settings taken from one config file:
####   1  simulate reads + call variants + format VCF (01b) -> PROJECT_DIR/variants/
####   2  N-masked genome + Bowtie2 index                   -> PROJECT_DIR/SNPsplit/
####   3  map + MAPQ filter + SNPsplit + per-allele bigWigs -> PROJECT_DIR/SNPsplit/<sample>/
####   4  genome1 + fraction of unassigned reads            -> PROJECT_DIR/merged/
####   5  bigWigs + mean per condition                      -> PROJECT_DIR/bigwig/
####
#### Nothing is asked interactively: every input comes from the config file. The run stops at the first step that fails.
#### Each step can also be run on its own, including interactively on bash, with the individual scripts in scripts/.
####
#### Usage:
####   ./run_pipeline.sh -c pipeline.conf [--steps 1-5] [--overwrite]
####
####   -c, --config     configuration file (see config/pipeline.example.conf)
####   -s, --steps      steps to run: "1-5" (default), "3-5", "5", "1,2", "4-"
####   -O, --overwrite  redo samples whose results already exist (steps 03-05);
####                    without it, finished samples are skipped
####
#### Outputs (besides those of each step):
####   PROJECT_DIR/run_info/<date_time>/   copy of the config and sample sheet, and the steps run (command.txt)
####
#### Requires: the scripts in scripts/ (with lib/) next to this file, and the tools each step needs (see README).
####################################################################################################################################################################

#### 0. Settings and command-line options

# 0.1 Stop on the first error, on unset variables and on failures inside pipes
set -euo pipefail

# 0.2 Location of the step scripts and defaults
HERE="$(cd "$(dirname "$0")" && pwd)"
S="$HERE/scripts"
CONFIG=""; STEPS="1-5"; OVERWRITE=0

# 0.3 Help text (-h): prints the header comment block above
usage() { awk 'NR > 1 && !/^#/ { exit } NR > 1' "$0" | sed 's/^#\{1,\} \{0,1\}//'; exit 1; }

# 0.4 Read the command-line options
while [ $# -gt 0 ]; do
  case "$1" in
    -c|--config)    CONFIG="$2"; shift 2 ;;
    -s|--steps)     STEPS="$2"; shift 2 ;;
    -O|--overwrite) OVERWRITE=1; shift ;;
    -h|--help)      usage ;;
    *) echo "Unknown option: $1" >&2; usage ;;
  esac
done
[ -n "$CONFIG" ] || usage
[ -f "$CONFIG" ] || { echo "ERROR: config not found: $CONFIG" >&2; exit 1; }

#### 1. Setup: config, steps to run, checks and run record

# 1.1 Defaults, then the values from the config file (BLACKLIST empty = no blacklist)
THREADS=8; SIM_READ_PAIRS=1000000; SIM_SEED=42; MAPQ=25
DEFAULT_FRACTION=0.5; SUBSAMPLE_SEED=42; BIN_SIZE=5; BLACKLIST=""
# shellcheck disable=SC1090
source "$CONFIG"
: "${PROJECT_DIR:?PROJECT_DIR not set in config}"

# 1.2 Which steps to run (--steps): RUN holds the list of steps, e.g. " 3 4 5 "
RUN=" "
IFS=',' read -r -a PARTS <<< "$STEPS"
for p in "${PARTS[@]}"; do
  if [[ "$p" =~ ^([1-5])-([1-5])?$ ]]; then
    a="${BASH_REMATCH[1]}"; b="${BASH_REMATCH[2]:-5}"
    for ((i = a; i <= b; i++)); do RUN="$RUN$i "; done
  elif [[ "$p" =~ ^[1-5]$ ]]; then
    RUN="$RUN$p "
  else
    echo "ERROR: invalid --steps '$STEPS' (use e.g. 1-5, 3-5, 5, 1,2)" >&2; exit 1
  fi
done
want() { [[ "$RUN" == *" $1 "* ]]; }

# 1.3 Stop if a setting needed by the chosen steps is missing from the config
need() { for v in "$@"; do [ -n "${!v:-}" ] || { echo "ERROR: $v not set in config" >&2; exit 1; }; done; }
want 1 && need ENDOGENOUS_FA SYNTHETIC_FA
want 2 && need SYNTHETIC_FA
{ want 3 || want 4 || want 5; } && need SAMPLES
BL="${BLACKLIST:-none}"     # empty BLACKLIST = "none": steps 03 and 05 run without a blacklist and do not ask

# 1.4 Output folders
VAR_DIR="$PROJECT_DIR/variants"
SNP_DIR="$PROJECT_DIR/SNPsplit"
MERGE_DIR="$PROJECT_DIR/merged"
BW_DIR="$PROJECT_DIR/bigwig"

# 1.5 Keep a copy of the config and sample sheet with every run
RUN_INFO="$PROJECT_DIR/run_info/$(date +%Y%m%d_%H%M%S)"
mkdir -p "$RUN_INFO"
cp "$CONFIG" "$RUN_INFO/"
[ -n "${SAMPLES:-}" ] && [ -f "$SAMPLES" ] && cp "$SAMPLES" "$RUN_INFO/"
echo "steps: $STEPS   overwrite: $OVERWRITE" > "$RUN_INFO/command.txt"

# 1.6 Step banner and the overwrite option in the form each script expects (R: yes/no, bash: -O)
step() { echo ""; echo "################  STEP $1: $2  ################"; }
OVR_R="no"; OVR_SH=()
if [ "$OVERWRITE" = 1 ]; then OVR_R="yes"; OVR_SH=(-O); fi

#### 2. Run the steps

# 2.1 Step 01 (+ 01b)
if want 1; then
  step 1 "simulate reads + call variants + format VCF (01b)"
  "$S/01_simulate_reads_call_and_format_variants.sh" -s "$ENDOGENOUS_FA" -a "$SYNTHETIC_FA" \
    -o "$VAR_DIR" -t "$THREADS" -n "$SIM_READ_PAIRS" -S "$SIM_SEED"
fi

# 2.2 Step 02
if want 2; then
  step 2 "N-masked genome + Bowtie2 index"
  Rscript "$S/02_prepare_nmasked_genome.R" --outdir "$PROJECT_DIR" \
    --vcf "$VAR_DIR/variants_modified.vcf" --reference_dir "$(dirname "$SYNTHETIC_FA")" \
    --threads "$THREADS"
fi

# 2.3 Step 03
if want 3; then
  step 3 "map + MAPQ filter + SNPsplit + per-allele bigWigs"
  Rscript "$S/03_align_and_snpsplit.R" --snpsplit_dir "$SNP_DIR" --samples "$SAMPLES" \
    --threads "$THREADS" --mapq "$MAPQ" --binsize "$BIN_SIZE" --blacklist "$BL" --overwrite "$OVR_R"
fi

# 2.4 Step 04
if want 4; then
  step 4 "genome1 + fraction of unassigned reads"
  "$S/04_merge_synthetic_allele.sh" -d "$SNP_DIR" -s "$SAMPLES" -o "$MERGE_DIR" \
    -f "$DEFAULT_FRACTION" -S "$SUBSAMPLE_SEED" -t "$THREADS" ${OVR_SH[@]+"${OVR_SH[@]}"}
fi

# 2.5 Step 05
if want 5; then
  step 5 "bigWigs + mean per condition"
  "$S/05_make_bigwigs.sh" -s "$SAMPLES" -b "$MERGE_DIR" -l "$BL" -o "$BW_DIR" \
    -w "$BIN_SIZE" -t "$THREADS" ${OVR_SH[@]+"${OVR_SH[@]}"}
fi

#### 3. Print the end of the run
echo ""
echo "Finished steps: $STEPS   (run record: $RUN_INFO)"