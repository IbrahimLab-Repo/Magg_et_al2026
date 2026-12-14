#!/usr/bin/env bash
#
####################################################################################################################################################################
#### SynSNPsplit - STEP 01 (+01b)
#### 01_simulate_reads_call_and_format_variants.sh
#### Script based on step01_simulate_reads_and_call_variants (v1) and step02_vcf_modifier (v6) by Sílvia Carvalho (originals kept in archive/).
####
#### SCRIPT AIM:
#### Simulates error-free paired-end reads with wgsim from one locus FASTA (e.g. the endogenous C57BL/6 Ihh locus, or an in silico modified version of it),
#### aligns them with BWA-MEM to a second locus FASTA - alignment FASTA (e.g. the synthetic Ihh construct),
#### and calls the differences between the two alleles with bcftools.
#### The variants (SNPs and indels) are written to a VCF file,
#### which is then formatted for SNPsplit by step 01b (lib/format_vcf_for_snpsplit.R, run automatically), producing variants_modified.vcf, the input for step 02.
####
#### Note: variant positions refer to the alignment FASTA. The same FASTA must be used as the reference in IGV and in step 02.
####
#### Outputs (in the output directory, -o):
####   simulated_R1.fastq, simulated_R2.fastq        simulated paired-end reads (wgsim)
####   simulated.sorted.bam (+ .bai)                 simulated reads aligned to the alignment FASTA
####   variants.vcf.gz (+ .csi)                      SNPs and indels called by bcftools (compressed, indexed)
####   variants.vcf                                  uncompressed copy of the same VCF (for IGV)
####   variants_modified.vcf                         SNPsplit-ready VCF (step 01b), the input for step 02
####   SynSNPsplit_01_report.txt               report: inputs, tool versions, mapping stats, SNP/indel counts
####
#### Also written next to the alignment FASTA (-a), not in -o:
####   .amb .ann .bwt .pac .sa (bwa index) and .fai (samtools faidx)
####
#### Usage:
####   01_simulate_reads_call_and_format_variants.sh -s simulation.fa -a alignment.fa -o outdir [-t threads] [-n read_pairs] [-S seed]    
####
####   -s  FASTA to simulate the reads from (endogenous / in silico sequence)
####   -a  FASTA to align to and call variants against (synthetic sequence) - must be the same FASTA used in step 02 and loaded as reference in IGV
####   -o  output directory
####   -t  threads for bwa / samtools           (default 8)
####   -n  number of read pairs to simulate     (default 1000000)
####   -S  wgsim random seed                    (default 42)
####
#### Any of -s/-a/-o that is not given is asked for interactively.
####
####
#### Requires: wgsim, bwa, samtools, bcftools, R (Rscript) - lib/format_vcf_for_snpsplit.R must be in the lib/ folder next to this script.
####################################################################################################################################################################


#### 0. Settings and command-line options 

# 0.1 Stop on the first error, on unset variables and on failures inside pipes
set -euo pipefail

# 0.2 Defaults (inputs empty = not given yet; changed with -t / -n / -S)
REF_SIM=""; REF_ALIGN=""; OUTDIR=""
THREADS=8; N_PAIRS=1000000; SEED=42

# 0.3 Help text (-h): prints the header comment block above
usage() { awk 'NR > 1 && !/^#/ { exit } NR > 1' "$0" | sed 's/^#\{1,\} \{0,1\}//'; exit 1; }

# 0.4 Read the command-line flags
while getopts "s:a:o:t:n:S:h" opt; do
  case "$opt" in
    s) REF_SIM="$OPTARG" ;;
    a) REF_ALIGN="$OPTARG" ;;
    o) OUTDIR="$OPTARG" ;;
    t) THREADS="$OPTARG" ;;
    n) N_PAIRS="$OPTARG" ;;
    S) SEED="$OPTARG" ;;
    *) usage ;;
  esac
done

#### 1. Setup: inputs, checks, output files and report 

# 1.1 Ask for any of -s / -a / -o that were not given
[ -n "$REF_SIM" ]   || read -rp "Enter path to FASTA for reads simulation (endogenous / in silico): " REF_SIM
[ -n "$REF_ALIGN" ] || read -rp "Enter path to FASTA for alignment + variant calling (synthetic): " REF_ALIGN
[ -n "$OUTDIR" ]    || read -rp "Enter output directory: " OUTDIR

# 1.2 Location of the step 01b script: lib/ folder next to this script
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FORMAT_SCRIPT="$SCRIPT_DIR/lib/format_vcf_for_snpsplit.R"

# 1.3 Check the FASTAs, the tools and the step 01b script before starting
for f in "$REF_SIM" "$REF_ALIGN"; do
  [ -f "$f" ] || { echo "ERROR: FASTA not found: $f" >&2; exit 1; }
done
for tool in wgsim bwa samtools bcftools Rscript; do
  command -v "$tool" >/dev/null || { echo "ERROR: '$tool' not found on PATH" >&2; exit 1; }
done
[ -f "$FORMAT_SCRIPT" ] || { echo "ERROR: step 01b script not found: $FORMAT_SCRIPT" >&2; exit 1; }

# 1.4 Output folder and file names
mkdir -p "$OUTDIR"

READ1="$OUTDIR/simulated_R1.fastq"
READ2="$OUTDIR/simulated_R2.fastq"
BAM="$OUTDIR/simulated.sorted.bam"
VCF="$OUTDIR/variants.vcf.gz"
MOD_VCF="$OUTDIR/variants_modified.vcf"
REPORT="$OUTDIR/SynSNPsplit_01_report.txt"

# 1.5 Start the report: date, inputs, settings and tool versions
{
  echo "=== SynSNPsplit - Step 01: Simulation / Variant Calling Report ==="
  echo "Date: $(date)"
  echo ""
  echo "Simulation reference: $REF_SIM"
  echo "Alignment / IGV reference: $REF_ALIGN"
  echo "Output directory: $OUTDIR"
  echo "Read pairs: $N_PAIRS   wgsim seed: $SEED"
  echo ""
  echo "=== Tool versions ==="
  echo "wgsim:    $({ wgsim 2>&1 || true; } | grep -i '^version' || echo unknown)"
  echo "bwa:      $({ bwa 2>&1 || true; } | grep -i '^version' || echo unknown)"
  echo "samtools: $(samtools --version | head -1)"
  echo "bcftools: $(bcftools --version | head -1)"
  echo "R:        $(Rscript --version 2>&1 | head -1)"
} > "$REPORT"

#### 2. Simulate reads (wgsim) 

# 2.1 Error-free 150 bp paired-end reads from the simulation FASTA (-e 0 -r 0 -R 0 -X 0: no sequencing errors, mutations or indels; -S: fixed seed)
wgsim -e 0 -r 0 -R 0 -X 0 -S "$SEED" \
  -d 150 -N "$N_PAIRS" -1 150 -2 150 \
  "$REF_SIM" "$READ1" "$READ2"
echo "Simulated reads saved to: $READ1 , $READ2" >> "$REPORT"

#### 3. Align the reads to the alignment FASTA (BWA-MEM) 

# 3.1 Index the alignment FASTA (bwa + samtools)
bwa index "$REF_ALIGN"
samtools faidx "$REF_ALIGN"

# 3.2 Align the simulated reads and sort the alignment
bwa mem -t "$THREADS" "$REF_ALIGN" "$READ1" "$READ2" \
  | samtools sort -@ "$THREADS" -o "$BAM"

# 3.3 Index the BAM and write mapping statistics to the report
samtools index "$BAM"
{ echo ""; echo "=== BAM Stats ==="; samtools flagstat "$BAM"; } >> "$REPORT"


#### 4. Call variants (bcftools) 

# 4.1 Call SNPs and indels (positions are relative to the alignment FASTA)
bcftools mpileup -Ou -f "$REF_ALIGN" "$BAM" \
  | bcftools call -mv -Ou \
  | bcftools view -Oz -o "$VCF"

# 4.2 Index the VCF and write an uncompressed copy (for IGV and step 01b)
bcftools index "$VCF"
zcat "$VCF" > "${VCF%.vcf.gz}.vcf"
echo "Uncompressed VCF saved to ${VCF%.vcf.gz}.vcf"

# 4.3 Count SNPs and indels and write them to the report
SNP_COUNT=$(bcftools view -H -v snps "$VCF" | wc -l)
INDEL_COUNT=$(bcftools view -H -v indels "$VCF" | wc -l)
{ echo ""; echo "=== Variant Summary ==="; echo "SNPs: $SNP_COUNT"; echo "Indels: $INDEL_COUNT"; } >> "$REPORT"

#### 5. Format the VCF for SNPsplit (= step 01b, run automatically)

# 5.1 Add the FI field (= 1) and write variants_modified.vcf
Rscript "$FORMAT_SCRIPT" --vcf "${VCF%.vcf.gz}.vcf" --out "$MOD_VCF"
{ echo ""; echo "=== SNPsplit VCF (step 01b) ==="; echo "SNPsplit-ready VCF: $MOD_VCF"; } >> "$REPORT"

#### 6. Print the summary to the terminal
echo ""
echo "Variant summary:"
echo "SNPs: $SNP_COUNT"
echo "Indels: $INDEL_COUNT"
echo "SNPsplit-ready VCF: $MOD_VCF"
echo ""
echo "Steps 01 (+ 01b) finished. Report: $REPORT"