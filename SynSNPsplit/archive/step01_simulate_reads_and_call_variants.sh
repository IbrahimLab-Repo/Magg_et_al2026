#!/bin/bash
#
####################################################################################################################################################################
#### SynSNPsplit - STEP 1
#### Version 1
#### Author: Sílvia Carvalho
#### Date: 20260128
####
#### SCRIPT AIM:
#### Simulates error-free paired-end reads with wgsim from one locus FASTA (e.g. the endogenous C57BL/6 Ihh locus, or an in silico modified version of it), 
#### aligns them with BWA-MEM to a second locus FASTA (e.g. the synthetic Ihh construct), which must be the same FASTA loaded as reference in IGV, 
#### and calls the differences between the two alleles with bcftools.
#### The variants (SNPs and indels) are then written to a VCF file, which is the input for SynSNPsplit - STEP 2.
####
#### Note: variant positions refer to the alignment FASTA. The same FASTA must be used as the reference in IGV and in SynSNPsplit - STEP 3.
####
#### Inputs (all asked interactively):
####   FASTA for simulation (endogenous / in silico sequence)
####   FASTA for alignment + variant calling (synthetic sequence)
####   output directory (created if it does not exist)
####
#### Settings: 1,000,000 read pairs of 150 bp, no sequencing errors, mutations or indels (wgsim -e 0 -r 0 -R 0 -X 0),
####           8 threads for bwa / samtools; no fixed random seed.
####
#### Output, inside the output directory:
####   simulated_R1.fastq, simulated_R2.fastq        simulated reads
####   simulated.sorted.bam(.bai)                    alignment to the alignment FASTA
####   variants.vcf.gz(.csi), variants.vcf           variant calls (compressed + uncompressed)
####   pipeline_report.txt                           inputs, BAM stats, SNP and indel counts
####
#### Usage:
####   bash step01_simulate_reads_and_call_variants.sh
####
#### Requires: wgsim, bwa, samtools, bcftools
####################################################################################################################################################################


# Stop at the first command that fails
set -e


#### 1. Setup: ask for the inputs 

# 1.1 Input FASTAs and output directory
echo "Enter FASTA for simulation (endogenous / in silico sequence):"
read REF_SIM

echo "Enter FASTA for alignment + variant calling (synthetic sequence):"
read REF_ALIGN

echo "Enter output directory:"
read OUTDIR

mkdir -p "$OUTDIR"

# 1.2 Output file names
READ1="$OUTDIR/simulated_R1.fastq"
READ2="$OUTDIR/simulated_R2.fastq"
BAM="$OUTDIR/simulated.sorted.bam"
VCF="$OUTDIR/variants.vcf.gz"
REPORT="$OUTDIR/pipeline_report.txt"

# 1.3 Start the report with the date and inputs
{
echo "=== Simulation / Variant Calling Report ==="
echo "Date: $(date)"
echo ""
echo "Simulation reference: $REF_SIM"
echo "Alignment / IGV reference: $REF_ALIGN"
echo "Output directory: $OUTDIR"
echo ""
} > "$REPORT"


#### 2. Simulate reads 
# 2.1 Error-free 150 bp paired-end reads from the simulation FASTA (-e 0 -r 0 -R 0 -X 0: no sequencing errors, mutations or indels; 1,000,000 pairs)

wgsim -e 0 -r 0 -R 0 -X 0 \
  -d 150 -N 1000000 -1 150 -2 150 \
  "$REF_SIM" "$READ1" "$READ2"

echo "Simulated reads saved to: $READ1 , $READ2" >> "$REPORT"


#### 3. Align the reads to the alignment FASTA

# 3.1 Index the alignment FASTA (bwa + samtools)
bwa index "$REF_ALIGN"
samtools faidx "$REF_ALIGN"

# 3.2 Align with BWA-MEM and sort the alignment
bwa mem -t 8 "$REF_ALIGN" "$READ1" "$READ2" \
  | samtools sort -@ 8 -o "$BAM"

# 3.3 Index the BAM
samtools index "$BAM"

# 3.4 Write mapping statistics to the report
echo "" >> "$REPORT"
echo "=== BAM Stats ===" >> "$REPORT"
samtools flagstat "$BAM" >> "$REPORT"


#### 4. Call variants 

# 4.1 Call SNPs and indels against the alignment FASTA (bcftools)
bcftools mpileup -Ou -f "$REF_ALIGN" "$BAM" \
  | bcftools call -mv -Ou \
  | bcftools view -Oz -o "$VCF"

# 4.2 Index the VCF and write an uncompressed copy (for IGV and step 02)
bcftools index "$VCF"

# Unzip VCF for IGV
zcat "$VCF" > "${VCF%.vcf.gz}.vcf"
echo "Uncompressed VCF saved to ${VCF%.vcf.gz}.vcf"


#### 5. Count variants and report

# 5.1 Count SNPs and indels
SNP_COUNT=$(bcftools view -v snps "$VCF" | grep -vc '^#')
INDEL_COUNT=$(bcftools view -v indels "$VCF" | grep -vc '^#')

# 5.2 Write the counts to the report
echo "" >> "$REPORT"
echo "=== Variant Summary ===" >> "$REPORT"
echo "SNPs: $SNP_COUNT" >> "$REPORT"
echo "Indels: $INDEL_COUNT" >> "$REPORT"

# 5.3 Print the summary to the terminal as well
echo ""
echo "Variant summary:"
echo "SNPs: $SNP_COUNT"
echo "Indels: $INDEL_COUNT"
echo ""
echo "Pipeline finished successfully. Full report saved to $REPORT"