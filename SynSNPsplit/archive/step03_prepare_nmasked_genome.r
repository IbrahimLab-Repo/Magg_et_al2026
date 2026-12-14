#!/usr/bin/env Rscript
#
###################################################################################################
###################################################################################################
#### SynSNPsplit - STEP 3 - Prepare N-masked genome
#### step03_prepare_N_masked_genome.r (prepare_N_masked_genome_v2.r)
#### Version 2
#### Date: 20250707
#### Author: Sílvia Carvalho
####
#### SCRIPT AIM:
#### Builds the N-masked synthetic-locus reference used for allele-specific mapping, and its Bowtie2 index:
####   1. SNPsplit_genome_preparation replaces every SNP position from the step-02 VCF with 'N' in the reference FASTA 
####      and writes the SNP annotation file that SNPsplit needs in step 04
####   2. bowtie2-build indexes the N-masked FASTA
####
#### Note: the reference genome folder must contain the same synthetic construct FASTA used as the alignment FASTA in step 01, so that the VCF positions match. 
####       The strain name "query_vs_reference.sorted.bam" must match the VCF sample name set in step 02.
####
#### Inputs (all asked interactively):
####   base folder (a 'SNPsplit' folder is created inside it)
####   VCF file from SynSNPsplit step 02 (variants_modified.vcf)
####   reference genome FOLDER containing the synthetic construct FASTA (.fa)
####
#### Output, inside <base folder>/SNPsplit/:
####   query_vs_reference.sorted.bam_N-masked/                    N-masked FASTA
####   query_vs_reference.sorted.bam_N-masked/index/              Bowtie2 index (Nmasked_index.*)
####   all_SNPs_query_vs_reference.sorted.bam_<build>.txt.gz      SNP file for step 04
####   query_vs_reference.sorted.bam_SNP_filtering_report.txt     SNPsplit report
####   query_vs_reference.sorted.bam_genome_preparation_report.txt SNPsplit report
####   snpsplit_step2_log.txt                                     log of this script
####
#### Usage:
####   Rscript step03_prepare_N_masked_genome.r
####
#### Requires: SNPsplit (SNPsplit_genome_preparation), bowtie2 (bowtie2-build), samtools, R (Rscript)
####
#### Known issues (fixed in 03_prepare_nmasked_genome.R): use full paths (relative paths break after the
#### script moves into the SNPsplit folder); if the reference folder has several .fa files, the first one
#### is used; failed commands are not detected.
###################################################################################################
###################################################################################################


#### 1. Setup: ask for the inputs 

# 1.1 Base folder, VCF and reference genome folder
cat("Enter base folder path to create 'SNPsplit' folder: ")
base_folder <- trimws(readLines("stdin", n = 1))

cat("Enter path to VCF file (e.g. variants_modified.vcf): ")
vcf_file <- trimws(readLines("stdin", n = 1))

cat("Enter path to reference genome FOLDER (with a single .fa file): ")
reference_genome_folder <- trimws(readLines("stdin", n = 1))

# 1.2 Create the SNPsplit folder and work inside it
snp_folder <- file.path(base_folder, "SNPsplit")
dir.create(snp_folder, showWarnings = FALSE, recursive = TRUE)
setwd(snp_folder)

# 1.3 Strain name used by SNPsplit (must match the VCF sample name from step 02)
bam_file <- "query_vs_reference.sorted.bam"

# 1.4 Find the reference FASTA in the reference folder
fa_files <- list.files(reference_genome_folder, pattern = "\\.fa$", full.names = TRUE)
if (length(fa_files) == 0) {
  stop("No .fa file found in the reference genome folder.")
}
fa_file <- fa_files[1]  # Take the first one (or adjust logic if needed)

# 1.5 Index the reference FASTA (samtools faidx) if no .fai exists
fai_file <- paste0(fa_file, ".fai")
if (!file.exists(fai_file)) {
  cat("Reference index (.fai) not found. Running samtools faidx...\n")
  system(paste("samtools faidx", shQuote(fa_file)))
} else {
  cat("Reference index (.fai) found.\n")
}

# 1.6 Create the log report with the inputs
logfile <- file("SynSNPsplit_03_report.txt", "wt")
writeLines(c(
  "=== SynSNPsplit - Step 03: N-masked Genome Preparation Report ===",
  paste("VCF file:", vcf_file),
  paste("Reference genome folder:", reference_genome_folder),
  paste("Reference genome file:", fa_file),
  paste("BAM file:", bam_file),
  paste("Working directory:", snp_folder),
  "----------------------------------------"
), logfile)


#### 2. N-mask the reference at all SNP positions 

# 2.1 Run SNPsplit_genome_preparation
cat("Running SNPsplit_genome_preparation...\n")
cmd_preparation <- paste(
  "SNPsplit_genome_preparation",
  "--vcf_file", shQuote(vcf_file),
  "--reference_genome", shQuote(reference_genome_folder),
  "--strain", shQuote(bam_file)
)

writeLines(paste("Running:", cmd_preparation), logfile)
system(cmd_preparation)

#### 3. Bowtie2 index of the N-masked FASTA

# 3.1 Find the N-masked FASTA written by SNPsplit
masked_dir <- file.path(snp_folder, paste0(basename(bam_file), "_N-masked"))
masked_fa_files <- list.files(path = masked_dir, pattern = "\\.N-masked\\.fa$", full.names = TRUE)

if (length(masked_fa_files) == 0) {
  stop("No N-masked .fa file found in the expected folder. Please check if SNPsplit_genome_preparation ran correctly.")
}

masked_fa <- masked_fa_files[1]  # Just take the first one (or improve selection logic)

# 3.2 Create the index folder
index_dir <- file.path(masked_dir, "index")

if (!dir.exists(index_dir)) {
  dir.create(index_dir, showWarnings = FALSE, recursive = TRUE)
}

# 3.3 Build the Bowtie2 index (bowtie2-build)
cat("Building Bowtie2 index for N-masked genome...\n")
cmd_bowtie2 <- paste(
  "bowtie2-build", shQuote(masked_fa),
  file.path(index_dir, "Nmasked_index")
)
writeLines(paste("Running:", cmd_bowtie2), logfile)
system(cmd_bowtie2)

# 3.4 Close the log
cat("SynSNPsplit step 03 complete. N-masked genome prepared and indexed.\n")
writeLines("SynSNPsplit step 03completed successfully.", logfile)
close(logfile)