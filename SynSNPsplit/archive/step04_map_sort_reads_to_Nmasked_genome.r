#!/usr/bin/env Rscript
#
####################################################################################################################################################################
#### SynSNPsplit - STEP 4 - Map, Flag and Sort Reads
#### step04_map_sort_reads_to_Nmasked_genome.r (map_ChIPseq_reads_to_Nmasked_genome.r)
#### Date: 20250708
#### Author: Sílvia Carvalho
####
#### SCRIPT AIM:
#### For each -seq sample (paired-end or single-end):
####   1. maps the reads to the N-masked genome from step 03 (Bowtie2, --end-to-end)
####   2. keeps mapped reads with MAPQ >= 25, converts to BAM, sorts and indexes them (samtools)
####   3. assigns reads to genome 1 (synthetic), genome 2 (endogenous) or unassigned with SNPsplit,
####      then sorts and indexes the three BAMs
####   4. makes CPM-normalised BigWig files of the three BAMs (deepTools bamCoverage)
####   4. makes CPM-normalised BigWig files of the three BAMs (deepTools bamCoverage); 
####      paired-end reads are extended to the full fragment (--extendReads); 
####      regions in a blacklist BED are removed if one is given
####
#### Note: genome1 = synthetic construct (reference allele, alignment FASTA in step 01);
####       genome2 = endogenous (alternative allele, simulation FASTA in step 01).
####
#### Inputs (all asked interactively):
####   SNPsplit folder from step 03, output folder name, paired-end yes/no, FASTQ file(s),
####   base name for output files, SNP file from step 03 (all_SNPs_query_vs_reference.sorted.bam_*.txt.gz),
####   BigWig bin size (Enter = 5), blacklist BED (Enter = no blacklist; must use the construct's sequence name and coordinates)
####
#### Output, inside <SNPsplit folder>/<output folder>/:
####   <base>.sam, <base>.bam, <base>_sorted.bam(.bai)                  alignment (filtered, sorted)
####   SynSNPsplit_04_mapping_report.txt                                mapping log
####   snpsplit_flag_sort/<base>_sorted.{genome1,genome2,unassigned}_sorted.bam(.bai)
####   snpsplit_flag_sort/<base>_sorted.{genome1,genome2,unassigned}_sorted.bin<N>.bigWig
####   snpsplit_flag_sort/SynSNPsplit_04_flag_sort_report.txt          SNPsplit + BigWig log
####
#### Usage:
####   Rscript step04_map_sort_reads_to_Nmasked_genome.r
####
#### Requires: bowtie2, samtools, SNPsplit, deepTools (bamCoverage), R (Rscript)
####################################################################################################################################################################


# Utility function to validate file existence
validate_file <- function(path, label) {
  if (!file.exists(path)) {
    stop(paste("❌", label, "file not found at", path))
  }
}

#### 1. Setup: ask for the inputs 

# 1.1 SNPsplit folder from step 03
cat("Enter path to the SNPsplit folder (e.g. /path/to/SNPsplit): ")
snp_folder <- trimws(readLines("stdin", n = 1))
validate_file(snp_folder, "SNPsplit folder")
setwd(snp_folder)

# 1.2 Output folder name
cat("Enter a name for the output folder (e.g. SNPsplit_K27ac_map): ")
output_name <- trimws(readLines("stdin", n = 1))
output_dir <- file.path(snp_folder, output_name)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# 1.3 Paired-end or single-end
cat("Are your ChIP-seq reads paired-end? (yes/no): ")
paired_response <- tolower(trimws(readLines("stdin", n = 1)))
is_paired <- paired_response == "yes"

# 1.4 FASTQ input(s)
if (is_paired) {
  cat("Enter path to R1 FASTQ (.fastq.gz): ")
  r1_fastq <- trimws(readLines("stdin", n = 1))
  validate_file(r1_fastq, "R1 FASTQ")

  cat("Enter path to R2 FASTQ (.fastq.gz): ")
  r2_fastq <- trimws(readLines("stdin", n = 1))
  validate_file(r2_fastq, "R2 FASTQ")
} else {
  cat("Enter path to single-end FASTQ (.fastq.gz): ")
  se_fastq <- trimws(readLines("stdin", n = 1))
  validate_file(se_fastq, "Single-end FASTQ")
}

# 1.5 Locate the Bowtie2 index of the N-masked genome (from step 03)
bam_file <- "query_vs_reference.sorted.bam"
nmasked_folder <- file.path(snp_folder, paste0(bam_file, "_N-masked"))
index_path <- file.path(nmasked_folder, "index", "Nmasked_index")

# Validate index
if (!file.exists(paste0(index_path, ".1.bt2"))) {
  stop("Bowtie2 index not found. Please ensure indexing was completed in the correct SNPsplit folder.")
}

# 1.6 Base name for the output files
cat("Enter a base name for output files (e.g. sample_K27ac): ")
output_base <- trimws(readLines("stdin", n = 1))

# Generate output file paths
output_sam <- file.path(output_dir, paste0(output_base, ".sam"))
output_bam <- file.path(output_dir, paste0(output_base, ".bam"))
output_sorted_bam <- file.path(output_dir, paste0(output_base, "_sorted.bam"))


#### 2. Mapping to the N-masked genome 

# 2.1 Mapping log
logfile_path <- file.path(output_dir, "SynSNPsplit_04_mapping_report.txt")
logfile <- file(logfile_path, "wt")  # Use "wt" to write a fresh log per run
writeLines("\n===== STEP 04: MAPPING =====", logfile)

# 2.2 Map the reads (Bowtie2, --end-to-end)
cat("Mapping data reads to N-masked genome. This might take a couple of minutes...\n")
if (is_paired) {
  bowtie_cmd <- c(
    "-x", index_path,
    "--end-to-end",
    "-1", r1_fastq,
    "-2", r2_fastq,
    "-S", output_sam
  )
} else {
  bowtie_cmd <- c(
    "-x", index_path,
    "--end-to-end",
    "-U", se_fastq,
    "-S", output_sam
  )
}

writeLines(paste("Running: bowtie2", paste(bowtie_cmd, collapse = " ")), logfile)

# Capture both stdout and stderr
bowtie_output <- system2("bowtie2", args = bowtie_cmd, stdout = TRUE, stderr = TRUE)

# Write Bowtie2 output to log
writeLines("\n--- Bowtie2 Output ---", logfile)
writeLines(bowtie_output, logfile)

# 2.3 Keep mapped reads with MAPQ >= 25, convert SAM to BAM, sort and index
cat("Converting SAM to BAM and sorting...\n")
system2("samtools", args = c("view", "-b", "-S", "-F4", "-q25", output_sam, "-o", output_bam))
system2("samtools", args = c("sort", output_bam, "-o", output_sorted_bam))
system2("samtools", args = c("index", output_sorted_bam))

# 2.4 Count mapped reads (samtools flagstat) and write them to the log
cat("Counting mapped reads...\n")
read_stats <- system2("samtools", args = c("flagstat", output_sorted_bam), stdout = TRUE)
writeLines("\nMapping summary:", logfile)
writeLines(read_stats, logfile)

#### Step 3.7 Finalizing
close(logfile)
cat("Step complete. Reads were mapped to N-masked genome. Mapped and indexed reads stored in:\n", output_dir, "\n")


#### 3. SNPsplit: assign reads to genome1 / genome2 / unassigned - Flag and sort reads by parental origin

# 3.1 SNP file from step 03
cat("Enter path to SNPsplit SNP file , located in your SNPsplit folder(all_SNPs_query_vs_reference.sorted.bam_GRCm39.txt.gz): ")
snp_file <- trimws(readLines("stdin", n = 1))
validate_file(snp_file, "SNPsplit SNP file")

# 3.2 SNPsplit output folder and log
snpsplit_dir <- file.path(output_dir, "snpsplit_flag_sort")
dir.create(snpsplit_dir, showWarnings = FALSE)

# Define a new log file for Step 4
step4_logfile_path <- file.path(snpsplit_dir, "SynSNPsplit_04_flag_sort_report.txt")
step4_logfile <- file(step4_logfile_path, "wt")

# 3.3 Run SNPsplit (tag and sort reads by allele)
cat("Running SNPsplit...\n")
snpsplit_cmd <- paste(
  "SNPsplit",
  "--snp_file", shQuote(snp_file),
  "--output_dir", shQuote(snpsplit_dir),
  shQuote(output_sorted_bam)
)

writeLines("===== STEP 4: SNPsplit Flag & Sort =====", step4_logfile)
writeLines(paste("Running:", snpsplit_cmd), step4_logfile)

# Run and capture output
snpsplit_output <- system(snpsplit_cmd, intern = TRUE)
writeLines(snpsplit_output, step4_logfile)

# Check for output files
flagged_bams <- list.files(snpsplit_dir, pattern = "\\.bam$", full.names = TRUE)
writeLines("\nSNPsplit Output Files:", step4_logfile)
writeLines(flagged_bams, step4_logfile)

cat("SNPsplit flag and sort complete. Reads are flagged and sorted by genome. SNPsplit output saved in:\n", snpsplit_dir, "\n")


# 3.4 Sort and index the genome1 / genome2 / unassigned BAMs
cat("Sorting and indexing SNPsplit output BAM files...\n")

snpsplit_input_base <- paste0(output_base, "_sorted")
bam_suffixes <- c("genome1.bam", "genome2.bam", "unassigned.bam")

for (suffix in bam_suffixes) {
  bam_path <- file.path(snpsplit_dir, paste0(snpsplit_input_base, ".", suffix))
  sorted_bam_path <- sub("\\.bam$", "_sorted.bam", bam_path)

  if (file.exists(bam_path)) {
    # Sort and index
    system2("samtools", args = c("sort", "-o", sorted_bam_path, bam_path))
    system2("samtools", args = c("index", sorted_bam_path))

    cat("Sorted and indexed:", basename(sorted_bam_path), "\n")
    writeLines(paste("Processed:", basename(sorted_bam_path)), step4_logfile)
  } else {
    warning(paste("⚠️ BAM file not found:", bam_path))
    writeLines(paste("Missing file:", basename(bam_path)), step4_logfile)
  }
}


#### 4. BigWig files (deepTools bamCoverage, CPM-normalised)

# 4.1 Bin size (Enter = 5)
cat("Enter bin size for BigWig (Enter = 5; larger = smoother tracks): ")
bin_size_input <- trimws(readLines("stdin", n = 1))
bin_size <- ifelse(bin_size_input == "", 5, as.numeric(bin_size_input))

# 4.2 Blacklist BED (Enter = no blacklist)
cat("Enter path to blacklist BED (press Enter to run without a blacklist): ")
blacklist <- trimws(readLines("stdin", n = 1))
if (length(blacklist) == 0) blacklist <- ""
if (blacklist != "") validate_file(blacklist, "Blacklist BED")

# 4.3 Extra bamCoverage options: blacklist (if given); paired-end reads extended to the fragment length
#     (single-end reads are not extended: deepTools would need the fragment length)
extra_args <- character(0)
if (blacklist != "") extra_args <- c(extra_args, "--blackListFileName", shQuote(blacklist))
if (is_paired) extra_args <- c(extra_args, "--extendReads")

cat("Generating BigWig files using bamCoverage (binSize =", bin_size, ", blacklist:",
    ifelse(blacklist == "", "none", blacklist), ", extended reads:", ifelse(is_paired, "yes", "no"), ")...\n")
writeLines(paste("BigWig settings: CPM, bin", bin_size, "| blacklist:", ifelse(blacklist == "", "none", blacklist),
                 "| extended reads:", ifelse(is_paired, "yes", "no")), step4_logfile)

# 4.4 Make one BigWig per BAM
for (suffix in bam_suffixes) {
  sorted_bam <- file.path(snpsplit_dir, paste0(snpsplit_input_base, ".", sub("\\.bam$", "_sorted.bam", suffix)))
  bigwig_out <- sub("\\.bam$", paste0(".bin", bin_size, ".bigWig"), sorted_bam)

  if (file.exists(sorted_bam)) {
    cmd_args <- c(
      "-b", sorted_bam,
      "-o", bigwig_out,
      "--normalizeUsing", "CPM",
      extra_args,
      "--binSize", as.character(bin_size)
    )
    system2("bamCoverage", args = cmd_args)

    cat("BigWig created:", basename(bigwig_out), "\n")
    writeLines(paste("Generated BigWig:", basename(bigwig_out)), step4_logfile)
  } else {
    warning(paste("⚠️ Sorted BAM not found for BigWig:", sorted_bam))
    writeLines(paste("Missing for BigWig:", basename(sorted_bam)), step4_logfile)
  }
}

cat("SynSNPsplit step 04 completed successfully. BigWig files were added saved in:\n", snpsplit_dir, "\n")

writeLines("SynSNPsplit step 04 pipeline completed successfully.", step4_logfile)
close(step4_logfile)