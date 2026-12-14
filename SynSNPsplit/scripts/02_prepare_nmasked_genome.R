#!/usr/bin/env Rscript
#
####################################################################################################################################################################
#### SynSNPsplit - STEP 02
#### 02_prepare_nmasked_genome.R
#### Script based on step03_prepare_nmasked_genome.r by Sílvia Carvalho (originals kept in archive/). 
#### Changes: command-line arguments, exit-status checks, multi-threaded bowtie2-build, append SNPsplit's reports to the step 02 report
####
#### SCRIPT AIM:
#### Builds the N-masked synthetic-locus reference used for allele-specific mapping, and its Bowtie2 index:
####   1. SNPsplit_genome_preparation replaces every SNP position from the step-01 VCF with 'N' in the reference FASTA 
####      and writes the SNP annotation file that SNPsplit needs in step 03
####   2. bowtie2-build indexes the N-masked FASTA
####
#### Creates <outdir>/SNPsplit/ containing:
####   query_vs_reference.sorted.bam_N-masked/            N-masked FASTA
####   query_vs_reference.sorted.bam_N-masked/index/      Bowtie2 index (Nmasked_index.*)
####   all_SNPs_query_vs_reference.sorted.bam_<build>.txt.gz   SNP file for step 03
####   SynSNPsplit_02_report.txt                          Step 02 report
####
#### Usage:
####   Rscript 02_prepare_nmasked_genome.R 
####      --outdir /path/to/project \
####      --vcf variants_modified.vcf 
####      --reference_dir /path/to/synthetic_fasta_dir \ [--strain query_vs_reference.sorted.bam] [--threads 4]
#### 
#### Requires: SNPsplit (SNPsplit_genome_preparation), bowtie2 (bowtie2-build), samtools, R (Rscript)
####
#### Note: --reference_dir must contain exactly ONE .fa file: the same synthetic construct FASTA used as the alignment reference (-a) in step 01, so that the VCF coordinates match.
####################################################################################################################################################################


usage <- "Usage: Rscript 02_prepare_nmasked_genome.R --outdir DIR --vcf variants_modified.vcf --reference_dir DIR [--strain NAME] [--threads N]"

#### 0. Helper functions 

# 0.1 Read command-line arguments (--name value or --name=value)
parse_args <- function(args = commandArgs(trailingOnly = TRUE)) {
  out <- list(); i <- 1
  while (i <= length(args)) {
    a <- args[i]
    if (a %in% c("-h", "--help")) { cat(usage, "\n"); quit(status = 0) }
    if (grepl("^--[^=]+=", a)) {
      kv <- sub("^--", "", a); out[[sub("=.*", "", kv)]] <- sub("^[^=]+=", "", kv); i <- i + 1
    } else if (grepl("^--", a) && i < length(args)) {
      out[[sub("^--", "", a)]] <- args[i + 1]; i <- i + 2
    } else stop("Unrecognised argument: ", a, "\n", usage)
  }
  out
}

# 0.2 Ask the user for a value in the terminal
ask <- function(prompt) { cat(prompt); trimws(readLines("stdin", n = 1)) }

# 0.3 Run a command, write it to the report, stop on failure
run <- function(cmd, args, logfile) {
  writeLines(paste("Running:", cmd, paste(args, collapse = " ")), logfile)
  status <- system2(cmd, args = args)
  if (!identical(status, 0L) && !identical(status, 0)) {
    stop(cmd, " failed with exit status ", status)
  }
}


#### 1. Setup: inputs, checks and report 

# 1.1 Options (missing --outdir / --vcf / --reference_dir are asked for)
opt <- parse_args()
base_folder             <- if (!is.null(opt$outdir)) opt$outdir else ask("Enter base folder path to create 'SNPsplit' folder: ")
vcf_file                <- if (!is.null(opt$vcf)) opt$vcf else ask("Enter path to VCF file (e.g. variants_modified.vcf): ")
reference_genome_folder <- if (!is.null(opt$reference_dir)) opt$reference_dir else ask("Enter path to reference genome FOLDER (with a single .fa file): ")
strain                  <- if (!is.null(opt$strain)) opt$strain else "query_vs_reference.sorted.bam"
threads                 <- if (!is.null(opt$threads)) opt$threads else "4"

# 1.2 Convert to absolute paths, because the script changes directory below
vcf_file                <- normalizePath(vcf_file, mustWork = TRUE)
reference_genome_folder <- normalizePath(reference_genome_folder, mustWork = TRUE)

# 1.3 Check that the required tools are installed
for (tool in c("SNPsplit_genome_preparation", "bowtie2-build", "samtools")) {
  if (Sys.which(tool) == "") stop("'", tool, "' not found on PATH")
}

# 1.4 Create the SNPsplit folder and work inside it
snp_folder <- file.path(normalizePath(base_folder, mustWork = FALSE), "SNPsplit")
dir.create(snp_folder, showWarnings = FALSE, recursive = TRUE)
setwd(snp_folder)

# 1.5 Find the reference FASTA (exactly one .fa: the synthetic construct FASTA from step 01)
fa_files <- list.files(reference_genome_folder, pattern = "\\.fa$", full.names = TRUE)
if (length(fa_files) == 0) stop("No .fa file found in the reference genome folder.")
if (length(fa_files) > 1) stop("More than one .fa file in ", reference_genome_folder,
                               " - keep only the synthetic construct FASTA there.")
fa_file <- fa_files[1]

# 1.6 Index the reference FASTA (samtools faidx) if no .fai exists
if (!file.exists(paste0(fa_file, ".fai"))) {
  cat("Reference index (.fai) not found. Running samtools faidx...\n")
  system2("samtools", c("faidx", shQuote(fa_file)))
}

# 1.7 Start the report with the date and inputs
logfile <- file("SynSNPsplit_02_report.txt", "wt")
writeLines(c(
  "=== SynSNPsplit - Step 02: N-masked Genome Preparation Report ===",
  paste("Date:", format(Sys.time())),
  paste("VCF file:", vcf_file),
  paste("Reference genome folder:", reference_genome_folder),
  paste("Reference genome file:", fa_file),
  paste("Strain name:", strain),
  paste("Working directory:", snp_folder),
  "----------------------------------------"
), logfile)


#### 2. N-mask the reference at all SNP positions 

# 2.1 Run SNPsplit_genome_preparation (writes the N-masked FASTA and the SNP file)
cat("Running SNPsplit_genome_preparation...\n")
run("SNPsplit_genome_preparation",
    c("--vcf_file", shQuote(vcf_file),
      "--reference_genome", shQuote(reference_genome_folder),
      "--strain", shQuote(strain)),
    logfile)


#### 3. Bowtie2 index of the N-masked FASTA 

# 3.1 Find the N-masked FASTA written by SNPsplit
masked_dir <- file.path(snp_folder, paste0(strain, "_N-masked"))
masked_fa  <- list.files(masked_dir, pattern = "\\.N-masked\\.fa$", full.names = TRUE)
if (length(masked_fa) == 0) {
  stop("No N-masked .fa file found in ", masked_dir,
       ". Check the SNPsplit_genome_preparation output above.")
}
masked_fa <- masked_fa[1]

# 3.2 Create the index folder
index_dir <- file.path(masked_dir, "index")
dir.create(index_dir, showWarnings = FALSE, recursive = TRUE)

# 3.3 Build the Bowtie2 index (bowtie2-build)
cat("Building Bowtie2 index for N-masked genome...\n")
run("bowtie2-build",
    c("--threads", threads, shQuote(masked_fa), shQuote(file.path(index_dir, "Nmasked_index"))),
    logfile)


#### 4. Finish the report

# 4.1 Record the SNP file needed in step 03
snp_file <- list.files(snp_folder, pattern = paste0("^all_SNPs_.*\\.txt\\.gz$"), full.names = TRUE)
writeLines(c("", "SNP file for step 03:", snp_file, "", "Step 02 completed successfully."), logfile)

# 4.2 Append SNPsplit's own reports (SNP filtering, genome preparation) to the step 02 report
for (rep in file.path(snp_folder, paste0(strain, c("_SNP_filtering_report.txt",
                                                    "_genome_preparation_report.txt")))) {
  if (file.exists(rep)) {
    writeLines(c("", paste("=====", basename(rep), "====="), readLines(rep)), logfile)
  }
}

close(logfile)

# 4.3 Print the summary to the terminal
cat("Step 02 SynSNPsplit complete. N-masked genome prepared and indexed in:\n ", masked_dir, "\n")
cat("SNP file for step 03:\n ", paste(snp_file, collapse = "\n  "), "\n")
cat("Tip: compare the SNP count in the SNPsplit_genome_preparation report with the\n",
    "'SNPs:' line of report from step 01.\n")