#!/usr/bin/env Rscript
#
####################################################################################################################################################################
#### SynSNPsplit - STEP 1b (helper, run automatically by step 01)
#### lib/format_vcf_for_snpsplit.R
#### Version 1
#### Author: Sílvia Carvalho
#### Date: 20260128
#### Script based on step02_vcf_modifier.R by Sílvia Carvalho (original kept in original_scripts/).
#### Changes: command-line arguments, optional output path; moved to lib/ because step 01 runs it automatically.
####
#### SCRIPT AIM:
#### Reformats the bcftools VCF from step 01 so that SNPsplit_genome_preparation (step 02) accepts it:
####   - appends the FI (filter) field to the FORMAT column and sets it to 1 for every variant
####     (SNPsplit only keeps variants with FI = 1)
####   - renames the sample column to a fixed "strain" name, which must match the --strain
####     given to SNPsplit_genome_preparation in step 02 (default: query_vs_reference.sorted.bam)
#### Variant coordinates and alleles are not changed.
####
#### Note: normally there is no need to run this script yourself - step 01 runs it and writes variants_modified.vcf.
####
#### Usage (on its own):
####   Rscript lib/format_vcf_for_snpsplit.R --vcf variants.vcf [--out variants_modified.vcf] [--strain query_vs_reference.sorted.bam]
####
#### --vcf is asked for interactively if not given. Plain or gzipped VCF.
####################################################################################################################################################################

usage <- "Usage: Rscript lib/format_vcf_for_snpsplit.R --vcf variants.vcf [--out variants_modified.vcf] [--strain query_vs_reference.sorted.bam]"


#### 0. Helper functions

# 0.1 Read command-line arguments (--name value or --name=value)
parse_args <- function(args = commandArgs(trailingOnly = TRUE)) {
  out <- list()
  i <- 1
  while (i <= length(args)) {
    a <- args[i]
    if (a %in% c("-h", "--help")) { cat(usage, "\n"); quit(status = 0) }
    if (grepl("^--[^=]+=", a)) {
      kv <- sub("^--", "", a)
      out[[sub("=.*", "", kv)]] <- sub("^[^=]+=", "", kv)
      i <- i + 1
    } else if (grepl("^--", a) && i < length(args)) {
      out[[sub("^--", "", a)]] <- args[i + 1]
      i <- i + 2
    } else {
      stop("Unrecognised argument: ", a, "\n", usage)
    }
  }
  out
}

# 0.2 Ask the user for a value in the terminal
ask <- function(prompt) {
  cat(prompt)
  trimws(readLines("stdin", n = 1))
}


#### 1. Inputs

# 1.1 Options (--vcf is asked for if not given; output defaults to variants_modified.vcf next to the input VCF)
opt <- parse_args()

vcf_file    <- if (!is.null(opt$vcf)) opt$vcf else ask("Enter path to VCF file: ")
sample_name <- if (!is.null(opt$strain)) opt$strain else "query_vs_reference.sorted.bam"
out_file    <- if (!is.null(opt$out)) opt$out else file.path(dirname(vcf_file), "variants_modified.vcf")

# 1.2 Check the VCF exists and read it (plain or gzipped)
if (!file.exists(vcf_file)) stop("VCF file not found: ", vcf_file)

lines <- readLines(vcf_file)   # file() transparently reads .gz too


#### 2. Reformat the VCF for SNPsplit
for (i in seq_along(lines)) {

  # 2.1 Keep meta lines (##) unchanged
  if (grepl("^##", lines[i])) next

  #  2.2 Column header: standardise FORMAT + set the sample column to the strain name
  if (grepl("^#CHROM", lines[i])) {
    fields <- strsplit(lines[i], "\t")[[1]]
    fields[9]  <- "FORMAT"
    fields[10] <- sample_name
    lines[i] <- paste(fields, collapse = "\t")
    next
  }

  # 2.3 Variant lines: add FI to FORMAT and FI=1 to the genotype column
  fields <- strsplit(lines[i], "\t")[[1]]
  fields[9]  <- paste0(fields[9], ":FI")
  fields[10] <- paste0(fields[10], ":1")
  lines[i] <- paste(fields, collapse = "\t")
}


#### 3. Write the SNPsplit-ready VCF and print a summary
writeLines(lines, out_file)

n_var <- sum(!grepl("^#", lines))
cat("Modified VCF written to:", out_file, "\n")
cat("Variants written:", n_var, "   strain/sample name:", sample_name, "\n")