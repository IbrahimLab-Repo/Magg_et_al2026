#!/usr/bin/env Rscript
#
####################################################################################################################################################################
#### SynSimSNPsplit - STEP 2 - VCF file modification
#### step02_vcf_modifier.R
#### Author: Sílvia Carvalho
#### Date: 2801026
####
#### SCRIPT AIM:
#### Reformats the VCF from step 01 so that SNPsplit_genome_preparation (step 03) accepts it:
####   1. renames the sample column to "query_vs_reference.sorted.bam", the strain name used by SNPsplit in step 03
####   2. appends the FI (filter) field to the FORMAT column and sets it to 1 for every variant (SNPsplit_genome_preparation only uses variants with FI = 1) Meta lines (##) are kept unchanged; variant positions and alleles are not changed.
####
#### Input (asked interactively):
####   path to the VCF file from step 01 (variants.vcf)
####
#### Output (written to the same folder as the input VCF):
####   variants_modified.vcf
####
#### Usage:
####   Rscript step02_vcf_modifier.R
####
#### Note: the sample name "query_vs_reference.sorted.bam" must match the --strain used in step 03.
####
#### Requires: R (base R only, no extra packages)
####################################################################################################################################################################



#### 1. Setup: input VCF, sample name and output file

# 1.1 Ask for the VCF from step 01 and check that it exists
cat("Enter path to VCF file: ")
vcf_file <- trimws(readLines("stdin", n = 1))

if (!file.exists(vcf_file)) {
  stop("VCF file not found.")
}

# 1.2 Sample (strain) name required downstream - must match --strain in step 03
sample_name <- "query_vs_reference.sorted.bam"

# 1.3 Output file: variants_modified.vcf, in the same folder as the input VCF
out_file <- file.path(dirname(vcf_file), "variants_modified.vcf")

#### 2. Modify the VCF line by line 
lines <- readLines(vcf_file)

for (i in seq_along(lines)) {

  # 2.1 Meta lines (##): keep unchanged
  if (grepl("^##", lines[i])) next

  # 2.2 Column header line (#CHROM): set column 9 to FORMAT and rename the sample column (column 10)
  if (grepl("^#CHROM", lines[i])) {
    fields <- strsplit(lines[i], "\t")[[1]]

    fields[9]  <- "FORMAT"
    fields[10] <- sample_name

    lines[i] <- paste(fields, collapse = "\t")
    next
  }

  # 2.3 Variant lines: add the FI (filter) field with value 1 (SNPsplit_genome_preparation only uses variants with FI = 1)
  if (!grepl("^#", lines[i])) {
    fields <- strsplit(lines[i], "\t")[[1]]

    # add FI to FORMAT
    fields[9] <- paste0(fields[9], ":FI")

    # add FI value
    fields[10] <- paste0(fields[10], ":1")

    lines[i] <- paste(fields, collapse = "\t")
  }
}

#### 3. Write the modified VCF
writeLines(lines, out_file)

cat("Modified VCF written to:\n", out_file, "\n")