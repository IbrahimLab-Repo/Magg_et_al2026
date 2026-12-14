#!/usr/bin/env Rscript
#
####################################################################################################################################################################
#### SynSNPsplit - STEP 03
#### 03_align_and_snpsplit.R
#### Script based on step04_map_sort_reads_to_Nmasked_genome.R by Sílvia Carvalho (original kept in archive/)
#### Changes: processes all samples listed in a sample sheet in one run (loop) instead of one sample per run;
####          paired-end only; command-line arguments (missing ones are asked for); multi-threading;
####          SNP file auto-detected; exit-status checks; finished samples are skipped on re-run;
####          summary of failed samples; BigWig bin size (default 5) and blacklist asked once for all samples; BigWig reads extended to the fragment length.
####
#### SCRIPT AIM:
#### For every paired-end sample listed in a sample sheet:
####   1. maps the reads to the N-masked synthetic locus (Bowtie2, --end-to-end)
####   2. keeps mapped reads with MAPQ >= 25, sorts and indexes them (samtools)
####   3. assigns reads/pairs to genome 1 (synthetic), genome 2 (endogenous) or unassigned with SNPsplit  
####   4. sorts and indexes the genome1 / genome2 / unassigned BAMs
####   5. makes CPM-normalised BigWig files of the three BAMs (deepTools bamCoverage);
####      reads are extended to the full fragment (--extendReads); 
####      regions in a blacklist BED are removed if one is given
####
#### Note: genome1 = synthetic construct (reference allele, -a in step 01); genome2 = endogenous/in silico  (alternative allele, -s in step 01)
####
#### Creates output per sample, inside the SNPsplit folder created in step 02:
####   <sample>/<sample>_sorted.bam(.bai)                         filtered alignment
####   <sample>/SynSNPsplit_03_<sample>_mapping_report.txt
####   <sample>/snpsplit_flag_sort/<sample>_sorted.genome1_sorted.bam(.bai)
####   <sample>/snpsplit_flag_sort/<sample>_sorted.genome2_sorted.bam(.bai)
####   <sample>/snpsplit_flag_sort/<sample>_sorted.unassigned_sorted.bam(.bai)
####   <sample>/snpsplit_flag_sort/<sample>_sorted.{genome1,genome2,unassigned}_sorted.bin<N>.bigWig
####   <sample>/snpsplit_flag_sort/SynSNPsplit_03_<sample>_snpsplit_report.txt
####   <sample>/snpsplit_flag_sort/*SNPsplit_report.txt, *SNPsplit_sort.txt
####
#### Note: BigWigs are CPM-normalised per allele BAM, so they compare the signal profile within each allele, not binding levels between alleles.
####
#### Usage:
####   Rscript 03_align_and_snpsplit.R --snpsplit_dir /path/to/project/SNPsplit --samples samples.tsv
####       [--snp_file all_SNPs_....txt.gz] [--threads 8] [--mapq 25] [--strain query_vs_reference.sorted.bam]
####       [--binsize 5] [--blacklist FILE|none] [--overwrite yes]
####   
####   samples.tsv: tab-separated sample sheet with a header line and the columns sample  condition  r1  r2  [unassigned_fraction] (see config/samples.example.tsv)
####    
####  This step uses sample, r1 and r2; the other columns are used by steps 04 and 05. Lines starting with '#' are ignored
####  
####  Samples whose SNPsplit output already exists are skipped, so an interrupted run can simply be restarted; use --overwrite yes to redo them
####  Missing --snpsplit_dir/--samples/--binsize/--blacklist are asked for interactively (bin size: Enter = 5; blacklist: Enter or "none" = no blacklist)
####  The blacklist must use the construct's sequence name and coordinates.
####################################################################################################################################################################

usage <- "Usage: Rscript 03_align_and_snpsplit.R --snpsplit_dir DIR --samples samples.tsv [--snp_file FILE] [--threads N] [--mapq 25] [--strain NAME] [--binsize 5] [--blacklist FILE|none] [--overwrite yes]"

#### 0. Helper functions #################################################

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

# 0.3 Stop if a file or folder does not exist
validate_file <- function(path, label) {
  if (!file.exists(path)) stop(label, " not found at ", path)
}

# 0.4 Run a command, append its output to the log, stop on failure
run <- function(cmd, args, logfile) {
  writeLines(paste("Running:", cmd, paste(args, collapse = " ")), logfile)
  out <- suppressWarnings(system2(cmd, args = args, stdout = TRUE, stderr = TRUE))
  writeLines(out, logfile)
  status <- attr(out, "status")
  if (!is.null(status) && status != 0) stop(cmd, " failed with exit status ", status)
  invisible(out)
}

# 0.5 Read the tab-separated sample sheet line by line (tolerates Windows line endings, trailing tabs and rows with fewer/more fields than the header)
read_sample_sheet <- function(path) {
  lines <- sub("\r$", "", readLines(path, warn = FALSE))
  lines <- lines[!grepl("^\\s*#", lines) & grepl("\\S", lines)]
  if (length(lines) < 2) stop("Sample sheet needs a header line and at least one sample: ", path)
  split <- lapply(strsplit(lines, "\t", fixed = TRUE), trimws)
  header <- split[[1]]
  required <- c("sample", "condition", "r1", "r2")
  missing_cols <- setdiff(required, header)
  if (length(missing_cols) > 0) {
    hint <- if (!grepl("\t", lines[1])) "\nThe header line contains no TAB characters - columns must be separated by tabs, not spaces." else ""
    stop("Sample sheet is missing column(s): ", paste(missing_cols, collapse = ", "),
         "\nFound header: ", paste(header, collapse = " | "),
         "\nExpected:     sample<TAB>condition<TAB>r1<TAB>r2[<TAB>unassigned_fraction]", hint)
  }
  extra <- vapply(split[-1], function(f) length(f) > length(header) &&
                    any(nzchar(f[-seq_along(header)])), logical(1))
  if (any(extra)) {
    warning("Some rows have more values than the header has columns; the extra values are IGNORED.\n",
            "  Rows: ", paste(vapply(split[-1][extra], `[`, "", 1), collapse = ", "), "\n",
            "  If these are subsampling fractions, add the column 'unassigned_fraction' to the header.",
            call. = FALSE, immediate. = TRUE)
  }
  rows <- lapply(split[-1], function(f) {
    f <- c(f, rep("", max(0, length(header) - length(f))))[seq_along(header)]
    setNames(as.list(f), header)
  })
  df <- data.frame(lapply(required, function(col) vapply(rows, `[[`, "", col)),
                   stringsAsFactors = FALSE)
  names(df) <- required
  df <- df[nzchar(df$sample), , drop = FALSE]
  for (col in c("r1", "r2")) {
    empty <- df$sample[!nzchar(df[[col]])]
    if (length(empty) > 0) stop("Empty ", col, " path for sample(s): ", paste(empty, collapse = ", "))
  }
  df
}


#### 1. Setup (once per batch)

# 1.1 Options (missing --snpsplit_dir / --samples are asked for)
opt <- parse_args()

snp_folder  <- if (!is.null(opt$snpsplit_dir)) opt$snpsplit_dir else ask("Enter path to the SNPsplit folder created in step 02: ")
master_file <- if (!is.null(opt$samples)) opt$samples else ask("Enter path to the sample sheet (samples.tsv): ")
overwrite   <- !is.null(opt$overwrite) && tolower(opt$overwrite) %in% c("yes", "true", "1")
threads     <- if (!is.null(opt$threads)) opt$threads else "4"
mapq        <- if (!is.null(opt$mapq)) opt$mapq else "25"
strain      <- if (!is.null(opt$strain)) opt$strain else "query_vs_reference.sorted.bam"


# 1.2 Bin size for the BigWig files (asked once for all samples; Enter = 5)
bin_size_input <- if (!is.null(opt$binsize)) opt$binsize else ask("Enter bin size for BigWig (Enter = 5; larger = smoother tracks): ")
bin_size <- if (length(bin_size_input) == 0 || bin_size_input == "") "5" else bin_size_input
if (!grepl("^[1-9][0-9]*$", bin_size)) stop("Bin size must be a positive whole number: ", bin_size)

# 1.3 Blacklist BED for the BigWig files (asked once for all samples; Enter or "none" = no blacklist)
blacklist <- if (!is.null(opt$blacklist)) opt$blacklist else ask("Enter path to blacklist BED (press Enter to run without a blacklist): ")
if (length(blacklist) == 0 || tolower(blacklist) %in% c("", "none")) blacklist <- ""
if (nzchar(blacklist)) blacklist <- normalizePath(blacklist, mustWork = TRUE)
bl_args <- if (nzchar(blacklist)) c("--blackListFileName", shQuote(blacklist)) else character(0)

# 1.4 Check input paths and required tools
validate_file(snp_folder, "SNPsplit folder")
validate_file(master_file, "Sample sheet")
snp_folder  <- normalizePath(snp_folder)
master_file <- normalizePath(master_file)

for (tool in c("bowtie2", "samtools", "SNPsplit", "bamCoverage")) {
  if (Sys.which(tool) == "") stop("'", tool, "' not found on PATH")
}

# 1.5 SNP file written by SNPsplit_genome_preparation in step 02
if (!is.null(opt$snp_file)) {
  snp_file <- normalizePath(opt$snp_file, mustWork = TRUE)
} else {
  snp_file <- list.files(snp_folder, pattern = paste0("^all_SNPs_", strain, ".*\\.txt\\.gz$"),
                         full.names = TRUE)
  if (length(snp_file) != 1) {
    stop("Could not find exactly one all_SNPs_", strain, "_*.txt.gz in ", snp_folder,
         " - pass it with --snp_file")
  }
}

# 1.6 Bowtie2 index of the N-masked genome from step 02 (same for every sample)
index_path <- file.path(snp_folder, paste0(strain, "_N-masked"), "index", "Nmasked_index")
if (!file.exists(paste0(index_path, ".1.bt2"))) {
  stop("Bowtie2 index not found at ", index_path, ".*.bt2 - run step 02 first.")
}

# 1.7 Read and check the sample sheet
sheet <- read_sample_sheet(master_file)
if (nrow(sheet) == 0) stop("Sample sheet has no samples.")
if (any(duplicated(sheet$sample))) {
  stop("Sample names must be unique: ", paste(unique(sheet$sample[duplicated(sheet$sample)]), collapse = ", "))
}
bad_names <- sheet$sample[!grepl("^[A-Za-z0-9._-]+$", sheet$sample)]
if (length(bad_names) > 0) {
  stop("Sample names may only contain letters, numbers, '.', '_' and '-': ", paste(bad_names, collapse = ", "))
}

cat("SNP file:     ", snp_file, "\n")
cat("Bowtie2 index:", index_path, "\n")
cat("Found", nrow(sheet), "sample(s) in sample sheet.\n")
cat("BigWig:        bin", bin_size, "bp | blacklist:", if (nzchar(blacklist)) blacklist else "none", "| extended reads: yes\n")


#### 2. Per-sample processing (function, called for each sample in section 3) 
run_sample <- function(output_base, r1_fastq, r2_fastq) {

  # 2.1 Check the FASTQ files; skip samples that are already finished
  validate_file(r1_fastq, "R1 FASTQ")
  validate_file(r2_fastq, "R2 FASTQ")

  done_marker <- file.path(snp_folder, output_base, "snpsplit_flag_sort",
                           paste0(output_base, "_sorted.genome1_sorted.bam.bai"))
  if (file.exists(done_marker) && !overwrite) {
    cat("\nSkipping", output_base, "- SNPsplit output already exists (use --overwrite yes to redo)\n")
    return(invisible(NULL))
  }

  cat("\n========================================\n")
  cat("Processing sample:", output_base, "\n")
  cat("  R1:", r1_fastq, "\n")
  cat("  R2:", r2_fastq, "\n")
  cat("========================================\n")

  output_dir <- file.path(snp_folder, output_base)
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  output_sam        <- file.path(output_dir, paste0(output_base, ".sam"))
  output_bam        <- file.path(output_dir, paste0(output_base, ".bam"))
  output_sorted_bam <- file.path(output_dir, paste0(output_base, "_sorted.bam"))

  # 2.2 Map the reads to the N-masked genome (Bowtie2)
  logfile <- file(file.path(output_dir, paste0("SynSNPsplit_03_", output_base, "_mapping_report.txt")), "wt")
  on.exit(close(logfile), add = TRUE)
  writeLines(c("===== STEP 03a: MAPPING =====", paste("Date:", format(Sys.time()))), logfile)

  cat("Mapping reads to the N-masked genome...\n")
  run("bowtie2", c("-p", threads, "-x", shQuote(index_path), "--end-to-end",
                   "-1", shQuote(r1_fastq), "-2", shQuote(r2_fastq),
                   "-S", shQuote(output_sam)), logfile)

  # 2.3 Keep mapped reads with MAPQ >= mapq, convert to BAM, sort and index
  cat("Filtering (MAPQ >=", mapq, "), converting to BAM and sorting...\n")
  run("samtools", c("view", "-@", threads, "-b", "-F4", paste0("-q", mapq),
                    shQuote(output_sam), "-o", shQuote(output_bam)), logfile)
  run("samtools", c("sort", "-@", threads, shQuote(output_bam), "-o", shQuote(output_sorted_bam)), logfile)
  run("samtools", c("index", shQuote(output_sorted_bam)), logfile)

  # remove intermediate files
  file.remove(output_sam)
  file.remove(output_bam)
  writeLines("Removed intermediate SAM and unsorted BAM files.", logfile)

  writeLines("\nMapping summary (after filtering):", logfile)
  writeLines(system2("samtools", c("flagstat", shQuote(output_sorted_bam)), stdout = TRUE), logfile)
  cat("Mapping done:", output_sorted_bam, "\n")

  # 2.4 Assign reads to genome1 / genome2 / unassigned (SNPsplit)
  snpsplit_dir <- file.path(output_dir, "snpsplit_flag_sort")
  dir.create(snpsplit_dir, showWarnings = FALSE)
  log4 <- file(file.path(snpsplit_dir, paste0("SynSNPsplit_03_", output_base, "_snpsplit_report.txt")), "wt")
  on.exit(close(log4), add = TRUE)
  writeLines("===== STEP 03b: SNPsplit tag & sort =====", log4)

  cat("Running SNPsplit...\n")
  run("SNPsplit", c("--snp_file", shQuote(snp_file),
                    "--output_dir", shQuote(snpsplit_dir),
                    shQuote(output_sorted_bam)), log4)

  # 2.5 Sort and index the genome1 / genome2 / unassigned BAMs
  cat("Sorting and indexing SNPsplit output BAM files...\n")
  snpsplit_input_base <- paste0(output_base, "_sorted")
  for (suffix in c("genome1", "genome2", "unassigned")) {
    bam_path        <- file.path(snpsplit_dir, paste0(snpsplit_input_base, ".", suffix, ".bam"))
    sorted_bam_path <- sub("\\.bam$", "_sorted.bam", bam_path)
    if (file.exists(bam_path)) {
      run("samtools", c("sort", "-@", threads, "-o", shQuote(sorted_bam_path), shQuote(bam_path)), log4)
      run("samtools", c("index", shQuote(sorted_bam_path)), log4)
      cat("  Sorted and indexed:", basename(sorted_bam_path), "\n")
    } else {
      warning("BAM file not found: ", bam_path)
      writeLines(paste("Missing file:", basename(bam_path)), log4)
    }
  }
  
  # 2.6 Make CPM-normalised BigWig files of the sorted BAMs (deepTools bamCoverage; reads extended to the fragment length; blacklist regions removed if a blacklist was given)
  cat("Generating BigWig files using bamCoverage (binSize =", bin_size, ", extended reads)...\n")

  for (suffix in c("genome1", "genome2", "unassigned")) {
    sorted_bam <- file.path(snpsplit_dir, paste0(snpsplit_input_base, ".", suffix, "_sorted.bam"))
    bigwig_out <- sub("\\.bam$", paste0(".bin", bin_size, ".bigWig"), sorted_bam)

    if (file.exists(sorted_bam)) {
      run("bamCoverage", c("-b", shQuote(sorted_bam), "-o", shQuote(bigwig_out),
                           "--normalizeUsing", "CPM", "--extendReads", bl_args,
                           "--binSize", bin_size, "-p", threads), log4)

      cat("  BigWig created:", basename(bigwig_out), "\n")
      writeLines(paste("Generated BigWig:", basename(bigwig_out)), log4)
    } else {
      warning("Sorted BAM not found for BigWig: ", sorted_bam)
      writeLines(paste("Missing for BigWig:", basename(sorted_bam)), log4)
    }
  }

  writeLines("SNPsplit and BigWig generation completed successfully for this sample.", log4)
  cat("Sample", output_base, "complete. Output in:\n ", snpsplit_dir, "\n")
}

#### 3. Run all samples and report failures 
failed <- character(0)
for (k in seq_len(nrow(sheet))) {
  s <- sheet$sample[k]
  tryCatch(run_sample(s, sheet$r1[k], sheet$r2[k]), error = function(e) {
    cat("ERROR processing", s, ":", conditionMessage(e), "\n")
    failed <<- c(failed, s)
  })
}

cat("\nAll samples processed:", nrow(sheet) - length(failed), "OK,", length(failed), "failed.\n")
if (length(failed) > 0) {
  cat("Failed samples:\n ", paste(failed, collapse = "\n  "), "\n")
  quit(status = 1)
}