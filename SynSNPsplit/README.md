# SynSNPsplit

**Version 1.0.0** (December 2026)

Allele-specific read mapping and signal tracks for a **genome-engineered synthetic locus** versus the **endogenous locus**, using [SNPsplit](https://github.com/FelixKrueger/SNPsplit).

The pipeline works for any locus where a synthetic copy and the endogenous copy differ by SNPs. It was developed for mouse cells, 
where the synthetic locus carries the **CAST** sequence and the endogenous locus is **C57BL/6 (B6)**, so the two alleles are told apart by CAST/B6 SNPs. It:

1. finds every SNP between the synthetic and the endogenous locus from simulated, error-free reads,
2. builds an N-masked version of the synthetic locus and maps sequencing reads to it,
3. assigns reads / read pairs to **genome 1 (synthetic)**, **genome 2 (endogenous)** or **unassigned**,
4. rebuilds a synthetic-allele alignment per sample (genome 1 + a chosen fraction of the unassigned reads),
5. makes CPM-normalised bigWig tracks per sample and a mean track per condition.

```
endogenous.fa ─┐
synthetic.fa  ─┴─ 01 simulate reads + call variants (+ 01b format VCF) ── 02 N-mask + Bowtie2 index
                                                                                  │
      samples.tsv ── 03 Bowtie2 + MAPQ filter + SNPsplit + per-allele bigWigs ─────┘
                                       │
                     04 genome1 + fraction of unassigned reads → <sample>_SYNmerged.bam
                                       │
                     05 bamCoverage per sample → <sample>.bw → <condition>_mean.bw
```

**genome 1 / genome 2:**
- genome 1 = synthetic (the alignment FASTA, `-a` in step 01)
- genome 2 = endogenous (the simulation FASTA, `-s` in step 01)


## Installation

SynSNPsplit is the `SynSNPsplit/` folder of the [Magg_et_al2026](https://github.com/IbrahimLab-Repo/Magg_et_al2026) repository:

```
Magg_et_al2026/
└── SynSNPsplit/          ← this folder (see "Repository layout" below)
```

```bash
git clone https://github.com/IbrahimLab-Repo/Magg_et_al2026.git
cd Magg_et_al2026/SynSNPsplit
conda env create -f environment.yml      # or: mamba env create -f environment.yml
conda activate synsnpsplit
chmod +x run_pipeline.sh scripts/*.sh
```

| Tool | Used in step | Notes |
|---|---|---|
| wgsim | 01 | read simulation |
| BWA | 01 | aligns the simulated reads |
| BCFtools | 01 | variant calling |
| SAMtools | 01–05 | BAM handling |
| R (base only) | 01b, 02, 03 | no extra packages |
| SNPsplit (+ `SNPsplit_genome_preparation`) | 02, 03 | needs Perl |
| Bowtie2 | 02, 03 | index + mapping |
| deepTools ≥ 3.5.2 | 03, 05 | `bamCoverage`; `bigwigAverage` (added in 3.5.2) in step 05 |
| bash ≥ 4 | 04, 05 | macOS ships bash 3.2: install a newer one (e.g. with Homebrew or conda) |

On Apple Silicon Macs (M1–M4) not all tools are built for the chip; install the Intel versions instead (they run through Rosetta):

```bash
CONDA_SUBDIR=osx-64 conda env create -f environment.yml
```

Tested with: wgsim 0.3.1-r13, BWA 0.7.19, SAMtools 1.25, BCFtools 1.25, Bowtie2 2.5.0, SNPsplit 0.6.0, deepTools 3.5.6, R 4.4.1.

If `bigwigAverage` is not found although `bamCoverage --version` shows ≥ 3.5.2, deepTools is installed but `bigwigAverage` is not on your PATH: add the folder that contains it to your PATH (e.g. `export PATH=/path/to/deeptools/bin:$PATH`) or ask your system administrator to link it.


## Repository layout

```
SynSNPsplit/
├── run_pipeline.sh                                   runs all or selected steps from one config file
├── scripts/
│   ├── 01_simulate_reads_call_and_format_variants.sh step 01 (+ 01b)
│   ├── 02_prepare_nmasked_genome.R                   step 02
│   ├── 03_align_and_snpsplit.R                       step 03
│   ├── 04_merge_synthetic_allele.sh                  step 04
│   ├── 05_make_bigwigs.sh                            step 05
│   └── lib/
│       ├── format_vcf_for_snpsplit.R                 step 01b - run automatically by step 01
│       └── sample_sheet.sh                           sample sheet reader used by steps 04 and 05
├── config/
│   ├── pipeline.example.conf                         example config for run_pipeline.sh
│   └── samples.example.tsv                           example sample sheet
├── archive/                                         the scripts this pipeline was adapted from (unchanged, for provenance)
└── environment.yml                                   conda environment
```

Keep `lib/` inside `scripts/`: steps 01, 04 and 05 look for their helpers there.


## Preparing the input

- **Two locus FASTAs (endogenous and synthetic)**, each in its **own folder**: step 02 needs a folder that contains exactly one `.fa`, the synthetic one.
- **FASTQ files** (paired-end).
- **A sample sheet** (`samples.tsv`, see below).
- Optional: **a blacklist BED** of regions to exclude from the bigWigs. It must use the synthetic construct's sequence name and coordinates; a genome-wide (e.g. mm10) blacklist would remove nothing.

```
project/
├── references/
│   ├── endogenous/endogenous.fa
│   ├── synthetic/synthetic.fa
│   └── blacklist.bed           (optional)
├── fastq/
└── samples.tsv
```

## Quick start

`run_pipeline.sh` runs all steps (01–05) in one go. It takes every path and setting from a **config file**: 
a plain text file where you write, once, where your input files are and where the results should go.
The repository contains a template (`config/pipeline.example.conf`) with placeholder paths; you make your own copy and fill in your paths. 
The template itself stays unchanged.

1. **Sample sheet:** copy the example and fill in your samples (see [The sample sheet](#the-sample-sheet)):
   ```bash
   cp config/samples.example.tsv /path/to/project/samples.tsv
   ```
2. **Config file:** copy the template under any name (e.g. `my_pipeline.conf`), open it in a text editor
   (e.g. `nano my_pipeline.conf`) and replace the `/path/to/...` placeholders with your own paths
   (see [The config file](#the-config-file)):

   ```bash
   cp config/pipeline.example.conf my_pipeline.conf
   ```

   ```bash
   PROJECT_DIR=/path/to/project                       # results are written here
   ENDOGENOUS_FA=/path/to/endogenous/endogenous.fa
   SYNTHETIC_FA=/path/to/synthetic/synthetic.fa
   SAMPLES=/path/to/project/samples.tsv
   BLACKLIST=                                         # optional; leave empty for no blacklist
   ```

     Use full paths (starting with `/`) and no spaces around `=`. Your config contains your own paths, so keep it out of the repository.


3. **Run** (`-c` tells the pipeline which config file to use):

   ```bash
   ./run_pipeline.sh -c my_pipeline.conf
   ```

   For a long run, keep it going after you log out and save the output to a log:

   ```bash
   nohup ./run_pipeline.sh -c my_pipeline.conf > run_pipeline.log 2>&1 &
   ```

   Nothing is asked during the run. It stops at the first step that fails, and the log shows which one.
   A copy of the config and sample sheet used is saved in `PROJECT_DIR/run_info/<date_time>/`.


### Running only parts of the pipeline

```bash
./run_pipeline.sh -c my_pipeline.conf --steps 1-2             # build the N-masked reference only
./run_pipeline.sh -c my_pipeline.conf --steps 3-5             # new samples, reference already built
./run_pipeline.sh -c my_pipeline.conf --steps 4-5 --overwrite # e.g. after changing fractions
./run_pipeline.sh -c my_pipeline.conf --steps 5               # only remake the bigWigs
```

`--steps` accepts a single step (`5`), a range (`3-5`, `4-`) or a list (`1,2`).

Steps 01 and 02 run **once per locus**; steps 03–05 run for all samples in the sample sheet and **skip samples that are already finished**, so you can add new rows to the sample sheet and rerun, or restart after an interruption, without redoing everything. Use `--overwrite` to recompute them (e.g. after changing `unassigned_fraction` or `BIN_SIZE`).

Every run saves a copy of the config and sample sheet in `PROJECT_DIR/run_info/<date_time>/`.


### Running the steps one by one

Each script can also be run on its own. Every script prints its help with `-h` (bash) or `--help` (R), and asks for required inputs that are not given on the command line.

```bash
# run from your project/ folder; set SCRIPTS once to the scripts/ folder of your clone
SCRIPTS=/path/to/Magg_et_al2026/SynSNPsplit/scripts

# Call script 01 (+ 01b): find all SNPs between the two alleles and write variants_modified.vcf
"$SCRIPTS"/01_simulate_reads_call_and_format_variants.sh          # asks for the inputs interactively
# or
"$SCRIPTS"/01_simulate_reads_call_and_format_variants.sh \
  -s references/endogenous/endogenous.fa -a references/synthetic/synthetic.fa -o variants

# Call script 02: N-mask the synthetic FASTA and build the Bowtie2 index (creates ./SNPsplit/)
Rscript "$SCRIPTS"/02_prepare_nmasked_genome.R                     # asks for the inputs interactively
# or
Rscript "$SCRIPTS"/02_prepare_nmasked_genome.R \
  --outdir . --vcf variants/variants_modified.vcf --reference_dir references/synthetic

# Call script 03: map every sample, split the reads by allele, make per-allele bigWigs
Rscript "$SCRIPTS"/03_align_and_snpsplit.R                         # asks for the inputs interactively
# or
Rscript "$SCRIPTS"/03_align_and_snpsplit.R \
  --snpsplit_dir SNPsplit --samples samples.tsv --threads 8 --binsize 5 --blacklist references/blacklist.bed

# Call script 04: genome1 + a fraction of the unassigned reads per sample
"$SCRIPTS"/04_merge_synthetic_allele.sh                            # asks for the inputs interactively
# or
"$SCRIPTS"/04_merge_synthetic_allele.sh -d SNPsplit -s samples.tsv -o merged -t 8

# Call script 05: bigWig per sample and mean per condition
"$SCRIPTS"/05_make_bigwigs.sh                                      # asks for the inputs interactively
# or
"$SCRIPTS"/05_make_bigwigs.sh -s samples.tsv -b merged -o bigwig -l references/blacklist.bed -w 5 -t 8
```

## The sample sheet

A **tab-separated** file with a header line and one row per sample. Steps 03, 04 and 05 read the same file.

| column | required | used in | meaning |
|---|---|---|---|
| `sample` | yes | 03, 04, 05 | sample name, used for all output files (letters, numbers, `.`, `_`, `-`; unique) |
| `condition` | yes | 05 | samples with the **same condition are replicates** and are averaged into `<condition>_mean.bw` |
| `r1`, `r2` | yes | 03 | paths to the paired-end FASTQ files |
| `unassigned_fraction` | no | 04 | fraction of unassigned reads added to this sample (0–1); empty = default (`DEFAULT_FRACTION` / `-f`, 0.5) |

Example (`config/samples.example.tsv`):
```
sample       condition  r1                            r2                            unassigned_fraction
SYN1_rep1    SYN1       /path/to/fastq/SYN1_rep1_R1.fastq.gz   /path/to/fastq/SYN1_rep1_R2.fastq.gz
SYN1_rep2    SYN1       /path/to/fastq/SYN1_rep2_R1.fastq.gz   /path/to/fastq/SYN1_rep2_R2.fastq.gz
SYN2_rep1    SYN2       /path/to/fastq/SYN2_rep1_R1.fastq.gz   /path/to/fastq/SYN2_rep1_R2.fastq.gz   0.3
```

This gives `SYN1_rep1.bw`, `SYN1_rep2.bw`, `SYN1_mean.bw`, `SYN2_rep1.bw` and `SYN2_mean.bw`.
The SYN1 samples get 50 % of their unassigned reads (default), SYN2_rep1 gets 30 %. A different fraction can be used when the synthetic allele is expected to make up a different share of the unassigned reads (e.g. a different copy number of the synthetic and endogenous alleles).

Tip: edit the sheet and save as *Text (tab delimited)*. Lines starting with `#` are ignored.


## The config file

`config/pipeline.example.conf`: paths plus the settings below.

| setting | default | step | meaning |
|---|---|---|---|
| `PROJECT_DIR` | – | all | output folder |
| `ENDOGENOUS_FA` | – | 01 | endogenous locus FASTA (reads are simulated from it) |
| `SYNTHETIC_FA` | – | 01, 02 | synthetic construct FASTA – must be the **only** `.fa` in its folder |
| `SAMPLES` | – | 03–05 | sample sheet |
| `BLACKLIST` | empty | 03, 05 | optional BED of regions excluded from the bigWigs; empty = no blacklist |
| `THREADS` | 8 | all | |
| `SIM_READ_PAIRS`, `SIM_SEED` | 1000000, 42 | 01 | wgsim |
| `MAPQ` | 25 | 03 | minimum mapping quality |
| `BIN_SIZE` | 5 | 03, 05 | bigWig bin size (bp) |
| `DEFAULT_FRACTION` | 0.5 | 04 | fraction of unassigned reads for samples without their own value |
| `SUBSAMPLE_SEED` | 42 | 04 | `samtools view -s` seed |

**Coordinates:** the synthetic FASTA is used for variant calling (step 01) and for N-masking (step 02), and is the reference to load in IGV. All VCF, BAM and bigWig coordinates refer to it.


## What each step does

| Step | Script | Key settings |
|---|---|---|
| 01 | `01_simulate_reads_call_and_format_variants.sh` | wgsim: 1,000,000 pairs, 2×150 bp, no errors or mutations (`-e 0 -r 0 -R 0 -X 0`), seed 42 · `bwa mem` · `bcftools mpileup \| bcftools call -mv` |
| 01b | `lib/format_vcf_for_snpsplit.R` (run by step 01) | appends `FI=1` to every variant; sample column renamed to `query_vs_reference.sorted.bam` |
| 02 | `02_prepare_nmasked_genome.R` | `SNPsplit_genome_preparation --strain query_vs_reference.sorted.bam` (N-masking) · `bowtie2-build` |
| 03 | `03_align_and_snpsplit.R` | `bowtie2 --end-to-end` · `samtools view -F4 -q25` · `SNPsplit` · per-allele `bamCoverage --normalizeUsing CPM --extendReads --binSize 5` (blacklist optional) |
| 04 | `04_merge_synthetic_allele.sh` | `samtools view -s 42.<fraction>` on the unassigned reads (seed 42; default 0.5 → `42.5`) · `samtools merge` with all genome1 reads |
| 05 | `05_make_bigwigs.sh` | `bamCoverage --normalizeUsing CPM --extendReads --binSize 5` (blacklist optional) · `bigwigAverage --binSize 5` per condition |

`samtools view -s` keeps or drops reads by a hash of the read name, so both mates of a pair stay together and the subsample is reproducible for a given seed.


## Outputs

```
PROJECT_DIR/
├── variants/
│   ├── simulated_R1.fastq, simulated_R2.fastq, simulated.sorted.bam
│   ├── variants.vcf(.gz), variants_modified.vcf
│   └── SynSNPsplit_01_report.txt
├── SNPsplit/
│   ├── query_vs_reference.sorted.bam_N-masked/          N-masked FASTA + Bowtie2 index/
│   ├── all_SNPs_query_vs_reference.sorted.bam_*.txt.gz  SNP file
│   ├── SynSNPsplit_02_report.txt
│   └── <sample>/
│       ├── <sample>_sorted.bam                          filtered alignment (MAPQ ≥ 25)
│       ├── SynSNPsplit_03_<sample>_mapping_report.txt
│       └── snpsplit_flag_sort/
│           ├── <sample>_sorted.{genome1,genome2,unassigned}_sorted.bam(.bai)
│           ├── <sample>_sorted.{genome1,genome2,unassigned}_sorted.bin5.bigWig
│           ├── *SNPsplit_report.txt, *SNPsplit_sort.txt
│           └── SynSNPsplit_03_<sample>_snpsplit_report.txt
├── merged/
│   ├── <sample>_SYNmerged.bam(.bai)
│   ├── merge_summary.tsv                fraction and read counts per sample
│   └── SynSNPsplit_04_report_<date>.txt
├── bigwig/
│   ├── <sample>.bw, <condition>_mean.bw
│   └── SynSNPsplit_05_report_<date>.txt
└── run_info/<date_time>/                config + sample sheet of each run_pipeline.sh run
```


## Quality checks

- **SNP count:** compare the `SNPs:` and `Indels:` lines of `SynSNPsplit_01_report.txt` with the SNPsplit reports appended to `SynSNPsplit_02_report.txt`. SNPsplit reads all VCF records (SNPs and indels), keeps only homozygous (1/1) calls, and reports how many positions were changed to N. These numbers are similar but not necessarily identical: not every called SNP or indel ends up N-masked. However, a large difference is worth a look.
- **Paired-end mode:** `*SNPsplit_report.txt` (step 03) should say *Allele-specific paired-end sorting report*.
- **Allele counts:** the same report lists how many reads/pairs went to genome 1, genome 2 and unassigned.
- **Subsampling:** `merge_summary.tsv` (step 04) lists the fraction and read counts used for every sample.
- **Low overall alignment rate is expected:** the reference is only the locus, so most reads of a genome-wide library do not map (≈1 % in our tests).


## Interpreting the tracks

- The reference contains only the locus, so the BAMs contain only locus reads. **CPM** therefore scales every track to the same total signal over the locus: the tracks compare the **profile** of the signal (within an allele in step 03, between samples in step 05), not absolute binding levels between alleles or samples.
- Only reads that overlap a SNP can be assigned to an allele, so genome 1 / genome 2 tracks have gaps in SNP-free regions. Step 04 fills these for the synthetic allele with unassigned reads; there is no equivalent endogenous track, so compare SYNmerged tracks between samples, and genome 1 with genome 2 only using the step 03 tracks.


## Requirements and limitations

- **Paired-end data only** (the sample sheet needs `r1` and `r2`).
- **No duplicate removal** and **no proper-pair filter**: reads are filtered by MAPQ only (`samtools view -F4 -q25`), so singletons are kept. For ATAC/ChIP data you may want to add these.
- Only reads overlapping a SNP can be assigned; `<sample>_SYNmerged.bam` contains an *estimated* share of the unassigned reads (`unassigned_fraction`), not reads proven to come from the synthetic allele.


## Archive

`archive/` contains the scripts this pipeline was adapted from, unchanged, for provenance.
They are **not part of the pipeline** and should not be run; see `archive/README.md`.


## Credits

Steps 01–03 (variant simulation, VCF formatting, N-masked genome preparation, mapping and SNPsplit, and the per-allele bigWigs) were written by **Sílvia Carvalho**. 
The subsampling/merging (step 04) and the replicate bigWigs (step 05) were written by **Daniel Ibrahim** and edited by **Sílvia Carvalho**.

All the underlying tools: SNPsplit (Krueger & Andrews, *F1000Research* 2016), Bowtie2, BWA, SAMtools/BCFtools, wgsim and deepTools.


## Citation
Magg et al. (2026), in preparation. The reference will be added on publication.

If you use this code, please also cite the underlying tools: SNPsplit (Krueger & Andrews, *F1000Research* 2016), Bowtie2, BWA, SAMtools/BCFtools, wgsim and deepTools.


## Contact

For questions, open an issue on GitHub or contact Daniel Ibrahim daniel.ibrahim@bih-charite.de and/or Sílvia Carvalho silvia.carvalho@bih-charite.de.


## License

A license will be added before public release.