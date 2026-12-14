# SynSNPsplit - archive - original scripts, not part of the pipeline


These are the scripts SynSNPsplit was adapted from, kept unchanged for provenance (they record how the analysis was first done). 

**Do not run them.** 

Use the scripts in `../scripts/` or `../run_pipeline.sh` instead.

| Original script | Became |
|---|---|
| step01_simulate_reads_and_call_variants.sh | scripts/01_simulate_reads_call_and_format_variants.sh |
| step02_vcf_modifier.R | scripts/lib/format_vcf_for_snpsplit.R (step 01b) |
| step03_prepare_nmasked_genome.r | scripts/02_prepare_nmasked_genome.R |
| step04_map_sort_reads_to_Nmasked_genome.r | scripts/03_align_and_snpsplit.R |
| step05_subsample_and_merge_DMI20260827.sh | scripts/04_merge_synthetic_allele.sh |
| step06_bigwig_from_replicates_DMI20260827.sh | scripts/05_make_bigwigs.sh |