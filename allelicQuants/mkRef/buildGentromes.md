### Build diploid reference features for Ihh regulatory landscape
#### Quantification of entire synthetic locus ####
Con3 (CONDENSED) is used as the reference in the quantification of CONDENSED, CLUSTERED, REVERSE, and REVERSE-CpG-FREE synthetic constructs. The Con9 (MINIMIZED) allele spans only the ATAC peaks and contains additional sequence variation to overcome reduces SNP density. In each, the core promoter and synthetic landscape are inserted as individual *features* (fasta headers). 
```bash
# subset to untiled landscape
samtools faidx Ihh_Con9_mm39_ATAC_features.fa "mm39_ATAC1-20" > Ihh_Con9_mm39.fa
samtools faidx Ihh_Con9_CAST_ATAC_features.fa "Syn_ATAC1-20" > Ihh_Con9_CAST.fa
# rename
mv CRM_1-13_mm39.fa Ihh_Con3_mm39.fa
mv SynCRM_1-13_CAST.fa Ihh_Con3_CAST.fa
```

Make decoys for salmon quantification to ensure accurate quantification of tiling coverage. In this case, we use as a decoy the whole mm39 reference tiled in 5kb windows, with the exeption of the TAD contaning Ihh (chr1:74850001-75100000).
```bash
bedtools makewindows -g $chrSize -w 5000 > tmp/all_windows.bed #chrSize is of mm39
bedtools subtract -a tmp/all_windows.bed -b bedFiles/Ihh_TAD.bed > tmp/decoy_windows.bed
bedtools getfasta -fi fasta/mm39.fa \
    -bed tmp/decoy_windows.bed -fo fasta/mm39_synIhh_decoys.fa
cat fasta/mm39_synIhh_decoys.fa | grep ">" | sed 's/>//' > indices/salmon/decoys.txt
```
Concatenate alleles (tiled and untiled) and decoy sequences into a gentrome (FIRST targets, THEN decoy).
```bash
# whole landscape
cat Ihh_Con9_mm39.fa Ihh_Con9_CAST.fa mm39_synIhh_decoys.fa > Ihh_Con9_diploid_gentrome.fa
cat Ihh_Con3_mm39.fa Ihh_Con3_CAST.fa mm39_synIhh_decoys.fa > Ihh_Con3_diploid_gentrome.fa
# tile with core promoter
cat Ihh_Con9_mm39_tiles.fa Ihh_Con9_CAST_tiles.fa mm39_synIhh_decoys.fa > Ihh_Con9_diploid_tiled_gentrome.fa
cat Ihh_Con3_mm39_tiles.fa Ihh_Con3_CAST_tiles.fa mm39_synIhh_decoys.fa > Ihh_Con3_diploid_tiled_gentrome.fa
```

Make indices for `salmon` and `bwa mem` mapping.
```bash
# bwa
FASTA_DIR=/project/fasta
parallel -j 3 '
  samtools faidx {}
  bwa index {}
' ::: "$FASTA_DIR"/*_gentrome.fa

# salmon
DECOYS=/project/indices/salmon/decoys.txt
parallel -j 3 '
  ref={}
  base=$(basename {/.})
  outdir=${base}
  salmon index -t "$ref" -d "$DECOYS" -i "$outdir" --keepDuplicates -k 31
' ::: "$FASTA_DIR"/*_gentrome.fa
```

