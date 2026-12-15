### Build transcriptome reference for mm39 +mCherry 
Add the mCherry transgene sequence to the mm39 reference trasncriptome for RNA-seq downstream quantification.
```bash
cat fasta/mm39.txp.fa fasta/mcherry.fa > fasta/mm39_mCh.txp.fa
samtools faidx fasta/mm39_mCh.txp.fa
```

Generate the `salmon` index for this transcriptome.
```bash
salmon index -t fasta/mm39_mCh.txp.fa -i indices/salmon/mm39_mCh --keepDuplicates -k 31
```
