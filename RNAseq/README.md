## RNA-seq analysis
Expression levels of endogenous *Ihh* and synthetic reporter *mCherry* were compared as a read out for the transcriptional activity of the regulatory landscapes. Differential gene expression between *Ihh<sup>+/mCh</sup>* and each synthetic construct was also calculated using [`DESeq2`](https://github.com/thelovelab/DESeq2).

### Running pipeline
Raw fastq files were quantified with `salmon` using an in-house pipeline, skipping the mapping and pileup with `STAR`.
```bash
#METADATA = Tab delimited file where the first column is the base name of each sample 
#FQDIR = Path to fastqs
#OUTDIR = Path to output directory
#SLMIDX = Path to salmon index

~/src/salmon_quant_pipeline_RNA.sh \
    -s <(tail -n +2 "$METADATA" | cut -f1) \
    -f "$FQDIR" -o "$OUTDIR" --salmon-index "$SLMIDX" --no-star
```

### Authors
In case of any questions, reach out to [annaalessandra.monaco@gmail.com](annaalessandra.monaco@gmail.com)
