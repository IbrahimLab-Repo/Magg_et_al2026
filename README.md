# Magg *et al.*, 2026

Code for analysis and figures of:
> **Sequence Composition and enhancer arrangement in synthetic regulatory domains modulate expression level but not tissue-specificity** <br>
> Magg *et al.* (2026) in preparation – the full reference will be added upon publication.

### Manuscript abstract
Tissue-specific gene expression is controlled by distal enhancers distributed at variable distances within gene regulatory domains, interspersed with DNA sequences of unknown function. Enhancer order is evolutionarily conserved, yet how enhancer spacing and order may affect expression patterns or levels has remained untested, because editing the genome at the scale of an entire regulatory domain has been out of reach.
Here, we establish a synthetic regulatory genomics workflow to build regulatory domains carrying 20 enhancers of up to 85 kb in vitro and replace the endogenous domain of the pleiotropically expressed Indian hedgehog gene in mice. In the developing embryo, synthetic domains containing only enhancer sequences, including domains with extensively reshuffled enhancer order, preserve expression patterns but alter expression levels in a tissue-specific manner. DNA accessibility and chromatin marks in these synthetic domains do not correspond to the observed changes in expression level. In contrast, embedding the same enhancers in artificial, reversed “inter-enhancer sequences” causes a drastic loss of expression through CpG-driven epigenetic repression. A synthetic domain with artificial, CpG-free inter-enhancer sequences and native enhancer spacing and order recruits more active chromatin marks and permits near-physiological expression. 
Thus, our results suggest that tissue-specificity is encoded primarily in the enhancer sequence, while inter-enhancer sequences, enhancer spacing and order are important for the expression level. Together, these results establish parameters that enable rational design of synthetic regulatory domains for biotechnology and biomedicine.


## Contents

| Folder | Description |
|---|---|
| [`SynSNPsplit`](SynSNPsplit/) | Allele-specific analysis of a synthetic locus versus the endogenous locus with SNPsplit: read mapping, allele assignment and signal tracks (bigWigs). See [SynSNPsplit/README.md](SynSNPsplit/README.md) for installation and usage. |
| [`RNAseq`](RNAseq/) | Differential gene expression analysis and comparison of mCherry:*Ihh* ratios across constructs. |
| [`allelicQuants`](allelicQuants/) | Allele-specific quantifications of ATAC-seq and CUT&Tag data using probabilistic estimates. |
| [`mkRef`](mkRef/) | Markdown step-by-steps of how the custom references were built for allele-specific analyses. |
| [`src`](src/) | Pipelines for sequencing data alignment and quantification. |


## Getting started

```bash
git clone https://github.com/IbrahimLab-Repo/Magg_et_al2026.git
cd Magg_et_al2026/SynSNPsplit
```

To use the SynSNPsplit reads visualisation pipeline, follow [SynSNPsplit/README.md](SynSNPsplit/README.md).

## Citation

**Sequence Composition and enhancer arrangement in synthetic regulatory domains modulate expression level but not tissue-specificity** <br>
> Magg *et al.* (2026) in preparation – the full reference will be added upon publication.


## Contact

For questions, please open an issue on GitHub or contact the authors listed in the README of each folder.


## License

A license will be added before public release.
