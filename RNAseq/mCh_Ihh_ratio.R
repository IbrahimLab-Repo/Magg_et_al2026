### Compare mCherry:Ihh expression ratio across different ###
suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
  library(ggplot2)
  library(cowplot)
  library(ggrepel)
  library(tibble)
  library(dplyr)
})


###################################
########## Configuration ##########
###################################
## set variables and palettes
construct_names <- c(
  Con8="SYNWT",
  Con3="CONDENSED",
  Con9="MINIMIZED",
  Con4="CLUSTERED",
  Con2="REVERSE",
  Con1="REVERSEnoCpG"
)
ref_gt <- "Con8"
alt_gt <- c("Con9", "Con1", "Con2", "Con3", "Con4")
wt_grey <- "#b9b8b8"
tissue_pal <- list(
  limb=c(light="#c4cce9", mid="#5480c0", dark="#224373"),
  GI=c(light="#c6dcda", mid="#00a8a0", dark="#02736d")
)
tissue_labels <- c(limb="Limb", GI="GI")


###################################
########### Load data #############
###################################
## load salmon counts
tx2g <- read.delim("indices/salmon/mm39_mCh.tx2g.tsv", header=FALSE, sep="\t")
count_dir <- "03_bulkRNA/data/counts"
samples <- read.table(file.path(count_dir,"RNA_metadata.txt"), header=TRUE)
rownames(samples) <- samples$name
# separate by tissue
samples.split <- split(samples, samples$tissue)

## make dds
dds_list <- lapply(samples.split, function(sample_group) {
  files <- setNames(file.path(count_dir, sample_group$Run, "quant.sf"), sample_group$name)
  stopifnot(all(file.exists(files)))
  txi <- tximport(files, type="salmon", tx2gene=tx2g)
  DESeqDataSetFromTximport(txi,
      colData=sample_group,
      design= ~sort+genotype)
})
# bind tissues
raw_counts <- do.call(cbind, lapply(dds_list, counts))
write.table(raw_counts, "data/dataframes/RNA_rawCounts.txt",
  quote=FALSE, sep="\t", col.names=TRUE, row.names=TRUE)


###################################
###### Normalisation and QC #######
###################################
## Check replicates
plot_pca <- function(dds, tissue) {
  pal <- tissue_pal[[tissue]]
  # variance stabilising transformation
  vsd <- vst(dds, blind=FALSE)
  # calculate PCs
  pca <- plotPCA(vsd, intgroup="genotype", returnData=TRUE)
  pv <- round(100 * attr(pca, "percentVar"))
  ggplot(pca, aes(PC1, PC2, color=genotype, shape=genotype, label=name)) +
    geom_point(size=3) +
    geom_text_repel(size=3, show.legend=FALSE, seed=1) +
    xlab(paste0("PC1: ", pv[1], "% variance")) +
    ylab(paste0("PC2: ", pv[2], "% variance")) +
    scale_shape_manual(values=c(Con8=16, Con1=18, Con2=20, Con3=18, Con4=20, Con9=20)) +
    scale_color_manual(values=c(
      Con8=wt_grey,
      Con1=pal[["light"]], Con2=pal[["light"]],
      Con3=pal[["mid"]],   Con4=pal[["mid"]],
      Con9=pal[["dark"]])) +
    ggtitle(paste(tissue_labels[[tissue]], "samples PCA")) +
    theme_classic() +
    theme(text=element_text(family="Arial", size=12))
}

### Fig Supp?
p_pca <- plot_grid(plot_pca(dds_list$limb, "limb"), plot_pca(dds_list$GI, "GI"), align="h")
ggsave("img/RNA_PCA_filteredSamples.png", p_pca,
  width=8, height=4, units="in")


## Normalisation 
# remove lowly expressed genes
dds_list <- lapply(dds_list, function(d) d[rowSums(counts(d))>=10,])
# DESeq2 normalisation
dds_norm <- lapply(dds_list, DESeq)
saveRDS(dds_norm, "data/Rdata/dds_norm.rds")


###################################
###### mCherry to Ihh ratio #######
###################################
# wrapper to get counts dataframe
norm_counts_df <- function(tissue, genes) {
  d <- dds_norm[[tissue]]
  d <- d[, ratio_keep(d)]
  nc <- counts(d, normalized=TRUE)[genes, , drop=FALSE]
  data.frame(
    sample=colnames(d),
    genotype=factor(unname(construct_names[as.character(d$genotype)]),
                      levels=unname(construct_names)),
    tissue=tissue_labels[[tissue]],
    t(nc),
    row.names=NULL, check.names=FALSE
  )
}

# ratio with Ihh as denominator (Ihh=stationary)
df <- bind_rows(lapply(c("limb", "GI"), norm_counts_df, genes=c("Ihh", "mCherry"))) %>%
  transmute(sample, value=mCherry/Ihh, genotype, tissue, Ihh, mCh=mCherry)
write.table(df, "data/dataframes/RNA_mChIhhRatio.txt",
  quote=FALSE, sep="\t", col.names=TRUE, row.names=FALSE)


### Fig 2g & 4g & 5h
plot_ratio <- function(tissue) {
  pal <- tissue_pal[[tissue]]
  lab <- tissue_labels[[tissue]]
  d <- filter(df, tissue == lab)
  wt <- d$value[d$genotype == "SYNWT"]
  n_alt <- length(construct_names) - 1
  ggplot(d, aes(x=genotype, y=value, fill=genotype, col=genotype)) +
    # SYNWT range and median as reference
    annotate("rect", xmin=-Inf, xmax=Inf, ymin=min(wt), ymax=max(wt),
      fill="grey80", alpha=0.25) +
    geom_hline(yintercept=median(wt), linetype="dashed", colour="grey50") +
    geom_boxplot(outlier.shape=NA) +
    scale_fill_manual(values=setNames(c(wt_grey, rep(pal[["light"]], n_alt)), construct_names)) +
    scale_color_manual(values=setNames(c("grey30", rep(pal[["mid"]], n_alt)), construct_names)) +
    ggtitle(paste(lab, "mCherry:Ihh ratio")) +
    labs(x="construct", y="mCherry:Ihh") +
    theme_classic() +
    theme(axis.text.x=element_text(size=10, angle=45, hjust=1),
      axis.text.y=element_text(size=10),
      legend.position="none")
}
for (tissue in names(tissue_labels)) {
  ggsave(paste0("img/RNA_mChIhhRatio_", tissue_labels[[tissue]], ".pdf"),
    plot_ratio(tissue), width=2.5, height=4, units="in")
}


## Stats (Welch two-sample t-test)
pvals <- bind_rows(lapply(split(df, df$tissue), function(d) {
  wt <- d$value[d$genotype == "SYNWT"]
  bind_rows(lapply(setdiff(levels(d$genotype), "SYNWT"), function(g) {
    x <- d$value[d$genotype == g]
    data.frame(
      tissue=d$tissue[1],
      genotype=g,
      mean_wt=mean(wt),
      mean_g=mean(x),
      p.value=t.test(wt, x)$p.value
    )
  }))
}))
pvals$padj <- p.adjust(pvals$p.value, method="BH")
write.table(pvals, "data/dataframes/RNA_mChIhhRatio_pvals.txt", 
  quote=FALSE, sep="\t", col.names=TRUE, row.names=FALSE)


###################################
####### Is Nhej1 affected? ########
###################################
## calculate DE
# Contrast synWT to alternate constructs
res_de <- lapply(dds_mch, function(d) {
  out <- lapply(alt_genotypes, function(g)
    results(d, contrast=c("genotype", ref_genotype, g),
      alpha=0.05, lfcThreshold=0.5))
  setNames(out, paste0(ref_genotype, "_vs_", alt_genotypes))
})
res_flat <- unlist(res_de, recursive=FALSE)
# Filter by p vals and LFC
filter_dataframe <- function(x) {
  as.data.frame(x) %>%
    rownames_to_column(var="gene") %>%
    as_tibble() %>%
    filter(padj < 0.05, abs(log2FoldChange) > 0.5) %>%
    arrange(dplyr::desc(log2FoldChange))
}
f.res <- lapply(res_flat, filter_dataframe)
# save
saveRDS(f.res, "data/Rdata/DEGs-lfc05-results-filtered.rds")


## Plot Nhej1 expression levels for reference
# get the normalised counts
to.plot <- bind_rows(lapply(c("limb", "GI"), norm_counts_df, genes="Nhej1"))

### Fig S???
p_nhej1 <- ggplot(to.plot, aes(x=genotype, y=log10(Nhej1), fill=tissue, col=tissue)) +
  geom_boxplot(outlier.shape=NA) +
  scale_fill_manual(values=c(GI=tissue_pal$GI[["light"]], Limb=tissue_pal$limb[["light"]])) +
  scale_color_manual(values=c(GI=tissue_pal$GI[["mid"]], Limb=tissue_pal$limb[["mid"]])) +
  facet_wrap(~tissue, nrow=2) +
  labs(x="", y="Log10 relative expression") +
  theme_classic() +
  theme(axis.text.x=element_text(angle=45, hjust=1, size=12),
    axis.title.y=element_text(size=12))
ggsave("img/Nhej1Expression_boxplot.pdf", p_nhej1, width=2.5, height=4, units="in")

