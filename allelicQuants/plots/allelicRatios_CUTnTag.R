### Allelic quantifications of CUT&Tag reads in synIhh ###
suppressPackageStartupMessages({
  library(tximport)
  library(ggplot2)
  library(cowplot)
  library(tidyr)
  library(dplyr)
})


###################################
########## Configuration ##########
###################################
count_dir <- "02_CutnTag/data/counts/whole_locus" # salmon quantifications
construct_names <- c(
  Con8="SYNWT",
  Con3="CONDENSED",
  Con9="MINIMIZED",
  Con4="CLUSTERED",
  Con2="REVERSE",
  Con1="REVERSEnoCpG"
)
mod_names <- c(
  K4me3="H3K4me3",
  K4me1="H3K4me1",
  K27ac="H3K27ac",
  K27me3="H3K27me3",
  H2AUb="H2AUb",
  K9me3="H3K9me3"
)
tissue_names <- c(GI="GI", mES="mESC", L="Limb")
syn_col <- c(Limb="#5480c0", GI="#00a8a0")
bl6_col <- "#b9b8b8"

match_label <- function(x, lookup) {
  hit <- sapply(names(lookup), grepl, x=x, fixed=TRUE)
  hit <- matrix(hit, nrow=length(x))
  unname(lookup[apply(hit, 1, function(h) if (any(h)) which(h)[1] else NA)])
}


###################################
########### Load counts ###########
###################################
samples <- read.table(file.path(count_dir, "CUTnTag_metadata.txt"), 
  sep="\t", header=TRUE, stringsAsFactors=FALSE)
samples <- samples %>% 
  mutate(idx=ifelse(genotype=="Con9", "idx9", "idx3"))
# split by index
samples_by_idx <- split(samples, samples$idx)

txi <- lapply(samples_by_idx, function(s) {
  files <- setNames(file.path(count_dir, s$Run, "quant.sf"), s$name)
  stopifnot(all(file.exists(files)))
  tximport(files, type="salmon", txOut=TRUE)
})

# Extract counts and lengths
n <- length(txi)
counts_list <- vector("list", n)
cpm_list <- vector("list", n)

for (idx in seq_len(n)) {
    i <- txi[[idx]]
    # get counts and lengths
    cnt <- i$counts
    len <- i$length
    x <- cnt / len
    # CPKM
    lib.size <- colSums(x)
    cpm <- sweep(x, 2, lib.size, "/") * 1e6
    # rename columns based on samples_by_idx
    sample_names <- samples_by_idx[[idx]]$name
    run_order <- samples_by_idx[[idx]]$Run
    # make sure to match the order of columns in cnt/cpm
    matched_names <- sample_names[match(colnames(cnt), run_order)]
    colnames(cpm) <- matched_names
    colnames(cnt) <- matched_names
    # subset for allelic reads
    keep <- rownames(cnt)[grep("^(mm39_|Syn_)", rownames(cnt))]
    cpm_list[[idx]] <- cpm[keep, , drop=FALSE]
    counts_list[[idx]] <- cnt[keep, , drop=FALSE]
}
names(cpm_list) <- names(txi)
names(counts_list) <- names(txi)

# Merge indices
rownames(cpm_list$idx3) <- c("mm39", "Syn")
rownames(cpm_list$idx9) <- c("mm39", "Syn")
cpm <- do.call(cbind, cpm_list)
rownames(counts_list$idx3) <- c("mm39", "Syn")
rownames(counts_list$idx9) <- c("mm39", "Syn")
counts <- do.call(cbind, counts_list)

write.table(cpm, "data/dataframes/CnT_CPM_wholeLocus.txt",
  quote=FALSE, sep="\t", col.names=TRUE, row.names=TRUE)
write.table(counts, "data/dataframes/CnT_wholeLocus_rawCounts.txt",
  quote=FALSE, sep="\t", col.names=TRUE, row.names=TRUE)


###################################
##### Calculate allelic ratio #####
###################################n
ar <- (cpm[1,]+1) / ((cpm[1,] + cpm[2,])+2)
ar.df <- data.frame(sample=names(ar), value=unname(ar)) %>% 
  mutate(
  genotype=factor(match_label(sample, construct_names), levels=unname(construct_names)),
  tissue=factor(match_label(sample, tissue_names), levels=unname(tissue_names)),
  sort=ifelse(grepl("DC", sample), "CD", "mCh"),
  mod=factor(match_label(sample, mod_names), levels=unname(mod_names))
  )

write.table(ar.df, "data/dataframes/CnT_AR_wholeLocus.txt",
    quote=FALSE, sep="\t", col.names=TRUE, row.names=TRUE)


## plot
# stacked barplot of allelic ratios
stacked_df <- ar.df %>%
  group_by(genotype, tissue, sort, mod) %>%
  summarise(Bl6=mean(value), .groups="drop") %>%
  mutate(Syn=1-Bl6) %>%
  pivot_longer(cols=c(Bl6, Syn), names_to="part", values_to="height") %>%
  mutate(part=factor(part, levels=c("Syn", "Bl6")))

### Fig 3g & 4h & 5e
plot_ar <- function(tis) {
  ggplot(filter(ar.df, tissue == tis), aes(x=genotype)) +
    geom_col(data=filter(stacked_df, tissue == tis),
      aes(y=height, fill=part), width=0.6, color="white") +
    geom_point(aes(y=ar), size=.8) +
    geom_hline(yintercept=0.5, linetype="dashed", color="grey18") +
    scale_fill_manual(values=c(Bl6=bl6_col, Syn=syn_col[[tis]])) +
    labs(y="Allelic Ratio", x="", title=paste(tis, "allelic ratios by construct")) +
    coord_cartesian(ylim=c(0, 1)) +
    facet_grid(sort ~ mod) +
    theme_classic() +
    theme(legend.title=element_blank(),
      axis.text.x=element_text(size=10, angle=45, hjust=1))
}

for (tis in c("Limb", "GI")) {
  ggsave(f_plot(tis), plot_ar(tis), width=8, height=5, units="in")
}


## statistical test
results <- ar.df %>%
  group_by(genotype, tissue, sort, mod) %>%
  summarise(
    n=n(),
    estimate=mean(ar),
    p.value=if (n >= 2 && sd(ar) > 0) t.test(ar, mu=0.5)$p.value else NA_real_,
    .groups="drop"
  ) %>%
  mutate(padj=p.adjust(p.value, method="BH"))

write.table(results, "data/dataframes/CnT_AR_wholeLocus_pvals.txt", 
  quote=FALSE, sep="\t", col.names=TRUE, row.names=TRUE)


