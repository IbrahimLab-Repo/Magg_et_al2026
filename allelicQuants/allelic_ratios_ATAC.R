### Allelic quantifications of ATAC reads in synthetic landscape ###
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
count_dir <- "01_ATAC/data/counts/whole_locus" # salmon quantifications
construct_names <- c(
  Con8="SYNWT",
  Con3="CONDENSED",
  Con9="MINIMIZED",
  Con4="CLUSTERED",
  Con2="REVERSE",
  Con1="REVERSEnoCpG"
)
syn_col <- c(Limb="#5480c0", GI="#00a8a0")
bl6_col <- "#b9b8b8"


###################################
########### Load counts ###########
###################################
samples <- read.table(file.path(count_dir, "ATAC_metadata.txt"),
    sep="\t", header=TRUE, stringsAsFactors=FALSE)
samples <- samples %>% 
    mutate(idx=ifelse(genotype=="Con9", "idx9", "idx3"))
# split by index (reference for CON3 or CON9)
samples_by_idx <- split(samples, samples$idx)

txi <- lapply(samples_by_idx, function(x) {
  files <- setNames(file.path(count_dir, x$Run, "quant.sf"), x$name)
  stopifnot(all(file.exists(files)))
  tximport(files, type="salmon", txOut=TRUE)
})

# Extract counts and lengths
n <- length(txi)
counts_list <- vector("list", n)
cpm_list <- vector("list", n)

for (idx in seq_len(n)) {
        i <- txi[[idx]]
        # get feature counts and lengths
        cnt <- i$counts
        len <- i$length
        x <- cnt/len
        # counts per kilobase million
        lib.size <- colSums(x)
        cpm <- sweep(x, 2, lib.size, "/") * 1e6
        # rename columns based on samples_by_idx
        sample_names <- samples_by_idx[[idx]]$name
        run_order <- samples_by_idx[[idx]]$Run
        # match the order of columns in cnt/cpm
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

# Merge indices into single matrix
rownames(cpm_list$idx3) <- c("mm39", "Syn")
rownames(cpm_list$idx9) <- c("mm39", "Syn")
cpm <- do.call(cbind, cpm_list)
rownames(counts_list$idx3) <- c("mm39", "Syn")
rownames(counts_list$idx9) <- c("mm39", "Syn")
counts <- do.call(cbind, counts_list)

write.table(cpm, "data/dataframes/ATAC_CPKM_wholeLocus.txt",
    quote=FALSE, sep="\t", col.names=TRUE, row.names=TRUE)
write.table(counts, "data/dataframes/ATAC_wholeLocus_rawCounts.txt",
    quote=FALSE, sep="\t", col.names=TRUE, row.names=TRUE)


###################################
##### Calculate allelic ratio #####
###################################
# Allelic ratio (1=Bl6, 0=Syn)
ar <- (cpm[1,]+1) / ((cpm[1,] + cpm[2,])+2)
ar <- as.data.frame(ar)

ar.df <- ar %>% mutate(
    genotype=case_when(
            str_detect(rownames(.), "Con1") ~ "REVERSEnoCpG",
            str_detect(rownames(.), "Con2") ~ "REVERSE",
            str_detect(rownames(.), "Con3") ~ "CONDENSED",
            str_detect(rownames(.), "Con4") ~ "CLUSTERED",
            str_detect(rownames(.), "Con9") ~ "MINIMIZED",
            str_detect(rownames(.), "Con8") ~ "SYNWT")
    ) %>% 
    mutate(tissue=ifelse(grepl("L", rownames(.)),"Limb","GI")) %>%
    mutate(sort=ifelse(grepl("DC", rownames(.)), "CD", "mCh"))

write.table(ar.df, "data/dataframes/ATAC_AR_wholeLocus.txt",
    quote=FALSE, sep="\t", col.names=TRUE, row.names=TRUE)

# stacked barplot of mean allelic ratio, individual samples as points
stacked_df <- ar.df %>%
    group_by(genotype, tissue, sort) %>%
    summarise(Bl6=mean(ar), .groups="drop") %>%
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
    facet_wrap(~sort, nrow=2) +
    theme_classic() +
    theme(legend.title=element_blank(),
      axis.text.x=element_text(size=10, angle=45, hjust=1))
}

p_ar <- plot_grid(plot_ar("Limb"), plot_ar("GI"), align="h")
ggsave("img/ATAC_AR_wholeLocus.pdf", p_ar, width=6, height=5, units="in")


## statistical test
results <- ar.df %>%
  group_by(genotype, tissue, sort) %>%
  summarise(
    n=n(),
    estimate=mean(ar),
    p.value=if (n >= 2 && sd(ar) > 0) t.test(ar, mu=0.5)$p.value else NA_real_,
    .groups="drop"
  ) %>%
  mutate(padj=p.adjust(p.value, method="BH"))

write.table(results, "data/dataframes/ATAC_AR_wholeLocus_pvals.txt", 
    quote=FALSE, sep="\t", col.names=TRUE, row.names=TRUE)

