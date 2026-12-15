### Allelic ratio across the synIhh locus core promoter (ATAC + CUT&Tag), ###
suppressPackageStartupMessages({
  library(tximport)
  library(ggplot2)
  library(tidyr)
  library(dplyr)
})


###################################
########## Configuration ##########
###################################
assays <- list(
  ATAC=list(count_dir="01_ATAC/data/counts/tiled_locus",
              metadata="ATAC_metadata.txt"),
  CnT=list(count_dir="02_CutnTag/data/counts/tiled_locus",
              metadata="CUTnTag_metadata.txt")
)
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
mod_levels <- c("ATAC", unname(mod_names))
tissue_names <- c(GI="GI", L="Limb") 
# Palettes
bl6_col <- "#b9b8b8"
tissue_pal <- list(
  Limb=c(light="#c4cce9", mid="#5480c0"),
  GI=c(light="#c6dcda", mid="#00a8a0")
)

match_label <- function(x, lookup) {
  hit <- matrix(sapply(names(lookup), grepl, x=x, fixed=TRUE), nrow=length(x))
  unname(lookup[apply(hit, 1, function(h) if (any(h)) which(h)[1] else NA)])
}


###################################
###### Quantify allelic reads #####
###################################
# define functions
allelic_long <- function(cnt, cpm) {
  to_long <- function(m, value) {
    setNames(as.data.frame(as.table(m), stringsAsFactors=FALSE), c("tx", "sample", value))
  }
  full_join(to_long(cnt, "count"), to_long(cpkm, "cpkm"), by=c("tx", "sample")) %>%
    mutate(allele=sub("_.*", "", tx),
           feat=sub("^(mm39|Syn)_", "", tx)) %>%
    select(-tx) %>%
    pivot_wider(names_from=allele, values_from=c(count, cpm))
}
quantify_assay <- function(assay) {
  cfg <- assays[[assay]]
  samples <- read.table(file.path(cfg$count_dir, cfg$metadata),
    sep="\t", header=TRUE, stringsAsFactors=FALSE)
  # salmon index: Con9 against the Con9 reference, all others against Con3
  samples$idx <- ifelse(samples$genotype == "Con9", "idx9", "idx3")
  samples_by_idx <- split(samples, samples$idx)
  txi <- lapply(samples_by_idx, function(df) {
    files <- file.path(cfg$count_dir, df$Run, "quant.sf")
    names(files) <- df$Run
    stopifnot(all(file.exists(files)))
    tximport(files, type="salmon", txOut=TRUE)
  })
  
  # Extract counts and lengths
  n <- length(txi)
  counts_list <- vector("list", n)
  cpkm_list <- vector("list", n)
  
  for (idx in seq_len(n)) {
    i <- txi[[idx]]
    # get counts and lengths
    cnt <- i$counts
    len <- i$length
    x <- cnt / len
    # CPM
    lib.size <- colSums(x)
    cpm <- sweep(x, 2, lib.size, "/") * 1e6
    # rename columns based on samples_by_idx
    sample_names <- samples_by_idx[[idx]]$name
    run_order <- samples_by_idx[[idx]]$Run
    # make sure to match the order of columns 
    matched_names <- sample_names[match(colnames(cnt), run_order)]
    stopifnot(!anyNA(matched_names))
    colnames(cpm) <- matched_names
    colnames(cnt) <- matched_names
    # subset for allelic reads
    keep <- rownames(cnt)[grep("^(mm39_|Syn_)", rownames(cnt))]
    cpm_list[[idx]] <- cpm[keep, , drop=FALSE]
    counts_list[[idx]] <- cnt[keep, , drop=FALSE]
  }
  names(cpm_list) <- names(txi)
  names(counts_list) <- names(txi)

# Take index matrices and make single table
bind_rows(lapply(names(txi), function(ix) {
    allelic_long(counts_list[[ix]], cpkm_list[[ix]]) %>% mutate(idx=ix)
  })) %>%
    left_join(select(samples, sample=name, geno_id=genotype), by="sample") %>%
    mutate(
      assay=assay,
      genotype=factor(unname(construct_names[geno_id]), levels=unname(construct_names)),
      tissue=match_label(sample, tissue_names),
      sort=ifelse(grepl("DC", sample), "CD", "mCh"),
      mod=if (assay == "ATAC") "ATAC" else match_label(sample, mod_names)
    ) %>%
    select(-geno_id)
}

ar.df <- bind_rows(lapply(names(assays), quantify_assay)) %>%
  mutate(
    mod=factor(mod, levels=mod_levels),
    totcpm=cpm_mm39 + cpm_Syn,
    # allelic ratio (1=Bl6, 0=Syn)
    allelic_ratio=(cpm_mm39 + 1) / (totcpm + 2)
  ) %>%
  select(assay, sample, idx, genotype, tissue, sort, mod, feat, allelic_ratio)

write.table(ar.df, "data/dataframes/TiledATAC-ps1-AR.txt", 
    quote=FALSE, sep="\t", col.names=TRUE, row.names=FALSE)


###################################
###### Core promoter (IhhCP) ######
###################################
cp <- ar.df %>% filter(feat == "IhhCP", tissue %in% names(tissue_pal))

## Stacked barplots: mean allelic ratio, samples as points
plot_stacked <- function(sort_name, mod_name) {
  pts <- filter(cp, sort == sort_name, mod == mod_name)
  bars <- pts %>%
    group_by(genotype, tissue, feat) %>%
    summarise(Bl6=mean(allelic_ratio), .groups="drop") %>%
    mutate(Syn=1 - Bl6) %>%
    pivot_longer(c(Bl6, Syn), names_to="part", values_to="height") %>%
    # first level stacks on top: Syn on top, Bl6 at the bottom
    mutate(fill_key=factor(if_else(part == "Bl6", "Bl6", paste0("Syn_", tissue)),
                             levels=c("Syn_Limb", "Syn_GI", "Bl6")))

  ggplot(pts, aes(x=genotype)) +
    geom_col(data=bars, aes(y=height, fill=fill_key), width=0.6, color="white") +
    geom_point(aes(y=allelic_ratio),
      position=position_jitter(width=0.1, height=0, seed=1), size=1.4) +
    geom_hline(yintercept=0.5, linetype="dashed", color="grey18") +
    scale_fill_manual(values=c(Syn_Limb=tissue_pal$Limb[["mid"]],
                                 Syn_GI=tissue_pal$GI[["mid"]],
                                 Bl6=bl6_col)) +
    scale_x_discrete(drop=FALSE) +
    scale_y_continuous(breaks=seq(0, 1, 0.25)) +
    coord_cartesian(ylim=c(0,1)) +
    facet_grid(feat ~ tissue) +
    labs(y="Allelic Ratio", x="", title=paste(mod_name, "-", sort_name)) + 
    theme_classic() +
    theme(legend.title=element_blank(),
      axis.text.x=element_text(size=9, angle=45, hjust=1),
      strip.background=element_rect(color="black", fill="white", linewidth=0.8),
      strip.text=element_text(size=12),
      panel.spacing=unit(1.2, "lines"),
      plot.margin=margin(t=10, r=10, b=10, l=20))
}

fig_size <- list(mCh=c(w=8, h=4.5), CD=c(w=4, h=4))
for (s in names(fig_size)) {
  for (m in levels(droplevels(cp$mod[cp$sort == s]))) {
    ggsave(sprintf("img/SynIhh-%sAR-CP-ps1-%s.pdf", s, m)),
      plot_stacked(s, m), width=fig_size[[s]][["w"]], height=fig_size[[s]][["h"]], units="in")
  }
}


## Allelic ratio normalised to the SYNWT mean (per tissue, sort and mark)
cp_norm <- cp %>%
  group_by(tissue, sort, mod) %>%
  mutate(SynWT_mean=mean(allelic_ratio[genotype == "SYNWT"]),
         SynWT_norm=allelic_ratio / SynWT_mean) %>%
  ungroup()
no_wt <- cp_norm %>% filter(!is.finite(SynWT_norm)) %>% distinct(tissue, sort, mod)
if (nrow(no_wt) > 0) {
  message("No SYNWT samples, dropped from normalised plots:\n",
          paste(capture.output(print(as.data.frame(no_wt))), collapse="\n"))
}
cp_norm <- filter(cp_norm, is.finite(SynWT_norm))

### Fig 3b & 5d
plot_norm <- function(tis) {
  d <- filter(cp_norm, tissue == tis)
  pal <- tissue_pal[[tis]]
  n_alt <- length(construct_names) - 1
  # SYNWT range per panel (sort x mark)
  wt_stats <- d %>%
    filter(genotype == "SYNWT") %>%
    group_by(sort, mod) %>%
    summarise(ymin=min(SynWT_norm), ymax=max(SynWT_norm), .groups="drop")

  ggplot(d, aes(x=genotype, y=SynWT_norm, fill=genotype, col=genotype)) +
    geom_rect(data=wt_stats, aes(xmin=-Inf, xmax=Inf, ymin=ymin, ymax=ymax),
      inherit.aes=FALSE, fill="grey80", alpha=0.25) +
    geom_hline(yintercept=1, linetype="dashed", colour="grey50") +
    geom_boxplot(outlier.shape=NA) +
    geom_point(size=1.8) +
    scale_fill_manual(values =setNames(c(bl6_col,  rep(pal[["light"]], n_alt)), construct_names)) +
    scale_color_manual(values=setNames(c("grey30", rep(pal[["mid"]],   n_alt)), construct_names)) +
    facet_wrap(~ sort + mod) +
    labs(x="construct", y="SynX:SynWT Allelic Ratio",
         title=paste(tis, "- normalised to SYNWT average")) +
    theme_classic() +
    theme(axis.text.x=element_text(size=10, angle=45, hjust=1),
      axis.text.y=element_text(size=10),
      legend.position="none")
}

for (tis in names(tissue_pal)) {
  ggsave(paste0("img/SynIhh-CP-SynWTnorm-", tis, ".pdf"),
    plot_norm(tis), width=10, height=7, units="in")
}
