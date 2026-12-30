# Shared functions for the CmeCUT&Tag downstream workflow.
# Author: Christopher William Lee

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(rtracklayer)
  library(dplyr)
})

ANNOTATION_LEVELS <- c("Promoter", "5' UTR", "Exon", "Intron", "3' UTR",
                       "Downstream", "Distal Intergenic", "Other")
CPG_LEVELS <- c("CpG Island", "Shore", "Shelf", "Open Sea")

#' Read a MACS broadPeak/narrowPeak file (0-based BED) into 1-based GRanges.
read_peaks <- function(path) {
  x <- read.table(path, sep = "\t", quote = "", comment.char = "#",
                  stringsAsFactors = FALSE)
  if (ncol(x) < 9) {
    stop(path, ": expected at least 9 columns (broadPeak), found ", ncol(x))
  }
  GRanges(x[[1]], IRanges(x[[2]] + 1L, x[[3]]),
          name = x[[4]], signalValue = x[[7]], qValue = x[[9]])
}

#' Read chromosome sizes as a named integer vector.
read_chrom_sizes <- function(path) {
  x <- read.table(path, sep = "\t", stringsAsFactors = FALSE)
  setNames(as.integer(x[[2]]), x[[1]])
}

#' Stop if two objects share no chromosome names (e.g. "chr1" versus "1").
check_seqnames <- function(x, y, label_x, label_y) {
  shared <- intersect(as.character(unique(seqnames(x))),
                      as.character(unique(seqnames(y))))
  if (length(shared) == 0) {
    stop(label_x, " and ", label_y, " share no chromosome names. ",
         "Check that both use the same genome build and naming style.")
  }
  invisible(shared)
}

#' Drop peaks that overlap a blacklisted region.
remove_blacklisted <- function(peaks, blacklist) {
  peaks[!overlapsAny(peaks, blacklist, ignore.strand = TRUE)]
}

#' Blacklist plus, unless `genome` is "none", the assembly gaps of that genome.
#' The gap tables of the common assemblies, hg38 included, ship with rGREAT.
excluded_regions <- function(blacklist, genome, chroms) {
  if (genome == "none") return(blacklist)
  suppressWarnings(c(blacklist, rGREAT::getGapFromUCSC(genome, chroms)))
}

#' Collapse ChIPseeker's detailed annotation strings into broad classes.
group_annotation <- function(annotation) {
  group <- case_when(
    grepl("^Promoter", annotation)          ~ "Promoter",
    grepl("^5' UTR", annotation)            ~ "5' UTR",
    grepl("^Exon", annotation)              ~ "Exon",
    grepl("^Intron", annotation)            ~ "Intron",
    grepl("^3' UTR", annotation)            ~ "3' UTR",
    grepl("^Downstream", annotation)        ~ "Downstream",
    grepl("^Distal Intergenic", annotation) ~ "Distal Intergenic",
    TRUE                                    ~ "Other"
  )
  factor(group, levels = ANNOTATION_LEVELS)
}

#' Read the UCSC cpgIslandExt table into GRanges.
read_cpg_islands <- function(path) {
  x <- read.table(path, sep = "\t", quote = "", stringsAsFactors = FALSE)
  GRanges(x[[2]], IRanges(x[[3]] + 1L, x[[4]]))
}

#' Classify peaks as CpG Island, Shore (0-2 kb), Shelf (2-4 kb) or Open Sea.
#' A peak that touches more than one class takes the one closest to an island.
classify_cpg <- function(peaks, islands, shore = 2000L, shelf = 2000L) {
  category <- rep("Open Sea", length(peaks))
  gap <- rep(Inf, length(peaks))
  hits <- distanceToNearest(peaks, islands, ignore.strand = TRUE)
  gap[queryHits(hits)] <- mcols(hits)$distance
  category[gap < shore + shelf] <- "Shelf"
  category[gap < shore] <- "Shore"
  category[overlapsAny(peaks, islands, ignore.strand = TRUE)] <- "CpG Island"
  factor(category, levels = CPG_LEVELS)
}

#' Percentage of peaks per class within each sample (absent classes are zero).
#' Working per sample stops deeply sequenced samples from dominating a group.
percent_by_sample <- function(df, class_col) {
  df |>
    count(sample_id, group, class = .data[[class_col]], name = "n",
          .drop = FALSE) |>
    group_by(sample_id, group) |>
    filter(sum(n) > 0) |>
    mutate(percent = 100 * n / sum(n)) |>
    ungroup()
}

#' Mean and standard deviation of the per-sample percentages in each group.
summarise_groups <- function(per_sample) {
  per_sample |>
    group_by(group, class) |>
    summarise(n_samples = n(), mean_percent = mean(percent),
              sd_percent = sd(percent), .groups = "drop")
}

#' Reference methylation over each peak, from CpG-level calls.
#' `cpgs` needs `coverage` and `percent` metadata columns (ENCODE bedMethyl).
#' Peaks without enough covered CpGs are reported as "Not covered", which is
#' different from being unmethylated.
reference_methylation <- function(peaks, cpgs, min_coverage = 5, min_cpgs = 3,
                                  methylated_at = 50) {
  cpgs <- cpgs[cpgs$coverage >= min_coverage]
  hits <- findOverlaps(peaks, cpgs, ignore.strand = TRUE)
  peak <- factor(queryHits(hits), levels = seq_along(peaks))
  cov <- cpgs$coverage[subjectHits(hits)]
  pct <- cpgs$percent[subjectHits(hits)]
  n_cpgs <- as.integer(table(peak))
  total <- as.numeric(tapply(cov, peak, sum, default = 0))
  level <- as.numeric(tapply(cov * pct, peak, sum, default = 0)) / total
  level[n_cpgs < min_cpgs] <- NA
  status <- case_when(
    is.na(level)           ~ "Not covered",
    level >= methylated_at ~ "Methylated in reference",
    TRUE                   ~ "Low methylation in reference"
  )
  data.frame(n_cpgs = n_cpgs, reference_percent = level, status = status)
}

#' Shared plot theme.
theme_report <- function() {
  ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(angle = 40, hjust = 1))
}

#' Bar plot of group means, with one point per sample.
plot_groups <- function(per_sample, title) {
  ggplot2::ggplot(per_sample,
                  ggplot2::aes(class, percent, fill = group)) +
    ggplot2::stat_summary(fun = mean, geom = "col",
                          position = ggplot2::position_dodge(0.8), width = 0.7) +
    ggplot2::geom_point(position = ggplot2::position_dodge(0.8), size = 1.2,
                        show.legend = FALSE) +
    ggplot2::scale_fill_manual(values = rep(c("#7FA6D6", "#E39B6D", "#8CBF9F",
                                              "#C3A2CF"), length.out = 24)) +
    ggplot2::labs(x = NULL, y = "Peaks per sample (%)", fill = "Group",
                  title = title) +
    theme_report()
}
