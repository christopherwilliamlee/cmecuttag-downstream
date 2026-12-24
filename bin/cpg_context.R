#!/usr/bin/env Rscript
# Module 3: CpG island, shore, shelf and open sea context.
# Author: Christopher William Lee

suppressPackageStartupMessages(library(optparse))
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script)), "utils.R"))

opt <- parse_args(OptionParser(option_list = list(
  make_option("--peaks", help = "peaks_annotated.csv from module 2"),
  make_option("--cpg_islands", help = "UCSC cpgIslandExt table")
)))

peaks <- read.csv(opt$peaks)
gr <- GRanges(peaks$seqnames, IRanges(peaks$start, peaks$end))
islands <- read_cpg_islands(opt$cpg_islands)
check_seqnames(gr, islands, "Peaks", "CpG islands")
peaks$cpg_context <- suppressWarnings(classify_cpg(gr, islands))

per_sample <- percent_by_sample(peaks, "cpg_context")
write.csv(peaks[c("sample_id", "group", "seqnames", "start", "end", "symbol",
                  "cpg_context")], "peaks_cpg_context.csv", row.names = FALSE)
write.csv(per_sample, "cpg_context_by_sample.csv", row.names = FALSE)
write.csv(summarise_groups(per_sample), "cpg_context_by_group.csv", row.names = FALSE)
ggplot2::ggsave("cpg_context.png", plot_groups(per_sample, "CpG context of peaks"),
                width = 6, height = 4.5, dpi = 300)
