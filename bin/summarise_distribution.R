#!/usr/bin/env Rscript
# Module 2: merge samples and summarise the genomic distribution.
# Author: Christopher William Lee

suppressPackageStartupMessages(library(optparse))
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script)), "utils.R"))

opt <- parse_args(OptionParser(), positional_arguments = c(1, Inf))
peaks <- bind_rows(lapply(sort(opt$args), read.csv))
peaks$annotation_group <- factor(peaks$annotation_group, levels = ANNOTATION_LEVELS)

per_sample <- percent_by_sample(peaks, "annotation_group")
write.csv(peaks, "peaks_annotated.csv", row.names = FALSE)
write.csv(per_sample, "genomic_distribution_by_sample.csv", row.names = FALSE)
write.csv(summarise_groups(per_sample), "genomic_distribution_by_group.csv",
          row.names = FALSE)
ggplot2::ggsave("genomic_distribution.png",
                plot_groups(per_sample, "Genomic distribution of peaks"),
                width = 7, height = 4.5, dpi = 300)
