#!/usr/bin/env Rscript
# Module 5: compare peaks with a reference methylome (ENCODE bedMethyl).
# Author: Christopher William Lee

suppressPackageStartupMessages(library(optparse))
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script)), "utils.R"))

opt <- parse_args(OptionParser(option_list = list(
  make_option("--peaks", help = "peaks_annotated.csv from module 2"),
  make_option("--bedmethyl", help = "CpG bedMethyl: column 10 coverage, column 11 percent"),
  make_option("--min_coverage", type = "integer", default = 5L),
  make_option("--min_cpgs", type = "integer", default = 3L),
  make_option("--methylated_at", type = "double", default = 50)
)))

peaks <- read.csv(opt$peaks)
gr <- GRanges(peaks$seqnames, IRanges(peaks$start, peaks$end))
reader <- if (grepl("\\.gz$", opt$bedmethyl)) "gzip -dc" else "cat"
x <- data.table::fread(cmd = paste(reader, shQuote(opt$bedmethyl)), select = c(1, 2, 3, 10, 11),
                       header = FALSE, col.names = c("chrom", "start", "end", "coverage", "percent"))
cpgs <- GRanges(x$chrom, IRanges(x$start + 1L, x$end),
                coverage = x$coverage, percent = x$percent)
check_seqnames(gr, cpgs, "Peaks", "reference methylome")

peaks <- cbind(
  peaks[c("sample_id", "group", "seqnames", "start", "end", "symbol")],
  reference_methylation(gr, cpgs, opt$min_coverage, opt$min_cpgs, opt$methylated_at))
write.csv(peaks, "peaks_vs_reference.csv", row.names = FALSE)
write.csv(percent_by_sample(peaks, "status"), "reference_status_by_sample.csv",
          row.names = FALSE)
