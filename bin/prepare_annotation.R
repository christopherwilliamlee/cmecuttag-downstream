#!/usr/bin/env Rscript
# Module 0: build the transcript database and gene table from a GTF.
# Author: Christopher William Lee

suppressPackageStartupMessages(library(optparse))
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script)), "utils.R"))

opt <- parse_args(OptionParser(option_list = list(
  make_option("--gtf", help = "Gene annotation (GTF, optionally gzipped)"),
  make_option("--chrom_sizes", help = "Two-column chromosome sizes; other sequences are dropped")
)))

sizes <- read_chrom_sizes(opt$chrom_sizes)
gtf <- import(opt$gtf)
check_seqnames(gtf, GRanges(names(sizes), IRanges(1, sizes)), "GTF", "chromosome sizes")
gtf <- keepSeqlevels(gtf, intersect(names(sizes), seqlevels(gtf)),
                     pruning.mode = "coarse")
seqlengths(gtf) <- sizes[seqlevels(gtf)]

txdb <- suppressWarnings(txdbmaker::makeTxDbFromGRanges(gtf))
AnnotationDbi::saveDb(txdb, "txdb.sqlite")

genes <- gtf[gtf$type == "gene"]
# GENCODE calls this column gene_type and Ensembl calls it gene_biotype
type_col <- intersect(c("gene_type", "gene_biotype"), colnames(mcols(genes)))[1]
if (is.na(type_col)) stop("The GTF has neither gene_type nor gene_biotype.")
write.csv(data.frame(
  gene_id = genes$gene_id, symbol = genes$gene_name,
  gene_type = mcols(genes)[[type_col]], chrom = as.character(seqnames(genes)),
  start = start(genes), end = end(genes), strand = as.character(strand(genes))
), "genes.csv", row.names = FALSE)
message(length(genes), " genes written")
