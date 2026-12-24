#!/usr/bin/env Rscript
# Module 1: blacklist filtering and genomic annotation of one sample.
# Author: Christopher William Lee

suppressPackageStartupMessages(library(optparse))
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script)), "utils.R"))
suppressPackageStartupMessages(library(ChIPseeker))

opt <- parse_args(OptionParser(option_list = list(
  make_option("--sample_id"), make_option("--group"),
  make_option("--peaks", help = "MACS3 broadPeak file"),
  make_option("--blacklist", help = "BED file of regions to exclude"),
  make_option("--txdb"), make_option("--genes"),
  make_option("--promoter", type = "integer", default = 3000L,
              help = "Promoter window on each side of the TSS [%default]")
)))

peaks <- read_peaks(opt$peaks)
blacklist <- import(opt$blacklist, format = "BED")
txdb <- AnnotationDbi::loadDb(opt$txdb)
check_seqnames(peaks, GenomicFeatures::genes(txdb), opt$sample_id, "gene annotation")

kept <- remove_blacklisted(peaks, blacklist)
on_reference <- as.character(seqnames(kept)) %in% seqlevels(txdb)
kept <- keepSeqlevels(kept[on_reference],
                      unique(as.character(seqnames(kept[on_reference]))))
if (length(kept) == 0) stop(opt$sample_id, ": no peaks left after filtering.")

annotated <- as.data.frame(annotatePeak(
  kept, TxDb = txdb, tssRegion = c(-opt$promoter, opt$promoter), verbose = FALSE
))
genes <- read.csv(opt$genes)
annotated$symbol <- genes$symbol[match(annotated$geneId, genes$gene_id)]
annotated$annotation_group <- group_annotation(annotated$annotation)
annotated <- cbind(sample_id = opt$sample_id, group = opt$group, annotated)

write.csv(annotated, paste0(opt$sample_id, ".annotation.csv"), row.names = FALSE)
write.csv(data.frame(
  sample_id = opt$sample_id, group = opt$group, peaks_input = length(peaks),
  peaks_blacklisted = length(peaks) - length(remove_blacklisted(peaks, blacklist)),
  peaks_off_reference = sum(!on_reference), peaks_annotated = nrow(annotated)
), paste0(opt$sample_id, ".qc.csv"), row.names = FALSE)
