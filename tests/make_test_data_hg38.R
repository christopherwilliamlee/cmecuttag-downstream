#!/usr/bin/env Rscript
# Writes the synthetic peaks of the test_hg38 profile in tests/data/hg38. No sample or
# participant is involved: the peaks are placed from public gene coordinates and random numbers.
# Run from the repository root, with the GENCODE GTF that nextflow.config points to:
#   Rscript tests/make_test_data_hg38.R gencode.v47.primary_assembly.annotation.gtf.gz

suppressPackageStartupMessages({
  library(rtracklayer)
  library(org.Hs.eg.db)
})

set.seed(1)
out <- "tests/data/hg38"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
autosomes <- paste0("chr", 1:22)
s <- read.table("assets/hg38.chrom.sizes", sep = "\t")
sizes <- setNames(s[[2]], s[[1]])[autosomes]

# The planted set: GO:0006120, mitochondrial electron transport, NADH to ubiquinone
genes <- import(commandArgs(TRUE)[1], feature.type = "gene")
genes <- genes[genes$gene_type == "protein_coding" &
                 as.character(seqnames(genes)) %in% autosomes]
genes <- genes[!duplicated(genes$gene_name)]
members <- suppressMessages(AnnotationDbi::select(
  org.Hs.eg.db, "GO:0006120", "SYMBOL", "GOALL"))$SYMBOL
target <- genes[genes$gene_name %in% members]
tss <- ifelse(as.character(strand(target)) == "-", end(target), start(target))
tss_chrom <- as.character(seqnames(target))

# One peak in each of 12 telomeres (UCSC hg38 gap table) that the blacklist does not cover,
# so that only the exclusion of assembly gaps can remove them. 1-based gap starts.
gap_chrom <- paste0("chr", c(2, 6, 6, 8, 8, 9, 13, 14, 16, 17, 20, 22))
gap_start <- c(1, 1, 170795980, 1, 145128637, 1, 1, 107033719, 1, 83247442, 64434168, 1)
gap_peaks <- as.integer(gap_start + 4000)

write_peaks <- function(id, planted, n_background) {
  bg <- sample(autosomes, n_background, TRUE, prob = sizes)
  chrom <- c(if (planted) tss_chrom, bg)
  start <- c(if (planted) tss - 200L + sample(-50:50, length(tss), TRUE),
             floor(runif(n_background) * (sizes[bg] - 1000)))
  o <- order(chrom, start)
  n <- length(o)
  peaks <- data.frame(chrom = chrom[o], start = as.integer(start[o]),
                      end = as.integer(start[o]) + 400L,
                      name = paste0(id, "_peak_", seq_len(n)), score = 100, strand = ".",
                      signal = round(runif(n, 3, 9), 2), p = 8, q = 5)
  peaks <- rbind(peaks, data.frame(chrom = gap_chrom, start = gap_peaks, end = gap_peaks + 400L,
                                   name = paste0(id, "_gap_", seq_along(gap_peaks)),
                                   score = 100, strand = ".", signal = 5, p = 8, q = 5))
  write.table(
    peaks,
    file.path(out, paste0(id, ".broadPeak")),
    sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
samples <- data.frame(sample_id = c("case_1", "case_2", "control_1", "control_2"),
                      group = rep(c("case", "control"), each = 2))
for (id in samples$sample_id) {
  planted <- startsWith(id, "case")
  write_peaks(id, planted, if (planted) 100 else 100 + length(tss))
}
samples$peaks <- paste0(samples$sample_id, ".broadPeak")  # relative to this sample sheet
write.csv(samples, file.path(out, "samplesheet.csv"), row.names = FALSE, quote = FALSE)
message(length(target), " planted genes")
