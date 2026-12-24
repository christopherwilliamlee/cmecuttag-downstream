#!/usr/bin/env Rscript
# Writes the synthetic test data in tests/data. Nothing here comes from a real
# genome, sample or participant: coordinates and gene names are made up.
# Run from the repository root: Rscript tests/make_test_data.R

set.seed(1)
out <- "tests/data"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
tab <- function(x, file) write.table(x, file.path(out, file), sep = "\t",
                                     quote = FALSE, row.names = FALSE, col.names = FALSE)

sizes <- c(chrA = 4000000L, chrB = 3000000L)
tab(data.frame(names(sizes), sizes), "chrom.sizes")

# One gene every 50 kb, each with three exons
genes <- do.call(rbind, lapply(names(sizes), function(chrom) {
  start <- seq(25001L, sizes[[chrom]] - 25000L, by = 50000L)
  data.frame(chrom, start, end = start + 8999L)
}))
genes$strand <- rep(c("+", "-"), length.out = nrow(genes))
genes$id <- sprintf("GENE%03d", seq_len(nrow(genes)))
gtf <- do.call(rbind, lapply(seq_len(nrow(genes)), function(i) {
  g <- genes[i, ]
  base <- sprintf('gene_id "%s"; gene_type "protein_coding"; gene_name "%s";', g$id, g$id)
  tx <- sprintf('%s transcript_id "%s.1";', base, g$id)
  data.frame(g$chrom, "synthetic", c("gene", "transcript", rep("exon", 3)),
             g$start + c(0L, 0L, 0L, 4000L, 8000L),
             g$start + c(8999L, 8999L, 999L, 4999L, 8999L),
             ".", g$strand, ".", c(base, tx, rep(tx, 3)))
}))
tab(gtf, "genes.gtf")

# CpG islands sit on the TSS of every second gene
tss <- ifelse(genes$strand == "+", genes$start, genes$end)
island <- seq(1, nrow(genes), by = 2)
tab(data.frame(585, genes$chrom[island], tss[island] - 500L, tss[island] + 500L,
               "CpG: 80", 1000, 80, 650, 16, 65, 0.8), "cpgIslandExt.txt")
tab(data.frame("chrA", 1000000L, 1010000L, "High Signal Region"), "blacklist.bed")

# Genes 1-20 form the set that the case samples are built to hit
sets <- list(TARGET_SET = genes$id[1:20], OTHER_SET_1 = genes$id[41:60],
             OTHER_SET_2 = genes$id[81:100])
writeLines(vapply(names(sets), function(n) {
  paste(c(n, paste("Synthetic", n), sets[[n]]), collapse = "\t")
}, ""), file.path(out, "gene_sets.gmt"))

write_peaks <- function(id, gene_index, n_background) {
  bg_chrom <- sample(names(sizes), n_background, TRUE, prob = sizes)
  chrom <- c(genes$chrom[gene_index], bg_chrom, "chrA")
  start <- c(tss[gene_index] - 200L + sample(-50:50, length(gene_index), TRUE),
             floor(runif(n_background) * (sizes[bg_chrom] - 1000)), 1002000)
  o <- order(chrom, start)
  n <- length(o)
  tab(data.frame(chrom[o], as.integer(start[o]), as.integer(start[o]) + 400L,
                 paste0(id, "_peak_", seq_len(n)), 100, ".",
                 round(runif(n, 3, 9), 2), 8, 5), paste0(id, ".broadPeak"))
}
samples <- data.frame(sample_id = c("case_1", "case_2", "control_1", "control_2"),
                      group = rep(c("case", "control"), each = 2))
for (id in samples$sample_id) {
  targets <- if (startsWith(id, "case")) 1:20 else sample(nrow(genes), 20)
  write_peaks(id, targets, 40)
}
samples$peaks <- paste0(samples$sample_id, ".broadPeak")  # relative to this sample sheet
write.csv(samples, file.path(out, "samplesheet.csv"), row.names = FALSE, quote = FALSE)

# Reference methylome: chrA is methylated, chrB is measured but unmethylated
# in its first half and has no coverage in its second half
pos <- list(chrA = seq(0L, sizes[["chrA"]] - 1L, by = 100L),
            chrB = seq(0L, sizes[["chrB"]] - 1L, by = 100L))
ref <- do.call(rbind, lapply(names(pos), function(chrom) {
  covered <- chrom == "chrA" | pos[[chrom]] < sizes[[chrom]] / 2
  data.frame(chrom, start = pos[[chrom]], end = pos[[chrom]] + 1L, ".", 0, "+",
             pos[[chrom]], pos[[chrom]] + 1L, "0,0,0",
             coverage = ifelse(covered, 20L, 0L),
             percent = ifelse(chrom == "chrA", 90L, 5L))
}))
con <- gzfile(file.path(out, "reference.bedMethyl.gz"), "w")
write.table(ref, con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
close(con)
