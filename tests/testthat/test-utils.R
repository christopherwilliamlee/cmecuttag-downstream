source("../../bin/utils.R")

gr <- function(start, end = start + 99, chrom = "chr1") GRanges(chrom, IRanges(start, end))

test_that("broadPeak starts are converted from 0-based to 1-based", {
  f <- tempfile()
  writeLines(paste("chr1", 100, 200, "p1", 50, ".", 4.2, 8, 5, sep = "\t"), f)
  p <- read_peaks(f)
  expect_equal(c(start(p), end(p), width(p)), c(101, 200, 100))
})

test_that("files that are not broadPeak are rejected", {
  f <- tempfile()
  writeLines("chr1\t100\t200", f)
  expect_error(read_peaks(f), "at least 9 columns")
})

test_that("only blacklisted peaks are removed", {
  expect_equal(start(remove_blacklisted(gr(c(1, 1000, 5000)), gr(1050))), c(1, 5000))
})

test_that("mismatched chromosome names stop the run", {
  expect_error(check_seqnames(gr(1), gr(1, chrom = "1"), "a", "b"), "share no chromosome")
})

test_that("annotation strings are grouped", {
  x <- c("Promoter (<=1kb)", "Intron (ENST1, intron 1 of 3)", "Exon (ENST1, exon 2 of 3)",
         "5' UTR", "3' UTR", "Downstream (<1kb)", "Distal Intergenic", "something else")
  expect_equal(as.character(group_annotation(x)),
               c("Promoter", "Intron", "Exon", "5' UTR", "3' UTR", "Downstream",
                 "Distal Intergenic", "Other"))
})

test_that("CpG classes change exactly at 2 kb and 4 kb", {
  island <- gr(10001, 11000)
  # distances to the island end: 0, 1999, 2000, 3999, 4000 bp
  peaks <- gr(11001 + c(0, 1999, 2000, 3999, 4000))
  expect_equal(as.character(classify_cpg(peaks, island)),
               c("Shore", "Shore", "Shelf", "Shelf", "Open Sea"))
  expect_equal(as.character(classify_cpg(gr(10950), island)), "CpG Island")
  expect_equal(as.character(classify_cpg(gr(9000), island)), "Shore")
})

test_that("a shelf next to a second island is called by the closest island", {
  islands <- gr(c(10001, 15001), c(11000, 16000))
  expect_equal(as.character(classify_cpg(gr(14000), islands)), "Shore")
})

test_that("peaks on chromosomes without islands are open sea", {
  p <- suppressWarnings(classify_cpg(gr(1, chrom = "chr2"), gr(1)))
  expect_equal(as.character(p), "Open Sea")
})

test_that("group summaries weigh samples equally, whatever their peak count", {
  df <- data.frame(
    sample_id = c(rep("deep", 100), "shallow"), group = "case",
    class = factor(c(rep("A", 100), "B"), levels = c("A", "B")))
  s <- summarise_groups(percent_by_sample(df, "class"))
  expect_equal(s$mean_percent, c(50, 50))
  expect_equal(s$n_samples, c(2, 2))
})

test_that("measured but unmethylated CpGs do not count as methylated", {
  cpgs <- c(gr(1 + 0:4 * 10, 1 + 0:4 * 10), gr(1001 + 0:4 * 10, 1001 + 0:4 * 10),
            gr(2001 + 0:4 * 10, 2001 + 0:4 * 10))
  cpgs$coverage <- rep(c(20, 20, 1), each = 5)
  cpgs$percent <- rep(c(90, 5, 90), each = 5)
  r <- reference_methylation(gr(c(1, 1001, 2001, 9001)), cpgs)
  expect_equal(r$status, c("Methylated in reference", "Low methylation in reference",
                           "Not covered", "Not covered"))
  expect_equal(r$reference_percent, c(90, 5, NA, NA))
})

test_that("reference methylation is weighted by coverage", {
  cpgs <- gr(c(1, 11, 21), c(1, 11, 21))
  cpgs$coverage <- c(10, 10, 80)
  cpgs$percent <- c(0, 0, 100)
  expect_equal(reference_methylation(gr(1), cpgs)$reference_percent, 80)
})

test_that("hg38 assembly gaps are excluded along with the blacklist", {
  blacklist <- gr(20000001, chrom = "chr13")
  x <- excluded_regions(blacklist, "hg38", "chr13")
  # the unsequenced short arm of chromosome 13
  expect_true(all(overlapsAny(gr(c(1000000, 15000000), chrom = "chr13"), x)))
  expect_true(overlapsAny(blacklist, x))
  expect_setequal(as.character(seqnames(x)), "chr13")
})

test_that("genome 'none' excludes only the blacklist", {
  blacklist <- gr(1)
  expect_identical(excluded_regions(blacklist, "none", "chr1"), blacklist)
})
