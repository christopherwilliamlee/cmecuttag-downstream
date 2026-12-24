#!/usr/bin/env Rscript
# Checks the results of `nextflow run . -profile test` against what the
# synthetic data were built to contain. Usage: check_outputs.R results_test

dir <- commandArgs(TRUE)[1]
get <- function(...) read.csv(file.path(dir, ...))

qc <- get("peak_qc.csv")
stopifnot(nrow(qc) == 4, all(qc$peaks_input == 61), all(qc$peaks_blacklisted >= 1),
          all(qc$peaks_annotated == qc$peaks_input - qc$peaks_blacklisted))

peaks <- get("distribution", "peaks_annotated.csv")
stopifnot(nrow(peaks) == sum(qc$peaks_annotated), !anyNA(peaks$symbol))

for (f in c("distribution/genomic_distribution_by_sample.csv",
            "cpg_context/cpg_context_by_sample.csv")) {
  x <- get(f)
  stopifnot(all(abs(tapply(x$percent, x$sample_id, sum) - 100) < 1e-6))
}

# The planted set is found in cases, is not found in controls, and nothing else is
case <- get("enrichment", "enrichment_case.csv")
control <- get("enrichment", "enrichment_control.csv")
stopifnot(identical(case$id[case$significant], "TARGET_SET"), !any(control$significant))

ref <- get("reference", "peaks_vs_reference.csv")
stopifnot(all(ref$status[ref$seqnames == "chrA"] == "Methylated in reference"),
          !any(ref$status[ref$seqnames == "chrB"] == "Methylated in reference"))
cat("All output checks passed\n")
