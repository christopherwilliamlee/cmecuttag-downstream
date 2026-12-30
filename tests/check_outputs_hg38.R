#!/usr/bin/env Rscript
# Checks the results of `nextflow run . -profile test_hg38`.
# Usage: check_outputs_hg38.R results_test_hg38

dir <- commandArgs(TRUE)[1]
get <- function(...) read.csv(file.path(dir, ...))

qc <- get("peak_qc.csv")
stopifnot(nrow(qc) == 4, all(qc$peaks_annotated > 100))

# GO Biological Process is used, its terms are named, and the planted term is found
# in the cases and not in the controls. Its parent terms may be significant too.
planted <- "GO:0006120"
case <- get("enrichment", "enrichment_case.csv")
control <- get("enrichment", "enrichment_control.csv")
stopifnot(nrow(case) > 100, all(startsWith(case$id, "GO:")), !anyNA(case$description),
          isTRUE(case$significant[case$id == planted]),
          !any(control$significant[control$id == planted]))

context <- get("cpg_context", "peaks_cpg_context.csv")
stopifnot(any(context$cpg_context == "CpG Island"))
cat("All hg38 output checks passed\n")
