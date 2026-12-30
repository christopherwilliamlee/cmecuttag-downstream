#!/usr/bin/env Rscript
# Checks the results of `nextflow run . -profile test_hg38`.
# Usage: check_outputs_hg38.R results_test_hg38

dir <- commandArgs(TRUE)[1]
get <- function(...) read.csv(file.path(dir, ...))

# The expected numbers are exact: the peaks come from a fixed seed, and GENCODE, the blacklist
# and the package versions are pinned. If one of those changes, check why before updating them.
qc <- get("peak_qc.csv")
stopifnot(identical(qc$peaks_annotated, c(149L, 151L, 144L, 147L)))

# Every sample has one peak in each of 12 telomeres. The blacklist keeps them, so they
# reach the enrichment step, where only the exclusion of assembly gaps can remove them.
peaks <- get("distribution", "peaks_annotated.csv")
stopifnot(sum(grepl("_gap_", peaks$name)) == 4 * 12)

# Regions tested: without the gap exclusion these would be 245, 279 and 512.
# Rows: GO Biological Process terms reached by at least 5 regions (rGREAT's default).
groups <- c("case", "control", "all")
tables <- lapply(setNames(groups, groups),
                 function(g) get("enrichment", paste0("enrichment_", g, ".csv")))
stopifnot(
  identical(vapply(tables, function(x) unique(x$regions_tested), 1L),
            c(case = 233L, control = 262L, all = 495L)),
  identical(vapply(tables, nrow, 1L), c(case = 843L, control = 988L, all = 1789L)))

# GO terms are named, and the planted term is found in the cases and not in the controls.
# Its parent terms may be significant too.
planted <- "GO:0006120"
case <- tables$case
control <- tables$control
stopifnot(all(startsWith(case$id, "GO:")), !anyNA(case$description),
          isTRUE(case$significant[case$id == planted]),
          !any(control$significant[control$id == planted]))

context <- get("cpg_context", "peaks_cpg_context.csv")
stopifnot(any(context$cpg_context == "CpG Island"))
cat("All hg38 output checks passed\n")
