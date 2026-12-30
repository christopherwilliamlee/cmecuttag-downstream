#!/usr/bin/env Rscript
# Module 4: functional enrichment of one peak set with local GREAT.
# Author: Christopher William Lee

suppressPackageStartupMessages(library(optparse))
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script)), "utils.R"))
suppressPackageStartupMessages(library(rGREAT))

opt <- parse_args(OptionParser(option_list = list(
  make_option("--peaks", help = "peaks_annotated.csv from module 2"),
  make_option("--group", help = "Group to test, or 'all'"),
  make_option("--genes"), make_option("--chrom_sizes"), make_option("--blacklist"),
  make_option("--gene_sets", default = NULL,
              help = "GMT file using gene symbols; default is GO Biological Process"),
  make_option("--genome", default = "hg38",
              help = "Assembly whose gaps are excluded, or 'none' [%default]"),
  make_option("--fdr", type = "double", default = 0.05)
)))

peaks <- read.csv(opt$peaks)
if (opt$group != "all") peaks <- peaks[peaks$group == opt$group, ]
gr <- GRanges(peaks$seqnames, IRanges(peaks$start, peaks$end))
# The same region found in several samples is one region, not several
# independent hits: without this step the binomial test is inflated.
regions <- reduce(gr)

sizes <- read_chrom_sizes(opt$chrom_sizes)
genes <- read.csv(opt$genes) |>
  filter(gene_type == "protein_coding", !is.na(symbol)) |>
  distinct(symbol, .keep_all = TRUE)
gene_gr <- GRanges(genes$chrom, IRanges(genes$start, genes$end), genes$strand,
                   gene_id = genes$symbol)
domains <- extendTSS(gene_gr, seqlengths = sizes[seqlevels(gene_gr)], verbose = FALSE)

if (is.null(opt$gene_sets)) {
  suppressPackageStartupMessages(library(org.Hs.eg.db))
  go <- suppressMessages(AnnotationDbi::select(
    org.Hs.eg.db, keys(org.Hs.eg.db, "GOALL"), "SYMBOL", "GOALL"))
  go <- go[go$ONTOLOGYALL == "BP" & go$SYMBOL %in% genes$symbol, ]
  gene_sets <- lapply(split(go$SYMBOL, go$GOALL), unique)
  gene_sets <- gene_sets[lengths(gene_sets) >= 10 & lengths(gene_sets) <= 1000]
  labels <- AnnotationDbi::Term(GO.db::GOTERM[names(gene_sets)])
} else {
  gmt <- strsplit(readLines(opt$gene_sets), "\t")
  gene_sets <- setNames(lapply(gmt, `[`, -(1:2)), vapply(gmt, `[`, "", 1))
  labels <- setNames(vapply(gmt, `[`, "", 2), names(gene_sets))
}

# Regions that can never contain a peak do not belong in the background
exclude <- excluded_regions(granges(import(opt$blacklist, format = "BED")),
                            opt$genome, names(sizes))
exclude <- reduce(exclude[as.character(seqnames(exclude)) %in% seqlevels(domains)])

result <- great(regions, gene_sets, extended_tss = domains, exclude = exclude,
                verbose = FALSE)
table <- getEnrichmentTable(result)
table$description <- unname(labels[table$id])
# Regions left after the blacklist and the gaps are excluded: the n of the binomial test
table$regions_tested <- rep(result@n_total, nrow(table))
# Binomial test: corrects for the size of each gene's regulatory domain.
# Hypergeometric test: guards against one gene collecting many regions.
table$significant <- table$p_adjust < opt$fdr & table$p_adjust_hyper < opt$fdr
table <- table[order(!table$significant, table$p_adjust), ]
write.csv(table, paste0("enrichment_", opt$group, ".csv"), row.names = FALSE)
message(opt$group, ": ", length(gr), " peaks, ", length(regions), " regions, ",
        sum(table$significant), " significant terms")

top <- head(table[table$significant, ], 20)
if (nrow(top) > 0) {
  top$score <- -log10(pmax(top$p_adjust, 1e-300))
  top$label <- reorder(strtrim(top$description, 60), top$score)
  p <- ggplot2::ggplot(top, ggplot2::aes(score, label)) +
    ggplot2::geom_col(fill = "#4C78A8") +
    ggplot2::labs(x = expression(-log[10] ~ "adjusted binomial p"), y = NULL,
                  title = paste("Enriched gene sets:", opt$group)) +
    ggplot2::theme_bw(base_size = 11)
  ggplot2::ggsave(paste0("enrichment_", opt$group, ".png"), p, width = 8,
                  height = 1.6 + 0.24 * nrow(top), dpi = 300)
}
