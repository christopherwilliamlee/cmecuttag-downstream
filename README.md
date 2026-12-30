# CmeCUT&Tag downstream

A Nextflow workflow that takes the peaks of a CUT&Tag experiment targeting methylated DNA and
answers three questions about them: where in the genome they fall, how they sit relative to CpG
islands, and which gene sets they are enriched for. It compares groups of samples, such as cases
and controls.

Written for a study of DNA methylation in peripheral blood, where alignment and peak calling are done
upstream and this workflow starts from the resulting `broadPeak` files.

## Run the test, which needs no data

```bash
nextflow run . -profile test,conda     # or -profile test,docker
Rscript tests/check_outputs.R results_test
```

No real data is needed: everything the test reads is in `tests/data`, which is synthetic. It has two
chromosomes, 138 genes, and four samples in which the case peaks were planted on the TSS of a known
set of genes. `tests/check_outputs.R` asserts that the workflow finds that set in the cases, finds
nothing in the controls, and that the counts add up.
`tests/make_test_data.R` writes the data and shows exactly what was planted.

A second test, `test_hg38`, runs synthetic peaks against the default public references, which it
downloads. It covers what the first one cannot: Gene Ontology enrichment (no `--gene_sets`) and the
exclusion of the hg38 assembly gaps. The case peaks are planted on the 42 genes of GO:0006120,
and every sample has peaks in 12 telomeres that only the gap exclusion can remove.

```bash
nextflow run . -profile test_hg38,conda
Rscript tests/check_outputs_hg38.R results_test_hg38
```

Continuous integration (`.github/workflows/ci.yml`) runs the unit tests and both tests, with conda and
again inside the Docker image.

The first run also builds the environment, which is R plus the Bioconductor packages, about 3 GB on
disk. How long that takes depends mostly on the connection and the disk. Nextflow
shows no progress while it happens, and the environment is cached for later runs.

Under WSL, keep the environment and the work directory on the Linux filesystem. On `/mnt/c` or
`/mnt/d`, where thousands of small files are slow to write, the build can take longer than the
twenty minutes Nextflow allows by default (the profiles here raise that to two hours):

```bash
export NXF_CONDA_CACHEDIR=$HOME/.nextflow-conda
nextflow run . -profile test,conda -w $HOME/nf-work
```

If R is not installed outside the environment, use the one inside it for the check:
`$HOME/.nextflow-conda/env-*/bin/Rscript tests/check_outputs.R results_test`.

To watch the environment being built, create it with conda first and run the workflow inside it:

```bash
conda env create -y -p $HOME/envs/cmecuttag -f envs/environment.yml
conda activate $HOME/envs/cmecuttag
nextflow run . -profile test -w $HOME/nf-work
Rscript tests/check_outputs.R results_test
```

`-profile test,micromamba` builds the same environment with micromamba. If the R on your path
already has the packages, `-profile test` alone uses it. `-profile test,docker` pulls the image that
continuous integration tests and publishes from `main`, `ghcr.io/christopherwilliamlee/cmecuttag-downstream:0.1.0`.
To build it yourself instead:
`docker build -t ghcr.io/christopherwilliamlee/cmecuttag-downstream:0.1.0 .`

A published version of the image is never overwritten. **Changing the image requires raising the
version** in `nextflow.config`, both in `process.container` and in `manifest.version`. Every push to
`main` publishes `sha-<commit>` and moves `latest`. The version tag is written only the first time.
After that, the publishing step leaves it as it is when nothing that goes into the image changed,
and fails when something did and the version was not raised. What goes into the image is the
`Dockerfile`, `envs/environment.yml` and the sources of its `COPY` and `ADD` instructions
(`.github/image_inputs.py`). Pull requests run the same comparison, so a forgotten version shows
before the merge. The base image is pinned by digest in the `Dockerfile`.

## Programs used, and what each one is for

| Program | What it does here |
|---|---|
| [Nextflow](https://www.nextflow.io) | Runs the steps in order, in parallel where possible, and passes files between them |
| [conda](https://docs.conda.io), micromamba or [Docker](https://www.docker.com) | Installs R and the packages below; only one of them is needed |
| [R](https://www.r-project.org) 4.4 | Runs every analysis script in `bin/` |
| [ChIPseeker](https://bioconductor.org/packages/ChIPseeker) | Finds the nearest gene and the genomic class of each peak |
| [rGREAT](https://bioconductor.org/packages/rGREAT) | Tests which gene sets the peaks are enriched for |
| [GenomicRanges](https://bioconductor.org/packages/GenomicRanges) | Overlaps and distances between regions: blacklist, CpG islands, reference methylome |
| [rtracklayer](https://bioconductor.org/packages/rtracklayer) | Reads the BED and GTF files |
| [txdbmaker](https://bioconductor.org/packages/txdbmaker) | Turns the GTF into the gene database that ChIPseeker needs |
| [org.Hs.eg.db](https://bioconductor.org/packages/org.Hs.eg.db) | Says which human genes belong to each Gene Ontology term, when no `--gene_sets` is given |
| dplyr, data.table | Summarise the tables, and read the large methylome file quickly |
| ggplot2 | Draws the figures |
| optparse | Reads the command-line options of each script |
| testthat | Runs the unit tests |

Nextflow and conda (or micromamba or Docker) are installed by you, and the rest comes with the environment.

| Step in `main.nf` | Script in `bin/` | What it does |
|---|---|---|
| `PREPARE_ANNOTATION` | `prepare_annotation.R` | Builds the gene database and gene table |
| `ANNOTATE_PEAKS` | `annotate_peaks.R` | Removes blacklisted peaks and annotates the rest, one sample at a time |
| `SUMMARISE_DISTRIBUTION` | `summarise_distribution.R` | Joins the samples and summarises where the peaks fall |
| `CPG_CONTEXT` | `cpg_context.R` | Places each peak relative to CpG islands |
| `GO_ENRICHMENT` | `go_enrichment.R` | Tests gene sets, once per group and once for all samples |
| `COMPARE_REFERENCE` | `compare_reference.R` | Compares the peaks with a reference methylome, when one is given |

## What goes in

This workflow reads text files, not Excel workbooks. The sample sheet is a CSV file, which Excel can
open and save.

| Input | Option | What it holds | In the test, `tests/data/` |
|---|---|---|---|
| Sample sheet | `--input` | One row per sample: `sample_id`, `group` (such as case or control) and `peaks` (path of its peak file) | `samplesheet.csv`, 4 samples |
| Peaks | listed in the sheet | MACS `broadPeak`, no header: chromosome, start, end, name, score, strand, signal, p-value, q-value | `case_1`, `case_2`, `control_1`, `control_2`, 61 peaks each |
| Gene annotation | `--gtf` | Position of each gene, transcript and exon | `genes.gtf`, 138 genes |
| Chromosome sizes | `--chrom_sizes` | Name and length of each chromosome | `chrom.sizes`, 2 chromosomes |
| Blacklist | `--blacklist` | Regions known to give false signal | `blacklist.bed`, 1 region |
| CpG islands | `--cpg_islands` | UCSC `cpgIslandExt` table | `cpgIslandExt.txt`, 69 islands |
| Gene sets | `--gene_sets`, optional | GMT file: set name, description, gene symbols | `gene_sets.gmt`, 3 sets of 20 genes |
| Reference methylome | `--reference_bedmethyl`, optional | ENCODE bedMethyl: one CpG per row, with coverage (column 10) and percent methylated (column 11) | `reference.bedMethyl.gz`, 70,000 positions |

## Run it on real peaks

```bash
nextflow run . -profile docker --input samplesheet.csv --outdir results
```

```csv
sample_id,group,peaks
S1,case,peaks/S1.broadPeak
S2,control,peaks/S2.broadPeak
```

A relative path in the sheet is taken as relative to the sheet itself, not to the directory you
launch from, so the same sheet works from anywhere. Absolute paths and URLs are used as given.

The references default to public hg38 URLs (GENCODE release 47, the Boyle Lab blacklist v2.0, UCSC CpG islands);
point `--gtf`, `--blacklist` and `--cpg_islands` at local copies to work offline. With
`--reference_bedmethyl` pointing at an ENCODE CpG bedMethyl file, the workflow also reports how each
peak looks in a reference methylome. The rest of the parameters are in
`nextflow.config`.

## What it produces

Every table is a CSV file. With `-profile test` they go to `results_test/`, otherwise to `--outdir`.

| File | One row is | What it tells you |
|---|---|---|
| `peak_qc.csv` | One sample | `peaks_input`, `peaks_blacklisted` (removed), `peaks_off_reference` (on sequences outside the annotation) and `peaks_annotated` (kept) |
| `samples/<sample>.annotation.csv` | One peak | The annotated peaks of that sample |
| `samples/<sample>.qc.csv` | One sample | That sample's line of `peak_qc.csv` |
| `distribution/peaks_annotated.csv` | One peak | All samples together: position, nearest gene (`symbol`), `distanceToTSS` and genomic class (`annotation_group`) |
| `distribution/genomic_distribution_by_sample.csv` | One class in one sample | Number (`n`) and percentage of peaks in promoters, UTRs, exons, introns, downstream and distal intergenic regions |
| `distribution/genomic_distribution_by_group.csv` | One class in one group | Mean and standard deviation of the sample percentages |
| `distribution/genomic_distribution.png` | | Bar chart: bars are group means, points are samples |
| `cpg_context/peaks_cpg_context.csv` | One peak | `cpg_context`: CpG island, shore (within 2 kb), shelf (2 to 4 kb) or open sea |
| `cpg_context/cpg_context_by_sample.csv`, `cpg_context_by_group.csv`, `cpg_context.png` | As above | The same summaries and chart for the CpG context |
| `enrichment/enrichment_<group>.csv` | One gene set | Enrichment in that group; `enrichment_all.csv` uses every sample |
| `enrichment/enrichment_<group>.png` | | Up to 20 top gene sets; written only when at least one is significant |
| `reference/peaks_vs_reference.csv` | One peak | `n_cpgs` with enough coverage, `reference_percent` (methylation level) and `status`: methylated, low methylation or not covered |
| `reference/reference_status_by_sample.csv` | One status in one sample | Number and percentage of peaks |

`reference/` is written only when `--reference_bedmethyl` is given.

`regions_tested` is the number of regions left after the blacklist and the assembly gaps are
excluded. The columns to read first in an enrichment table are `description`, `fold_enrichment` (observed over
expected), `observed_region_hits` (regions that fall in the set), `p_adjust` (binomial test),
`p_adjust_hyper` (hypergeometric test) and `significant`, which is `TRUE` only when both adjusted
values are below `--fdr`. Gene sets hit by fewer than five regions are left out.

### Results of the test

The test data are synthetic, so these numbers only show that the workflow recovers what was planted.
They say nothing about biology.

| Result | Cases (2 samples) | Controls (2 samples) |
|---|---|---|
| Peaks kept, per sample | 60 of 61; one is in the blacklist | 60 of 61; one is in the blacklist |
| Peaks in promoters, mean | 40.8% | 39.2% |
| Peaks in distal intergenic regions, mean | 50.8% | 54.2% |
| Peaks in CpG islands, mean | 17.5% | 14.2% |
| Planted set, `TARGET_SET` | 2.42-fold, adjusted p = 7.3e-07 (binomial) and 2.5e-04 (hypergeometric): significant | 1.11-fold, adjusted p = 0.57 and 0.83: not significant |
| The two other gene sets | Not significant | Not significant |

In the reference comparison, every peak on `chrA`, which was built as methylated, is reported as
methylated, and no peak on `chrB` is. `tests/check_outputs.R` checks these points, except the
percentages in the table, and ends with `All output checks passed`.

## Choices worth knowing about

- **Percentages are per sample, then averaged.** A deeply sequenced sample would otherwise dominate
  its group. Each figure shows the group mean with one point per sample.
- **Overlapping peaks are merged before enrichment.** The same region found in several samples is
  one region; counting it several times inflates the binomial test.
- **Both GREAT tests must pass.** The binomial test corrects for the size of each gene's regulatory
  domain, and the hypergeometric test guards against a single gene collecting many regions. A term
  is marked significant only when both are below the FDR.
- **Blacklisted and unmappable regions are excluded from the background**, not just from the peaks.
- **"Not covered" is not "unmethylated".** A bedMethyl file lists every measured CpG, whatever its
  methylation, so a plain overlap would call almost every peak methylated. The workflow requires a
  minimum coverage and a minimum number of CpGs per peak, averages the methylation weighted by
  coverage, and reports peaks that fail those thresholds separately.

## Reproducibility

Every process runs in a container (`-profile docker`, built from the `Dockerfile`) or a conda
environment (`-profile conda`, from `envs/environment.yml`), with the main Bioconductor versions pinned. `testthat` covers the
functions in `bin/utils.R`:

```bash
Rscript -e 'testthat::test_dir("tests/testthat")'
```

## Credits

Upstream alignment uses [snakePipes](https://github.com/maxplanck-ie/snakepipes), and peak calling uses
the [CmeCUT-Tag](https://github.com/EpiGN-EPFL/CmeCUT-Tag) workflows. This repository includes neither. The analysis uses ChIPseeker, rGREAT, rtracklayer and GenomicRanges. Written by
Christopher William Lee, under the MIT licence (`LICENSE`). The reference files are downloaded at
run time from GENCODE, the Boyle Lab blacklist and UCSC, under their own terms.
