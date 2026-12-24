#!/usr/bin/env nextflow
// Downstream analysis of CmeCUT&Tag peaks. Author: Christopher William Lee
nextflow.enable.dsl = 2

process PREPARE_ANNOTATION {
    input:
    path gtf
    path chrom_sizes

    output:
    path 'txdb.sqlite', emit: txdb
    path 'genes.csv',   emit: genes

    script:
    "prepare_annotation.R --gtf ${gtf} --chrom_sizes ${chrom_sizes}"
}

process ANNOTATE_PEAKS {
    tag "${sample_id}"
    publishDir "${params.outdir}/samples", mode: 'copy'

    input:
    tuple val(sample_id), val(group), path(peaks)
    path blacklist
    path txdb
    path genes

    output:
    path '*.annotation.csv', emit: annotation
    path '*.qc.csv',         emit: qc

    script:
    """
    annotate_peaks.R --sample_id '${sample_id}' --group '${group}' --peaks ${peaks} \\
        --blacklist ${blacklist} --txdb ${txdb} --genes ${genes} --promoter ${params.promoter}
    """
}

process SUMMARISE_DISTRIBUTION {
    publishDir "${params.outdir}/distribution", mode: 'copy'

    input:
    path annotations

    output:
    path 'peaks_annotated.csv', emit: peaks
    path 'genomic_distribution*'

    script:
    "summarise_distribution.R ${annotations}"
}

process CPG_CONTEXT {
    publishDir "${params.outdir}/cpg_context", mode: 'copy'

    input:
    path peaks
    path cpg_islands

    output:
    path '*cpg_context*'

    script:
    "cpg_context.R --peaks ${peaks} --cpg_islands ${cpg_islands}"
}

process GO_ENRICHMENT {
    tag "${group}"
    publishDir "${params.outdir}/enrichment", mode: 'copy'

    input:
    val group
    path peaks
    path genes
    path chrom_sizes
    path blacklist
    path gene_sets

    output:
    path 'enrichment_*'

    script:
    def sets = gene_sets ? "--gene_sets ${gene_sets}" : ''
    """
    go_enrichment.R --group '${group}' --peaks ${peaks} --genes ${genes} \\
        --chrom_sizes ${chrom_sizes} --blacklist ${blacklist} \\
        --genome ${params.genome} --fdr ${params.fdr} ${sets}
    """
}

process COMPARE_REFERENCE {
    publishDir "${params.outdir}/reference", mode: 'copy'

    input:
    path peaks
    path bedmethyl

    output:
    path '*reference*.csv'

    script:
    """
    compare_reference.R --peaks ${peaks} --bedmethyl ${bedmethyl} \\
        --min_coverage ${params.min_coverage} --min_cpgs ${params.min_cpgs} \\
        --methylated_at ${params.methylated_at}
    """
}

workflow {
    if (!params.input) error "Provide a sample sheet with --input"

    def valid = ~/[A-Za-z0-9_.-]+/
    def sheet = file(params.input, checkIfExists: true)
    samples = Channel.fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            if (!row.sample_id || !row.group || !row.peaks)
                error "Sample sheet needs sample_id, group and peaks in every row: ${row}"
            if (!(row.sample_id ==~ valid) || !(row.group ==~ valid) || row.group == 'all')
                error "Use only letters, digits, '_', '.', '-' in names, and do not call a group 'all': ${row}"
            // A relative path is taken as relative to the sample sheet, not to the directory the
            // workflow was launched from, so that a sheet keeps working wherever it is run from.
            def peaks = (row.peaks ==~ ~/^(\/|[A-Za-z]:[\\\/]|[A-Za-z0-9+.-]+:\/\/).*/) ? file(row.peaks)
                                                                                   : sheet.parent.resolve(row.peaks)
            tuple(row.sample_id, row.group, file(peaks, checkIfExists: true))
        }
    samples.map { it[0] }.toList().subscribe { ids ->
        if (ids.size() != ids.unique(false).size()) error "Duplicate sample_id in the sample sheet"
    }

    blacklist   = file(params.blacklist, checkIfExists: true)
    chrom_sizes = file(params.chrom_sizes, checkIfExists: true)
    gene_sets   = params.gene_sets ? file(params.gene_sets, checkIfExists: true) : []

    PREPARE_ANNOTATION(file(params.gtf, checkIfExists: true), chrom_sizes)
    ANNOTATE_PEAKS(samples, blacklist, PREPARE_ANNOTATION.out.txdb, PREPARE_ANNOTATION.out.genes)
    ANNOTATE_PEAKS.out.qc.collectFile(name: 'peak_qc.csv', storeDir: params.outdir,
                                      keepHeader: true, sort: { it.name })
    SUMMARISE_DISTRIBUTION(ANNOTATE_PEAKS.out.annotation.collect())

    peaks = SUMMARISE_DISTRIBUTION.out.peaks
    CPG_CONTEXT(peaks, file(params.cpg_islands, checkIfExists: true))
    GO_ENRICHMENT(samples.map { it[1] }.unique().mix(Channel.of('all')), peaks,
                  PREPARE_ANNOTATION.out.genes, chrom_sizes, blacklist, gene_sets)
    if (params.reference_bedmethyl)
        COMPARE_REFERENCE(peaks, file(params.reference_bedmethyl, checkIfExists: true))
}
