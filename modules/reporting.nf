#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/*
    Each report takes ONE tuple, built in the workflow by joining the per-sample
    channels on sample_id. Separate tuple inputs would be paired by arrival order,
    mixing samples whenever more than one runs.

    generate_report.py is in bin/, which Nextflow puts on PATH and mounts into
    containers (a ${projectDir}/scripts path would not exist inside a container).
    The thresholds passed here are the same params the QC gate and coverage use.
*/

process GENERATE_GERMLINE_REPORT {
    tag "$sample_id"
    publishDir "${params.outdir}/reports", mode: 'copy'

    input:
    tuple val(sample_id), path(qc_json), path(coverage_summary), path(variants_tsv), path(dup_metrics)

    output:
    path "${sample_id}.clinical_report.html", emit: html

    script:
    """
    generate_report.py \\
        --sample ${sample_id} \\
        --analysis germline \\
        --qc ${qc_json} \\
        --coverage ${coverage_summary} \\
        --variants ${variants_tsv} \\
        --duplicates ${dup_metrics} \\
        --min-reads ${params.min_reads} \\
        --min-q30 ${params.min_q30} \\
        --min-coverage ${params.min_coverage} \\
        --min-target-pct ${params.min_target_pct} \\
        --pipeline-version '${workflow.manifest.version}' \\
        --output ${sample_id}.clinical_report.html
    """
}

process GENERATE_SOMATIC_REPORT {
    tag "$sample_id"
    publishDir "${params.outdir}/reports", mode: 'copy'

    input:
    tuple val(sample_id), path(qc_json), path(coverage_summary), path(variants_tsv), path(dup_metrics), path(purity)

    output:
    path "${sample_id}.clinical_report.html", emit: html

    script:
    """
    generate_report.py \\
        --sample ${sample_id} \\
        --analysis ${params.analysis_type} \\
        --qc ${qc_json} \\
        --coverage ${coverage_summary} \\
        --variants ${variants_tsv} \\
        --duplicates ${dup_metrics} \\
        --purity ${purity} \\
        --min-reads ${params.min_reads} \\
        --min-q30 ${params.min_q30} \\
        --min-coverage ${params.min_coverage} \\
        --min-target-pct ${params.min_target_pct} \\
        --pipeline-version '${workflow.manifest.version}' \\
        --output ${sample_id}.clinical_report.html
    """
}
