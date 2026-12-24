#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/*
========================================================================================
    Clinical NGS Analysis Pipeline
========================================================================================
    Pipeline Maintainer: Prabir
    
    A production-grade Next Generation Sequencing analysis pipeline for clinical
    applications including germline and somatic variant detection.
    
    Key Features:
    - GATK HaplotypeCaller for germline variant calling
    - GATK Mutect2 for somatic variant calling with Panel of Normals
    - Comprehensive QC and coverage analysis
    - Clinical-grade variant annotation
    - Professional HTML reports
    
    Usage:
        nextflow run main.nf -profile <docker|singularity|conda> \\
            --analysis_type <germline|somatic_paired|somatic_tumor_only> \\
            --sample_sheet samples.csv
========================================================================================
    Maintained by: Prabir
========================================================================================
*/

// Import workflow modules
include { GERMLINE_WORKFLOW } from './workflows/germline'
include { SOMATIC_WORKFLOW } from './workflows/somatic'

// Print pipeline header
def printHeader() {
    log.info """
    ╔═══════════════════════════════════════════════════════════════╗
    ║                                                               ║
    ║           Clinical NGS Analysis Pipeline v2.0                 ║
    ║                                                               ║
    ║              Maintained by: Prabir                            ║
    ║                                                               ║
    ╚═══════════════════════════════════════════════════════════════╝
    
    Pipeline Configuration:
    ─────────────────────────────────────────────────────────────────
    Analysis Type    : ${params.analysis_type}
    Sample Sheet     : ${params.sample_sheet}
    Reference Genome : ${params.reference_genome}
    Target BED       : ${params.target_bed}
    Output Directory : ${params.outdir}
    
    Variant Calling:
    ─────────────────────────────────────────────────────────────────
    Germline Caller  : GATK HaplotypeCaller v4.5+
    Somatic Caller   : GATK Mutect2 v4.5+
    Panel of Normals : ${params.pon ?: 'Not configured (required for tumor-only)'}
    
    ═════════════════════════════════════════════════════════════════
    """.stripIndent()
}

workflow {
    // Print header
    printHeader()
    
    // Validate required parameters
    if (!params.sample_sheet || !params.reference_genome || !params.target_bed) {
        error "ERROR: Required parameters missing. Please provide: --sample_sheet, --reference_genome, --target_bed"
    }

    if (!params.skip_annotation && !params.vep_cache && workflow.containerEngine) {
        log.warn "No --vep_cache given: inside a ${workflow.containerEngine} container VEP will not find a cache in ~/.vep. Pass --vep_cache <dir> or --skip_annotation"
    }

    // Parse sample sheet
    // Expected format: sample_id,patient_id,sample_type,fastq_1,fastq_2
    // Relative FASTQ paths resolve against the launch directory (run from the repo root
    // for test_data/samples.csv); checkIfExists turns a wrong path into a clear error
    // here instead of a failed FastQC task later.
    channel
        .fromPath(params.sample_sheet, checkIfExists: true)
        .splitCsv(header: true, sep: ',')
        .map { row ->
            tuple(
                row.sample_id,
                row.patient_id,
                row.sample_type,
                file(row.fastq_1, checkIfExists: true),
                file(row.fastq_2, checkIfExists: true)
            )
        }
        .set { samples_ch }
    
    // Route to appropriate workflow based on analysis type
    if (params.analysis_type == 'germline') {
        log.info "Starting Germline Workflow with GATK HaplotypeCaller..."
        GERMLINE_WORKFLOW(samples_ch)
        
    } else if (params.analysis_type in ['somatic_paired', 'somatic_tumor_only']) {
        log.info "Starting Somatic Workflow with GATK Mutect2..."
        
        if (params.analysis_type == 'somatic_tumor_only' && !params.pon) {
            error "ERROR: Panel of Normals (--pon) is required for tumor-only analysis"
        }

        if (!params.gnomad_common) {
            error "ERROR: Somatic analysis requires --gnomad_common: a common-variant VCF with INFO/AF and its index (e.g. small_exac_common_3.hg38.vcf.gz), used for contamination estimation"
        }

        // Mutect2 --germline-resource. Without a matched normal it is the main guard
        // against reporting inherited variants as somatic, so tumor-only needs it.
        if (!params.gnomad_af) {
            if (params.analysis_type == 'somatic_tumor_only') {
                error "ERROR: Tumor-only analysis requires --gnomad_af: an allele-frequency-only gnomAD VCF and its index (e.g. af-only-gnomad.hg38.vcf.gz), used as Mutect2's --germline-resource"
            }
            log.warn "No --gnomad_af given: Mutect2 runs without a germline resource (GATK recommends af-only-gnomad.hg38.vcf.gz)"
        }

        SOMATIC_WORKFLOW(samples_ch)
        
    } else {
        error "ERROR: Invalid analysis_type. Must be: germline, somatic_paired, or somatic_tumor_only"
    }

    // Completion handlers live inside the entry workflow: top-level statements
    // are not allowed next to declarations in Nextflow's strict syntax.
    // `workflow` does not resolve inside the handler closure once it fires from
    // here, so the run metadata and outdir are captured in locals first.
    def run_meta = workflow
    def outdir = params.outdir

    run_meta.onComplete {
        log.info """
        ╔═══════════════════════════════════════════════════════════════╗
        ║                    Pipeline Completed                         ║
        ╚═══════════════════════════════════════════════════════════════╝

        Status      : ${run_meta.success ? 'SUCCESS ✓' : 'FAILED ✗'}
        Duration    : ${run_meta.duration}
        Results     : ${outdir}

        ═════════════════════════════════════════════════════════════════
        Maintained by: Prabir
        """.stripIndent()
    }

    run_meta.onError {
        log.error """
        ╔═══════════════════════════════════════════════════════════════╗
        ║                      Pipeline Error                           ║
        ╚═══════════════════════════════════════════════════════════════╝

        Error Message: ${run_meta.errorMessage}
        Error Report : ${run_meta.errorReport}

        ═════════════════════════════════════════════════════════════════
        Maintained by: Prabir
        """.stripIndent()
    }
}
