#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/*
    Maintained by: Prabir
========================================================================================
    GERMLINE WORKFLOW
========================================================================================
    Constitutional variant detection workflow for hereditary cancer panels and WES

    CLINICAL USE CASES:
    - Lynch syndrome screening
    - BRCA1/2 testing
    - Hereditary cancer panels (50-500 genes)
    - Pharmacogenomics

    QC STANDARDS:
    - Target bases are expected to reach ≥50x coverage (reported, not enforced)
    - Variants called at ≥20% VAF (heterozygous ~50%, homozygous ~100%)
    - Population-frequency filtering (gnomAD AF > 1%) is NOT implemented yet
========================================================================================
*/

include { RAW_QC } from '../modules/qc'
include { MULTIQC } from '../modules/qc'
include { BWA_MEM } from '../modules/alignment'
include { MARK_DUPLICATES } from '../modules/alignment'
include { BQSR } from '../modules/alignment'
include { CALCULATE_COVERAGE } from '../modules/coverage'
include { CALL_VARIANTS_GERMLINE } from '../modules/variant_calling'
include { FILTER_VARIANTS } from '../modules/variant_filtering'
include { ANNOTATE_VARIANTS } from '../modules/annotation'
include { CNV_COVERAGE } from '../modules/cnv'
include { GENERATE_GERMLINE_REPORT } from '../modules/reporting'
include { bwaIndexFiles; fastaIndexFiles; vcfIndexFile } from '../modules/reference'

workflow GERMLINE_WORKFLOW {
    take:
        samples_ch // tuple(sample_id, patient_id, sample_type, fastq_1, fastq_2)

    main:
        // Reference files, staged together with the index files each tool expects
        reference = file(params.reference_genome, checkIfExists: true)
        bwa_index = bwaIndexFiles(params.reference_genome)
        ref_index = fastaIndexFiles(params.reference_genome)
        target_bed = file(params.target_bed, checkIfExists: true)

        // Stage 1: Raw QC. Only samples judged by FASTQC_FILTER move on.
        RAW_QC(samples_ch)

        // Stage 2: Alignment
        BWA_MEM(RAW_QC.out.passed, reference, bwa_index)
        MARK_DUPLICATES(BWA_MEM.out.bam)

        // Stage 3: Base Quality Score Recalibration (BQSR)
        // Clinical rationale: Corrects systematic errors in base quality scores
        // Improves variant calling accuracy, especially for low-frequency variants
        if (params.known_sites) {
            BQSR(
                MARK_DUPLICATES.out.bam,
                reference,
                ref_index,
                file(params.known_sites, checkIfExists: true),
                vcfIndexFile(params.known_sites)
            )
            aligned_bam_ch = BQSR.out.bam
        } else {
            aligned_bam_ch = MARK_DUPLICATES.out.bam
            log.warn "BQSR skipped: no known sites provided. Variant quality may be suboptimal."
        }

        // Stage 4: Coverage Analysis
        CALCULATE_COVERAGE(aligned_bam_ch, target_bed)

        // Stage 5: Germline Variant Calling
        CALL_VARIANTS_GERMLINE(aligned_bam_ch, reference, ref_index, target_bed)

        // Stage 6: Variant Filtering
        // Germline-specific filters (see modules/variant_filtering.nf):
        // - Min depth: params.min_variant_depth (default 50x)
        // - VAF from FORMAT/AD: 0.20-0.80 (heterozygous) or >=0.90 (homozygous alt)
        FILTER_VARIANTS(CALL_VARIANTS_GERMLINE.out.vcf, 'germline')

        // Stage 7: Annotation (VEP, then the variant table; --skip_annotation skips VEP)
        ANNOTATE_VARIANTS(FILTER_VARIANTS.out.vcf)

        // Stage 8: CNV-ready coverage matrix
        if (params.enable_cnv_analysis) {
            CNV_COVERAGE(aligned_bam_ch, target_bed)
        }

        // Stage 9: Clinical report - one joined tuple per sample
        report_ch = RAW_QC.out.qc_json
            .join(CALCULATE_COVERAGE.out.summary)
            .join(ANNOTATE_VARIANTS.out.tsv)
            .join(MARK_DUPLICATES.out.metrics)
        GENERATE_GERMLINE_REPORT(report_ch)

    emit:
        bam = aligned_bam_ch
        vcf = FILTER_VARIANTS.out.vcf
        annotated = ANNOTATE_VARIANTS.out.tsv
        report = GENERATE_GERMLINE_REPORT.out.html
}
