#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/*
    Maintained by: Prabir
========================================================================================
    SOMATIC WORKFLOW
========================================================================================
    Tumor-specific variant detection for actionable mutations

    CLINICAL USE CASES:
    - Lung/colorectal/breast cancer hotspot panels
    - Comprehensive solid tumor panels (300-500 genes)
    - Liquid biopsy (ctDNA) with ultra-low VAF detection

    CRITICAL DIFFERENCES FROM GERMLINE:
    - Lower VAF threshold (1-5% for targeted panels, 10% for tumor-only)
    - Tumor-normal paired analysis preferred
    - Panel of Normals (PON) filtering for tumor-only
    - Strand bias and context-specific error filtering

    FAILURE MODES TO WATCH:
    - Tumor purity <20%: Low VAF variants may be missed
    - High tumor necrosis: Coverage dropout in specific regions
    - FFPE artifacts: C>T transitions require aggressive filtering
========================================================================================
*/

include { RAW_QC } from '../modules/qc'
include { MULTIQC } from '../modules/qc'
include { BWA_MEM } from '../modules/alignment'
include { MARK_DUPLICATES } from '../modules/alignment'
include { CALCULATE_COVERAGE } from '../modules/coverage'
include { CALL_VARIANTS_SOMATIC_PAIRED } from '../modules/variant_calling'
include { CALL_VARIANTS_SOMATIC_TUMOR_ONLY } from '../modules/variant_calling'
include { FILTER_VARIANTS } from '../modules/variant_filtering'
include { ANNOTATE_VARIANTS } from '../modules/annotation'
include { CNV_COVERAGE } from '../modules/cnv'
include { GENERATE_SOMATIC_REPORT } from '../modules/reporting'
include { TUMOR_PURITY_ESTIMATE } from '../modules/qc'
include { bwaIndexFiles; fastaIndexFiles; vcfIndexFile } from '../modules/reference'

workflow SOMATIC_WORKFLOW {
    take:
        samples_ch // tuple(sample_id, patient_id, sample_type, fastq_1, fastq_2)

    main:
        // Reference and resources, staged together with the index files each tool expects
        reference = file(params.reference_genome, checkIfExists: true)
        bwa_index = bwaIndexFiles(params.reference_genome)
        ref_index = fastaIndexFiles(params.reference_genome)
        target_bed = file(params.target_bed, checkIfExists: true)
        common_variants = file(params.gnomad_common, checkIfExists: true)
        common_variants_index = vcfIndexFile(params.gnomad_common)
        // Mutect2 --germline-resource; [] means "not given" (main.nf requires it for tumor-only)
        germline_af = params.gnomad_af ? file(params.gnomad_af, checkIfExists: true) : []
        germline_af_index = params.gnomad_af ? vcfIndexFile(params.gnomad_af) : []

        // Stage 1: Raw QC. Only samples judged by FASTQC_FILTER move on.
        RAW_QC(samples_ch)
        passed_ch = RAW_QC.out.passed

        // Stage 2: Alignment
        BWA_MEM(passed_ch, reference, bwa_index)
        MARK_DUPLICATES(BWA_MEM.out.bam)

        // Stage 3: Coverage Analysis
        CALCULATE_COVERAGE(MARK_DUPLICATES.out.bam, target_bed)

        // Stage 4: Tumor Purity Estimation
        // Clinical rationale: Low purity samples may need adjusted VAF thresholds
        tumor_samples = passed_ch.filter { _sample_id, _patient_id, sample_type, _fastq_1, _fastq_2 -> sample_type == 'tumor' }
        TUMOR_PURITY_ESTIMATE(
            MARK_DUPLICATES.out.bam.join(tumor_samples),
            target_bed
        )

        // Stage 5: Somatic Variant Calling
        if (params.analysis_type == 'somatic_paired') {
            // Tumor-Normal Paired Analysis (GOLD STANDARD)
            // Pair by the patient_id and sample_type columns of the sample sheet,
            // not by parsing sample names.
            sample_meta = passed_ch.map { sample_id, patient_id, sample_type, _fastq_1, _fastq_2 ->
                tuple(sample_id, patient_id, sample_type)
            }

            paired_ch = MARK_DUPLICATES.out.bam
                .join(sample_meta)
                .map { sample_id, bam, bai, patient_id, sample_type ->
                    tuple(patient_id, sample_type, sample_id, bam, bai)
                }
                .groupTuple()
                .filter { patient_id, types, _sample_ids, _bams, _bais ->
                    def complete = types.contains('tumor') && types.contains('normal')
                    if (!complete) {
                        log.warn "Patient ${patient_id}: paired calling needs a 'tumor' and a 'normal' sample (found ${types}); skipped"
                    }
                    complete
                }
                .map { patient_id, types, sample_ids, bams, bais ->
                    def t = types.indexOf('tumor')
                    def n = types.indexOf('normal')
                    tuple(patient_id, sample_ids[t], bams[t], bais[t], sample_ids[n], bams[n], bais[n])
                }

            CALL_VARIANTS_SOMATIC_PAIRED(
                paired_ch,
                reference,
                ref_index,
                target_bed,
                common_variants,
                common_variants_index,
                germline_af,
                germline_af_index
            )

            variants_ch = CALL_VARIANTS_SOMATIC_PAIRED.out.vcf

        } else {
            // Tumor-Only Analysis (requires Panel of Normals; main.nf checks --pon)
            // Clinical context: Used when matched normal unavailable
            // CRITICAL: Higher false positive rate without matched normal
            CALL_VARIANTS_SOMATIC_TUMOR_ONLY(
                MARK_DUPLICATES.out.bam.join(tumor_samples),
                reference,
                ref_index,
                target_bed,
                file(params.pon, checkIfExists: true),
                vcfIndexFile(params.pon),
                common_variants,
                common_variants_index,
                germline_af,
                germline_af_index
            )

            variants_ch = CALL_VARIANTS_SOMATIC_TUMOR_ONLY.out.vcf
        }

        // Stage 6: Variant Filtering (see modules/variant_filtering.nf)
        // - FILTER=PASS from FilterMutectCalls (orientation bias, contamination, ...)
        // - Min VAF on the tumor sample: 5% (paired) or 10% (tumor-only)
        // - Min alt reads: params.min_alt_reads (default 5)
        FILTER_VARIANTS(variants_ch, params.analysis_type)

        // Stage 7: Annotation
        // Prioritize:
        // - COSMIC mutations (known oncogenic)
        // - ClinVar pathogenic variants
        // - OncoKB actionable mutations
        ANNOTATE_VARIANTS(FILTER_VARIANTS.out.vcf)

        // Stage 8: CNV Analysis
        if (params.enable_cnv_analysis) {
            CNV_COVERAGE(MARK_DUPLICATES.out.bam, target_bed)
        }

        // Stage 9: Clinical report - one joined tuple per tumor sample.
        // Variants, purity and the rest are all keyed by the tumor's sample_id.
        report_ch = RAW_QC.out.qc_json
            .join(CALCULATE_COVERAGE.out.summary)
            .join(ANNOTATE_VARIANTS.out.tsv)
            .join(MARK_DUPLICATES.out.metrics)
            .join(TUMOR_PURITY_ESTIMATE.out.purity)
        GENERATE_SOMATIC_REPORT(report_ch)

    emit:
        bam = MARK_DUPLICATES.out.bam
        vcf = FILTER_VARIANTS.out.vcf
        annotated = ANNOTATE_VARIANTS.out.tsv
        report = GENERATE_SOMATIC_REPORT.out.html
}
