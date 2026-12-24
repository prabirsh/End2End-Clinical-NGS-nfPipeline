#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/*
    ANNOTATE_VARIANTS = VEP, then VCF_TO_TSV.

    They are separate processes because they need different containers: the VEP
    image has neither bcftools nor bgzip, so VEP writes a plain VCF and VCF_TO_TSV
    (bcftools image) compresses it and builds the variant table.

    --skip_annotation sends the filtered VCF straight to VCF_TO_TSV (no VEP cache
    needed, e.g. for the bundled test data). --vep_cache stages the cache into the
    task, which a container needs; without it VEP looks in ~/.vep.
*/

process VEP {
    tag "$sample_id"
    label 'annotation'

    input:
    tuple val(sample_id), path(vcf), path(tbi)
    path vep_cache  // directory, or [] to use VEP's default (~/.vep)

    output:
    tuple val(sample_id), path("${sample_id}.annotated.vcf"), emit: vcf

    script:
    def cache_opt = vep_cache ? "--dir_cache ${vep_cache}" : ''
    """
    # VEP annotation with clinical databases
    vep \\
        --input_file ${vcf} \\
        --output_file ${sample_id}.annotated.vcf \\
        --format vcf \\
        --vcf \\
        --everything \\
        --assembly ${params.vep_assembly} \\
        --species ${params.vep_species} \\
        --cache \\
        --offline \\
        ${cache_opt} \\
        --fork ${task.cpus} \\
        --force_overwrite
    """
}

process VCF_TO_TSV {
    tag "$sample_id"
    label 'low_memory'
    publishDir "${params.outdir}/annotated", mode: 'copy'

    input:
    tuple val(sample_id), path(vcf)

    output:
    tuple val(sample_id), path("${sample_id}.*.tsv"), emit: tsv
    path "${sample_id}.annotated.vcf.gz", emit: vcf, optional: true

    script:
    // VEP output is plain text and is bgzipped here; a skipped annotation arrives
    // as the already-compressed filtered VCF and is only tabulated.
    def annotated = !vcf.name.endsWith('.gz')
    def stem = annotated ? 'annotated' : 'variants'
    def compress = annotated ? "bgzip -c ${vcf} > ${sample_id}.annotated.vcf.gz" : ''
    """
    ${compress}

    # Only FORMAT fields shared by HaplotypeCaller and Mutect2 output are queried:
    # Mutect2 VCFs have no INFO/AF, and bcftools query errors on an undefined tag.
    bcftools query -H -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%FILTER[\\t%GT][\\t%AD][\\t%DP]\\n' \\
        ${vcf} > ${sample_id}.${stem}.tsv
    """
}

workflow ANNOTATE_VARIANTS {
    take:
        vcf_ch // tuple(sample_id, vcf, tbi) from FILTER_VARIANTS

    main:
        if (params.skip_annotation) {
            tsv_input = vcf_ch.map { sample_id, vcf, _tbi -> tuple(sample_id, vcf) }
        } else {
            vep_cache = params.vep_cache ? file(params.vep_cache, checkIfExists: true) : []
            VEP(vcf_ch, vep_cache)
            tsv_input = VEP.out.vcf
        }
        VCF_TO_TSV(tsv_input)

    emit:
        tsv = VCF_TO_TSV.out.tsv
}
