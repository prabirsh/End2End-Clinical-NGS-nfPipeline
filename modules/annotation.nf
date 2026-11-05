#!/usr/bin/env nextflow
nextflow.enable.dsl=2

process ANNOTATE_VARIANTS {
    tag "$sample_id"
    label 'annotation'
    publishDir "${params.outdir}/annotated", mode: 'copy'
    
    input:
    tuple val(sample_id), path(vcf), path(tbi)
    val analysis_mode
    
    output:
    tuple val(sample_id), path("${sample_id}.annotated.tsv"), emit: tsv
    path "${sample_id}.annotated.vcf.gz", emit: vcf
    
    script:
    """
    # VEP annotation with clinical databases
    vep \
        --input_file ${vcf} \
        --output_file ${sample_id}.annotated.vcf \
        --format vcf \
        --vcf \
        --everything \
        --assembly ${params.vep_assembly} \
        --species ${params.vep_species} \
        --cache \
        --offline \
        --fork ${task.cpus} \
        --force_overwrite
    
    # Convert to TSV for clinical review. Only FORMAT fields shared by HaplotypeCaller
    # and Mutect2 output are queried: Mutect2 VCFs have no INFO/AF, and asking
    # bcftools query for an undefined tag is an error.
    bcftools query -H -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER[\t%GT][\t%AD][\t%DP]\n' \
        ${sample_id}.annotated.vcf > ${sample_id}.annotated.tsv
    
    bgzip ${sample_id}.annotated.vcf
    """
}
