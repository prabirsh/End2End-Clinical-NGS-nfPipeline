#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/*
    analysis_mode: 'germline', 'somatic_paired' or 'somatic_tumor_only'

    Multi-allelic records are split first (bcftools norm -m -any) so FORMAT/AD is
    always [ref, alt] for a single alt allele.

    Germline (HaplotypeCaller / FreeBayes, one sample):
      VAF = alt reads / (ref + alt reads), from FORMAT/AD. INFO/AF is the genotype
      allele frequency (0.5 het, 1.0 hom), not a read fraction, so it is not used.
      Thresholds are written as alt >= x * (ref + alt) to avoid dividing by zero.

    Somatic (Mutect2 after FilterMutectCalls):
      Keep FILTER=PASS, then test the tumor sample's FORMAT/DP, FORMAT/AF and
      FORMAT/AD. Mutect2 has no INFO/AF. The tumor column is located from the
      ##tumor_sample header because sample order in the VCF is not guaranteed.
*/

process FILTER_VARIANTS {
    tag "$sample_id"
    label 'low_memory'
    publishDir "${params.outdir}/vcf/filtered", mode: 'copy'

    input:
    tuple val(sample_id), path(vcf), path(tbi)
    val analysis_mode

    output:
    tuple val(sample_id), path("${sample_id}.filtered.vcf.gz"), path("${sample_id}.filtered.vcf.gz.tbi"), emit: vcf
    path "${sample_id}.filter_report.txt", emit: report

    script:
    def min_vaf = analysis_mode == 'somatic_tumor_only' ? params.min_vaf_tumor_only : params.min_vaf_somatic
    if (analysis_mode == 'germline')
        """
        set -o pipefail

        bcftools norm -m -any -O u ${vcf} \\
            | bcftools filter \\
                -i 'FORMAT/DP[0] >= ${params.min_variant_depth} && ((GT="het" && FORMAT/AD[0:1] >= ${params.min_vaf_germline} * (FORMAT/AD[0:0] + FORMAT/AD[0:1]) && FORMAT/AD[0:1] <= 0.80 * (FORMAT/AD[0:0] + FORMAT/AD[0:1])) || (GT="AA" && FORMAT/AD[0:1] >= 0.90 * (FORMAT/AD[0:0] + FORMAT/AD[0:1])))' \\
                -O z -o ${sample_id}.filtered.vcf.gz -

        tabix -p vcf ${sample_id}.filtered.vcf.gz

        echo "Germline filtering applied: FORMAT/DP >= ${params.min_variant_depth}; het VAF ${params.min_vaf_germline}-0.80; hom-alt VAF >= 0.90 (VAF from FORMAT/AD)" > ${sample_id}.filter_report.txt
        echo "Variants kept: \$(zcat ${sample_id}.filtered.vcf.gz | grep -vc '^#' || true)" >> ${sample_id}.filter_report.txt
        """
    else
        """
        # Index of the tumor sample's column (0 if the header line is absent)
        TUMOR=\$(bcftools view -h ${vcf} | sed -n 's/^##tumor_sample=//p')
        T=\$(bcftools query -l ${vcf} | awk -v s="\$TUMOR" '\$0 == s { print NR - 1 }')
        T=\${T:-0}

        set -o pipefail

        bcftools view -f PASS -O u ${vcf} \\
            | bcftools norm -m -any -O u - \\
            | bcftools filter \\
                -i "FORMAT/DP[\$T] >= ${params.min_variant_depth} && FORMAT/AF[\$T:0] >= ${min_vaf} && FORMAT/AD[\$T:1] >= ${params.min_alt_reads}" \\
                -O z -o ${sample_id}.filtered.vcf.gz -

        tabix -p vcf ${sample_id}.filtered.vcf.gz

        echo "Somatic (${analysis_mode}) filtering applied on tumor sample '\$TUMOR' (column \$T): FILTER=PASS; FORMAT/DP >= ${params.min_variant_depth}; FORMAT/AF >= ${min_vaf}; alt reads >= ${params.min_alt_reads}" > ${sample_id}.filter_report.txt
        echo "Variants kept: \$(zcat ${sample_id}.filtered.vcf.gz | grep -vc '^#' || true)" >> ${sample_id}.filter_report.txt
        """
}
