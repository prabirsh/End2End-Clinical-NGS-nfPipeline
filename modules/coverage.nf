#!/usr/bin/env nextflow
nextflow.enable.dsl=2

process CALCULATE_COVERAGE {
    tag "$sample_id"
    label 'low_memory'
    publishDir "${params.outdir}/coverage", mode: 'copy'
    
    input:
    tuple val(sample_id), path(bam), path(bai)
    path target_bed
    
    output:
    tuple val(sample_id), path("${sample_id}.coverage_summary.txt"), emit: summary
    path "${sample_id}.coverage_per_base.txt", emit: per_base
    
    script:
    """
    # Calculate coverage metrics
    bedtools coverage -a ${target_bed} -b ${bam} -d > ${sample_id}.coverage_per_base.txt
    
    # Summary statistics. -a keeps zero-depth target bases, so dropouts lower the
    # mean instead of disappearing; the guard avoids dividing by zero on an empty BAM.
    echo "=== Coverage Summary for ${sample_id} ===" > ${sample_id}.coverage_summary.txt
    samtools depth -a -b ${target_bed} ${bam} \\
        | awk -v min=${params.min_coverage} '
            { sum += \$3; n++; if (\$3 >= min) hit++ }
            END {
                if (n == 0) { print "Mean depth: 0"; print "Bases >=" min "x: 0 (0.00%)"; exit }
                printf "Mean depth: %.1f\\n", sum / n
                printf "Bases >=%sx: %d of %d (%.2f%%)\\n", min, hit, n, 100 * hit / n
            }' \\
        >> ${sample_id}.coverage_summary.txt
    """
}
