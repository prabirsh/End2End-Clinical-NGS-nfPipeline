#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/*
========================================================================================
    REFERENCE HELPERS
========================================================================================
    Nextflow stages only the files a process declares. Tools look for their index
    files next to the input (BWA: .amb/.ann/.bwt/.pac/.sa, GATK: .fai and .dict,
    VCF resources: .tbi or .idx), so those must be passed in alongside it.
    checkIfExists makes a missing index fail at launch instead of mid-run.
========================================================================================
*/

def bwaIndexFiles(fasta) {
    ['amb', 'ann', 'bwt', 'pac', 'sa'].collect { ext -> file("${fasta}.${ext}", checkIfExists: true) }
}

def fastaIndexFiles(fasta) {
    def dict = fasta.toString().replaceFirst(/\.(fa|fasta|fna)(\.gz)?$/, '') + '.dict'
    [file("${fasta}.fai", checkIfExists: true), file(dict, checkIfExists: true)]
}

def vcfIndexFile(vcf) {
    def tbi = file("${vcf}.tbi")
    tbi.exists() ? tbi : file("${vcf}.idx", checkIfExists: true)
}
