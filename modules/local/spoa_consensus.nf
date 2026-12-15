process SPOA_CONSENSUS {
    tag { "$meta.id" }
    publishDir { "${params.outdir}/06b_spoa/${meta.id}" }, mode: 'copy'
    conda 'bioconda::spoa'

    input:
    tuple val(meta), path(fastq)

    output:
    tuple val(meta), path("${meta.id}.spoa.fasta"), emit: fasta

    script:
    """
    spoa ${fastq} -r 0 > raw_consensus.fasta
    sed "1s/.*/>${meta.id}_spoa/" raw_consensus.fasta > ${meta.id}.spoa.fasta
    """
}
