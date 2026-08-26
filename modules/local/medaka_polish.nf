process MEDAKA_POLISH {
    tag { "$meta.id" }
    publishDir { "${params.outdir}/06_medaka/${meta.id}" }, mode: 'copy'
    conda 'bioconda::medaka'

    input:
    tuple val(meta), path(draft), path(reads)

    output:
    tuple val(meta), path("${meta.id}.medaka.fasta"), emit: fasta

    script:
    """
    medaka_consensus -i ${reads} -d ${draft} -o medaka_out -m ${params.medaka_model} -t ${task.cpus}
    sed "1s/.*/>${meta.id}_medaka/" medaka_out/consensus.fasta > ${meta.id}.medaka.fasta
    """
}
