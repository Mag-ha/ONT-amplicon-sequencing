process MEDAKA_POLISH {
    tag { "$meta.id" }
    publishDir { "${params.outdir}/06_medaka/${meta.id}" }, mode: 'copy'
    conda 'bioconda::medaka'

    input:
    tuple val(meta), path(draft), path(reads)

    output:
    tuple val(meta), path("${meta.id}.medaka.fasta"), emit: fasta

    script:
    // workflow.runName is Nextflow's built-in run identifier -- whatever
    // -name set explicitly, or the auto-generated adjective_scientist one
    // otherwise. This header carries through cutadapt unchanged and into
    // ITSx's .positions.txt, so this is the one place to set it.
    """
    medaka_consensus -i ${reads} -d ${draft} -o medaka_out -m ${params.medaka_model} -t ${task.cpus}
    sed "1s/.*/>${meta.id}_${workflow.runName}/" medaka_out/consensus.fasta > ${meta.id}.medaka.fasta
    """
}
