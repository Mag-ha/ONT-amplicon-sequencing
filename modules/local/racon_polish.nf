process RACON_POLISH {
    tag { "${meta.id}_round${round}" }
    conda 'bioconda::racon bioconda::minimap2'

    input:
    tuple val(meta), path(draft), path(reads)
    val round

    output:
    tuple val(meta), path("${meta.id}.racon${round}.fasta"), emit: fasta

    script:
    """
    minimap2 -x map-ont -t ${task.cpus} ${draft} ${reads} > overlap.paf
    racon -t ${task.cpus} ${reads} overlap.paf ${draft} > ${meta.id}.racon${round}.fasta
    """
}
