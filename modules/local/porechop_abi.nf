process PORECHOP_ABI {
    tag { "$meta.id" }
    publishDir { "${params.outdir}/03_trim_adapters/${meta.id}" }, mode: 'copy'
    conda 'bioconda::porechop_abi'

    input:
    tuple val(meta), path(fastq)

    output:
    tuple val(meta), path("${meta.id}.porechop.fastq.gz"), emit: fastq

    script:
    """
    porechop_abi -i ${fastq} -o ${meta.id}.porechop.fastq.gz -t ${task.cpus}
    """
}
