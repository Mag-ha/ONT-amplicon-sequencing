process SEQKIT_SAMPLE {
    tag { "$meta.id" }
    conda 'bioconda::seqkit'

    input:
    tuple val(meta), path(fastq)

    output:
    tuple val(meta), path("${meta.id}.subsample.fastq.gz"), emit: fastq

    script:
    """
    N_TOTAL=\$(seqkit stats -j ${task.cpus} -T ${fastq} | tail -n1 | cut -f4)
    if [ "\${N_TOTAL}" -le "${params.downsample_reads}" ]; then
        cp ${fastq} ${meta.id}.subsample.fastq.gz
    else
        seqkit sample -j ${task.cpus} -2 -n ${params.downsample_reads} -s 42 ${fastq} -o ${meta.id}.subsample.fastq.gz
    fi
    """
}
