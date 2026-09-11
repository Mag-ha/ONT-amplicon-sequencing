process COUNT_READS {
    tag { "$meta.id" }
    conda 'bioconda::seqkit'

    input:
    tuple val(meta), path(fastq)

    output:
    tuple val(meta), path(fastq), env('N_READS'), emit: counted

    script:
    """
    export N_READS=\$(seqkit stats -j ${task.cpus} -T ${fastq} | tail -n1 | cut -f4)
    """
}
