process SEQKIT_SAMPLE {
    tag { "$meta.id" }
    conda 'bioconda::seqkit'

    input:
    tuple val(meta), path(fastq)

    output:
    tuple val(meta), path("${meta.id}.subsample.fastq.gz"), emit: fastq

    script:
    // Fragment assembly needs more reads than a full-length POA does, so the
    // cap depends on the library prep.
    def rapid = params.library_prep.toString().toLowerCase() == 'rapid'
    def cap   = rapid ? params.downsample_reads_rapid : params.downsample_reads
    """
    N_TOTAL=\$(seqkit stats -j ${task.cpus} -T ${fastq} | tail -n1 | cut -f4)
    if [ "\${N_TOTAL}" -le "${cap}" ]; then
        cp ${fastq} ${meta.id}.subsample.fastq.gz
    else
        seqkit sample -j ${task.cpus} -2 -n ${cap} -s 42 ${fastq} -o ${meta.id}.subsample.fastq.gz
    fi
    """
}
