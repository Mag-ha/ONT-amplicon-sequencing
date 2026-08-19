process CONCAT_FASTQ {
    tag "concat"
    publishDir "${params.outdir}/00_concat", mode: 'copy'

    input:
    path fastq_files

    output:
    path "pooled.fastq.gz", emit: fastq

    script:
    """
    cat ${fastq_files} > pooled.fastq.gz
    """
}
