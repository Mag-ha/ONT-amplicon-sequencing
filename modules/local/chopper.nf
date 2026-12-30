process CHOPPER_FILTER {
    tag { "$meta.id" }
    publishDir { "${params.outdir}/04_length_filter/${meta.id}" }, mode: 'copy'
    conda 'bioconda::chopper'

    input:
    tuple val(meta), path(fastq)

    output:
    tuple val(meta), path("${meta.id}.filtered.fastq.gz"), emit: fastq

    script:
    // Rapid prep fragments the amplicon, so the amplicon-sized lower bound
    // would discard nearly every read. The upper bound is kept either way.
    def rapid  = params.library_prep.toString().toLowerCase() == 'rapid'
    def minlen = rapid ? params.rapid_min_length : params.amplicon_min - params.length_pad
    def maxlen = params.amplicon_max + params.length_pad
    """
    zcat -f ${fastq} | chopper --threads ${task.cpus} -q ${params.min_quality} -l ${minlen} --maxlength ${maxlen} | gzip > ${meta.id}.filtered.fastq.gz
    """
}
