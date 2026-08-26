process NANOPLOT {
    tag { "$meta.id" }
    publishDir { "${params.outdir}/02_qc/${meta.id}" }, mode: 'copy'
    conda 'bioconda::nanoplot'

    input:
    tuple val(meta), path(fastq)

    output:
    path "*", emit: report

    script:
    """
    NanoPlot --fastq ${fastq} -o . -p ${meta.id}_ --N50 --tsv_stats -t ${task.cpus}
    """
}
