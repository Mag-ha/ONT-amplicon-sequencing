process QCAT_DEMUX {
    tag "qcat"
    publishDir "${params.outdir}/01_demux", mode: 'copy'
    conda 'bioconda::qcat'

    input:
    path pooled_fastq

    output:
    path "demux_out/barcode*.fastq", emit: barcode_fastqs
    path "demux_out/none.fastq", emit: unclassified, optional: true

    script:
    """
    mkdir -p demux_out
    zcat -f ${pooled_fastq} | qcat -b demux_out --kit ${params.barcode_kit} --min-score ${params.qcat_min_score}
    """
}
