process NANOPLOT {
    tag { "$meta.id" }
    publishDir { "${params.outdir}/02_qc/${meta.id}" }, mode: 'copy'
    conda 'bioconda::nanoplot'

    input:
    tuple val(meta), path(fastq)

    output:
    path "*", emit: report

    script:
    // No known NanoPlot flag suppresses its HTML output at the source, so
    // it still gets generated and then deleted -- static PNGs are kept
    // instead. The four rm'd plot types (by name) are dropped entirely,
    // not useful for amplicon QC; WeightedHistogramReadlength,
    // LengthvsQualityScatterPlot_kde, Yield_By_Length and NanoStats.txt
    // are kept. This also removes the combined NanoPlot-report.html.
    """
    NanoPlot --fastq ${fastq} -o . -p ${meta.id}_ --N50 --tsv_stats -t ${task.cpus}
    rm -f ${meta.id}_Non_weightedHistogramReadlength.* \\
          ${meta.id}_Non_weightedLogTransformed_HistogramReadlength.* \\
          ${meta.id}_WeightedLogTransformed_HistogramReadlength.* \\
          ${meta.id}_LengthvsQualityScatterPlot_dot.*
    rm -f *.html
    """
}
