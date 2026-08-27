process NANOPLOT {
    tag { "$meta.id" }
    publishDir { "${params.outdir}/02_qc/${meta.id}" }, mode: 'copy'
    conda 'bioconda::nanoplot'

    input:
    tuple val(meta), path(fastq)

    output:
    path "*", emit: report

    script:
    // NanoPlot's -f/--format only accepts static image formats (png, pdf,
    // svg, ...), not "html" -- the interactive HTML plots are generated
    // separately regardless of that flag. So instead of trying to force an
    // html-only mode, just delete the .png files afterward. The four rm'd
    // plot types (by name) are dropped entirely, not useful for amplicon
    // QC; WeightedHistogramReadlength, LengthvsQualityScatterPlot_kde,
    // Yield_By_Length, NanoPlot-report.html and NanoStats.txt are kept.
    """
    NanoPlot --fastq ${fastq} -o . -p ${meta.id}_ --N50 --tsv_stats -t ${task.cpus}
    rm -f ${meta.id}_Non_weightedHistogramReadlength.* \\
          ${meta.id}_Non_weightedLogTransformed_HistogramReadlength.* \\
          ${meta.id}_WeightedLogTransformed_HistogramReadlength.* \\
          ${meta.id}_LengthvsQualityScatterPlot_dot.*
    rm -f *.png
    """
}
