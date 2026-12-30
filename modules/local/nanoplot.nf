process NANOPLOT {
    tag { "$meta.id" }
    publishDir { "${params.outdir}/02_qc/${meta.id}" }, mode: 'copy'
    conda 'bioconda::nanoplot'

    input:
    tuple val(meta), path(fastq)

    output:
    // NanoPlot's -p prefixes every file it writes with the sample id, so this
    // glob takes its outputs and leaves the staged input fastq behind -- a
    // bare "*" published the input into 02_qc/ as well, and handed it to
    // MultiQC.
    path "${meta.id}_*", emit: report

    script:
    // No known NanoPlot flag suppresses its per-plot HTML output at the
    // source, so it still gets generated and then deleted -- static PNGs
    // are kept for individual plots instead. The four rm'd plot types (by
    // name) are dropped entirely, not useful for amplicon QC;
    // WeightedHistogramReadlength, LengthvsQualityScatterPlot_kde,
    // Yield_By_Length and NanoStats.txt are kept. The combined
    // NanoPlot-report.html is kept as the one HTML exception.
    """
    NanoPlot --fastq ${fastq} -o . -p ${meta.id}_ --N50 --tsv_stats -t ${task.cpus}
    rm -f ${meta.id}_Non_weightedHistogramReadlength.* \\
          ${meta.id}_Non_weightedLogTransformed_HistogramReadlength.* \\
          ${meta.id}_WeightedLogTransformed_HistogramReadlength.* \\
          ${meta.id}_LengthvsQualityScatterPlot_dot.*
    for f in *.html; do
        [ "\$f" = "${meta.id}_NanoPlot-report.html" ] || rm -f "\$f"
    done
    """
}
