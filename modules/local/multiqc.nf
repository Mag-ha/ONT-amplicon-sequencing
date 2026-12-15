process MULTIQC {
    publishDir "${params.outdir}/multiqc", mode: 'copy'
    conda 'bioconda::multiqc'

    input:
    path '*'

    output:
    path "${workflow.runName}_multiqc_report.html", emit: report

    script:
    """
    multiqc . -n "${workflow.runName}_multiqc_report.html"
    """
}
