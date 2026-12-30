process MULTIQC {
    publishDir "${params.outdir}/multiqc", mode: 'copy'
    conda 'bioconda::multiqc'

    input:
    path '*'

    output:
    path "${workflow.runName}_multiqc_report.html", emit: report

    script:
    // MultiQC scales read counts to MILLIONS by default (read_count_multiplier
    // 1e-6), which on an amplicon run of a few thousand reads per barcode
    // renders every General Statistics cell as 0.0. Base counts default to
    // millions too, and a small barcode lands at 0.1 Mb. Both are switched to
    // thousands so the table shows real numbers. long_read_count_* is already
    // thousands in MultiQC defaults and is set here only to say so explicitly.
    """
    cat > multiqc_config.yaml <<'MQC_CONFIG'
read_count_multiplier: 0.001
read_count_prefix: "K"
read_count_desc: "thousands"
long_read_count_multiplier: 0.001
long_read_count_prefix: "K"
long_read_count_desc: "thousands"
base_count_multiplier: 0.001
base_count_prefix: "Kb"
base_count_desc: "thousands"
MQC_CONFIG

    multiqc . -c multiqc_config.yaml -n "${workflow.runName}_multiqc_report.html"
    """
}
