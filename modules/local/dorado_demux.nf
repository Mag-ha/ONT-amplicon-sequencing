process DORADO_DEMUX {
    tag "dorado_demux"
    publishDir "${params.outdir}/01_demux", mode: 'copy'
    // No `conda` directive: Dorado is a standalone ONT binary, not on
    // Bioconda. Install it separately and make sure it's on PATH, or set
    // --dorado_path to the full path of the binary.

    input:
    path pooled_fastq

    output:
    path "demux_out/*barcode*.fastq",      emit: barcode_fastqs
    path "demux_out/*unclassified*.fastq", emit: unclassified, optional: true

    script:
    // --threads, like the other flags here, is worth confirming against your
    // installed Dorado version (`dorado demux --help`) -- this fallback path
    // only runs when fastq_pass isn't already split per sample, so it sees
    // far less real-world use than the rest of the pipeline.
    """
    mkdir -p demux_out
    ${params.dorado_path} demux \\
        --kit-name ${params.barcode_kit} \\
        --output-dir demux_out \\
        --emit-fastq \\
        --threads ${task.cpus} \\
        ${pooled_fastq}
    """
}
