process DORADO_BASECALL {
    tag "dorado_basecall"
    publishDir "${params.outdir}/00_basecall", mode: 'copy'
    // No `conda` directive: Dorado is a standalone ONT binary, not on
    // Bioconda. Install it separately and make sure it's on PATH, or set
    // --dorado_path to the full path of the binary.

    input:
    path signal_dir

    output:
    path "basecalled.fastq.gz", emit: fastq

    script:
    // Only runs when --input_dir holds raw signal (pod5/fast5) and no
    // basecalled fastq -- an existing basecall always wins over redoing it.
    //
    // Basecalling is by far the most compute-heavy step in the pipeline and
    // is GPU work in practice: a sup-model run on CPU takes days, not hours.
    // --dorado_device defaults to 'auto'; set it to 'cuda:all' to pin a GPU
    // or 'cpu' if you really mean to. Verify the flags against your
    // installed version with `dorado basecaller --help`.
    //
    // --medaka_model must correspond to --dorado_model: polishing with a
    // model that doesn't match the basecaller degrades the consensus
    // silently.
    """
    ${params.dorado_path} basecaller \\
        ${params.dorado_model} \\
        ${signal_dir} \\
        --device ${params.dorado_device} \\
        --emit-fastq \\
        > basecalled.fastq

    gzip basecalled.fastq
    """
}
