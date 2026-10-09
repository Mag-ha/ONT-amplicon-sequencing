process DORADO_BASECALL {
    tag "dorado_basecall"
    publishDir "${params.outdir}/00_basecall", mode: 'copy'
    // samtools comes from conda; Dorado is a standalone ONT binary and is NOT
    // on Bioconda, so it is called from the host PATH via --dorado_path.
    // Nextflow prepends the conda env to PATH rather than replacing it, so a
    // dorado on the host PATH still resolves inside the task.
    conda 'bioconda::samtools'

    input:
    path signal_dir

    output:
    path "basecalled.fastq.gz", emit: fastq

    script:
    // Only runs when --input_dir holds raw signal (pod5/fast5) and no
    // basecalled fastq -- an existing basecall always wins over redoing it.
    //
    // Dorado writes BAM to stdout; that is the only output form its own
    // documentation shows (`dorado basecaller hac pod5s/ > calls.bam`), so the
    // conversion to fastq goes through samtools rather than an --emit-fastq
    // flag, which is absent from current Dorado docs. Piping straight through
    // also avoids materialising a whole run's BAM next to the fastq.
    //
    // --device is omitted unless set: Dorado already defaults to multi-GPU
    // `cuda:all` on its own. Set --dorado_device to pick specific GPUs
    // (e.g. 'cuda:0,2') or to force 'cpu' -- though CPU basecalling of a full
    // run takes days, not hours.
    def device_opt = params.dorado_device ? "--device ${params.dorado_device}" : ''
    """
    set -o pipefail

    ${params.dorado_path} basecaller \\
        ${params.dorado_model} \\
        ${signal_dir} \\
        ${device_opt} \\
        | samtools fastq - \\
        | gzip > basecalled.fastq.gz
    """
}
