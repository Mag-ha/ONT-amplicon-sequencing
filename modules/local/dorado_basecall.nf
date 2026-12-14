process DORADO_BASECALL {
    tag "dorado_basecall"
    publishDir "${params.outdir}/00_basecall", mode: 'copy'
    // No conda env: dorado writes FASTQ itself via --emit-fastq, so samtools
    // is not needed. Dorado is a standalone ONT binary, not on Bioconda, and is
    // called via --dorado_path. A task shell is NON-INTERACTIVE and does not
    // read ~/.bashrc, so a dorado put on PATH there is invisible here -- hence
    // the preflight check below.

    input:
    path signal_dir

    output:
    path "basecalled.fastq.gz", emit: fastq
    path "dorado.log",          emit: log

    script:
    // Only runs when --input_dir holds raw signal (pod5/fast5) and no
    // basecalled fastq -- an existing basecall always wins over redoing it.
    //
    // --emit-fastq writes FASTQ to stdout directly. An earlier version piped
    // dorado's default BAM through `samtools fastq` because the flag is absent
    // from dorado's README -- but `dorado basecaller --help` lists it, so that
    // detour only added a conda environment and a pipe for nothing.
    //
    // --no-trim is REQUIRED here, not optional. dorado trims barcodes,
    // adapters and primers by default ("If option is not chosen, trimming of
    // all three is enabled"), and this process is always followed by
    // DORADO_DEMUX. Trimmed barcodes leave demux nothing to classify: every
    // read lands in unclassified and no per-barcode file is written. ONT's own
    // documentation warns of exactly this. Keeping the primers matters too --
    // CUTADAPT_TRIM needs them to orient reads under ligation prep. Adapters
    // are removed later by PORECHOP_ABI, and demux trims the barcodes itself.
    //
    // --device is omitted unless set: Dorado already defaults to multi-GPU
    // `cuda:all` on its own. Set --dorado_device to pick specific GPUs
    // (e.g. 'cuda:0,2') or to force 'cpu' -- though CPU basecalling of a full
    // run takes days, not hours.
    def device_opt = params.dorado_device ? "--device ${params.dorado_device}" : ''
    """
    set -o pipefail

    # A task shell does not source ~/.bashrc, so a dorado added to PATH there
    # is not on this PATH. Say that, instead of failing with "command not found".
    if ! command -v ${params.dorado_path} >/dev/null 2>&1; then
        echo "ERROR: dorado not found as '${params.dorado_path}'." >&2
        echo "" >&2
        echo "Nextflow runs each task in a non-interactive shell, which does NOT read" >&2
        echo "~/.bashrc -- so adding dorado to PATH there does not make it visible here," >&2
        echo "even though it works in your own terminal." >&2
        echo "" >&2
        echo "Pass the binary's full path instead:" >&2
        echo "  --dorado_path /full/path/to/dorado-<version>-linux-x64/bin/dorado" >&2
        echo "" >&2
        echo "Check it with:  ls -l <that path> && <that path> --version" >&2
        exit 127
    fi

    # Version first, so a successful run records which dorado produced the reads.
    echo "=== dorado --version ===" > dorado.log
    ${params.dorado_path} --version >> dorado.log 2>&1 || true
    echo "=== basecaller ===" >> dorado.log

    # dorado's progress and any error go to stderr; keep them. Note Nextflow
    # publishes nothing from a FAILED task, so on failure this log stays in the
    # work directory -- read .command.err there instead.
    ${params.dorado_path} basecaller \\
        ${params.dorado_model} \\
        ${signal_dir} \\
        --no-trim \\
        --emit-fastq \\
        ${device_opt} \\
        2>> dorado.log \\
        | gzip > basecalled.fastq.gz
    """
}
