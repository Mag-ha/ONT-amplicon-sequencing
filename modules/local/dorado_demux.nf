process DORADO_DEMUX {
    tag "dorado_demux"
    publishDir "${params.outdir}/01_demux", mode: 'copy'
    // No `conda` directive: Dorado is a standalone ONT binary, not on
    // Bioconda. Install it separately and point --dorado_path at it. A task
    // shell does not read ~/.bashrc, so a dorado added to PATH there is not
    // visible here -- hence the preflight check below, as in DORADO_BASECALL.

    input:
    path pooled_fastq

    output:
    // '**' so nested output is found. dorado's --output-dir is documented as
    // "the root of the nested output folder structure", and it does nest: a
    // single-level glob matched nothing and the process failed with "missing
    // output file" while the per-barcode files sat one directory deeper.
    path "demux_out/**barcode*.fastq",      emit: barcode_fastqs
    path "demux_out/**unclassified*.fastq", emit: unclassified, optional: true
    path "dorado_demux.log",               emit: log

    script:
    // Flags are worth confirming against your installed Dorado version
    // (`dorado demux --help`) -- this path only runs when the input is not
    // already split per sample, so it sees far less use than the rest of the
    // pipeline.
    """
    if ! command -v ${params.dorado_path} >/dev/null 2>&1; then
        echo "ERROR: dorado not found as '${params.dorado_path}'. A Nextflow task shell does not read ~/.bashrc, so pass the full path: --dorado_path /full/path/to/dorado" >&2
        exit 127
    fi

    mkdir -p demux_out

    echo "=== dorado --version ===" > dorado_demux.log
    ${params.dorado_path} --version >> dorado_demux.log 2>&1 || true
    echo "=== demux ===" >> dorado_demux.log

    ${params.dorado_path} demux \\
        --kit-name ${params.barcode_kit} \\
        --output-dir demux_out \\
        --emit-fastq \\
        --threads ${task.cpus} \\
        ${pooled_fastq} 2>> dorado_demux.log

    # dorado can exit 0 having classified nothing, in which case the output
    # glob matches no file and Nextflow reports only "missing output file".
    # Say what actually happened instead.
    echo "=== files written (recursive) ===" >> dorado_demux.log
    find demux_out -type f >> dorado_demux.log 2>&1 || true

    N_BC=\$(find demux_out -type f -name '*barcode*' 2>/dev/null | wc -l)
    if [ "\${N_BC}" -eq 0 ]; then
        echo "ERROR: dorado demux produced no per-barcode file." >&2
        echo "" >&2
        echo "It wrote (recursive listing):" >&2
        find demux_out >&2 2>/dev/null || echo "  (demux_out is empty)" >&2
        echo "" >&2
        echo "Two usual causes:" >&2
        echo " 1. The reads carry no barcodes any more. If this pipeline did the" >&2
        echo "    basecalling, dorado basecaller may have trimmed the adapters and" >&2
        echo "    barcodes off -- ONT's own docs warn that trimming before demux" >&2
        echo "    'could prevent demultiplexing from working properly'. Check" >&2
        echo "    'dorado basecaller --help' for a no-trim option, or have dorado" >&2
        echo "    classify during basecalling instead (it supports --kit-name there)." >&2
        echo " 2. --barcode_kit (${params.barcode_kit}) is not the kit that was used," >&2
        echo "    so nothing matches and every read lands in unclassified." >&2
        echo "" >&2
        echo "If the files above are .bam rather than .fastq, --emit-fastq is not" >&2
        echo "doing what this module assumes; check 'dorado demux --help'." >&2
        exit 1
    fi
    """
}
