process CUTADAPT_TRIM {
    tag { "$meta.id" }
    publishDir { "${params.outdir}/07_primer_trim/${meta.id}" }, mode: 'copy'
    conda 'bioconda::cutadapt'

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("${meta.id}.trimmed.fasta"), emit: fasta
    path "${meta.id}.cutadapt.log", emit: log

    script:
    // Forward primer at the 5' end, reverse-complement of the reverse
    // primer at the 3' end (that's what the reverse primer looks like on
    // the top strand). --revcomp makes cutadapt also search/rescue the
    // opposite orientation and output everything in canonical orientation.
    //
    // Deliberately NOT using linked-adapter syntax (-g FWD...REV_RC): that
    // requires both primers to match essentially in full, so a consensus
    // truncated by even a few bp at one end (common after miniasm/spoa +
    // racon/medaka polishing, which can pull back slightly at the true
    // termini) gets the whole read discarded. Independent -g/-a adapters
    // let cutadapt's normal boundary-tolerant matching apply to each end
    // separately -- it finds the longest confident partial match at a read
    // boundary (down to -O bp overlap) rather than requiring the full
    // primer. --discard-untrimmed then only drops a read if NEITHER primer
    // was found at all.
    """
    REV_RC=\$(echo "${params.primer_rev_seq}" | rev | tr ACGTacgt TGCAtgca)
    cutadapt \\
        -g "${params.primer_fwd_seq}" \\
        -a "\${REV_RC}" \\
        --revcomp \\
        -e ${params.cutadapt_max_error_rate} \\
        -O 3 \\
        -j ${task.cpus} \\
        --discard-untrimmed \\
        -o ${meta.id}.trimmed.fasta \\
        ${fasta} > ${meta.id}.cutadapt.log
    """
}
