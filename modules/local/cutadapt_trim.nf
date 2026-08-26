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
    // Linked-adapter trimming: forward primer at the 5' end, and the
    // reverse-complement of the reverse primer at the 3' end (that's what
    // the reverse primer looks like on the top strand). --revcomp makes
    // cutadapt also search/rescue the opposite orientation and output
    // everything in canonical (forward-primer-first) orientation.
    """
    REV_RC=\$(echo "${params.primer_rev_seq}" | rev | tr ACGTacgt TGCAtgca)
    cutadapt \\
        -g "${params.primer_fwd_seq}...\${REV_RC}" \\
        --revcomp \\
        -e ${params.cutadapt_max_error_rate} \\
        --discard-untrimmed \\
        -o ${meta.id}.trimmed.fasta \\
        ${fasta} > ${meta.id}.cutadapt.log
    """
}
