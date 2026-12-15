process CUTADAPT_CONSENSUS {
    tag { "$meta.id" }
    publishDir { "${params.outdir}/07b_primer_trim/${meta.id}" }, mode: 'copy'
    conda 'bioconda::cutadapt'

    input:
    tuple val(meta), path(consensus)

    output:
    tuple val(meta), path("${meta.id}.trimmed.fasta"), emit: fasta
    path "${meta.id}.cutadapt-consensus.log", emit: log

    script:
    // The rapid-prep counterpart to CUTADAPT_TRIM: primers come off the
    // finished consensus instead of the reads, because rapid reads mostly
    // carry no primer at all.
    //
    // Three differences from the read-level step:
    //   1. No --discard-untrimmed. An assembled consensus may genuinely not
    //      reach the primer sites, and that is no reason to throw the sequence
    //      away -- ITSx locates the regions from sequence content regardless.
    //   2. A much lower -O: assembly often stops partway into the primer, so
    //      only the first few bases are left to match.
    //   3. -n 2, for the same reason as the read-level step: cutadapt strips
    //      only one adapter per sequence by default, which would leave one
    //      primer on the consensus.
    //   4. --revcomp still matters. A miniasm contig comes out in whichever
    //      orientation the overlap graph produced, so this is the one chance
    //      to put it forward-primer-first.
    """
    REV_RC=\$(echo "${params.primer_rev_seq}" | rev | tr ACGTacgt TGCAtgca)

    cutadapt \\
        -g "${params.primer_fwd_seq}" \\
        -a "\${REV_RC}" \\
        --revcomp \\
        -e ${params.cutadapt_max_error_rate} \\
        -O ${params.consensus_primer_min_overlap} \\
        -n 2 \\
        -j ${task.cpus} \\
        -o ${meta.id}.trimmed.fasta \\
        ${consensus} > ${meta.id}.cutadapt-consensus.log

    # cutadapt --revcomp appends " rc" to the name of a sequence it flipped;
    # the header is the sample id and run name, so restore it either way.
    sed -i "1s/.*/>${meta.id}_${workflow.runName}/" ${meta.id}.trimmed.fasta
    """
}
