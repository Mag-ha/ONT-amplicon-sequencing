process CUTADAPT_TRIM {
    tag { "$meta.id" }
    publishDir { "${params.outdir}/05_primer_trim/${meta.id}" }, mode: 'copy'
    conda 'bioconda::cutadapt'

    input:
    tuple val(meta), path(fastq)

    output:
    tuple val(meta), path("${meta.id}.primertrim.fastq.gz"), emit: fastq
    path "${meta.id}.cutadapt.log", emit: log

    script:
    // Runs on READS, before consensus building -- not on the finished
    // consensus. Two reasons, and the orientation one is the critical one:
    //
    //   1. Nanopore reads come off the flow cell in both orientations
    //      (~50/50). spoa's partial order alignment assumes a single
    //      orientation, so a mixed-strand pileup yields a chimeric consensus
    //      -- in practice longer than any input read, with garbled ends.
    //      --revcomp checks both strands and writes every read out in
    //      canonical (forward-primer-first) orientation, which is what makes
    //      the consensus step work at all.
    //   2. Primers are intact on the reads; after assembly/polishing the
    //      termini are the least reliable part of the consensus.
    //
    // -n 2 is required, not cosmetic: cutadapt removes at most ONE adapter per
    // read by default, so with both -g and -a given it trims whichever matched
    // best and leaves the other primer on. Checked against cutadapt 5.2 on
    // reads carrying both primers: 417 bp out of a 400 bp insert with the
    // default, 400 bp with -n 2.
    //
    // -g and -a are independent (not a linked FWD...REV_RC adapter), so
    // --discard-untrimmed only drops a read when NEITHER primer matched --
    // i.e. reads whose orientation couldn't be established, which are exactly
    // the ones that would poison the consensus.
    """
    REV_RC=\$(echo "${params.primer_rev_seq}" | rev | tr ACGTacgt TGCAtgca)
    cutadapt \\
        -g "${params.primer_fwd_seq}" \\
        -a "\${REV_RC}" \\
        --revcomp \\
        -e ${params.cutadapt_max_error_rate} \\
        -O ${params.primer_min_overlap} \\
        -n 2 \\
        -j ${task.cpus} \\
        --discard-untrimmed \\
        -o ${meta.id}.primertrim.fastq.gz \\
        ${fastq} > ${meta.id}.cutadapt.log
    """
}
