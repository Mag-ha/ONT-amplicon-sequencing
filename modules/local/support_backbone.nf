process SUPPORT_BACKBONE {
    tag { "$meta.id" }
    publishDir { "${params.outdir}/06c_backbone/${meta.id}" }, mode: 'copy'
    conda 'bioconda::seqkit bioconda::minimap2'

    input:
    tuple val(meta), path(fastq)

    output:
    tuple val(meta), path("${meta.id}.backbone.fasta"), emit: fasta
    path "${meta.id}.backbone.txt",          emit: report
    path "${meta.id}.candidate_support.tsv", emit: support

    script:
    // Fallback draft for rapid prep when overlap assembly yields nothing.
    //
    // A consensus does not strictly need an assembly here: racon and medaka
    // rebuild a draft base by base from ALL of the sample's reads, so a single
    // read can serve as the backbone. WHICH read decides everything that
    // follows, though, because neither polisher ever extends or restructures a
    // draft -- it only corrects the bases it is given.
    //
    // Up to 1.3.2 this took the longest read inside the amplicon window, which
    // is precisely the wrong rule: in a transposase library the long tail is
    // enriched for chimeras, concatemers and hairpin artefacts, so sorting by
    // length puts the least representative molecules on top.
    //
    // Candidates are scored by bin/select_draft.sh, which is shared with the
    // contig selection in MINIASM_ASSEMBLE -- the same question is being asked
    // of a set of reads as of a set of unitigs.
    def max_cand = params.backbone_max_candidates as int
    def min_cov  = params.backbone_min_covered
    def min_rep  = params.backbone_min_repeat_span
    """
    set -o pipefail

    # ---- 1. Candidate pool -------------------------------------------------
    # Narrowed to plausibly intact molecules first: a read outside the amplicon
    # window makes a poor backbone however well supported it turns out to be.
    seqkit seq -m ${params.amplicon_min} -M ${params.amplicon_max} ${fastq} > pool.fastq 2>/dev/null || true
    POOL="within the expected amplicon window (${params.amplicon_min}-${params.amplicon_max} bp)"

    if [ ! -s pool.fastq ]; then
        seqkit seq -M ${params.amplicon_max} ${fastq} > pool.fastq 2>/dev/null || true
        POOL="at or below amplicon_max (NO read reached ${params.amplicon_min} bp)"
    fi

    if [ ! -s pool.fastq ]; then
        cp ${fastq} pool.fastq
        POOL="UNFILTERED (every read exceeds amplicon_max, so every candidate is probably a chimera)"
    fi

    # ---- 2. The longest candidates, IDs only -------------------------------
    # Length still decides who gets SCORED -- a backbone has to span the
    # amplicon and cannot be lengthened later -- but no longer who wins.
    #
    # Sorted to a FILE first, deliberately. `seqkit sort | seqkit head` exits as
    # soon as head has its N records, which sends SIGPIPE to the sort still
    # writing upstream; with pipefail set that fails the task with exit 141,
    # and only when the pool is larger than ${max_cand} -- so a small test
    # sample never shows it.
    seqkit sort -l -r pool.fastq > pool.sorted.fastq
    seqkit head -n ${max_cand} pool.sorted.fastq \\
        | seqkit fq2fa \\
        | seqkit seq -i > candidates.fasta

    # ---- 3. Score and rank -------------------------------------------------
    select_draft.sh candidates.fasta ${fastq} ${min_cov} \\
        ${params.amplicon_min} ${params.amplicon_max} ${min_rep} ${task.cpus}

    if [ ! -s ranked.tsv ]; then
        echo "ERROR: no backbone candidate could be scored for ${meta.id}." >&2
        exit 1
    fi
    cp candidate_metrics.tsv ${meta.id}.candidate_support.tsv

    # ---- 4. The winner -----------------------------------------------------
    read -r WINNER W_LEN W_SUP W_COV W_REP W_WIN W_ELIG < ranked.tsv
    seqkit grep -f winner.txt candidates.fasta > backbone.raw.fasta
    sed "1s/.*/>${meta.id}_backbone/" backbone.raw.fasta > ${meta.id}.backbone.fasta

    # ---- 5. Report ---------------------------------------------------------
    STATS=\$(seqkit stats -T ${fastq} | tail -n 1)
    N_ALL=\$(printf '%s' "\${STATS}" | cut -f4)
    L_MIN=\$(printf '%s' "\${STATS}" | cut -f6)
    L_AVG=\$(printf '%s' "\${STATS}" | cut -f7)
    L_MAX=\$(printf '%s' "\${STATS}" | cut -f8)
    N_POOL=\$(seqkit stats -T pool.fastq | tail -n 1 | cut -f4)
    N_CAND=\$(grep -c '^>' candidates.fasta || true)
    N_REPEAT=\$(awk -F'\\t' '\$5 != "none"' ranked.tsv | wc -l || true)
    PCT_SUP=\$(awk -v a="\${W_SUP}" -v b="\${N_ALL}" 'BEGIN { printf "%.1f", (b > 0 ? 100 * a / b : 0) }')
    LONGEST=\$(head -n 1 candidates.fasta | sed 's/^>//')

    if [ "\${W_ELIG}" = "1" ]; then
        VERDICT="accepted -- no internal repeat, and the reads cover it end to end"
    elif [ "\${W_REP}" != "none" ]; then
        VERDICT="NO CLEAN CANDIDATE -- the best one carries a \${W_REP} repeat"
    else
        VERDICT="NO CANDIDATE PASSED -- best coverage was \${W_COV}%, ${min_cov}% required"
    fi

    {
        echo "sample:              ${meta.id}"
        echo "backbone:            \${WINNER}"
        echo "backbone length:     \${W_LEN} bp"
        echo "read support:        \${W_SUP} of \${N_ALL} reads (\${PCT_SUP}%)"
        echo "backbone covered:    \${W_COV}% (threshold ${min_cov}%)"
        echo "internal repeat:     \${W_REP}"
        echo "verdict:             \${VERDICT}"
        echo ""
        echo "expected amplicon:   ${params.amplicon_min}-${params.amplicon_max} bp"
        echo "candidate pool:      \${POOL}"
        echo "candidates scored:   \${N_CAND} of \${N_POOL} pooled reads (the longest ones)"
        echo "rejected for repeat: \${N_REPEAT} of \${N_CAND}"
        echo "all reads:           \${N_ALL} reads, length min/mean/max \${L_MIN}/\${L_AVG}/\${L_MAX} bp"
        echo "longest candidate:   \${LONGEST}"
        echo "                     (the backbone that versions up to 1.3.2 would have taken)"
        echo ""
        echo "Full ranking: ${meta.id}.candidate_support.tsv"
        echo ""
        echo "Overlap assembly produced no contig for this sample, so a single read is"
        echo "used as the draft and polished with all of the sample's reads."
        echo ""
        echo "Three limits to keep in mind:"
        echo " 1. racon and medaka correct a draft but never extend it, so the final"
        echo "    consensus is capped at the backbone length above. Well short of the"
        echo "    expected amplicon means a fragment of the target, not the whole product."
        echo " 2. The consensus inherits the backbone's structure. The coverage figure"
        echo "    above is the check on a chimera: a chimeric backbone is covered only"
        echo "    over the part of it that came from the real amplicon."
        echo " 3. Coverage cannot see a repeat. A hairpin read carries the amplicon"
        echo "    twice, so its own reads cover it end to end and it scores as well as"
        echo "    a genuine molecule. The 'internal repeat' line above is that check:"
        echo "    it comes from aligning the candidate against itself."
        if [ "\${W_ELIG}" != "1" ]; then
            echo ""
            echo "ACTION NEEDED FOR THIS SAMPLE. No candidate was both repeat-free and"
            echo "covered to ${min_cov}%, so no long read here is a clean, representative"
            echo "molecule. Treat this consensus as unreliable, and read"
            echo "06a_miniasm/${meta.id}/${meta.id}.miniasm.log: a high overlap count with"
            echo "zero unitigs means the assembly graph was too dense to resolve, and"
            echo "raising --miniasm_min_span will recover the sample where no choice of"
            echo "backbone can."
        fi
    } > ${meta.id}.backbone.txt
    """
}
