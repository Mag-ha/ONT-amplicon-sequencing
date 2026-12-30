process MINIASM_ASSEMBLE {
    tag { "$meta.id" }
    publishDir { "${params.outdir}/06a_miniasm/${meta.id}" }, mode: 'copy'
    conda 'bioconda::miniasm bioconda::minimap2 bioconda::seqkit'

    input:
    tuple val(meta), path(fastq)

    output:
    tuple val(meta), path("${meta.id}.miniasm.fasta"), env('N_CONTIGS'), emit: result
    path "${meta.id}.miniasm.log",        emit: log
    path "${meta.id}.contig_choice.tsv",  emit: choice

    script:
    // miniasm is a genome assembler and its defaults are sized for genomes:
    // -s (min span) defaults to 2000 bp, at or above a typical amplicon, so
    // every overlap is filtered out and the assembly comes back empty however
    // much depth a sample has. It is scaled to the data instead.
    //
    // Both knobs are overridable, because the right value is not predictable
    // from the amplicon alone. Observed on a real rapid-prep sample: 1.2M
    // overlaps from 1957 reads (~620 per read) passed every miniasm filter --
    // 1940 of 1957 sequences survived selection -- and graph cleaning then
    // emitted no unitig at all. A minimum overlap set from the fragment FLOOR
    // rather than the typical fragment length makes the graph that dense, so
    // raising --miniasm_min_span is the first thing to try there.
    def rapid     = params.library_prep.toString().toLowerCase() == 'rapid'
    def auto_span = rapid ? Math.max(100, (params.rapid_min_length * 0.5) as int)
                          : Math.max(200, (params.amplicon_min * 0.5) as int)
    def min_span  = params.miniasm_min_span ?: auto_span
    def min_cov   = params.miniasm_min_coverage
    def sel_cov   = params.backbone_min_covered
    def sel_rep   = params.backbone_min_repeat_span
    """
    minimap2 -x ava-ont -t ${task.cpus} ${fastq} ${fastq} | gzip -1 > overlaps.paf.gz

    # miniasm reports its per-filter statistics on stderr. Keep them next to
    # the result instead of only in the task's work directory: when an
    # assembly comes back empty, this file is the explanation, and `|| true`
    # below means a hard failure otherwise looks identical to "no contigs".
    miniasm -s ${min_span} -c ${min_cov} -f ${fastq} overlaps.paf.gz \\
        > assembly.gfa 2> ${meta.id}.miniasm.log || true

    echo "miniasm invoked with -s ${min_span} -c ${min_cov}" >> ${meta.id}.miniasm.log
    printf 'overlap records from minimap2: %s\\n' "\$(zcat overlaps.paf.gz | wc -l)" >> ${meta.id}.miniasm.log
    printf 'unitigs (S lines) in the graph: %s\\n' "\$(grep -c '^S' assembly.gfa || true)" >> ${meta.id}.miniasm.log

    if [ -s assembly.gfa ]; then
        awk '/^S/{print ">"\$2"\\n"\$3}' assembly.gfa > all_contigs.fasta
    else
        touch all_contigs.fasta
    fi

    # Choose among the contigs rather than taking the longest. Length is the
    # wrong tie-break here for the same reason it is wrong for the read
    # backbone: an inverted repeat makes a unitig fold back on itself and a
    # concatemer carries the amplicon twice, so BOTH artefacts come out longer
    # than the genuine contig and win a length sort. Neither is visible to read
    # support either -- a concatemer is covered end to end by the very reads it
    # duplicates -- which is why select_draft.sh aligns each candidate against
    # itself as well. See bin/select_draft.sh.
    export N_CONTIGS=\$(grep -c '^>' all_contigs.fasta || true)
    if [ "\${N_CONTIGS}" -gt 0 ]; then
        select_draft.sh all_contigs.fasta ${fastq} ${sel_cov} \\
            ${params.amplicon_min} ${params.amplicon_max} ${sel_rep} ${task.cpus}
        seqkit grep -f winner.txt all_contigs.fasta > ${meta.id}.miniasm.fasta
        cp candidate_metrics.tsv ${meta.id}.contig_choice.tsv
        {
            echo ""
            echo "contig selection (see ${meta.id}.contig_choice.tsv):"
            echo "  candidates: \${N_CONTIGS}"
            echo "  chosen:     \$(cat winner.txt)"
            echo "  rejected for an internal repeat: \$(awk -F'\\t' 'NR > 1 && \$5 != "none"' ${meta.id}.contig_choice.tsv | wc -l)"
        } >> ${meta.id}.miniasm.log
    else
        touch ${meta.id}.miniasm.fasta
        printf 'candidate\\tlength_bp\\treads_supporting\\tpct_covered\\trepeat\\tin_window\\teligible\\n' > ${meta.id}.contig_choice.tsv
    fi
    """
}
