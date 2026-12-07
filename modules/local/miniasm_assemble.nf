process MINIASM_ASSEMBLE {
    tag { "$meta.id" }
    publishDir { "${params.outdir}/06a_miniasm/${meta.id}" }, mode: 'copy'
    conda 'bioconda::miniasm bioconda::minimap2 bioconda::seqkit'

    input:
    tuple val(meta), path(fastq)

    output:
    tuple val(meta), path("${meta.id}.miniasm.fasta"), env('N_CONTIGS'), emit: result
    path "${meta.id}.miniasm.log", emit: log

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

    # Keep only the longest contig as the draft (fragmented/chimeric assemblies
    # are treated as a failure and handled downstream).
    export N_CONTIGS=\$(grep -c '^>' all_contigs.fasta || true)
    if [ "\${N_CONTIGS}" -gt 0 ]; then
        seqkit sort -l -r all_contigs.fasta | seqkit head -n 1 > ${meta.id}.miniasm.fasta
    else
        touch ${meta.id}.miniasm.fasta
    fi
    """
}
