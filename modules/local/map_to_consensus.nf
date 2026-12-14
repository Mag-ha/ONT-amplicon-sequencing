process MAP_TO_CONSENSUS {
    tag { "$meta.id" }
    // Only the BAM pair is published. coverage/flagstat/stats/support are all
    // folded into 09_mapping/consensus_read_support.tsv and the MultiQC report,
    // so publishing them per sample as well was four files repeating one row.
    // Per-base depth is one samtools command away from the published BAM, so it
    // is not written either -- see "Taking the BAM further" in the README.
    publishDir { "${params.outdir}/09_mapping/${meta.id}" }, mode: 'copy', pattern: "*.consensus.bam*"
    publishDir { "${params.outdir}/09_mapping/${meta.id}" }, mode: 'copy', pattern: "*.mapping.skipped.txt"
    conda 'bioconda::minimap2 bioconda::samtools'

    input:
    tuple val(meta), path(consensus), path(reads)

    output:
    tuple val(meta), path("${meta.id}.consensus.bam"), path("${meta.id}.consensus.bam.bai"), emit: bam, optional: true
    // .stats and .flagstat are exactly the filename patterns MultiQC's samtools
    // modules look for, and they leave a clean sample name once MultiQC strips
    // the extension -- "barcode01", not "barcode01.samtools-stats".
    path "${meta.id}.stats",               emit: stats,    optional: true
    path "${meta.id}.flagstat",            emit: flagstat, optional: true
    path "${meta.id}.coverage.tsv",        emit: coverage, optional: true
    path "${meta.id}.support.tsv",         emit: support,  optional: true
    path "${meta.id}.mapping.skipped.txt", emit: skipped,  optional: true

    script:
    // Maps the ALL primer-trimmed, oriented reads for the sample back onto its
    // own finished medaka consensus. That is the number people mean by "reads
    // supporting the consensus": the draft was built from at most
    // --downsample_reads reads, and medaka's own internal BAM is reads against
    // the pre-medaka draft, so neither answers the question for the sequence
    // that actually gets reported.
    //
    // A sample whose consensus came out empty (near-zero reads at sequencing)
    // would make minimap2 fail on an empty index, so it is skipped with a note
    // instead -- every output is optional for that reason.
    """
    if [ ! -s ${consensus} ] || ! grep -q '^>' ${consensus}; then
        echo "No consensus sequence for ${meta.id} -- skipped mapping." > ${meta.id}.mapping.skipped.txt
        exit 0
    fi

    set -o pipefail

    minimap2 -ax map-ont -t ${task.cpus} ${consensus} ${reads} \\
        | samtools sort -@ ${task.cpus} -o ${meta.id}.consensus.bam
    samtools index -@ ${task.cpus} ${meta.id}.consensus.bam

    # Per-contig: length, reads mapped, % covered, mean depth, mean MAPQ.
    samtools coverage ${meta.id}.consensus.bam > ${meta.id}.coverage.tsv

    # Both are MultiQC-parseable, and are the reason the mapping numbers appear
    # per sample in the report. Not published: the report is where they are read.
    samtools flagstat ${meta.id}.consensus.bam > ${meta.id}.flagstat
    samtools stats    ${meta.id}.consensus.bam > ${meta.id}.stats

    # One row per sample for the combined table.
    #
    # Read counts come from flag-filtered record counts, not from flagstat's
    # "in total" line: minimap2 emits supplementary alignments, so that line
    # exceeds the number of reads. -F 0x900 drops secondary (0x100) and
    # supplementary (0x800), leaving exactly one record per input read;
    # -F 0x904 additionally drops unmapped (0x4).
    TOTAL=\$(samtools view -c -F 0x900 ${meta.id}.consensus.bam)
    MAPPED=\$(samtools view -c -F 0x904 ${meta.id}.consensus.bam)

    # From samtools coverage: \$3 endpos (consensus length), \$6 coverage
    # (percent of bases with any read over them), \$7 meandepth, \$9 meanmapq.
    # NR==2 is the first data row under its #rname header; the consensus holds
    # a single sequence, so there is only one.
    awk -v s="${meta.id}" -v tot="\${TOTAL}" -v mapped="\${MAPPED}" 'NR==2 {
        printf "%s\\t%s\\t%s\\t%s\\t%s\\t%.1f\\t%.2f\\t%.1f\\t%.1f\\n",
            s, \$1, \$3, tot, mapped, (tot > 0 ? 100 * mapped / tot : 0), \$6, \$7, \$9
    }' ${meta.id}.coverage.tsv > ${meta.id}.support.tsv
    """
}
