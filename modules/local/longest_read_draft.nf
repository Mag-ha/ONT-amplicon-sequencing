process LONGEST_READ_DRAFT {
    tag { "$meta.id" }
    publishDir { "${params.outdir}/06c_longest_read/${meta.id}" }, mode: 'copy'
    conda 'bioconda::seqkit'

    input:
    tuple val(meta), path(fastq)

    output:
    tuple val(meta), path("${meta.id}.backbone.fasta"), emit: fasta
    path "${meta.id}.backbone.txt", emit: report

    script:
    // Fallback draft for rapid prep when overlap assembly yields nothing.
    //
    // A consensus does not strictly need an assembly here: every read comes
    // from the same locus, so one read can serve as a backbone, and the racon
    // and medaka stages that follow rebuild it base by base from ALL the
    // reads.
    //
    // Which read, though, matters more than it looks. Taking the plain longest
    // read selects exactly the wrong thing: in a transposase library the
    // longest molecules are disproportionately chimeras and concatemers -- two
    // fragments joined -- and those sort straight to the top of a length sort.
    // A chimeric backbone yields a mosaic consensus that still contains real
    // sequence in places, so ITSx finds some regions and not others and the
    // result matches nothing in a database. Prefer a read that is the length
    // the amplicon is supposed to be; only fall back to "longest available"
    // when no read reaches amplicon_min.
    """
    # 1st choice: reads inside the expected amplicon window -- a plausible
    # intact molecule rather than the longest thing in the library.
    seqkit seq -m ${params.amplicon_min} -M ${params.amplicon_max} ${fastq} > candidates.fastq 2>/dev/null || true
    POOL="within the expected amplicon window (${params.amplicon_min}-${params.amplicon_max} bp)"

    # 2nd: nothing reached amplicon_min, so take the longest read that is at
    # least not over-length -- over-length reads cannot be single molecules.
    if [ ! -s candidates.fastq ]; then
        seqkit seq -M ${params.amplicon_max} ${fastq} > candidates.fastq 2>/dev/null || true
        POOL="at or below amplicon_max (no read reached ${params.amplicon_min} bp)"
    fi

    # 3rd: every read is over-length. Use them, but say so loudly.
    if [ ! -s candidates.fastq ]; then
        cp ${fastq} candidates.fastq
        POOL="UNFILTERED -- every read exceeds amplicon_max, so this backbone is probably a chimera"
    fi

    seqkit sort -l -r candidates.fastq | seqkit head -n 1 | seqkit fq2fa > backbone.raw.fasta
    sed "1s/.*/>${meta.id}_backbone/" backbone.raw.fasta > ${meta.id}.backbone.fasta

    LEN=\$(seqkit fx2tab -nl ${meta.id}.backbone.fasta | cut -f2)
    N_CAND=\$(seqkit stats -T candidates.fastq | tail -n1 | cut -f4)
    N_ALL=\$(seqkit stats -T ${fastq} | tail -n1 | cut -f4)
    {
        echo "sample:            ${meta.id}"
        echo "backbone length:   \${LEN} bp"
        echo "expected amplicon: ${params.amplicon_min}-${params.amplicon_max} bp"
        echo "chosen from:       \${POOL}"
        echo "candidate reads:   \${N_CAND} of \${N_ALL} reads were eligible"
        echo ""
        echo "Overlap assembly produced no contig for this sample, so a single read"
        echo "is used as the draft and polished with all of the sample's reads."
        echo ""
        echo "Two limits to keep in mind:"
        echo " 1. racon and medaka correct a draft but never extend it, so the final"
        echo "    consensus is capped at the length above. Well short of the expected"
        echo "    amplicon means a fragment of the target, not the whole product."
        echo " 2. The consensus inherits the backbone's structure. If the backbone was"
        echo "    a chimera the consensus is a mosaic -- typically recognisable by ITSx"
        echo "    finding only some regions, and by the sequence matching nothing in a"
        echo "    database. Check read support in 09_mapping/consensus_read_support.tsv."
    } > ${meta.id}.backbone.txt
    """
}
