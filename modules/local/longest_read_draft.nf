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
    // A consensus does not actually need an assembly here: every read comes
    // from the same locus, so the longest read is a usable backbone, and the
    // racon and medaka stages that follow rebuild it base by base from ALL the
    // reads. Transposase fragmentation is random, so the tail of the length
    // distribution usually holds reads that escaped cutting and span most or
    // all of the amplicon.
    //
    // The limitation is honest and reported: racon and medaka correct a draft,
    // they do not extend it, so the consensus can be no longer than this
    // backbone. The report records its length against the expected amplicon so
    // a truncated result is visible rather than silently passed off as full
    // length.
    """
    seqkit sort -l -r ${fastq} | seqkit head -n 1 | seqkit fq2fa \\
        | seqkit replace -p '.*' -r '${meta.id}_backbone' > ${meta.id}.backbone.fasta

    LEN=\$(seqkit fx2tab -nl ${meta.id}.backbone.fasta | cut -f2)
    {
        echo "sample:            ${meta.id}"
        echo "backbone length:   \${LEN} bp (longest single read)"
        echo "expected amplicon: ${params.amplicon_min}-${params.amplicon_max} bp"
        echo ""
        echo "Overlap assembly produced no contig for this sample, so its longest"
        echo "read is used as the draft and polished with all of the sample's reads."
        echo "racon and medaka correct a draft but never extend it, so the final"
        echo "consensus is capped at the length above. If that is well short of the"
        echo "expected amplicon, the sequence is a fragment of the target, not the"
        echo "whole product -- check it before using it."
    } > ${meta.id}.backbone.txt
    """
}
