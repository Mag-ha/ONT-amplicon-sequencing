process MINIASM_ASSEMBLE {
    tag { "$meta.id" }
    publishDir { "${params.outdir}/06a_miniasm/${meta.id}" }, mode: 'copy'
    conda 'bioconda::miniasm bioconda::minimap2 bioconda::seqkit'

    input:
    tuple val(meta), path(fastq)

    output:
    tuple val(meta), path("${meta.id}.miniasm.fasta"), env('N_CONTIGS'), emit: result

    script:
    // miniasm is a genome assembler and its defaults are sized for genomes:
    // -s (min span) defaults to 2000bp, which is at or above a typical
    // amplicon, so every overlap gets filtered out and the assembly comes
    // back empty no matter how much depth a sample has. Scale it to the
    // configured amplicon instead, and drop -c (min coverage) to 2 since an
    // amplicon pileup is shallow compared to a genome assembly.
    // The minimum overlap span has to sit below the length of the sequences
    // being overlapped: half the amplicon for intact reads, half the shortest
    // retained fragment for rapid prep.
    def rapid    = params.library_prep.toString().toLowerCase() == 'rapid'
    def min_span = rapid ? Math.max(100, (params.rapid_min_length * 0.5) as int)
                         : Math.max(200, (params.amplicon_min * 0.5) as int)
    """
    minimap2 -x ava-ont -t ${task.cpus} ${fastq} ${fastq} | gzip -1 > overlaps.paf.gz
    miniasm -s ${min_span} -c 2 -f ${fastq} overlaps.paf.gz > assembly.gfa || true

    if [ -s assembly.gfa ]; then
        awk '/^S/{print ">"\$2"\\n"\$3}' assembly.gfa > all_contigs.fasta
    else
        touch all_contigs.fasta
    fi

    # Keep only the longest contig as the draft (fragmented/chimeric assemblies
    # are treated as a failure and fall back to spoa downstream).
    export N_CONTIGS=\$(grep -c '^>' all_contigs.fasta || true)
    if [ "\${N_CONTIGS}" -gt 0 ]; then
        seqkit sort -l -r all_contigs.fasta | seqkit head -n 1 > ${meta.id}.miniasm.fasta
    else
        touch ${meta.id}.miniasm.fasta
    fi
    """
}
