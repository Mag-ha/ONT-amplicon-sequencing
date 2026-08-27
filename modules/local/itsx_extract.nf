process ITSX_EXTRACT {
    tag { "$meta.id" }
    publishDir { "${params.outdir}/08_itsx/${meta.id}" }, mode: 'copy'
    conda 'bioconda::itsx'

    input:
    tuple val(meta), path(fasta)

    output:
    path "${meta.id}.ITSx.ITS1.fasta",   emit: its1,     optional: true
    path "${meta.id}.ITSx.5_8S.fasta",   emit: its5_8s,  optional: true
    path "${meta.id}.ITSx.ITS2.fasta",   emit: its2,     optional: true
    path "${meta.id}.ITSx.full.fasta",   emit: full_its, optional: true
    path "${meta.id}.ITSx.*",            emit: all_files

    script:
    // --save_regions explicitly requests ITS1, 5.8S and ITS2 as separate
    // fasta files; ITSx additionally always writes a *.full.fasta with the
    // concatenated ITS1-5.8S-ITS2 region for sequences where both ITS1 and
    // ITS2 were detected. Each output file holds at most one sequence (one
    // consensus per sample), so rewriting just the first header line is
    // enough; sed is skipped harmlessly if a given region file wasn't
    // produced or came out empty.
    """
    ITSx -i ${fasta} -o ${meta.id}.ITSx -t ${params.itsx_taxon} \\
        --save_regions ITS1,5.8S,ITS2 \\
        --cpu ${task.cpus} --graphical F --preserve T

    sed -i "1s/.*/>${meta.id}_ITS1/"  ${meta.id}.ITSx.ITS1.fasta 2>/dev/null || true
    sed -i "1s/.*/>${meta.id}_5.8S/" ${meta.id}.ITSx.5_8S.fasta 2>/dev/null || true
    sed -i "1s/.*/>${meta.id}_ITS2/"  ${meta.id}.ITSx.ITS2.fasta 2>/dev/null || true
    sed -i "1s/.*/>${meta.id}_full/"  ${meta.id}.ITSx.full.fasta 2>/dev/null || true

    rm -f ${meta.id}.ITSx.summary.txt
    """
}
