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
    // fasta files. Each output file holds at most one sequence (one
    // consensus per sample), so rewriting just the first header line is
    // enough; sed is skipped harmlessly if a given region file wasn't
    // produced or came out empty.
    //
    // "full" is deliberately NOT ITSx's own *.full.fasta (which is only the
    // ITS1-5.8S-ITS2 concatenation, dropping the flanking SSU/LSU) -- it's
    // overwritten with the complete primer-trimmed input instead, which
    // already spans partial SSU through partial LSU per the amplicon's
    // primer design.
    //
    // A sample that failed upstream (e.g. ~0 reads at sequencing) can reach
    // here with a completely empty input fasta -- ITSx has nothing to
    // search and errors out on that, which would otherwise abort the whole
    // run. Guard against it: skip calling ITSx and write a placeholder
    // note instead (matches the `all_files` output glob so the process
    // still succeeds).
    """
    if [ -s ${fasta} ] && grep -q '^>' ${fasta}; then
        ITSx -i ${fasta} -o ${meta.id}.ITSx -t ${params.itsx_taxon} \\
            --save_regions ITS1,5.8S,ITS2 \\
            --cpu ${task.cpus} --graphical F --preserve T

        sed -i "1s/.*/>${meta.id}_ITS1/"  ${meta.id}.ITSx.ITS1.fasta 2>/dev/null || true
        sed -i "1s/.*/>${meta.id}_5.8S/" ${meta.id}.ITSx.5_8S.fasta 2>/dev/null || true
        sed -i "1s/.*/>${meta.id}_ITS2/"  ${meta.id}.ITSx.ITS2.fasta 2>/dev/null || true

        cp ${fasta} ${meta.id}.ITSx.full.fasta
        sed -i "1s/.*/>${meta.id}_full/" ${meta.id}.ITSx.full.fasta

        rm -f ${meta.id}.ITSx.summary.txt
    else
        echo "No sequence in input fasta for ${meta.id} -- skipped ITSx (likely zero reads upstream)." > ${meta.id}.ITSx.skipped.txt
    fi
    """
}
