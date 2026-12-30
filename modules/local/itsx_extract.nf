process ITSX_EXTRACT {
    tag { "$meta.id" }
    publishDir { "${params.outdir}/08_itsx/${meta.id}" }, mode: 'copy'
    conda 'bioconda::itsx'

    input:
    tuple val(meta), path(fasta)

    output:
    path "${meta.id}.ITSx.SSU.fasta",       emit: ssu,      optional: true
    path "${meta.id}.ITSx.ITS1.fasta",      emit: its1,     optional: true
    path "${meta.id}.ITSx.5_8S.fasta",      emit: its5_8s,  optional: true
    path "${meta.id}.ITSx.ITS2.fasta",      emit: its2,     optional: true
    path "${meta.id}.ITSx.LSU.fasta",       emit: lsu,      optional: true
    path "${meta.id}.ITSx.fullITS.fasta",   emit: full_its, optional: true
    path "${meta.id}.ITSx.SSU-LSU.fasta",   emit: ssu_lsu,  optional: true
    path "${meta.id}.ITSx.*",               emit: all_files

    script:
    // --save_regions now also requests SSU and LSU, so every detected
    // segment (SSU, ITS1, 5.8S, ITS2, LSU) is saved as its own file, not
    // just the three ITS sub-regions. Each output file holds at most one
    // sequence (one consensus per sample), so rewriting just the first
    // header line is enough; sed is skipped harmlessly if a given region
    // file wasn't produced or came out empty.
    //
    // Two combined outputs on top of the individual segments:
    //   - fullITS  : ITSx's own native *.full.fasta (ITS1-5.8S-ITS2 only),
    //                just relabeled/renamed for clarity.
    //   - SSU-LSU  : the complete medaka consensus, which spans partial SSU
    //                through partial LSU per the amplicon's primer design
    //                (primers were already removed at the read level, before
    //                consensus building) -- but ITSx reverse-complements its
    //                own extracted regions whenever a sequence matches its
    //                reference profiles on the opposite strand, so a plain
    //                copy of the input could end up oriented opposite to
    //                the individual region files / fullITS. Checked below
    //                against an anchor from one of ITSx's own outputs and
    //                reverse-complemented to match if needed.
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
            --save_regions SSU,ITS1,5.8S,ITS2,LSU \\
            --cpu ${task.cpus} --graphical F --preserve T

        sed -i "1s/.*/>${meta.id}_SSU/"  ${meta.id}.ITSx.SSU.fasta  2>/dev/null || true
        sed -i "1s/.*/>${meta.id}_ITS1/" ${meta.id}.ITSx.ITS1.fasta 2>/dev/null || true
        sed -i "1s/.*/>${meta.id}_5.8S/" ${meta.id}.ITSx.5_8S.fasta 2>/dev/null || true
        sed -i "1s/.*/>${meta.id}_ITS2/" ${meta.id}.ITSx.ITS2.fasta 2>/dev/null || true
        sed -i "1s/.*/>${meta.id}_LSU/"  ${meta.id}.ITSx.LSU.fasta  2>/dev/null || true

        if [ -s ${meta.id}.ITSx.full.fasta ]; then
            sed "1s/.*/>${meta.id}_fullITS/" ${meta.id}.ITSx.full.fasta > ${meta.id}.ITSx.fullITS.fasta
        fi
        rm -f ${meta.id}.ITSx.full.fasta

        # Orient SSU-LSU to match ITSx's own output orientation: find an
        # anchor sequence from whichever ITS sub-region ITSx detected, and
        # check whether it (or its reverse complement) appears in the raw
        # input. Only reverse-complement when the RC match is what's found;
        # if neither matches (region too short/ambiguous) or no region was
        # detected at all, fall back to the input's own orientation as-is.
        ANCHOR_SRC=""
        for cand in ${meta.id}.ITSx.ITS1.fasta ${meta.id}.ITSx.5_8S.fasta ${meta.id}.ITSx.ITS2.fasta; do
            if [ -s "\$cand" ]; then
                ANCHOR_SRC="\$cand"
                break
            fi
        done

        RAW_SEQ=\$(tail -n +2 ${fasta} | tr -d '\\n')
        FINAL_SEQ="\$RAW_SEQ"
        if [ -n "\$ANCHOR_SRC" ]; then
            ANCHOR=\$(tail -n +2 "\$ANCHOR_SRC" | tr -d '\\n' | cut -c1-30)
            ANCHOR_RC=\$(echo "\$ANCHOR" | rev | tr ACGTacgt TGCAtgca)
            if echo "\$RAW_SEQ" | grep -qF "\$ANCHOR"; then
                FINAL_SEQ="\$RAW_SEQ"
            elif echo "\$RAW_SEQ" | grep -qF "\$ANCHOR_RC"; then
                FINAL_SEQ=\$(echo "\$RAW_SEQ" | rev | tr ACGTacgt TGCAtgca)
            fi
        fi
        printf ">${meta.id}_SSU-LSU\\n%s\\n" "\$FINAL_SEQ" > ${meta.id}.ITSx.SSU-LSU.fasta

        # fullITS and SSU-LSU aren't native ITSx regions, so its own
        # positions.txt has no entry for them -- append their lengths as
        # extra lines rather than editing ITSx's own column format.
        if [ -s ${meta.id}.ITSx.fullITS.fasta ]; then
            FULLITS_LEN=\$(tail -n +2 ${meta.id}.ITSx.fullITS.fasta | tr -d '\\n' | wc -c)
            echo -e "${meta.id}_fullITS\\t\${FULLITS_LEN} bp." >> ${meta.id}.ITSx.positions.txt
        fi
        if [ -s ${meta.id}.ITSx.SSU-LSU.fasta ]; then
            SSULSU_LEN=\$(tail -n +2 ${meta.id}.ITSx.SSU-LSU.fasta | tr -d '\\n' | wc -c)
            echo -e "${meta.id}_SSU-LSU\\t\${SSULSU_LEN} bp." >> ${meta.id}.ITSx.positions.txt
        fi

        rm -f ${meta.id}.ITSx.summary.txt
    else
        echo "No sequence in input fasta for ${meta.id} -- skipped ITSx (likely zero reads upstream)." > ${meta.id}.ITSx.skipped.txt
    fi
    """
}
