process MAPPING_SUMMARY {
    publishDir "${params.outdir}/09_mapping", mode: 'copy'

    input:
    path support_rows

    output:
    path "consensus_read_support.tsv",   emit: summary
    path "consensus_qc_flagged.txt",     emit: flagged
    path "consensus_support_mqc.tsv",    emit: mqc

    script:
    // One table for the whole run, so read support can be compared across
    // samples without opening each sample's folder. Samples that were skipped
    // contribute no row, which is itself the signal that they produced nothing.
    //
    // The verdict column exists because a consensus can look perfectly normal
    // -- right length, clean bases -- and still be a mosaic built on a chimeric
    // draft. What gives that away is its own reads not supporting it: they map
    // poorly, or leave parts of it uncovered. Flagging is deliberate rather
    // than filtering; the sequence is still published, just not silently
    // presented as a result.
    """
    {
        printf "sample\\tconsensus\\tlength_bp\\treads_total\\treads_mapped\\tpct_mapped\\tpct_covered\\tmean_depth\\tmean_mapq\\tverdict\\n"
        cat ${support_rows} | sort -k1,1 | awk -F'\\t' -v OFS='\\t' \\
            -v minmap=${params.qc_min_pct_mapped} \\
            -v mincov=${params.qc_min_pct_covered} \\
            -v mindep=${params.qc_min_depth} '
            {
                r = ""
                if (\$6 + 0 < minmap) r = r "low_pct_mapped "
                if (\$7 + 0 < mincov) r = r "incomplete_coverage "
                if (\$8 + 0 < mindep) r = r "low_depth "
                sub(/ \$/, "", r)
                print \$0, (r == "" ? "ok" : r)
            }'
    } > consensus_read_support.tsv

    {
        echo "# Consensus sequences whose own reads do not support them."
        echo "# Thresholds: pct_mapped >= ${params.qc_min_pct_mapped}, pct_covered >= ${params.qc_min_pct_covered}, mean_depth >= ${params.qc_min_depth}"
        echo "#"
        echo "# These are still published and still went through ITSx. They are listed"
        echo "# here because a consensus its own reads disagree with is usually a mosaic"
        echo "# built on a chimeric draft -- which typically shows up as ITSx finding only"
        echo "# some regions, and the sequence matching nothing in a database."
        echo "#"
        echo "# Under rapid prep, check 06c_longest_read/<sample>/<sample>.backbone.txt"
        echo "# for any sample listed: it records which read the draft came from."
        echo ""
        awk -F'\\t' 'NR > 1 && \$10 != "ok" { printf "%-20s %s\\n", \$1, \$10 }' consensus_read_support.tsv
        if [ "\$(awk -F'\\t' 'NR > 1 && \$10 != "ok"' consensus_read_support.tsv | wc -l)" -eq 0 ]; then
            echo "(none -- every consensus is supported by its reads)"
        fi
    } > consensus_qc_flagged.txt

    # Same table again as MultiQC custom content. The leading #-comment block is
    # MultiQC's own embedded-config format, and the *_mqc.tsv suffix is what
    # makes it pick the file up. This puts consensus length, read support,
    # coverage and the QC verdict in the report next to the read QC, rather than
    # only in a TSV nobody opens.
    {
        echo "# id: 'consensus_support'"
        echo "# section_name: 'Consensus read support'"
        # No apostrophe in the description: MultiQC parses this block as YAML,
        # and an escaped quote inside a single-quoted scalar ends the string
        # early, which makes it reject the whole file.
        echo "# description: 'All reads that went into consensus building, mapped back onto the polished consensus of each sample. A consensus its own reads do not support is usually a mosaic built on a chimeric draft.'"
        echo "# plot_type: 'table'"
        echo "# pconfig:"
        echo "#     id: 'consensus_support_table'"
        echo "#     namespace: 'Consensus'"
        cut -f1,3,4,5,6,7,8,9,10 consensus_read_support.tsv
    } > consensus_support_mqc.tsv
    """
}
