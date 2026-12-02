process MAPPING_SUMMARY {
    publishDir "${params.outdir}/09_mapping", mode: 'copy'

    input:
    path support_rows

    output:
    path "consensus_read_support.tsv", emit: summary

    script:
    // One table for the whole run, so read support can be compared across
    // samples without opening each sample's folder. Samples that were skipped
    // contribute no row, which is itself the signal that they produced nothing.
    """
    {
        printf "sample\\tconsensus\\tlength_bp\\treads_total\\treads_mapped\\tpct_mapped\\tpct_covered\\tmean_depth\\tmean_mapq\\n"
        cat ${support_rows} | sort -k1,1
    } > consensus_read_support.tsv
    """
}
