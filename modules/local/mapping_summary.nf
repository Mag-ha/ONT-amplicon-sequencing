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
        echo "# Under rapid prep, check 06c_backbone/<sample>/<sample>.backbone.txt"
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
    # Written as a quoted heredoc rather than a stack of echo lines: the YAML
    # scalars below are double-quoted so they can hold apostrophes, and nesting
    # those inside shell double quotes needed an escape on every one. The quotes
    # stop the shell touching the body; Nextflow still interpolates \${params.*}
    # before the script is written, so the thresholds below are real numbers.
    #
    # The per-column entries under `headers:` become hover tooltips on the
    # column headings, which is where the definition of each number belongs --
    # the report is read by people who did not write the pipeline. Only `title`
    # and `description` are set: adding `scale`, `format` or conditional
    # formatting here would change the colouring, and the colours are
    # deliberately left as MultiQC chooses them.
    cat > consensus_support_mqc.tsv <<'MQC_HEADER'
# id: "consensus_support"
# section_name: "Consensus read support"
# description: "All reads that went into consensus building, mapped back onto the polished consensus of each sample. A consensus its own reads do not support is usually a mosaic built on a chimeric draft. Hover any column heading for how that number is calculated and how to read it."
# plot_type: "table"
# pconfig:
#     id: "consensus_support_table"
#     namespace: "Consensus"
#     col1_header: "Sample"
# headers:
#     length_bp:
#         title: "Length (bp)"
#         description: "Length of the polished consensus. racon and medaka correct a draft but never extend it, so this is capped by the length of the draft. Compare it with the expected amplicon size: well short means a fragment of the target rather than the whole product, and roughly double means a concatemer."
#     reads_total:
#         title: "Reads"
#         description: "Every read the sample carried into consensus building. Counted as primary, non-supplementary alignment records (samtools view -c -F 0x900), which is exactly one record per input read; the in total line of flagstat is higher because minimap2 also emits supplementary alignments."
#     reads_mapped:
#         title: "Mapped"
#         description: "Of those reads, the ones that align to the consensus anywhere (samtools view -c -F 0x904, the same filter with unmapped removed as well)."
#     pct_mapped:
#         title: "% mapped"
#         description: "100 x Mapped / Reads. Asks whether the reads come from this molecule at all. Near zero means the consensus is a different sequence from the reads it was built from. A middling value together with a high % covered usually means a mixed barcode or a truncated consensus rather than a wrong one: pull the unmapped reads out of the BAM with samtools fasta -f 4 and BLAST a few to tell which. Flagged below ${params.qc_min_pct_mapped}."
#     pct_covered:
#         title: "% covered"
#         description: "Percentage of consensus bases with at least one read over them (the coverage column of samtools coverage). Asks whether the reads span the whole sequence. This is the column that catches a mosaic: a chimeric draft is covered only over the part of it that came from the real amplicon. Flagged below ${params.qc_min_pct_covered}."
#     mean_depth:
#         title: "Mean depth"
#         description: "Mean number of reads per consensus base (the meandepth column of samtools coverage). Flagged below ${params.qc_min_depth}. Low depth on an otherwise clean row means the sequence is probably right but thinly supported."
#     mean_mapq:
#         title: "Mean MAPQ"
#         description: "Mean mapping quality of the aligned reads (the meanmapq column of samtools coverage). MAPQ is the confidence of the aligner that a read is in the right PLACE, not that its bases are correct. The reference here is a single sequence, so a read can only be ambiguous if the consensus contains that sequence twice: a value near 0 points to a concatemer or an internal duplication, which the Length column confirms. Not gated, and a mean can hide a split population, so compare samtools view -c -F 0x904 against the same with -q 1."
#     verdict:
#         title: "Verdict"
#         description: "ok, or which of the gated thresholds this consensus failed. Flagged sequences are still published and still went through ITSx: this is a label, not a filter."
MQC_HEADER
    cut -f1,3,4,5,6,7,8,9,10 consensus_read_support.tsv >> consensus_support_mqc.tsv
    """
}
