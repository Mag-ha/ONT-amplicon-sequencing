process SUPPORT_BACKBONE {
    tag { "$meta.id" }
    publishDir { "${params.outdir}/06c_backbone/${meta.id}" }, mode: 'copy'
    conda 'bioconda::seqkit bioconda::minimap2'

    input:
    tuple val(meta), path(fastq)

    output:
    tuple val(meta), path("${meta.id}.backbone.fasta"), emit: fasta
    path "${meta.id}.backbone.txt",          emit: report
    path "${meta.id}.candidate_support.tsv", emit: support

    script:
    // Fallback draft for rapid prep when overlap assembly yields nothing.
    //
    // A consensus does not strictly need an assembly here: racon and medaka
    // rebuild a draft base by base from ALL of the sample's reads, so a single
    // read can serve as the backbone. WHICH read decides everything that
    // follows, though, because neither polisher ever extends or restructures a
    // draft -- it only corrects the bases it is given.
    //
    // Up to 1.3.2 this took the longest read inside the amplicon window, which
    // is precisely the wrong rule. In a transposase library the long tail is
    // enriched for chimeras, concatemers and off-target products, so sorting by
    // length puts the least representative molecules on top. The outcome is a
    // mosaic consensus that still carries real sequence in places: ITSx finds
    // some regions and not others, and the sequence matches nothing in a
    // database.
    //
    // Candidates are therefore ranked by whether the sample's own reads support
    // them -- every read is mapped onto every candidate, and the winner is the
    // longest candidate the reads cover end to end. A chimera fails that test by
    // construction: its reads only cover the portion that came from the real
    // amplicon. It is the same criterion stage 9 applies to the finished
    // consensus, moved to the point where it can still change the result.
    def max_cand = params.backbone_max_candidates as int
    def min_cov  = params.backbone_min_covered
    def n_sec    = max_cand * 2
    """
    set -o pipefail

    # ---- 1. Candidate pool -------------------------------------------------
    # Narrowed to plausibly intact molecules first: a read outside the amplicon
    # window makes a poor backbone however well supported it turns out to be.
    seqkit seq -m ${params.amplicon_min} -M ${params.amplicon_max} ${fastq} > pool.fastq 2>/dev/null || true
    POOL="within the expected amplicon window (${params.amplicon_min}-${params.amplicon_max} bp)"

    if [ ! -s pool.fastq ]; then
        seqkit seq -M ${params.amplicon_max} ${fastq} > pool.fastq 2>/dev/null || true
        POOL="at or below amplicon_max (NO read reached ${params.amplicon_min} bp)"
    fi

    if [ ! -s pool.fastq ]; then
        cp ${fastq} pool.fastq
        POOL="UNFILTERED (every read exceeds amplicon_max, so every candidate is probably a chimera)"
    fi

    # ---- 2. The longest candidates, IDs only -------------------------------
    # Length still decides who gets SCORED -- a backbone has to span the
    # amplicon and cannot be lengthened later -- but no longer who wins.
    # Sorted to a FILE first, deliberately. `seqkit sort | seqkit head` exits as
    # soon as head has its N records, which sends SIGPIPE back to the sort still
    # writing upstream; with pipefail set that fails the task with exit 141,
    # and only when the pool is larger than ${max_cand} -- so a small test
    # sample never shows it.
    seqkit sort -l -r pool.fastq > pool.sorted.fastq
    seqkit head -n ${max_cand} pool.sorted.fastq \\
        | seqkit fq2fa \\
        | seqkit seq -i > candidates.fasta

    # ---- 3. Score every candidate independently ----------------------------
    # --secondary=yes with a high -N and a low -p makes minimap2 report each
    # read against EVERY candidate it matches. Without it the candidates (all
    # from one locus, hence near-identical) compete for each read: minimap2
    # picks one primary arbitrarily and reports MAPQ 0, and the support counts
    # become an artefact of that tie-break instead of a measurement.
    minimap2 -x map-ont -t ${task.cpus} --secondary=yes -N ${n_sec} -p 0.1 \\
        candidates.fasta ${fastq} > support.paf 2> minimap2.log || true

    seqkit fx2tab -nil candidates.fasta > candidate_lengths.tsv

    # Merge each candidate's covered intervals and count the distinct reads
    # touching it. PAF fields: 1 qname, 6 tname, 7 tlen, 8 tstart, 9 tend.
    if [ -s support.paf ]; then
        LC_ALL=C sort -k6,6 -k8,8n support.paf \\
          | awk '
                # A candidate is also one of the reads, and a read covers itself
                # end to end, so without this every candidate scores ~100% and
                # the measurement is meaningless.
                \$1 == \$6 { next }
                {
                    t = \$6; q = \$1; s = \$8; e = \$9; tl = \$7
                    if (t != cur) {
                        if (cur != "") {
                            cov += me - ms
                            printf "%s\\t%s\\t%d\\t%.1f\\n", cur, tlen, n, 100 * cov / tlen
                        }
                        cur = t; tlen = tl; cov = 0; ms = s; me = e
                        delete seen; seen[q] = 1; n = 1
                        next
                    }
                    if (!(q in seen)) { seen[q] = 1; n++ }
                    if (s > me) { cov += me - ms; ms = s; me = e }
                    else if (e > me) { me = e }
                }
                END {
                    if (cur != "") {
                        cov += me - ms
                        printf "%s\\t%s\\t%d\\t%.1f\\n", cur, tlen, n, 100 * cov / tlen
                    }
                }
            ' > measured.tsv
    else
        : > measured.tsv
    fi

    # A candidate no read aligns to never appears in the PAF at all; score it 0
    # rather than dropping it, so the ranking covers every candidate.
    awk -v OFS='\\t' -v thr=${min_cov} '
        # Keyed on FILENAME, not the usual NR==FNR: measured.tsv is empty
        # whenever no read supports any candidate, and NR==FNR would then load
        # the SECOND file as if it were the first and print nothing at all.
        FILENAME == "measured.tsv" { m[\$1] = \$0; next }
        {
            row = (\$1 in m) ? m[\$1] : \$1 OFS \$2 OFS 0 OFS 0
            split(row, f, OFS)
            ok = (f[4] + 0 >= thr) ? 1 : 0
            print row, ok
        }
    ' measured.tsv candidate_lengths.tsv \\
      | LC_ALL=C sort -k5,5nr -k2,2nr -k3,3nr > ranked.tsv

    if [ ! -s ranked.tsv ]; then
        echo "ERROR: no backbone candidate could be scored for ${meta.id}." >&2
        exit 1
    fi

    {
        printf 'candidate\\tlength_bp\\treads_supporting\\tpct_covered\\teligible\\n'
        cat ranked.tsv
    } > ${meta.id}.candidate_support.tsv

    # ---- 4. The winner -----------------------------------------------------
    read -r WINNER W_LEN W_SUP W_COV W_ELIG < ranked.tsv
    printf '%s\\n' "\${WINNER}" > winner.txt
    seqkit grep -f winner.txt candidates.fasta > backbone.raw.fasta
    sed "1s/.*/>${meta.id}_backbone/" backbone.raw.fasta > ${meta.id}.backbone.fasta

    # ---- 5. Report ---------------------------------------------------------
    STATS=\$(seqkit stats -T ${fastq} | tail -n 1)
    N_ALL=\$(printf '%s' "\${STATS}" | cut -f4)
    L_MIN=\$(printf '%s' "\${STATS}" | cut -f6)
    L_AVG=\$(printf '%s' "\${STATS}" | cut -f7)
    L_MAX=\$(printf '%s' "\${STATS}" | cut -f8)
    N_POOL=\$(seqkit stats -T pool.fastq | tail -n 1 | cut -f4)
    N_CAND=\$(grep -c '^>' candidates.fasta || true)
    N_ALIGNED=\$(awk '\$1 != \$6 { print \$1 }' support.paf 2>/dev/null | LC_ALL=C sort -u | wc -l || true)
    PCT_SUP=\$(awk -v a="\${W_SUP}" -v b="\${N_ALL}" 'BEGIN { printf "%.1f", (b > 0 ? 100 * a / b : 0) }')
    LONGEST=\$(head -n 1 candidate_lengths.tsv | cut -f1)

    if [ "\${W_ELIG}" = "1" ]; then
        VERDICT="accepted -- the sample's own reads cover this candidate end to end"
    else
        VERDICT="NO CANDIDATE PASSED -- best coverage was \${W_COV}%, ${min_cov}% required"
    fi

    {
        echo "sample:              ${meta.id}"
        echo "backbone:            \${WINNER}"
        echo "backbone length:     \${W_LEN} bp"
        echo "read support:        \${W_SUP} of \${N_ALL} reads (\${PCT_SUP}%)"
        echo "backbone covered:    \${W_COV}% (threshold ${min_cov}%)"
        echo "verdict:             \${VERDICT}"
        echo ""
        echo "expected amplicon:   ${params.amplicon_min}-${params.amplicon_max} bp"
        echo "candidate pool:      \${POOL}"
        echo "candidates scored:   \${N_CAND} of \${N_POOL} pooled reads (the longest ones)"
        echo "all reads:           \${N_ALL} reads, length min/mean/max \${L_MIN}/\${L_AVG}/\${L_MAX} bp"
        echo "reads aligning to any candidate: \${N_ALIGNED}"
        echo "longest candidate:   \${LONGEST}"
        echo "                     (the backbone that versions up to 1.3.2 would have taken)"
        echo ""
        echo "Full ranking: ${meta.id}.candidate_support.tsv"
        echo ""
        echo "Overlap assembly produced no contig for this sample, so a single read is"
        echo "used as the draft and polished with all of the sample's reads."
        echo ""
        echo "Two limits to keep in mind:"
        echo " 1. racon and medaka correct a draft but never extend it, so the final"
        echo "    consensus is capped at the backbone length above. Well short of the"
        echo "    expected amplicon means a fragment of the target, not the whole product."
        echo " 2. The consensus inherits the backbone's structure. The coverage figure"
        echo "    above is the check on that: a chimeric backbone is covered only over"
        echo "    the part of it that came from the real amplicon."
        if [ "\${W_ELIG}" != "1" ]; then
            echo ""
            echo "ACTION NEEDED FOR THIS SAMPLE. No candidate reached ${min_cov}% coverage,"
            echo "so no long read in the pool is representative of the reads around it."
            echo "Treat this consensus as unreliable, and read"
            echo "06a_miniasm/${meta.id}/${meta.id}.miniasm.log: a high overlap count with"
            echo "zero unitigs means the assembly graph was too dense to resolve, and"
            echo "raising --miniasm_min_span will recover the sample where no choice of"
            echo "backbone can."
        fi
    } > ${meta.id}.backbone.txt
    """
}
