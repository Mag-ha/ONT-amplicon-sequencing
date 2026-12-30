#!/usr/bin/env bash
#
# Pick the best draft from a set of candidates, by what the sample's own reads
# say about them -- not by length.
#
# Used at two points in the pipeline, which is why it lives here rather than
# inside one module: choosing among the unitigs miniasm produced, and choosing
# among single reads when miniasm produced none.
#
# Three things disqualify a candidate, and they catch different failures:
#
#   1. An INTERNAL REPEAT, found by aligning the candidate against itself.
#      A reverse-strand self-hit is an inverted repeat or a hairpin; a
#      forward-strand one is a tandem duplication or a concatemer. Read support
#      cannot see either of these -- a concatemer carries the real amplicon
#      twice, so every read maps to it and it scores ~99% covered exactly like
#      the genuine sequence. Length cannot see them either, except that the
#      artefact is usually the LONGEST candidate, which is precisely why
#      choosing by length picks it.
#   2. POOR READ COVERAGE, which catches a chimera: its reads cover only the
#      part that came from the real amplicon.
#   3. A LENGTH OUTSIDE the expected amplicon window, used to rank rather than
#      to disqualify, so a clean but truncated candidate can still win when
#      nothing in the window is clean.
#
# Writes candidate_metrics.tsv (ranked, with a header), ranked.tsv (the same
# without one) and winner.txt into the working directory.
set -euo pipefail

CANDIDATES=$1      # multi-FASTA of candidates, IDs only, no descriptions
READS=$2           # all of the sample's reads
MIN_COVERED=$3     # percent of a candidate its reads must cover
AMP_MIN=$4
AMP_MAX=$5
MIN_REPEAT=$6      # shortest self-hit counted as an internal repeat, in bp
THREADS=$7

# ---- 1. Internal repeats, by aligning the candidates against themselves -----
# -P keeps all chains rather than choosing primaries, so a repeat inside one
# sequence is reported. minimap2 omits the trivial whole-length diagonal, so a
# clean sequence yields no self-hit at all.
minimap2 -x ava-ont -P -t "${THREADS}" "${CANDIDATES}" "${CANDIDATES}" 2>/dev/null \
    | awk -v m="${MIN_REPEAT}" '$1 == $6 && ($9 - $8) >= m { print $1 "\t" $5 }' \
    | sort -u \
    | awk '
        { if ($2 == "-") inv[$1] = 1; else tan[$1] = 1; seen[$1] = 1 }
        END {
            for (c in seen) {
                if (inv[c] && tan[c]) print c "\tinverted+tandem"
                else if (inv[c])      print c "\tinverted"
                else                  print c "\ttandem"
            }
        }' > repeats.tsv

# ---- 2. Read support, per candidate -----------------------------------------
# --secondary=yes with a high -N and low -p scores every candidate
# independently; without it, near-identical candidates compete for each read
# and the counts become an artefact of minimap2 tie-breaking.
N_CAND=$(grep -c '^>' "${CANDIDATES}" || true)
minimap2 -x map-ont -t "${THREADS}" --secondary=yes -N $((N_CAND * 2 + 10)) -p 0.1 \
    "${CANDIDATES}" "${READS}" > support.paf 2>/dev/null || true

if [ -s support.paf ]; then
    # A candidate drawn from the reads is also one of the reads, and a read
    # covers itself end to end, so self-alignments have to go or every
    # candidate scores ~100%.
    LC_ALL=C sort -k6,6 -k8,8n support.paf \
      | awk '
            $1 == $6 { next }
            {
                t = $6; q = $1; s = $8; e = $9; tl = $7
                if (t != cur) {
                    if (cur != "") {
                        cov += me - ms
                        printf "%s\t%s\t%d\t%.1f\n", cur, tlen, n, 100 * cov / tlen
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
                    printf "%s\t%s\t%d\t%.1f\n", cur, tlen, n, 100 * cov / tlen
                }
            }' > measured.tsv
else
    : > measured.tsv
fi

seqkit fx2tab -nil "${CANDIDATES}" > lengths.tsv

# ---- 3. Combine and rank -----------------------------------------------------
# Keyed on FILENAME rather than the usual NR==FNR idiom: measured.tsv is empty
# whenever no read supports any candidate, and NR==FNR would then load the next
# file as if it were the first and emit nothing at all.
awk -v OFS='\t' -v thr="${MIN_COVERED}" -v amin="${AMP_MIN}" -v amax="${AMP_MAX}" '
    FILENAME == "measured.tsv" { cov[$1] = $3 OFS $4; next }
    FILENAME == "repeats.tsv"  { rep[$1] = $2; next }
    {
        id = $1; len = $2
        c = (id in cov) ? cov[id] : 0 OFS 0
        split(c, f, OFS)
        r  = (id in rep) ? rep[id] : "none"
        inwin    = (len + 0 >= amin && len + 0 <= amax) ? 1 : 0
        eligible = (f[2] + 0 >= thr && r == "none") ? 1 : 0
        print id, len, f[1], f[2], r, inwin, eligible
    }
' measured.tsv repeats.tsv lengths.tsv \
  | LC_ALL=C sort -k7,7nr -k6,6nr -k2,2nr -k3,3nr > ranked.tsv

{
    printf 'candidate\tlength_bp\treads_supporting\tpct_covered\trepeat\tin_window\teligible\n'
    cat ranked.tsv
} > candidate_metrics.tsv

cut -f1 ranked.tsv | head -n 1 > winner.txt
