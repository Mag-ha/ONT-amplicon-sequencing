process RACON_POLISH {
    tag { "${meta.id}_round${round}" }
    conda 'bioconda::racon bioconda::minimap2'

    input:
    tuple val(meta), path(draft), path(reads)
    val round

    output:
    tuple val(meta), path("${meta.id}.racon${round}.fasta"), emit: fasta

    script:
    // racon silently drops sequences whose windows lack enough supporting
    // reads, so a low-coverage sample can come out of round 1 with an empty
    // fasta. Round 2 then gets an empty draft, minimap2 produces an empty
    // PAF, and racon aborts ("empty overlap set") taking the whole run with
    // it. Guard each round: if there's nothing to polish against, or racon
    // fails or returns nothing, pass the draft through unpolished rather
    // than failing the pipeline. Those samples still reach medaka; the
    // warning lands in .command.err and the sample is flagged below.
    """
    minimap2 -x map-ont -t ${task.cpus} ${draft} ${reads} > overlap.paf

    if [ -s ${draft} ] && [ -s overlap.paf ]; then
        racon -t ${task.cpus} ${reads} overlap.paf ${draft} > polished.fasta || {
            echo "WARNING: racon round ${round} failed for ${meta.id} -- keeping unpolished draft." >&2
            cp ${draft} polished.fasta
        }
    else
        echo "WARNING: racon round ${round} skipped for ${meta.id} (empty draft or no read overlaps) -- keeping unpolished draft." >&2
        cp ${draft} polished.fasta
    fi

    if [ -s polished.fasta ]; then
        mv polished.fasta ${meta.id}.racon${round}.fasta
    else
        echo "WARNING: racon round ${round} produced no sequence for ${meta.id} -- keeping unpolished draft." >&2
        cp ${draft} ${meta.id}.racon${round}.fasta
    fi
    """
}
