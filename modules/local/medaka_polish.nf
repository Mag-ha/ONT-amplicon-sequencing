process MEDAKA_POLISH {
    tag { "$meta.id" }
    publishDir { "${params.outdir}/07_medaka/${meta.id}" }, mode: 'copy'
    conda 'bioconda::medaka'

    input:
    tuple val(meta), path(draft), path(reads)
    val medaka_model

    output:
    tuple val(meta), path("${meta.id}.medaka.fasta"), emit: fasta

    script:
    // medaka_model is resolved once in main.nf: --medaka_model verbatim if
    // given, otherwise the basecaller model read from the input reads (or
    // taken from --dorado_model) with a ':consensus' suffix, which medaka maps
    // to its own matching model. Passing -m explicitly matters: left to its
    // own --auto_model, medaka_consensus inspects the reads it is handed --
    // these ones, already through porechop/chopper/cutadapt -- and on finding
    // no model tag falls back to its built-in default with just a warning.
    //
    // workflow.runName is Nextflow's built-in run identifier -- whatever
    // -name set explicitly, or the auto-generated adjective_scientist one
    // otherwise. This header carries through into ITSx's .positions.txt, so
    // this is the one place to set it.
    """
    echo "Polishing ${meta.id} with medaka model: ${medaka_model}" >&2

    medaka_consensus -i ${reads} -d ${draft} -o medaka_out -m "${medaka_model}" -t ${task.cpus}
    sed "1s/.*/>${meta.id}_${workflow.runName}/" medaka_out/consensus.fasta > ${meta.id}.medaka.fasta
    """
}
