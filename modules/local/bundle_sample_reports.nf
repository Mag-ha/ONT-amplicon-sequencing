process BUNDLE_SAMPLE_REPORTS {
    tag { "$meta.id" }
    publishDir { "${params.outdir}/08_itsx/${meta.id}" }, mode: 'copy'

    input:
    tuple val(meta), path(mqc_report, stageAs: 'staged/*'), path(run_manifest, stageAs: 'staged/*')

    output:
    path "*_multiqc_report.html", emit: report
    path "run_manifest.txt",      emit: manifest

    script:
    // Drops a copy of the run's MultiQC report and its run manifest into every
    // per-sample ITSx folder, so one sample's folder can be handed on by itself
    // and still carry its QC and its provenance. The originals stay where they
    // are, in multiqc/ and pipeline_info/ -- publishDir copies.
    //
    // This cannot happen inside ITSX_EXTRACT: MultiQC consumes the mapping
    // stats, which are produced after ITSx, so the report does not exist yet
    // when ITSx runs. Hence a separate step at the end of the workflow.
    //
    // The inputs are staged into staged/ and copied out, because a process
    // cannot declare a file as both input and output under the same name.
    // cp -L resolves Nextflow's staging symlinks, so what gets published are
    // real files rather than links into the work directory.
    """
    cp -L staged/*_multiqc_report.html .
    cp -L staged/run_manifest.txt .
    """
}
