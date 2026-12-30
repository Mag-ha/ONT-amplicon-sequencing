process CONCAT_PER_BARCODE {
    tag "$bc_id"

    input:
    tuple val(bc_id), path(fastq_files)

    output:
    tuple val(bc_id), path("${bc_id}.fastq.gz"), emit: fastq

    script:
    """
    cat ${fastq_files} > ${bc_id}.fastq.gz
    """
}
