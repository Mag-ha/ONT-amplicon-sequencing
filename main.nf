#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { CONCAT_FASTQ    } from './modules/local/concat_fastq.nf'
include { DORADO_DEMUX    } from './modules/local/dorado_demux.nf'
include { NANOPLOT        } from './modules/local/nanoplot.nf'
include { PORECHOP_ABI    } from './modules/local/porechop_abi.nf'
include { CHOPPER_FILTER  } from './modules/local/chopper.nf'
include { COUNT_READS     } from './modules/local/count_reads.nf'
include { SEQKIT_SAMPLE as SEQKIT_SAMPLE_MINIASM } from './modules/local/seqkit_sample.nf'
include { SEQKIT_SAMPLE as SEQKIT_SAMPLE_SPOA    } from './modules/local/seqkit_sample.nf'
include { MINIASM_ASSEMBLE } from './modules/local/miniasm_assemble.nf'
include { SPOA_CONSENSUS  } from './modules/local/spoa_consensus.nf'
include { RACON_POLISH    } from './modules/local/racon_polish.nf'
include { MEDAKA_POLISH   } from './modules/local/medaka_polish.nf'
include { CUTADAPT_TRIM   } from './modules/local/cutadapt_trim.nf'
include { ITSX_EXTRACT    } from './modules/local/itsx_extract.nf'
include { MULTIQC         } from './modules/local/multiqc.nf'

if (!params.input_dir) {
    error "Missing required parameter --input_dir (directory of pooled, non-demultiplexed fastq/fastq.gz files, e.g. MinKNOW's fastq_pass/)"
}
if (!params.medaka_model) {
    error "Missing required parameter --medaka_model. Find it in the run's final_summary_*.txt (basecalling model field) or via `medaka tools list_models`."
}

workflow {

    // ---- 1. Gather + demultiplex ---------------------------------------
    ch_fastq_files = Channel.fromPath("${params.input_dir}/*.{fastq,fastq.gz}", checkIfExists: true)
        .collect()

    CONCAT_FASTQ(ch_fastq_files)
    DORADO_DEMUX(CONCAT_FASTQ.out.fastq)

    // Normalize demux tool output filenames (e.g. dorado's
    // "SQK-NBD114-24_barcode01.fastq") down to a plain "barcode01" id, so
    // the rest of the pipeline and the samplesheet don't care which demux
    // tool produced the files.
    ch_barcode_fastqs = DORADO_DEMUX.out.barcode_fastqs
        .flatten()
        .map { fq ->
            def m = (fq.baseName =~ /barcode\d+/)
            def bc_id = m.find() ? m.group() : fq.baseName
            tuple(bc_id, fq)
        }

    if (params.samplesheet) {
        ch_sample_map = Channel.fromPath(params.samplesheet, checkIfExists: true)
            .splitCsv(header: true)
            .map { row -> tuple(row.barcode, row.sample_id) }

        ch_input = ch_barcode_fastqs
            .join(ch_sample_map, remainder: true)
            .map { bc_id, fq, sample_id -> tuple([id: (sample_id ?: bc_id)], fq) }
    } else {
        ch_input = ch_barcode_fastqs.map { bc_id, fq -> tuple([id: bc_id], fq) }
    }

    // ---- 2. Pre-filter QC -----------------------------------------------
    NANOPLOT(ch_input)

    // ---- 3. Adapter trim + length/quality filter -------------------------
    PORECHOP_ABI(ch_input)
    CHOPPER_FILTER(PORECHOP_ABI.out.fastq)
    ch_filtered = CHOPPER_FILTER.out.fastq   // tuple(meta, fastq) -- full filtered reads, kept for polishing

    // ---- 4. Depth-based routing: low depth -> spoa directly --------------
    ch_split_by_depth = COUNT_READS(ch_filtered).counted.branch {
        low:  it[2].toInteger() < params.min_reads_for_assembly
        high: true
    }

    ch_spoa_input_direct = ch_split_by_depth.low.map { meta, fastq, n -> tuple(meta, fastq) }
    ch_high_depth         = ch_split_by_depth.high.map { meta, fastq, n -> tuple(meta, fastq) }

    // ---- 5a. High depth: downsample -> miniasm ---------------------------
    ch_miniasm_input = SEQKIT_SAMPLE_MINIASM(ch_high_depth).fastq
    ch_miniasm_split  = MINIASM_ASSEMBLE(ch_miniasm_input).result.branch {
        failed: it[2].toInteger() == 0
        ok:     true
    }
    ch_miniasm_ok = ch_miniasm_split.ok.map { meta, fasta, n -> tuple(meta, fasta) }

    // Samples where miniasm produced zero contigs fall back to spoa, using
    // their full filtered reads (not the miniasm-only downsample).
    ch_spoa_input_fallback = ch_filtered
        .join(ch_miniasm_split.failed.map { meta, fasta, n -> tuple(meta, true) })
        .map { meta, fastq, flag -> tuple(meta, fastq) }

    // ---- 5b. spoa branch: direct low-depth + miniasm failures -------------
    ch_spoa_input   = ch_spoa_input_direct.mix(ch_spoa_input_fallback)
    ch_spoa_sampled = SEQKIT_SAMPLE_SPOA(ch_spoa_input).fastq
    ch_spoa_out     = SPOA_CONSENSUS(ch_spoa_sampled).fasta

    // ---- 6. Unified draft consensus, one per sample -----------------------
    ch_draft = ch_miniasm_ok.mix(ch_spoa_out)

    // ---- 7. Polish: N rounds of racon (on full filtered reads) -> medaka --
    ch_current = ch_draft.join(ch_filtered)   // tuple(meta, draft, reads)
    (1..(params.racon_rounds as int)).each { r ->
        ch_racon_out = RACON_POLISH(ch_current, r).fasta   // tuple(meta, fasta)
        ch_current   = ch_racon_out.join(ch_filtered)      // tuple(meta, fasta, reads)
    }

    ch_medaka_out = MEDAKA_POLISH(ch_current).fasta   // tuple(meta, fasta)

    // ---- 8. Primer trim -> ITSx -------------------------------------------
    CUTADAPT_TRIM(ch_medaka_out)
    ITSX_EXTRACT(CUTADAPT_TRIM.out.fasta)

    // ---- 9. Aggregate report ------------------------------------------------
    ch_multiqc_files = NANOPLOT.out.report
        .mix(CUTADAPT_TRIM.out.log)
        .collect()
    MULTIQC(ch_multiqc_files)
}
