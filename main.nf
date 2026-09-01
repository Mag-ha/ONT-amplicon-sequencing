#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { CONCAT_FASTQ    } from './modules/local/concat_fastq.nf'
include { CONCAT_PER_BARCODE } from './modules/local/concat_per_barcode.nf'
include { DORADO_DEMUX    } from './modules/local/dorado_demux.nf'
include { NANOPLOT        } from './modules/local/nanoplot.nf'
include { PORECHOP_ABI    } from './modules/local/porechop_abi.nf'
include { CHOPPER_FILTER  } from './modules/local/chopper.nf'
include { COUNT_READS     } from './modules/local/count_reads.nf'
include { SEQKIT_SAMPLE as SEQKIT_SAMPLE_MINIASM } from './modules/local/seqkit_sample.nf'
include { SEQKIT_SAMPLE as SEQKIT_SAMPLE_SPOA    } from './modules/local/seqkit_sample.nf'
include { MINIASM_ASSEMBLE } from './modules/local/miniasm_assemble.nf'
include { SPOA_CONSENSUS  } from './modules/local/spoa_consensus.nf'
include { RACON_POLISH as RACON_POLISH_1 } from './modules/local/racon_polish.nf'
include { RACON_POLISH as RACON_POLISH_2 } from './modules/local/racon_polish.nf'
include { MEDAKA_POLISH   } from './modules/local/medaka_polish.nf'
include { CUTADAPT_TRIM   } from './modules/local/cutadapt_trim.nf'
include { ITSX_EXTRACT    } from './modules/local/itsx_extract.nf'
include { MULTIQC         } from './modules/local/multiqc.nf'

// A "sample subfolder" is any directory -- whatever it's named, no naming
// convention assumed -- that directly contains fastq(.gz) files, other than
// one literally named "unclassified" (the fixed name ONT tools use for
// reads that couldn't be assigned to a barcode).
def findSampleSubdirs(java.io.File dirFile) {
    def subdirs = dirFile.listFiles()?.findAll { candidate ->
        candidate.isDirectory() &&
        candidate.name.toLowerCase() != 'unclassified' &&
        candidate.listFiles()?.any { it.name ==~ /.*\.(fastq|fastq\.gz)$/ }
    } ?: []
    return subdirs.sort { it.name }
}

// MinKNOW nests fastq_pass under <experiment>/<sample_id>/<run_id>/fastq_pass/,
// with the intermediate folder names varying per run. Accept --input_dir
// pointing either directly at fastq_pass, or at any parent above it, and
// locate the actual fastq_pass directory automatically.
def resolveFastqDir(String input_dir) {
    def base = file(input_dir)
    if (!base.exists()) {
        error "--input_dir does not exist: ${input_dir}"
    }
    def baseFile = base.toFile()

    def hasFastqDirectly = baseFile.listFiles()?.any { it.name ==~ /.*\.(fastq|fastq\.gz)$/ }
    def hasSampleSubdirs = !findSampleSubdirs(baseFile).isEmpty()
    if (hasFastqDirectly || hasSampleSubdirs) {
        return base
    }

    def candidates = []
    baseFile.eachFileRecurse { f ->
        if (f.isDirectory() && f.name == 'fastq_pass') {
            candidates << f
        }
    }
    if (candidates.isEmpty()) {
        error "No fastq(.gz) files or per-sample subfolders directly in --input_dir (${input_dir}), and no 'fastq_pass' directory found underneath it. Point --input_dir at the exact folder containing your fastq files (or per-sample subfolders), or a parent of a 'fastq_pass' directory."
    }
    if (candidates.size() > 1) {
        error "Found multiple 'fastq_pass' directories under ${input_dir}:\n" +
            candidates.collect { "  - ${it}" }.join('\n') +
            "\nPoint --input_dir at the specific run's fastq_pass folder (or its direct parent) instead."
    }
    return file(candidates[0].toString())
}

// MinKNOW sometimes already classifies reads into per-sample subfolders
// inside fastq_pass, each holding an arbitrary number of fastq(.gz) chunks --
// if a barcoding kit was set for the run, even without a separate demux step
// afterward. Detect this layout automatically; no naming convention or fixed
// count is assumed for the subfolders or chunks within them.
def detectBarcodeDirs(fastqDir) {
    return findSampleSubdirs(fastqDir.toFile()).collect { file(it.toString()) }
}

// Minimal TOML reader for --sample_config: flat key = value pairs, [section]
// headers used only for readability (ignored -- all keys land in one flat
// map), '#' comments (full-line or trailing), double-quoted strings, and
// bare integers. That's the entire subset our config schema needs; this is
// not a general-purpose TOML parser.
def parseToml(String path) {
    def result = [:]
    def f = file(path)
    if (!f.exists()) {
        error "--sample_config file not found: ${path}"
    }
    f.toFile().eachLine { rawLine ->
        def line = rawLine.trim()
        if (!line || line.startsWith('#') || line.startsWith('[')) {
            return
        }
        def parts = line.split('=', 2)
        if (parts.size() != 2) {
            return
        }
        def key = parts[0].trim()
        def rawValue = parts[1].trim().replaceAll(/\s+#.*$/, '')
        def value
        if (rawValue ==~ /^".*"$/) {
            value = rawValue[1..-2]
        } else if (rawValue ==~ /^-?\d+$/) {
            value = rawValue as Integer
        } else {
            value = rawValue
        }
        result[key] = value
    }
    return result
}

workflow {

    // ---- Optional TOML config: overrides the relevant params if given ----
    if (params.sample_config) {
        def cfg = parseToml(params.sample_config)
        if (cfg.length_min)  params.amplicon_min    = cfg.length_min
        if (cfg.length_max)  params.amplicon_max    = cfg.length_max
        if (cfg.fwd_name)    params.primer_fwd_name = cfg.fwd_name
        if (cfg.fwd_seq)     params.primer_fwd_seq  = cfg.fwd_seq
        if (cfg.rev_name)    params.primer_rev_name = cfg.rev_name
        if (cfg.rev_seq)     params.primer_rev_seq  = cfg.rev_seq
        if (cfg.kit)         params.barcode_kit     = cfg.kit
        if (cfg.region_type) params.region_type     = cfg.region_type
    }

    if (!params.input_dir) {
        error "Missing required parameter --input_dir (directory of pooled, non-demultiplexed fastq/fastq.gz files, e.g. MinKNOW's fastq_pass/, or a parent folder containing it)"
    }
    if (!params.medaka_model) {
        error "Missing required parameter --medaka_model. Find it in the run's final_summary_*.txt (basecalling model field) or via `medaka tools list_models`."
    }

    // ---- 1. Gather + demultiplex ---------------------------------------
    ch_fastq_dir  = resolveFastqDir(params.input_dir)
    barcodeDirs   = detectBarcodeDirs(ch_fastq_dir)

    if (barcodeDirs) {
        // Already split into per-barcode subfolders by MinKNOW -- just
        // concatenate each barcode's chunks, no demux tool needed.
        ch_barcode_fastq_sets = Channel.fromList(barcodeDirs).map { dir ->
            def files = dir.toFile().listFiles()?.findAll { it.name ==~ /.*\.(fastq|fastq\.gz)$/ }?.sort() ?: []
            if (!files) {
                error "Barcode directory ${dir} contains no fastq(.gz) files"
            }
            tuple(dir.name, files.collect { file(it.toString()) })
        }
        ch_barcode_fastqs = CONCAT_PER_BARCODE(ch_barcode_fastq_sets).fastq
    } else {
        // Pooled, not yet demultiplexed -- concat everything, then dorado demux.
        ch_fastq_files = Channel.fromPath("${ch_fastq_dir}/*.{fastq,fastq.gz}", checkIfExists: true)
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

    // ---- 7. Polish: 2 rounds of racon (on full filtered reads) -> medaka --
    // Process calls can't happen inside a Groovy closure (e.g. `.each`) under
    // Nextflow's strict syntax, so the racon rounds are unrolled explicitly
    // rather than looped over params.racon_rounds.
    ch_to_polish = ch_draft.join(ch_filtered)                     // tuple(meta, draft, reads)
    ch_racon1    = RACON_POLISH_1(ch_to_polish, 1).fasta.join(ch_filtered)  // tuple(meta, fasta, reads)
    ch_racon2    = RACON_POLISH_2(ch_racon1, 2).fasta.join(ch_filtered)     // tuple(meta, fasta, reads)

    ch_medaka_out = MEDAKA_POLISH(ch_racon2).fasta   // tuple(meta, fasta)

    // ---- 8. Primer trim -> ITSx (ITS amplicons only) ----------------------
    // For a non-ITS amplicon region, the primer-trimmed, medaka-polished
    // consensus in 07_primer_trim/ (header already includes the sample id,
    // set in medaka_polish.nf) is the final per-sample output; ITSx is
    // skipped entirely rather than run and discarded.
    CUTADAPT_TRIM(ch_medaka_out)
    if (params.region_type.toString().toUpperCase() == 'ITS') {
        ITSX_EXTRACT(CUTADAPT_TRIM.out.fasta)
    }

    // ---- 9. Aggregate report ------------------------------------------------
    ch_multiqc_files = NANOPLOT.out.report
        .mix(CUTADAPT_TRIM.out.log)
        .collect()
    MULTIQC(ch_multiqc_files)
}
