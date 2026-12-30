#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { CONCAT_FASTQ    } from './modules/local/concat_fastq.nf'
include { CONCAT_PER_BARCODE } from './modules/local/concat_per_barcode.nf'
include { DORADO_BASECALL } from './modules/local/dorado_basecall.nf'
include { DORADO_DEMUX    } from './modules/local/dorado_demux.nf'
include { NANOPLOT        } from './modules/local/nanoplot.nf'
include { PORECHOP_ABI    } from './modules/local/porechop_abi.nf'
include { CHOPPER_FILTER  } from './modules/local/chopper.nf'
include { COUNT_READS     } from './modules/local/count_reads.nf'
include { SEQKIT_SAMPLE as SEQKIT_SAMPLE_MINIASM } from './modules/local/seqkit_sample.nf'
include { SEQKIT_SAMPLE as SEQKIT_SAMPLE_SPOA    } from './modules/local/seqkit_sample.nf'
include { MINIASM_ASSEMBLE } from './modules/local/miniasm_assemble.nf'
include { SPOA_CONSENSUS  } from './modules/local/spoa_consensus.nf'
include { SUPPORT_BACKBONE } from './modules/local/support_backbone.nf'
include { RACON_POLISH as RACON_POLISH_1 } from './modules/local/racon_polish.nf'
include { RACON_POLISH as RACON_POLISH_2 } from './modules/local/racon_polish.nf'
include { MEDAKA_POLISH   } from './modules/local/medaka_polish.nf'
include { CUTADAPT_TRIM   } from './modules/local/cutadapt_trim.nf'
include { CUTADAPT_CONSENSUS } from './modules/local/cutadapt_consensus.nf'
include { MAP_TO_CONSENSUS } from './modules/local/map_to_consensus.nf'
include { MAPPING_SUMMARY  } from './modules/local/mapping_summary.nf'
include { ITSX_EXTRACT    } from './modules/local/itsx_extract.nf'
include { MULTIQC         } from './modules/local/multiqc.nf'
include { BUNDLE_SAMPLE_REPORTS } from './modules/local/bundle_sample_reports.nf'

// MinKNOW's own output folders. These sit as siblings inside a run directory
// and denote read CLASSES, not samples, so they must never be mistaken for
// per-sample subfolders: in a non-barcoded run both fastq_pass/ and
// fastq_fail/ hold fastq files directly, and without this list a run folder
// passed as --input_dir would be read as two samples called "fastq_pass" and
// "fastq_fail" -- silently analysing the failed reads as if they were a
// sample. "unclassified" is the fixed name ONT tools give reads that couldn't
// be assigned to a barcode.
def reservedDirNames() {
    return [
        'unclassified',
        'fastq_pass', 'fastq_fail', 'fastq_skip',
        'bam_pass',   'bam_fail',   'bam_skip',
        'pod5',       'pod5_pass',  'pod5_fail',  'pod5_skip',
        'fast5',      'fast5_pass', 'fast5_fail', 'fast5_skip',
        'other_reports',
    ]
}

// A "sample subfolder" is any directory -- whatever it's named, no naming
// convention assumed -- that directly contains fastq(.gz) files, except for
// MinKNOW's own read-class folders (see reservedDirNames above).
def findSampleSubdirs(java.io.File dirFile) {
    def reserved = reservedDirNames()
    def subdirs = dirFile.listFiles()?.findAll { candidate ->
        candidate.isDirectory() &&
        !(candidate.name.toLowerCase() in reserved) &&
        candidate.listFiles()?.any { it.name ==~ /.*\.(fastq|fastq\.gz)$/ }
    } ?: []
    return subdirs.sort { it.name }
}

// MinKNOW nests fastq_pass under <experiment>/<sample_id>/<run_id>/fastq_pass/,
// with the intermediate folder names varying per run. Accept --input_dir
// pointing either directly at fastq_pass, or at any parent above it, and
// locate the actual fastq_pass directory automatically. Returns null rather
// than erroring when there's no basecalled fastq at all, so the caller can
// fall back to basecalling raw signal instead.
def findFastqDir(String input_dir) {
    def base = file(input_dir)
    if (!base.exists()) {
        error "--input_dir does not exist: ${input_dir}"
    }
    def baseFile = base.toFile()

    // A direct fastq_pass child settles it: --input_dir is a MinKNOW run
    // folder, so descend into fastq_pass rather than looking at what else is
    // lying around next to it (fastq_fail/, pod5_pass/, other_reports/ ...).
    def directPass = baseFile.listFiles()?.find { it.isDirectory() && it.name == 'fastq_pass' }
    if (directPass) {
        return file(directPass.toString())
    }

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
        return null
    }
    if (candidates.size() > 1) {
        error "Found multiple 'fastq_pass' directories under ${input_dir}:\n" +
            candidates.collect { "  - ${it}" }.join('\n') +
            "\nPoint --input_dir at the specific run's fastq_pass folder (or its direct parent) instead."
    }
    return file(candidates[0].toString())
}

// Raw nanopore signal: pod5 (current) or fast5 (legacy). Only consulted when
// no basecalled fastq was found, so an existing basecall always wins over
// re-basecalling the same run. MinKNOW writes pod5_pass/ and pod5_fail/
// alongside each other; prefer the _pass set when both are present.
def detectSignalDir(String input_dir) {
    def baseFile = file(input_dir).toFile()

    if (baseFile.listFiles()?.any { it.name ==~ /.*\.(pod5|fast5)$/ }) {
        return file(input_dir)
    }

    def dirs = []
    baseFile.eachFileRecurse { f ->
        if (f.isFile() && f.name ==~ /.*\.(pod5|fast5)$/) {
            dirs << f.parentFile.toString()
        }
    }
    def unique = dirs.unique().sort()
    if (unique.isEmpty()) {
        return null
    }
    if (unique.size() > 1) {
        def passOnly = unique.findAll { it.toLowerCase().contains('pass') }
        if (passOnly.size() == 1) {
            return file(passOnly[0])
        }
        error "Found raw signal files in multiple directories under ${input_dir}:\n" +
            unique.collect { "  - ${it}" }.join('\n') +
            "\nPoint --input_dir at the specific run's pod5 directory."
    }
    return file(unique[0])
}

// MinKNOW sometimes already classifies reads into per-sample subfolders
// inside fastq_pass, each holding an arbitrary number of fastq(.gz) chunks --
// if a barcoding kit was set for the run, even without a separate demux step
// afterward. Detect this layout automatically; no naming convention or fixed
// count is assumed for the subfolders or chunks within them.
def detectBarcodeDirs(fastqDir) {
    return findSampleSubdirs(fastqDir.toFile()).collect { file(it.toString()) }
}

// MinKNOW and dorado stamp the basecalling model into every read header:
//   @<uuid> runid=... basecall_model_version_id=dna_r10.4.1_e8.2_400bps_hac@v5.2.0 ...
// (some MinKNOW versions write a bare model_version_id= instead). Read it from
// the ORIGINAL input reads here, rather than leaving medaka to sniff the
// processed ones: porechop/chopper/cutadapt make no promise to preserve header
// comments, and when medaka's own --auto_model finds nothing it falls back to
// its built-in default -- currently a *sup* model -- with only a warning. That
// is exactly the silent tier mismatch this detection exists to prevent.
def detectBasecallModel(fastqDir) {
    def candidates = []
    fastqDir.toFile().eachFileRecurse { f ->
        if (f.isFile() && f.name ==~ /.*\.(fastq|fastq\.gz)$/) {
            candidates << f
        }
    }
    if (candidates.isEmpty()) {
        return null
    }
    def fq = candidates.sort { it.name }.first()

    def model = null
    def firstHeader = null
    try {
        def raw = fq.name.endsWith('.gz') \
            ? new java.util.zip.GZIPInputStream(new FileInputStream(fq)) \
            : new FileInputStream(fq)
        // Bounded read rather than a line-by-line scan: Nextflow's strict
        // syntax has no C-style for loop, and the tag lives in the read
        // headers anyway -- 256 KB covers far more than the first 100 records
        // medaka itself searches.
        def limit = 262144
        def bytes = raw.readNBytes(limit)
        raw.close()
        def lines = new String(bytes, 'UTF-8').readLines()
        // A full buffer means the last line was probably cut mid-record.
        if (bytes.length >= limit && lines.size() > 1) {
            lines = lines[0..-2]
        }
        def headers = lines.findAll { it.startsWith('@') }

        // Preferred: MinKNOW/dorado's explicit tag, which holds the model on
        // its own and can simply be read off.
        //   @<id> runid=... basecall_model_version_id=dna_r10.4.1_e8.2_400bps_hac@v5.2.0 ...
        def tagged = headers.find { it =~ /(?:basecall_)?model_version_id=/ }
        if (tagged) {
            def m = (tagged =~ /(?:basecall_)?model_version_id=(\S+)/)
            model = m.find() ? m.group(1) : null
        }

        // Otherwise a read group, as written when a dorado BAM is converted
        // with `samtools fastq`:
        //   @<id> ... RG:Z:<run_id>_dna_r10.4.1_e8.2_400bps_hac@v5.2.0_<kit>_<barcode>
        // Here the model is buried in an underscore-joined string and contains
        // underscores itself, so there is no separator to split on. Match the
        // model's own shape instead -- medaka solves the same problem by
        // substring-matching its table of known model names.
        if (!model) {
            model = headers.findResult { h ->
                def m = (h =~ /(?:dna|rna)[A-Za-z0-9_.]*@v[0-9][0-9.]*/)
                m.find() ? m.group() : null
            }
        }

        // Keep the first header around so a failure can show what was actually
        // there instead of just reporting nothing found.
        if (!model && headers) {
            firstHeader = headers.first()
        }
    } catch (Exception e) {
        return null
    }
    return [model: model, header: firstHeader]
}

// ---- Run provenance --------------------------------------------------------
// workflow.commitId and workflow.revision are null unless the pipeline was
// launched as `nextflow run <repo>`, which is not how a local checkout is run,
// so the git state is read directly. Note that .execute() does NOT throw on a
// non-zero exit: a missing repo returns empty output, which would otherwise
// read as a clean tree.
def runGit(dir, List args) {
    try {
        def cmd = ['git', '-C', dir.toString()] + args
        def proc = cmd.execute()
        def out = proc.text
        proc.waitFor()
        return proc.exitValue() == 0 ? out.trim() : null
    }
    catch (Exception e) {
        return null
    }
}

def gitInfo(dir) {
    def sha = runGit(dir, ['rev-parse', '--short', 'HEAD'])
    if (!sha) {
        return [sha: 'not a git checkout', describe: 'n/a', branch: 'n/a', tree: 'n/a']
    }
    // Only TRACKED modifications mean the recorded commit does not contain what
    // ran. `git status --porcelain` on its own also lists untracked files, so a
    // stray log or scratch file would otherwise raise the same alarm as an
    // edited module -- reported separately below instead.
    def tracked   = runGit(dir, ['status', '--porcelain', '--untracked-files=no'])
    def untracked = runGit(dir, ['ls-files', '--others', '--exclude-standard'])
    def untrackedFiles = untracked ? untracked.readLines() : []
    return [
        sha           : sha,
        describe      : runGit(dir, ['describe', '--tags', '--always', '--dirty']) ?: sha,
        branch        : runGit(dir, ['rev-parse', '--abbrev-ref', 'HEAD']) ?: 'unknown',
        tree          : (tracked == null) ? 'unknown'
                                          : (tracked ? 'MODIFIED -- tracked files changed, so this exact code is not recoverable from the commit alone' : 'clean'),
        changedFiles  : tracked ? tracked.readLines().size() : 0,
        untracked     : untrackedFiles.size(),
        untrackedCode : untrackedFiles.findAll { it.endsWith('.nf') || it.endsWith('.config') }
    ]
}

// Writes pipeline_info/ at the start of the run: the version and git state of
// the code, the command line, every resolved parameter, and a copy of the
// .toml if one was given. The point is that a result folder on its own is
// enough to say what produced it -- and that the params recorded are the
// EFFECTIVE ones, after the .toml has been applied.
def writeRunManifest(medakaModel) {
    def infoDir = file("${params.outdir}/pipeline_info")
    infoDir.mkdirs()
    def g = gitInfo(workflow.projectDir)

    def lines = []
    lines << "# Run manifest"
    lines << "# Everything needed to identify, and re-run, what produced this result."
    lines << ""
    lines << "run name           : ${workflow.runName}"
    lines << "started            : ${workflow.start}"
    lines << ""
    lines << "pipeline           : ${workflow.manifest.name} ${workflow.manifest.version ?: '(unversioned)'}"
    lines << "git commit         : ${g.sha}"
    lines << "git describe       : ${g.describe}"
    lines << "git branch         : ${g.branch}"
    lines << "working tree       : ${g.tree}"
    lines << "untracked files    : ${g.untracked}${g.untrackedCode ? ' (including pipeline code: ' + g.untrackedCode.join(', ') + ')' : ''}"
    lines << ""
    lines << "nextflow version   : ${nextflow.version}"
    lines << "profile            : ${workflow.profile}"
    lines << "config files       : ${workflow.configFiles ? workflow.configFiles.join(', ') : '(none)'}"
    // Whether the tool versions were pinned is the one thing about an
    // environment that a result folder cannot otherwise recover: conda
    // resolves unpinned specs to whatever was newest when the environment was
    // first built, which is a property of the machine and the date, not of the
    // commit. Record it next to the version it qualifies.
    lines << "tool versions      : ${workflow.configFiles.any { f -> f.toString().contains('tool_versions') } ? 'pinned by a tool_versions config' : 'NOT pinned -- see bin/pin_tool_versions.sh'}"
    lines << "command line       : ${workflow.commandLine}"
    lines << ""
    lines << "library prep       : ${params.library_prep}"
    lines << "medaka model       : ${medakaModel}"
    lines << "sample config      : ${params.sample_config ?: '(none -- all values from nextflow.config)'}"
    lines << ""
    lines << "launch dir         : ${workflow.launchDir}"
    lines << "project dir        : ${workflow.projectDir}"
    lines << "work dir           : ${workflow.workDir}"
    lines << "output dir         : ${params.outdir}"
    lines << ""
    lines << "# Effective parameters, after any --sample_config was applied."
    lines << "# Also machine-readable in params.json beside this file."
    params.sort { it.key }.each { k, v ->
        lines << "  ${k.padRight(30)} = ${v}"
    }
    lines << ""
    lines << "# To re-run this exact version, see 'Versions and reproducing a run'"
    lines << "# in the README. In short:"
    lines << "#   git worktree add ../pipeline-${g.describe} ${g.sha}"

    infoDir.resolve('run_manifest.txt').text = lines.join('\n') + '\n'
    infoDir.resolve('params.json').text =
        groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(params)) + '\n'

    if (params.sample_config) {
        def src = file(params.sample_config)
        if (src.exists()) {
            infoDir.resolve('sample_config.used.toml').text = src.text
        }
    }
    return g
}

workflow {

    // --sample_config is applied in nextflow.config, before the run starts --
    // `params` cannot be changed from here. All this does is report a bad path
    // clearly, since the config deliberately ignores a file it cannot find.
    if (params.sample_config && !file(params.sample_config).exists()) {
        error "--sample_config file not found: ${params.sample_config}"
    }

    if (!params.input_dir) {
        error "Missing required parameter --input_dir (directory of pooled, non-demultiplexed fastq/fastq.gz files, e.g. MinKNOW's fastq_pass/, or a parent folder containing it)"
    }
    // ---- Library prep: decides the trimming and consensus route -----------
    isRapid = params.library_prep.toString().toLowerCase() == 'rapid'
    if (!isRapid && params.library_prep.toString().toLowerCase() != 'ligation') {
        error "--library_prep must be 'ligation' or 'rapid', not '${params.library_prep}'."
    }
    log.info isRapid
        ? "library prep: rapid -- reads kept untrimmed, consensus by overlap assembly only, primers trimmed off the consensus"
        : "library prep: ligation -- primers trimmed off the reads (which also orients them), spoa fallback available"

    // ---- Rapid fallback: what happens to a sample that will not assemble ---
    rapidFallback = params.rapid_fallback.toString().toLowerCase()
    if (rapidFallback == 'longest-read') {
        rapidFallback = 'support-backbone'
        if (isRapid) {
            log.warn "--rapid_fallback 'longest-read' is deprecated: since 1.4.0 the backbone is chosen by read support rather than by length. Treating it as 'support-backbone'."
        }
    }
    if (isRapid && rapidFallback != 'support-backbone' && rapidFallback != 'none') {
        error "--rapid_fallback must be 'support-backbone' or 'none', not '${params.rapid_fallback}'."
    }

    // ---- 1. Basecall (if needed) + gather + demultiplex -------------------
    // An existing basecall always wins: raw signal is only looked for when
    // --input_dir holds no fastq at all, so a MinKNOW run that wrote both
    // pod5/ and fastq_pass/ is never re-basecalled.
    ch_fastq_dir = findFastqDir(params.input_dir)
    signalDir    = ch_fastq_dir ? null : detectSignalDir(params.input_dir)

    if (!ch_fastq_dir && !signalDir) {
        error "Nothing to process in --input_dir (${params.input_dir}): no fastq(.gz) files, no per-sample subfolders, no 'fastq_pass' directory, and no raw signal (pod5/fast5) either."
    }

    barcodeDirs = ch_fastq_dir ? detectBarcodeDirs(ch_fastq_dir) : []

    // ---- Which medaka model to polish with --------------------------------
    // medaka's -m takes either one of its own model names, or a BASECALLER
    // model name suffixed with ':consensus', which it maps through its own
    // authoritative table (medaka.options.basecaller_models). Always hand it
    // the basecaller name where we know it and let medaka do the mapping: the
    // correspondence is a lookup, not a string transformation, so deriving the
    // medaka name ourselves would be wrong for several real models --
    // dna_r10.4.1_e8.2_400bps_hac@v3.5.1 maps to r1041_e82_400bps_hac_g615,
    // and dna_r10.4.1_e8.2_5khz_400bps_hac@v4.2.0 to r1041_e82_400bps_hac_v4.2.0.
    if (params.medaka_model) {
        medakaModel = params.medaka_model
        log.info "medaka model: '${medakaModel}' (from --medaka_model)"
    }
    else if (ch_fastq_dir) {
        detected = detectBasecallModel(ch_fastq_dir)
        if (!detected || !detected.model) {
            seen = (detected && detected.header)
                ? "The first read header found was:\n  ${detected.header}\n"
                : "No read headers could be read at all.\n"
            error "Could not read the basecalling model from the reads in ${ch_fastq_dir}.\n" +
                seen +
                "Two header conventions are recognised: a 'basecall_model_version_id=<model>' entry (MinKNOW/dorado fastq), or a model name of the form 'dna_..._hac@v5.2.0' anywhere in the header, which covers an 'RG:Z:<run_id>_<model>_<kit>_<barcode>' read group from a dorado BAM converted with `samtools fastq`. An unversioned model name (no '@v...') cannot be picked out of a read group, since it has no separator distinguishing it from the surrounding fields.\n" +
                "Pass the model explicitly instead: --medaka_model <medaka model name>, e.g. 'r1041_e82_400bps_hac_v5.2.0' (`medaka tools list_models` lists them), or a basecaller model name with a ':consensus' suffix."
        }
        medakaModel = "${detected.model}:consensus"
        log.info "medaka model: auto-detected basecaller '${detected.model}' from the read headers; medaka will map it to its matching consensus model"
    }
    else {
        // Basecalling path: we choose the model, so we already know it -- but
        // only if --dorado_model is a full model name. dorado also accepts the
        // 'fast'/'hac'/'sup' shorthand and picks a model itself at runtime,
        // which leaves nothing to map here.
        if (params.dorado_model.toString() ==~ /(?i)(fast|hac|sup)/) {
            error "--dorado_model is the shorthand '${params.dorado_model}', so the matching medaka model can't be determined before basecalling runs.\n" +
                "Either give --dorado_model a full model name (e.g. 'dna_r10.4.1_e8.2_400bps_hac@v5.2.0'), or set --medaka_model explicitly."
        }
        medakaModel = "${params.dorado_model}:consensus"
        log.info "medaka model: derived from --dorado_model '${params.dorado_model}'; medaka will map it to its matching consensus model"
    }

    // ---- Record what is about to run --------------------------------------
    gitState = writeRunManifest(medakaModel)
    log.info "pipeline version: ${workflow.manifest.version ?: 'unversioned'} (git ${gitState.describe}, tree ${gitState.tree})"
    log.info "provenance written to ${params.outdir}/pipeline_info/"

    // A version number is only meaningful if the code matches it. Uncommitted
    // changes are the case that actually loses work: the manifest records a
    // commit that does not contain what ran.
    if (gitState.tree.startsWith('MODIFIED')) {
        log.warn "${gitState.changedFiles} tracked file(s) modified in ${workflow.projectDir} -- the commit recorded in the run manifest does NOT contain the code being run. Run `git status --short` to see them, and commit before a run you intend to keep."
    }
    else if (gitState.untrackedCode) {
        // Untracked .nf or .config files are the one untracked case that can
        // change behaviour, since a module can be included from one.
        log.warn "untracked pipeline file(s) in ${workflow.projectDir}: ${gitState.untrackedCode.join(', ')} -- not in any commit, so this run is not reproducible from the recorded commit."
    }
    else if (gitState.describe != 'n/a' && gitState.describe != "v${workflow.manifest.version}") {
        log.info "note: this checkout is at git '${gitState.describe}', not exactly tag v${workflow.manifest.version}. The run manifest records the commit, so the run stays traceable by commit rather than by version number."
    }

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
        // One pooled fastq -- either basecalled here from raw signal, or
        // concatenated from existing fastq -- then split by barcode.
        if (signalDir) {
            ch_pooled = DORADO_BASECALL(signalDir).fastq
        } else {
            ch_fastq_files = Channel.fromPath("${ch_fastq_dir}/*.{fastq,fastq.gz}", checkIfExists: true)
                .collect()
            ch_pooled = CONCAT_FASTQ(ch_fastq_files).fastq
        }

        DORADO_DEMUX(ch_pooled)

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

    // ---- 4. Primer trim + orient the READS --------------------------------
    // Must happen before consensus building, not after. Nanopore reads come
    // off in both orientations (~50/50) and spoa's partial order alignment
    // assumes a single orientation -- a mixed-strand pileup produces a
    // chimeric consensus (longer than any input read, with unrecognizable
    // ends). cutadapt --revcomp writes every read out forward-primer-first,
    // which is what makes the consensus step work at all.
    if (isRapid) {
        // Rapid reads mostly carry no primer, so there is nothing to trim off
        // them and nothing to orient by. --discard-untrimmed here would throw
        // away almost the whole run. Primers come off the consensus instead,
        // in CUTADAPT_CONSENSUS below.
        ch_trimmed = CHOPPER_FILTER.out.fastq
    }
    else {
        CUTADAPT_TRIM(CHOPPER_FILTER.out.fastq)
        ch_trimmed = CUTADAPT_TRIM.out.fastq   // oriented, primer-free, kept for polishing
    }

    // ---- 5. Depth-based routing: low depth -> spoa directly ---------------
    ch_by_depth = COUNT_READS(ch_trimmed).counted.branch {
        empty: it[2].toInteger() == 0
        low:   it[2].toInteger() < params.min_reads_for_assembly
        high:  true
    }

    // Primer trimming discards reads whose orientation couldn't be
    // established, so a sample can legitimately come out of it with nothing
    // left. Drop those with a warning rather than feeding empty files into
    // spoa/racon/medaka.
    ch_by_depth.empty.view { meta, fastq, n ->
        "WARNING: ${meta.id} has no reads left after filtering -- dropped."
    }

    ch_spoa_input_direct = ch_by_depth.low.map { meta, fastq, n -> tuple(meta, fastq) }
    ch_high_depth        = ch_by_depth.high.map { meta, fastq, n -> tuple(meta, fastq) }

    // ---- 6a. High depth: downsample -> miniasm ----------------------------
    ch_miniasm_input = SEQKIT_SAMPLE_MINIASM(ch_high_depth).fastq
    ch_miniasm_split  = MINIASM_ASSEMBLE(ch_miniasm_input).result.branch {
        failed: it[2].toInteger() == 0
        ok:     true
    }
    ch_miniasm_ok = ch_miniasm_split.ok.map { meta, fasta, n -> tuple(meta, fasta) }

    if (isRapid) {
        // No spoa fallback: spoa's partial-order alignment assumes every input
        // covers the same locus, which random transposase fragments do not. A
        // POA of fragments is not a worse consensus, it is a meaningless one,
        // so a sample that will not assemble is reported instead.
        ch_spoa_input_direct.view { meta, fastq ->
            "WARNING: ${meta.id} has fewer than ${params.min_reads_for_assembly} reads -- dropped (rapid prep needs enough fragments to assemble)."
        }

        // Reads from a failed assembly, matched back to their full read set.
        ch_rapid_failed = ch_trimmed
            .join(ch_miniasm_split.failed.map { meta, fasta, n -> tuple(meta, true) })
            .map { meta, fastq, flag -> tuple(meta, fastq) }

        if (rapidFallback == 'support-backbone') {
            // No assembly needed in principle: all reads come from one locus,
            // so a single read is a serviceable draft and racon/medaka rebuild
            // it from the full read set. The draft is the longest read the
            // sample's own reads cover end to end -- not simply the longest
            // read, which in a transposase library is most often a chimera.
            // Capped at that read's length, which the published report states.
            ch_rapid_failed.view { meta, fastq ->
                "NOTE: ${meta.id} produced no contig from overlap assembly -- falling back to its best-supported read as a draft (see 06c_backbone/${meta.id}/). The consensus cannot exceed that read's length."
            }
            ch_backbone = SUPPORT_BACKBONE(ch_rapid_failed).fasta
        }
        else {
            ch_rapid_failed.view { meta, fastq ->
                "WARNING: ${meta.id} produced no contig from overlap assembly -- dropped (--rapid_fallback none)."
            }
            ch_backbone = Channel.empty()
        }

        // ---- 7. Draft consensus: assembly, else supported backbone -------
        ch_draft = ch_miniasm_ok.mix(ch_backbone)
    }
    else {
        // Samples where miniasm produced zero contigs fall back to spoa, using
        // their full trimmed reads (not the miniasm-only downsample).
        ch_spoa_input_fallback = ch_trimmed
            .join(ch_miniasm_split.failed.map { meta, fasta, n -> tuple(meta, true) })
            .map { meta, fastq, flag -> tuple(meta, fastq) }

        // ---- 6b. spoa branch: direct low-depth + miniasm failures ---------
        ch_spoa_input   = ch_spoa_input_direct.mix(ch_spoa_input_fallback)
        ch_spoa_sampled = SEQKIT_SAMPLE_SPOA(ch_spoa_input).fastq
        ch_spoa_out     = SPOA_CONSENSUS(ch_spoa_sampled).fasta

        // ---- 7. Unified draft consensus, one per sample -------------------
        ch_draft = ch_miniasm_ok.mix(ch_spoa_out)
    }

    // Polish: 2 rounds of racon (on the full trimmed reads) -> medaka.
    // Process calls can't happen inside a Groovy closure (e.g. `.each`) under
    // Nextflow's strict syntax, so the racon rounds are unrolled explicitly.
    ch_to_polish = ch_draft.join(ch_trimmed)                     // tuple(meta, draft, reads)
    ch_racon1    = RACON_POLISH_1(ch_to_polish, 1).fasta.join(ch_trimmed)  // tuple(meta, fasta, reads)
    ch_racon2    = RACON_POLISH_2(ch_racon1, 2).fasta.join(ch_trimmed)     // tuple(meta, fasta, reads)

    ch_medaka_out = MEDAKA_POLISH(ch_racon2, medakaModel).fasta   // tuple(meta, fasta)

    // ---- 7b. Primer trim on the consensus (rapid prep only) ---------------
    // For ligation this already happened at the read level, so the medaka
    // consensus is the finished sequence. For rapid it is the only chance to
    // remove the primers and to settle the contig's orientation.
    if (isRapid) {
        ch_final = CUTADAPT_CONSENSUS(ch_medaka_out).fasta
    }
    else {
        ch_final = ch_medaka_out
    }

    // ---- 8. ITSx (ITS amplicons only) -------------------------------------
    // The medaka consensus is already primer-free and correctly oriented, so
    // it goes straight to ITSx. For a non-ITS amplicon region it is itself
    // the final per-sample output (in 07_medaka/, header carrying the sample
    // id and run name) and ITSx is skipped entirely.
    if (params.region_type.toString().toUpperCase() == 'ITS') {
        ITSX_EXTRACT(ch_final)
    }

    // ---- 9. Map the reads back onto the finished consensus ----------------
    // Gives per-sample read support for the sequence that is actually
    // reported, plus a sorted+indexed BAM to take into any other samtools or
    // genome-browser work. Independent of ITSx -- it runs either way.
    MAP_TO_CONSENSUS(ch_medaka_out.join(ch_trimmed))
    ch_mapping_summary = MAPPING_SUMMARY(MAP_TO_CONSENSUS.out.support.collect())

    // ---- 10. Aggregate report ----------------------------------------------
    // MultiQC parses samtools stats and flagstat natively, so the mapping
    // numbers appear per sample alongside the read QC.
    ch_cutadapt_log = isRapid ? CUTADAPT_CONSENSUS.out.log : CUTADAPT_TRIM.out.log
    ch_multiqc_files = NANOPLOT.out.report
        .mix(ch_cutadapt_log)
        .mix(MAP_TO_CONSENSUS.out.stats)
        .mix(MAP_TO_CONSENSUS.out.flagstat)
        .mix(ch_mapping_summary.mqc)
        .collect()
    MULTIQC(ch_multiqc_files)

    // ---- 11. Per-sample report bundle (ITS runs) --------------------------
    // Copies the run's MultiQC report and run manifest into each
    // 08_itsx/<sample>/ folder, so a single sample folder carries its own QC
    // and provenance. Both originals stay in multiqc/ and pipeline_info/.
    if (params.region_type.toString().toUpperCase() == 'ITS') {
        ch_bundle = ch_final
            .map { meta, fasta -> meta }
            .combine(MULTIQC.out.report.first())
            .combine(Channel.value(file("${params.outdir}/pipeline_info/run_manifest.txt")))
            .map { meta, mqc, manifest -> tuple(meta, mqc, manifest) }
        BUNDLE_SAMPLE_REPORTS(ch_bundle)
    }
}
