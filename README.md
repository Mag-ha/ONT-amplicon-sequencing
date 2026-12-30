# ONT amplicon sequencing pipeline

A Nextflow (DSL2) pipeline that turns an Oxford Nanopore amplicon run into one
polished consensus sequence per sample.

Point it at a MinKNOW run directory and it works out where to start:

- **Reads already basecalled** (a `fastq_pass/` somewhere under `--input_dir`) —
  the usual case — it starts from those. Existing basecalls are never redone.
- **Raw signal only** (`.pod5`, or legacy `.fast5`, and no fastq anywhere) — it
  basecalls with **Dorado** first. This is GPU work in practice: basecalling a
  full run on CPU takes days, not hours, and under WSL2 it needs working CUDA
  passthrough.

From there: split reads per sample, QC, trim adapters, filter by length and
quality, trim primers, build a consensus, polish it twice, and — for ITS
amplicons — split the result into its individual ribosomal regions. Where the
primers come off, and how the consensus is built, depends on
[`--library_prep`](#library-preparation). Finally the reads are mapped back onto each finished
consensus, giving an indexed BAM and a per-sample read-support table.

**Default configuration** targets fungal ITS with the `V9G_ONT_F` / `LR5_ONT_R`
primer pair (partial SSU – ITS1 – 5.8S – ITS2 – partial LSU, ~1000–2000 bp) and
the `SQK-NBD114-24` barcoding kit. None of that is baked in: amplicon length,
primers, barcoding kit, and whether ITSx runs at all are configurable per run,
either through a single
[`--sample_config` `.toml` file](#configuration-file---sample_config) or
[individual CLI flags](#parameters).

---

## Quick start

```bash
nextflow run main.nf \
  --input_dir /path/to/minknow_run_folder \
  --outdir    results/myrun \
  -name       myrun \
  -resume
```

`--input_dir` is the only required parameter; everything else has a default
(see [Parameters](#parameters)).

In particular you do **not** have to name a polishing model: the pipeline reads
the basecalling model out of your reads and derives the matching medaka model
itself. See [How the medaka model is chosen](#how-the-medaka-model-is-chosen).

---

## Pipeline

```
--input_dir
  |
  |-- basecalled fastq present?
  |     yes -> use it as-is (never re-basecalled)
  |     no  -> [00] dorado basecaller (pod5/fast5)
  |
  |-- reads already in per-sample subfolders?
  |     yes -> concatenate each subfolder's chunks   (subfolder name = sample id)
  |     no  -> [00] concatenate everything
  |            [01] dorado demux                     (barcodeNN       = sample id)
  v
  ====================== per sample from here on ======================

  [02] NanoPlot ............. read QC, before any trimming
  [03] porechop_abi ......... sequencing-adapter / barcode trim
  [04] chopper .............. mean-quality filter + length window
                              ligation: amplicon_min-pad .. amplicon_max+pad
                              rapid:    rapid_min_length  .. amplicon_max+pad
  |
  +== library_prep = ligation (default) ===============================
  |  [05] cutadapt --revcomp  primers off the READS, which also orients
  |   |                       them; reads with no primer are discarded
  |   |-- reads left?
  |   |    0 ............................. dropped, with a warning
  |   |    < min_reads_for_assembly ...... [06b] downsample -> spoa
  |   |    >= min_reads_for_assembly ..... [06a] downsample -> miniasm
  |   |                                      |-- >=1 contig -> use it
  |   |                                      `--  0 contigs -> [06b] spoa
  |
  +== library_prep = rapid ============================================
  |   (no read-level primer trim: rapid reads carry no primer, and
  |    overlap assembly works out orientation by itself)
  |   |-- reads left?
  |   |    < min_reads_for_assembly ...... dropped, with a warning
  |   |    >= min_reads_for_assembly ..... [06a] downsample -> miniasm
  |   |                                      |-- >=1 contig -> use it
  |   |                                      `--  0 contigs -> [06c] backbone
  |   |                                           read as draft (no spoa)
  v
  one draft consensus per sample
  |
       racon x2 ............. minimap2 remap each round, on all kept reads
  [07] medaka ............... polished consensus
                              (model derived from the basecaller)
  |
  +-- rapid only:
  | [07b] cutadapt --revcomp  primers off the CONSENSUS, and settles the
  |                           contig's orientation
  v
  final consensus per sample
  |
  [08] ITSx ................. only when --region_type is ITS
  [09] minimap2 + samtools .. map all kept reads back onto the consensus
                              -> BAM + read support per sample
       multiqc .............. aggregates NanoPlot, cutadapt and samtools reports
```

Numbers match the output subdirectories under `--outdir` (see
[Outputs](#outputs)).

### Three things worth understanding

**Where primers are trimmed depends on the library prep, and orientation is
the reason.** Nanopore reads come off the flow cell in both orientations
(roughly 50/50). `spoa`'s partial-order alignment assumes a single orientation
— a mixed-strand pileup yields a *chimeric* consensus, in practice longer than
any input read and with unrecognisable ends.

Under **ligation** prep, reads span the whole amplicon with both primers, so
`cutadapt --revcomp` at stage 05 writes every read out forward-primer-first.
That orientation pass is what makes the spoa route work at all; removing the
primers while they are still intact on the reads is the secondary benefit.
Reads where neither primer is found are discarded, since their orientation
cannot be established — so a sample can legitimately come out of stage 05 with
zero reads, and is then dropped with a warning rather than fed onward as an
empty file.

Under **rapid** prep none of that is possible or necessary: the reads are
fragments carrying no primer, and overlap assembly resolves strand by itself.
Primers come off the finished consensus at stage 07b instead. See
[Library preparation](#library-preparation).

**Two consensus routes under ligation, one under rapid.** With ligation prep
`miniasm` is tried first for samples with enough depth, and samples below
`--min_reads_for_assembly` or where miniasm yields zero contigs fall back to a
direct `spoa` partial-order alignment — so `06a_miniasm/` being empty for a
sample is normal, and its draft is in `06b_spoa/`. With rapid prep spoa is never used,
because a POA of random fragments is meaningless rather than merely worse. Its
fallback is different: one of the sample's own reads becomes the draft -- the
longest one its reads cover end to end -- and racon and medaka rebuild it from
the full read set — every read is from the same
locus, so an assembly is not strictly necessary. See
[When assembly yields nothing](#when-assembly-yields-nothing).

Either way exactly one draft per sample continues to polishing. (Note that
miniasm's own default minimum overlap span is 2000 bp, sized for genomes; the
pipeline scales it to half of `--amplicon_min`, or half of
`--rapid_min_length` under rapid prep — otherwise every overlap is filtered out
and miniasm returns nothing for *every* sample.)

**Basecalling only runs if it has to.** Dorado basecalling is invoked only when
`--input_dir` contains raw signal (`.pod5`, or legacy `.fast5`) and **no**
basecalled fastq anywhere underneath. A MinKNOW run that wrote both `pod5/` and
`fastq_pass/` uses the existing fastq. Be aware this step is GPU work in
practice — basecalling a full run on CPU takes days, not hours — so under WSL2
you need working CUDA passthrough before pointing the pipeline at pod5. The
model Dorado uses also determines the polishing model, so the two stay in step
— see [How the medaka model is chosen](#how-the-medaka-model-is-chosen).

---

## Requirements

- **Nextflow** ≥ 23.10, and a Java 17+ runtime.
- **Conda/Mamba** (Miniforge recommended) with the `bioconda` and `conda-forge`
  channels configured. Each process declares its own `conda` directive, so
  Nextflow builds one environment per tool automatically on first run — there is
  no manual environment setup. Envs are cached in `.conda-envs/` inside the repo.
  The first run is therefore slow; later runs reuse the cache.
- **Dorado**, installed separately — it is *not* on Bioconda. Download a release
  from <https://github.com/nanoporetech/dorado/releases>, unpack it, and either
  put its `bin/` on `PATH` or pass `--dorado_path /path/to/dorado`. A CPU-only
  build is sufficient for demultiplexing; basecalling wants a GPU, and fetches
  the basecalling model on first use (or pre-fetch it with
  `dorado download --model <name>`).
  Dorado is only needed if the pipeline actually has to demultiplex or basecall —
  a run whose reads MinKNOW already split per sample never calls it.
- `ITSx` needs HMMER, which bioconda pulls in as a dependency.
- **medaka downloads its consensus model** on first use, into `~/.medaka/`, so
  the first polishing task of a new model needs network access.

Tools used, all installed via conda: `nanoplot`, `porechop_abi`, `chopper`,
`seqkit`, `minimap2`, `miniasm`, `spoa`, `racon`, `medaka`, `cutadapt`, `ITSx`,
`multiqc` and `samtools`. (Dorado writes FASTQ itself, so the basecalling
step needs no conda environment at all.)

### WSL2 setup

```bash
# Miniforge (conda + mamba)
curl -L -O https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b -p ~/miniforge3
~/miniforge3/bin/conda init bash

# Java + Nextflow
sudo apt update && sudo apt install -y openjdk-17-jre-headless
curl -s https://get.nextflow.io | bash
sudo mv nextflow /usr/local/bin/

conda config --add channels bioconda
conda config --add channels conda-forge
conda config --set channel_priority strict
```

Keep this repo **and** Nextflow's `work/` directory on the Linux filesystem
(e.g. `~/projects/...`, `~/nf-work/...`), not under `/mnt/c/...` or `/mnt/d/...`.
Nextflow does a great deal of small-file I/O and the WSL 9p bridge to Windows
drives is slow enough to dominate the runtime. Reading the raw data from a
Windows drive is fine — it is read once, sequentially.

---

## Library preparation

`--library_prep` picks between two genuinely different routes. It is not a
threshold — it changes where primers are trimmed and how the consensus is
built, because the two preparations produce different kinds of reads.

| | `ligation` (default) | `rapid` |
|---|---|---|
| Kits | `SQK-LSK*`, `SQK-NBD*` | `SQK-RAD*`, `SQK-RBK*` |
| What the reads look like | One read spans the whole amplicon, both primers present | A transposase cuts the DNA at random positions, so reads are fragments of the amplicon and most carry **no** primer |
| Length filter | `amplicon_min - length_pad` to `amplicon_max + length_pad` | `rapid_min_length` to `amplicon_max + length_pad` |
| Primer trimming | On the **reads**, before consensus building | On the finished **consensus** (`07b_primer_trim/`) |
| Read orientation | From the primers, via `cutadapt --revcomp` | Not needed — overlap assembly handles both strands itself |
| Consensus | miniasm, falling back to spoa | miniasm, falling back to the best-supported read as a draft (`--rapid_fallback`); never spoa |
| Reads per sample into consensus | `downsample_reads` (300) | `downsample_reads_rapid` (2000) |

### Why rapid needs its own route

Three of the ligation route's steps are actively wrong for fragmented reads:

1. **The length filter** would reject almost everything. Fragments are shorter
   than the amplicon by design, so an amplicon-sized lower bound is a
   near-total filter.
2. **Read-level primer trimming uses `--discard-untrimmed`**, which drops reads
   where neither primer was found — which is most rapid reads. That is correct
   for ligation (a read with no primer has no establishable orientation and
   would poison a POA) and catastrophic for rapid.
3. **spoa would produce nonsense.** Partial-order alignment assumes every input
   covers the same locus. A POA of random fragments is not a worse consensus,
   it is a meaningless one. So under rapid there is no spoa fallback: a sample
   that will not assemble is reported and dropped instead.

What makes the rapid route work is that **overlap assembly is orientation-
agnostic**: `minimap2 -x ava-ont` finds reverse-complement overlaps natively,
so miniasm reconstructs the amplicon from fragments on either strand. Primer
orientation only ever mattered because of spoa.

The trade-off is depth. A ligation read covers the whole amplicon on its own; a
set of fragments only does so collectively, so rapid needs enough reads for the
fragments to tile and overlap. Samples under `--min_reads_for_assembly` are
dropped with a warning rather than fudged.

### If you can choose

Prefer **ligation** for amplicon consensus work. Keeping one read per amplicon
is worth a great deal: orientation is free, the length window is a real quality
filter, and a low-depth sample still gives a usable sequence. Rapid prep is
supported here because the data exists, not because it is the better choice for
this application.

---

## Input

### `--input_dir` (required)

The run directory. It can be:

- the exact `fastq_pass/` folder, **or**
- any parent above it — including the experiment folder MinKNOW created, with
  its `<sample_id>/<run_id>/fastq_pass/` nesting, so you do not need to know the
  exact nesting for a given run.
- a folder of raw signal, or a run folder containing one — if there is no
  basecalled fastq anywhere underneath, the pipeline looks for `.pod5`/`.fast5`
  instead and basecalls with Dorado first. Where MinKNOW wrote both `pod5_pass/`
  and `pod5_fail/`, the `_pass` set is used.

Resolution happens in this order, and the first match wins:

1. `--input_dir` has a `fastq_pass/` child → use that. This identifies it as a
   MinKNOW run folder, so its siblings (`fastq_fail/`, `pod5_pass/`,
   `other_reports/`, ...) are correctly left alone.
2. `--input_dir` itself holds fastq files → use it directly.
3. `--input_dir` holds subfolders that directly contain fastq files → each
   subfolder is one sample.
4. a single `fastq_pass` directory exists somewhere underneath → use it.
   More than one → the pipeline stops and asks you to be specific.
5. raw signal exists somewhere underneath → basecall it.

MinKNOW's own read-class folder names are never mistaken for samples at step 3:
`fastq_pass`/`fastq_fail`/`fastq_skip`, the `bam_*`, `pod5_*` and `fast5_*`
equivalents, `other_reports`, and `unclassified`.

### Per-sample splitting

If the resolved input directory already contains per-sample subfolders — MinKNOW
does this automatically when a barcoding kit is set for the run, even without a
separate demux step — the pipeline just concatenates each subfolder's chunks and
uses the **subfolder's own name** as the sample id. No naming convention is
assumed: the subfolders do not have to be called `barcodeNN` or follow any
pattern, and there is no fixed expectation of how many there are or how many
fastq chunks each holds. The only names treated specially are MinKNOW's own
read-class folders, listed above — matched case-insensitively and always
excluded, so failed or unassigned reads are never analysed as if they were a
sample.

Only if the input directory is flat does the pipeline pool everything and run
`dorado demux --kit-name <--barcode_kit>`, in which case sample ids come from
Dorado's `barcodeNN` output names.

### `--samplesheet` (optional)

A CSV that renames sample ids to something readable. The `barcode` column must
match **exactly** the id the pipeline actually used — the subfolder's own name if
the reads were already split per sample, or Dorado's `barcodeNN` if it ran demux
itself. Check the folder names under `results/02_qc/` if unsure. Unlisted ids
keep their original name.

```csv
barcode,sample_id
barcode01,SampleA
barcode02,SampleB
```

---

## Parameters

`nextflow.config` is the source of truth; these tables mirror it. The handful
that change per amplicon can also be set in one file — see
[Configuration file](#configuration-file---sample_config) at the end of this
section.

### Required

| Parameter | Description |
|---|---|
| `--input_dir` | Run directory — see [Input](#input). |

That really is the only one — notably the polishing model is derived rather
than requested, as described next.

#### How the medaka model is chosen

Medaka is not a general-purpose error corrector: it is a network trained on
reads from one specific basecaller model, and what it learned is *that model's
error profile* — which mistakes it makes, in which sequence contexts, how often.
Given the wrong model it reads the pileup with the wrong priors, under-correcting
errors it does not expect and "correcting" agreement it misreads as systematic
bias. Nothing warns you: a mismatch shows up only as a quietly worse consensus.

So the pipeline works the model out rather than making you supply it:

| Input | Where the model comes from |
|---|---|
| Already basecalled | Read from the input reads' own headers — see the two conventions below. |
| Raw signal | Taken from `--dorado_model`, since the pipeline is choosing it. |
| `--medaka_model` given | That value, verbatim. It overrides both of the above. |

Two header conventions are recognised, since which one you get depends on how
the fastq was produced:

```
# MinKNOW / dorado fastq -- an explicit tag
@<id> runid=... basecall_model_version_id=dna_r10.4.1_e8.2_400bps_hac@v5.2.0 ...

# dorado BAM converted with `samtools fastq` -- a read group
@<id> ... RG:Z:<run_id>_dna_r10.4.1_e8.2_400bps_hac@v5.2.0_<kit>_<barcode>
```

The tag is read off directly. In the read group the model is buried in an
underscore-joined string and contains underscores itself, so there is no
separator to split on — it is matched by its own shape (`dna_...@v<version>`)
instead. One limitation follows from that: an **unversioned** model name in a
read group (no `@v...`) cannot be isolated from the fields around it, so that
case stops with an error asking for `--medaka_model`. The error prints the
header it actually saw, which tells you which convention your run uses.

The detected **basecaller** name is what gets handed to medaka, suffixed with
`:consensus` (e.g. `dna_r10.4.1_e8.2_400bps_hac@v5.2.0:consensus`), and medaka
maps it to its own model through its internal table. That mapping is a lookup,
not a string transformation, which is why the pipeline does not try to build the
medaka name itself — for several real models the obvious transformation is
wrong:

| Basecaller model | Actual medaka model | Transforming the string would give |
|---|---|---|
| `dna_r10.4.1_e8.2_400bps_hac@v5.2.0` | `r1041_e82_400bps_hac_v5.2.0` | *(correct by luck)* |
| `dna_r10.4.1_e8.2_400bps_hac@v3.5.1` | `r1041_e82_400bps_hac_g615` | `..._hac_v3.5.1` ✗ |
| `dna_r10.4.1_e8.2_5khz_400bps_hac@v4.2.0` | `r1041_e82_400bps_hac_v4.2.0` | `..._5khz_400bps_hac_v4.2.0` ✗ |
| `dna_r10.4.1_e8.2_400bps_hac` *(unversioned)* | `r1041_e82_400bps_hac_g632` | `..._400bps_hac` ✗ |

The resolved choice is printed once at startup (`medaka model: ...`) and again
per sample in each medaka task's log, so it is always on the record.

**Why not just let medaka auto-detect?** `medaka_consensus` does do its own
detection when `-m` is omitted — but it inspects the reads *it* is given, which
by that point have been through porechop, chopper and cutadapt, none of which
promise to preserve header comments. When its detection finds nothing it falls
back to its built-in default with only a warning, and that default is currently
`r1041_e82_400bps_sup_v5.2.0` — a **sup** model. On hac reads that is exactly
the silent tier mismatch described above. Reading the model from the untouched
input instead, and passing `-m` explicitly, removes that failure mode.

#### Checking or overriding it yourself

To see what your reads say:

```bash
zcat "$(find /path/to/run -name '*.fastq.gz' | head -1)" \
  | head -1 | tr ' ' '\n' | grep -i model
# basecall_model_version_id=dna_r10.4.1_e8.2_400bps_hac@v5.2.0
```

Note the tier. **MinKNOW's live basecalling commonly defaults to `hac`**,
because `sup` is several times slower and often cannot keep pace with the
sequencer in real time — so unless sup was selected deliberately, expect `hac`.

```
r1041_e82_400bps_hac_v5.2.0
 |     |    |      |    `-- model version
 |     |    |      `------- accuracy tier: fast | hac | sup
 |     |    `-------------- translocation speed
 |     `------------------- kit chemistry (E8.2)
 `------------------------- pore / flow cell (R10.4.1)
```

`--medaka_model` overrides the automatic choice. It takes **either** a medaka
model name (`r1041_e82_400bps_hac_v5.2.0` — `medaka tools list_models` lists the
valid ones) **or** a basecaller model name with a `:consensus` suffix — one or
the other, not both: a medaka name with `:consensus` appended is not recognised.
You need it when:

- the reads carry neither recognised form of the model — the pipeline stops at
  startup ("Could not read the basecalling model from the reads in ..."),
  printing the first header it saw, rather than guessing;
- the reads name a basecaller model your installed medaka does not know, e.g.
  one newer than that medaka release — the medaka task fails with medaka's own
  "not a recognised basecaller model" error;
- the reads were basecalled with a `fast` model — medaka does not support those
  at all, and says so. Re-basecall with `hac` or `sup`;
- `--dorado_model` is one of dorado's `fast`/`hac`/`sup` shorthands, which leave
  dorado to pick a model at runtime and so give the pipeline nothing to map.
  It stops at startup and tells you to use a full model name or set
  `--medaka_model`.

### Optional

| Parameter | Default | In TOML | Description |
|---|---|---|---|
| `--outdir` | `results` | — | Where published outputs land. |
| `--sample_config` | `null` | — | Path to a `.toml` file bundling the per-amplicon settings, see [below](#configuration-file---sample_config). |
| `--medaka_model` | `null` *(auto)* | — | Overrides the automatically derived polishing model — see [How the medaka model is chosen](#how-the-medaka-model-is-chosen). |
| `--samplesheet` | `null` | — | CSV (`barcode,sample_id`) renaming sample ids. |
| `--library_prep` | `ligation` | `prep` | `ligation` (SQK-LSK/NBD) or `rapid` (SQK-RAD/RBK) — see [Library preparation](#library-preparation). Changes the trimming and consensus route, not just a threshold. |
| `--region_type` | `ITS` | `region_type` | `ITS` (case-insensitive) runs ITSx as the final step. Any other value skips ITSx, and the consensus itself is then the final output — `07_medaka/` under ligation prep, `07b_primer_trim/` under rapid. |
| `--threads` | `4` | — | CPUs per process; `nextflow.config` sets `process.cpus` from it and each module passes `task.cpus` on. Passed to every tool that takes a thread count: NanoPlot, `dorado demux`, porechop_abi, chopper, seqkit, minimap2, racon, medaka, cutadapt and ITSx. `spoa`, the concatenation steps and MultiQC are not given one; Dorado *basecalling* throughput is governed by `--dorado_device` instead. |
| **Basecalling / demux** | | | |
| `--barcode_kit` | `SQK-NBD114-24` | `kit` | Full ONT kit name for `dorado demux --kit-name`. Only used when the input is not already split per sample. |
| `--dorado_path` | `dorado` | — | Path to the Dorado binary, if not on `PATH`. |
| `--dorado_model` | `dna_r10.4.1_e8.2_400bps_hac@v5.2.0` | — | Basecalling model, used only when basecalling actually runs. A **full** model name by default rather than a `fast`/`hac`/`sup` shorthand, so the matching medaka model can be looked up; a shorthand leaves dorado to choose at runtime, and then `--medaka_model` must be set too. This default matches what MinKNOW's live basecalling produces on R10.4.1/E8.2, so a re-basecalled run stays consistent with the rest of the dataset — swap in the `sup` equivalent for offline basecalling if the GPU time is there. |
| `--dorado_device` | `null` | — | Left unset, `--device` is not passed and Dorado uses its own default (multi-GPU `cuda:all`). Set it to pick specific GPUs (`cuda:0,2`) or to force `cpu` — CPU basecalling of a full run takes days. |
| `--qcat_min_score` | `60` | — | Only read by the unused qcat fallback module (see [caveats](#scope-and-known-caveats)); irrelevant unless you swap it in. |
| **Primers** | | | |
| `--primer_fwd_seq` | `TTAAGTCCCTGCCCTTTGTA` | `fwd_seq` | Forward primer, 5'→3'. Searched at the read's 5' end (cutadapt `-g`). |
| `--primer_rev_seq` | `TCCTGAGGGAAACTTCG` | `rev_seq` | Reverse primer, 5'→3'. Its reverse complement is computed by the pipeline and searched at the 3' end (cutadapt `-a`) — enter the primer as ordered, not pre-reverse-complemented. |
| `--primer_fwd_name` / `--primer_rev_name` | `V9G_ONT_F` / `LR5_ONT_R` | `fwd_name` / `rev_name` | Recorded for provenance only. No process reads them — they do not affect trimming and do not appear in any output. |
| `--cutadapt_max_error_rate` | `0.15` | — | Error rate cutadapt tolerates in a primer match. |
| `--primer_min_overlap` | `10` | — | **ligation only.** Minimum bp of a primer that must match a read. Reads where *neither* primer matches are discarded, since their orientation cannot be established. |
| **Filtering** | | | |
| `--amplicon_min` / `--amplicon_max` | `1000` / `2000` | `length_min` / `length_max` | Expected amplicon size window. Drives chopper's length filter, and also scales miniasm's minimum overlap span. |
| `--length_pad` | `100` | — | bp added on each side of that window before filtering, to tolerate residual adapter/barcode still present ahead of primer trimming. |
| `--min_quality` | `10` | — | Minimum mean read quality (chopper `-q`). |
| `--rapid_min_length` | `200` | — | **rapid only.** Replaces the amplicon-sized lower bound, since transposase fragments are legitimately shorter than the product. The upper bound still applies. |
| **Consensus / polishing** | | | |
| `--min_reads_for_assembly` | `20` | — | Below this read count a sample skips miniasm and goes straight to spoa. |
| `--downsample_reads` | `300` | — | Cap on reads fed into consensus building per sample. Polishing still uses all trimmed reads. |
| `--downsample_reads_rapid` | `2000` | — | **rapid only.** Replaces `--downsample_reads`. Assembling fragments needs more depth than a POA of full-length reads: every position has to be covered by enough overlapping pieces. |
| `--miniasm_min_span` | `null` *(derived)* | — | miniasm `-s`. Unset, it is half of `--amplicon_min`, or half of `--rapid_min_length` under rapid prep. Raise it when an assembly comes back empty despite plenty of overlaps — see [When assembly yields nothing](#when-assembly-yields-nothing). |
| `--miniasm_min_coverage` | `2` | — | miniasm `-c`. Low because an amplicon pileup is shallow next to a genome assembly. |
| `--rapid_fallback` | `support-backbone` | — | **rapid only.** What to do when assembly yields no contig: `support-backbone` uses a single read as the draft — the longest read the sample's own reads cover end to end (see [When assembly yields nothing](#when-assembly-yields-nothing)) — and `none` drops the sample. `longest-read` is accepted as a deprecated alias for `support-backbone`. |
| `--backbone_max_candidates` | `50` | reads | **rapid only.** How many of the pool's longest reads are scored as possible backbones. Scoring them is one short minimap2 pass, so raising this is cheap. |
| `--backbone_min_covered` | `95` | % | How much of a candidate's own length the sample's reads must cover for it to be eligible. A chimera fails this, because its reads cover only the part that came from the real amplicon. Applies to miniasm contigs and to backbone reads alike. |
| `--backbone_min_repeat_span` | `150` | bp | Shortest self-alignment counted as an internal repeat. Every candidate is aligned against itself and rejected if it hits itself: a reverse-strand hit is an inverted repeat or hairpin, a forward-strand one a tandem duplication or concatemer. Lower it to catch shorter repeats, at the cost of rejecting candidates over genuine short repeats in the target. |
| `--qc_min_pct_mapped` | `70` | — | Below this, the consensus is flagged in `consensus_qc_flagged.txt`. |
| `--qc_min_pct_covered` | `90` | — | Percent of consensus bases needing read support before it is flagged. |
| `--qc_min_depth` | `100` | — | Mean depth below which the consensus is flagged. |
| `--consensus_primer_min_overlap` | `3` | — | **rapid only.** Minimum primer overlap when trimming the finished consensus rather than the reads — much lower than `--primer_min_overlap`, because an assembly often stops partway into the primer. |
| **ITSx** | | | |
| `--itsx_taxon` | `fungi` | — | ITSx `-t` profile. Only relevant when `--region_type` is `ITS`. |

Racon polishing is fixed at **2 rounds** and is not configurable: Nextflow's
strict syntax forbids calling a process from inside a Groovy loop or closure, so
the rounds are written out as two explicit calls in `main.nf` rather than looped
over a parameter.

### Configuration file (`--sample_config`)

The settings that genuinely change between amplicons and projects — length
window, primers, region type, barcoding kit — can be bundled into one `.toml`
file instead of being passed as separate flags.

#### Where to keep it

**Never edit `assets/sample_config.example.toml` itself.** It is tracked by
git, so editing it in place makes every later `git pull` refuse to merge — and
because a pull is all-or-nothing, that silently leaves your checkout on old
code instead of failing visibly. Copy it. `configs/` and any `*.local.toml`
are gitignored, so either of these is safe:

```bash
mkdir -p configs
cp assets/sample_config.example.toml configs/ITS_20260814.toml
# then edit configs/ITS_20260814.toml
```

One file per run also makes the config a record of what that run actually used.

#### Passing it

A relative path is resolved against the directory you **launch Nextflow from**,
not the directory `main.nf` lives in. Those coincide only if you `cd` into the
repo first:

```bash
cd ~/projects/ONT-ITS-amplicon-sequencing
nextflow run main.nf --sample_config configs/ITS_20260814.toml --input_dir ...
```

Launch from anywhere else and the same relative path quietly looks in the wrong
place:

```bash
cd ~/somewhere-else
nextflow run ~/projects/ONT-ITS-amplicon-sequencing/main.nf \
  --sample_config configs/ITS_20260814.toml ...
# looked for in ~/somewhere-else/configs/ — not in the repo
```

In a wrapper script, use an absolute path and it cannot go wrong:

```bash
REPO=$HOME/projects/ONT-ITS-amplicon-sequencing
nextflow run "$REPO/main.nf" \
  --sample_config "$REPO/configs/ITS_20260814.toml" \
  --input_dir ...
```

A wrong path fails immediately with `--sample_config file not found: <path>`,
so a typo is loud. What is **not** loud is leaving `--sample_config` off
altogether: the file is simply never read and every value comes from
`nextflow.config`.

```toml
[amplicon]
length_min  = 1000
length_max  = 2000
region_type = "ITS"

[primers]
fwd_name = "V9G_ONT_F"
fwd_seq  = "TTAAGTCCCTGCCCTTTGTA"
rev_name = "LR5_ONT_R"
rev_seq  = "TCCTGAGGGAAACTTCG"

[barcoding]
kit = "SQK-NBD114-24"
prep = "ligation"          # or "rapid" for SQK-RAD* / SQK-RBK*
```

| TOML key      | Pipeline parameter  |
|---------------|---------------------|
| `length_min`  | `--amplicon_min`    |
| `length_max`  | `--amplicon_max`    |
| `region_type` | `--region_type`     |
| `fwd_name`    | `--primer_fwd_name` |
| `fwd_seq`     | `--primer_fwd_seq`  |
| `rev_name`    | `--primer_rev_name` |
| `rev_seq`     | `--primer_rev_seq`  |
| `kit`         | `--barcode_kit`     |
| `prep`        | `--library_prep`    |

How it behaves:

- **Every key is optional.** Anything left out keeps the default from
  `nextflow.config`.
- **A CLI flag wins over the file.** Precedence is
  `--flag` > `.toml` > `nextflow.config` default, so passing
  `--library_prep ligation` alongside a `.toml` that says `prep = "rapid"`
  gives you ligation, while every other key in the file still applies. That
  makes a one-off override easy: pass the flag, leave the file alone.
- **The file is read by `nextflow.config`, before the run starts.** That is the
  only point at which a parameter can still be set: `params` is immutable once
  the workflow is executing, so a `params.x = ...` assignment inside
  `workflow {}` is accepted silently and changes nothing. An earlier version of
  this pipeline did exactly that, which meant every `.toml` key was ignored.
- **`[section]` headers are cosmetic.** The parser is a small hand-rolled one
  written for exactly this flat schema — double-quoted strings, bare integers,
  `#` comments (full-line or trailing). It is not a general-purpose TOML
  implementation: no nested tables, arrays, or multi-line strings.

---

## Running

### Naming the run

Nextflow invents a random run name (`scruffy_hawking`) unless you give it one
with `-name`. That name is not cosmetic here — it ends up in the FASTA headers
of every final sequence (`>SampleA_myrun`), carries through into ITSx's
`positions.txt`, and names the MultiQC report. Pass `-name` for anything you
intend to keep.

Nextflow requires a run name to **start with a letter**, so `20260910_ITS` is
rejected; `ITS_20260910` works. A name can only be used once per work directory —
reuse it only together with `-resume`.

### A worked WSL2 example

Raw data on a Windows drive, Nextflow's scratch `work/` on the Linux disk for
speed, results published wherever you keep them:

```bash
RUN_ID=ITS_20260713_run1

nextflow run main.nf \
  --input_dir     "/mnt/d/nanopore_raw_data/ampliconrun20260713" \
  --outdir        "$HOME/analysis/ONT-amplicon/${RUN_ID}/results" \
  --sample_config assets/sample_config.example.toml \
  -work-dir       "$HOME/nf-work/${RUN_ID}" \
  -name           "${RUN_ID}" \
  -resume
```

`-resume` reuses completed tasks from `-work-dir`, which makes re-running after
a failure or a parameter tweak cheap. It is matched on the work directory, so
keep `-work-dir` consistent between attempts at the same run.

Each run records its own pipeline version and git commit into
`<outdir>/pipeline_info/` — see
[Versions and reproducing a run](#versions-and-reproducing-a-run) for reading
that back, and for re-running an older release.

### A rapid-prep run

Same thing with the library prep switched. Put `prep = "rapid"` in the run's
`.toml` so it travels with the run rather than living in your shell history,
or pass it directly:

```bash
nextflow run main.nf \
  --input_dir     "/mnt/d/nanopore_raw_data/rapidrun20261201" \
  --outdir        "$HOME/analysis/ONT-amplicon/RAD_20261201/results" \
  --library_prep  rapid \
  -work-dir       "$HOME/nf-work/RAD_20261201" \
  -name           "RAD_20261201"
```

The startup log says which route is taken, so it is worth a glance:

```
library prep: rapid -- reads kept untrimmed, consensus by overlap assembly only, primers trimmed off the consensus
```

### Checking it compiles first

After pulling changes, or editing anything under `modules/`, a syntax check
costs a second and saves a failed launch:

```bash
nextflow lint .
```

It parses every `.nf` against Nextflow's strict syntax and reports errors with
line and column. Errors must be fixed; the warnings it also prints (unused
closure parameters, implicit `it`) are style only and safe to ignore. Note that
the strict syntax is narrower than plain Groovy — C-style `for (int i = 0; ...)`
loops, for instance, are rejected.

---

## Outputs

Everything lands under `--outdir`, by pipeline stage. Stages marked
*per sample* create one subfolder per sample id.

| Directory | Contents |
|---|---|
| `00_basecall/` | `basecalled.fastq.gz` — only if the pipeline basecalled raw signal. |
| `00_concat/` | `pooled.fastq.gz` — only if it had to pool a flat input before demux. |
| `01_demux/` | Per-barcode fastq from `dorado demux`, under a `demux_out/` subfolder — only if it had to demultiplex. Unassigned reads land in an `*unclassified*.fastq` beside them. |
| `02_qc/` *(per sample)* | NanoPlot, on the reads **before** trimming and filtering: `<sample>_NanoPlot-report.html`, `<sample>_NanoStats.txt`, and PNGs of the plots worth having for an amplicon (weighted read-length histogram, length-vs-quality KDE, yield by length). The non-weighted and log-transformed histograms, the dot-plot variant and the per-plot HTML copies are deleted — NanoPlot has no flag to suppress them. |
| `03_trim_adapters/` *(per sample)* | `<sample>.porechop.fastq.gz` — sequencing adapters/barcodes removed. |
| `04_length_filter/` *(per sample)* | `<sample>.filtered.fastq.gz` — inside the padded length window and above the quality floor. |
| `05_primer_trim/` *(per sample)* | **ligation only.** `<sample>.primertrim.fastq.gz` (primer-free, single orientation) and `<sample>.cutadapt.log`. The log's "discarded as untrimmed" count tells you how many reads had no recognisable primer. Absent under rapid prep, which does not trim the reads. |
| `06a_miniasm/` *(per sample)* | `<sample>.miniasm.fasta` — the chosen contig, `<sample>.contig_choice.tsv` — every contig with its read support, coverage and internal-repeat status, and `<sample>.miniasm.log`, which is miniasm's own per-filter report plus the parameters used, the overlap count from minimap2 and the number of unitigs. **Empty fasta is normal**: under ligation that sample fell back to spoa, under rapid to a single backbone read. The log says why. |
| `06b_spoa/` *(per sample)* | **ligation only.** `<sample>.spoa.fasta` — draft for low-depth samples and miniasm failures. |
| `06c_backbone/` *(per sample)* | **rapid only.** `<sample>.backbone.fasta`, `<sample>.backbone.txt` and `<sample>.candidate_support.tsv` — the single read used as a draft when assembly produced nothing, how much of it the sample's own reads cover, the pool it was chosen from, the sample's read-length distribution, and the full ranking of the candidates considered. Read that report: the consensus can be neither longer than this backbone nor structurally different from it. |
| `07_medaka/` *(per sample)* | `<sample>.medaka.fasta` — the polished consensus, header `><sample>_<run name>`. Under **ligation** prep this is the finished sequence (already primer-free and oriented, both done at the read level in stage 05), and the final output whenever `--region_type` is not `ITS`. Under **rapid** prep it still carries its primers — `07b_primer_trim/` holds the finished sequence. |
| `07b_primer_trim/` *(per sample)* | **rapid only.** `<sample>.trimmed.fasta` — the consensus with primers removed and orientation settled, plus the cutadapt log. This is the finished sequence under rapid prep. |
| `08_itsx/` *(per sample)* | ITSx results, see below. Only when `--region_type` is `ITS`. |
| `09_mapping/` *(per sample)* | All trimmed reads mapped back onto that sample's finished consensus — see below. |
| `09_mapping/consensus_read_support.tsv` | One row per sample: read support, coverage, mapping quality and a `verdict` column for the whole run in one table. |
| `09_mapping/consensus_qc_flagged.txt` | The samples whose own reads do not support their consensus, with the reason. **Check this before using any sequence.** |
| `multiqc/` | `<run name>_multiqc_report.html` — NanoPlot, cutadapt and samtools stats for all samples side by side, plus a **Consensus read support** table carrying the same per-sample mapping numbers and QC verdict as `consensus_read_support.tsv`. |
| `pipeline_info/` | What produced this result: the run manifest, effective parameters, a copy of the `.toml` used, and Nextflow's execution report, timeline, trace and DAG — see [Versions and reproducing a run](#versions-and-reproducing-a-run). |

### `08_itsx/<sample>/`

| File | Contents |
|---|---|
| `<sample>.ITSx.SSU.fasta` | partial SSU, individually |
| `<sample>.ITSx.ITS1.fasta` | ITS1, individually |
| `<sample>.ITSx.5_8S.fasta` | 5.8S, individually |
| `<sample>.ITSx.ITS2.fasta` | ITS2, individually |
| `<sample>.ITSx.LSU.fasta` | partial LSU, individually |
| `<sample>.ITSx.fullITS.fasta` | ITS1 – 5.8S – ITS2 combined (ITSx's own "full" region) |
| `<sample>.ITSx.SSU-LSU.fasta` | the complete amplicon, SSU through LSU — the whole medaka consensus |
| `<sample>.ITSx.positions.txt` | ITSx's region coordinates, with the lengths of `fullITS` and `SSU-LSU` appended as `<name>\t<N> bp.` lines |
| `<run name>_multiqc_report.html` | A copy of the run's MultiQC report, so this folder can be handed on by itself |
| `run_manifest.txt` | A copy of the run manifest — pipeline version, git commit and effective parameters — for the same reason |

Each FASTA holds one sequence, and its header names the region it contains
(`>SampleA_ITS1`, `>SampleA_fullITS`, …).

The MultiQC report and run manifest are **copies**; the originals stay in
`multiqc/` and `pipeline_info/`. They are duplicated per sample so that one
sample's folder is self-contained: sequences, QC and provenance together,
without having to ship the whole results tree alongside it. They are added
after MultiQC has run, which is necessarily after ITSx, so they appear at the
very end of a run.

A region file is absent when ITSx did not detect that region — ITS amplicons
carry only partial SSU/LSU, so those two in particular may be short or missing.
ITSx reverse-complements its own extracted regions whenever a sequence matches
its reference profiles on the opposite strand, so `SSU-LSU` is explicitly
orientation-checked against one of ITSx's own outputs and reverse-complemented
if needed — all files in the folder read in the same direction.

A sample that produced no usable sequence upstream (e.g. near-zero reads at
sequencing) gets a `<sample>.ITSx.skipped.txt` note instead of region files,
rather than aborting the run.

---

### `09_mapping/`

All of the reads the sample carried into consensus building — primer-trimmed
and oriented under ligation prep, length- and quality-filtered only under rapid
— mapped back onto its own medaka consensus with `minimap2 -ax map-ont`, then
sorted and indexed.

| File | Contents |
|---|---|
| `<sample>/<sample>.consensus.bam` + `.bam.bai` | Sorted, indexed alignments. The starting point for any further samtools work, or for loading into IGV/Tablet against the consensus FASTA in `07_medaka/`. |
| `<sample>/<sample>.mapping.skipped.txt` | Written instead when the consensus was empty, so one failed sample cannot abort the run. |
| `consensus_read_support.tsv` | One row per sample — see below. |
| `consensus_qc_flagged.txt` | The samples whose own reads do not support their consensus, with the reason. **Check this before using any sequence.** |

That is deliberately all. `samtools coverage`, `flagstat` and `stats` are still
run — their numbers are what fill the support table and the MultiQC report —
but publishing them per sample as well meant four files restating a single row.
Per-base depth is one command away from the published BAM, so it is not written
either; see [Taking the BAM further](#taking-the-bam-further).

**Why a fresh alignment rather than reuse an existing BAM?** The draft was
built from at most `--downsample_reads` reads (`--downsample_reads_rapid` under
rapid prep), and medaka's own internal BAM aligns reads against the *pre-medaka*
draft. Neither answers "how many reads support the sequence I am about to
report". This stage uses every read the sample kept, against the polished
consensus.

It maps against the **medaka** consensus in `07_medaka/` under both preps, so
coverage is reported over the whole polished sequence. Under rapid prep the
published sequence in `07b_primer_trim/` is that same consensus with the primers
removed, so it is shorter at the ends by the primer lengths; the headers match.

### Read support per sample

`09_mapping/consensus_read_support.tsv` collects one row per sample:

| Column | Meaning |
|---|---|
| `sample` | Sample id |
| `consensus` | FASTA header of the consensus (`<sample>_<run name>`) |
| `length_bp` | Consensus length |
| `reads_total` | Reads offered to the mapping — every read the sample carried into consensus building |
| `reads_mapped` | Of those, how many aligned to the consensus |
| `pct_mapped` | `reads_mapped` as a percentage of `reads_total` |
| `pct_covered` | Percent of consensus bases with at least one read over them |
| `mean_depth` | Mean read depth across the consensus |
| `mean_mapq` | Mean mapping quality |
| `verdict` | `ok`, or why it was flagged: `low_pct_mapped`, `incomplete_coverage`, `low_depth` |

The same table appears in the MultiQC report under **Consensus read support**.
There, hovering a column heading shows how that number is calculated and how to
read it, including the exact `samtools` invocation behind it — worth doing once
before interpreting a flagged sample. Note that `mean_mapq` is reported but
never gated: because the reference is a single sequence, a read can only be
placed ambiguously if the consensus contains that sequence twice, so a value
near 0 points to a concatemer even on a row whose verdict is `ok`. Check it
against `length_bp`.

Read counts come from flag-filtered record counts
(`samtools view -c -F 0x900` and `-F 0x904`), not from `flagstat`'s "in total"
line: minimap2 emits supplementary alignments, so that line is larger than the
number of reads. Filtering out secondary (`0x100`) and supplementary (`0x800`)
leaves exactly one record per read.

What to look for:

- **Low `pct_mapped`** — reads that survived primer trimming but do not fit the
  consensus. A mixed sample, contamination, or a chimeric consensus.
- **`pct_covered` well under 100** — the consensus has positions no read
  supports; its ends are usually the weakest part.
- **Low `mean_depth`** — few reads behind the sequence, so treat it with
  caution regardless of how clean it looks.

Samples that produced no consensus contribute no row, which is itself the
signal that nothing came out of them.

### Taking the BAM further

The BAM is a normal sorted, indexed BAM, so anything samtools does is
available. A few that fit this data:

```bash
cd results/<run>/09_mapping/<sample>

# Per-base depth, zero-depth positions included so gaps are visible
samtools depth -a <sample>.consensus.bam > depth.tsv

# Depth at one region, and the deepest positions
samtools depth -r "<consensus>:1-100" <sample>.consensus.bam
samtools depth -a <sample>.consensus.bam | sort -k3,3nr | head

# Per-position pileup against the consensus the BAM was mapped to
# (always 07_medaka/, including under rapid prep)
samtools mpileup -f ../../07_medaka/<sample>/<sample>.medaka.fasta \
  <sample>.consensus.bam | less

# Reads that did NOT map, as fastq, to look at separately
samtools fastq -f 4 <sample>.consensus.bam > unmapped.fastq

# Only well-aligned reads (MAPQ >= 20), as a new BAM
samtools view -b -q 20 -F 0x904 <sample>.consensus.bam > highmapq.bam
samtools index highmapq.bam

# Soft-clipping at the ends, which flags a consensus that over-ran its reads
samtools view <sample>.consensus.bam | awk '{print $6}' | grep -c 'S'
```

---

## When assembly yields nothing

Overlap assembly coming back empty is the usual way a rapid-prep sample fails,
and it is not always a shortage of data. On a real sample: minimap2 produced
**1.2 million overlaps from 1,957 reads** (~620 per read), miniasm's selection
filters kept **1,940 of those 1,957 sequences**, graph cleaning ran — and no
unitig came out. There was no lack of overlap; the graph was simply too dense
to resolve.

That happens when the minimum overlap is far below the typical read length. For
rapid prep it is derived from `--rapid_min_length`, your *floor* (200 bp →
`-s 100`), not from the typical fragment, so every pair of reads sharing 100 bp
becomes an edge. `--miniasm_min_span` overrides it; something near half the
*typical* fragment length is a sensible first try.

`06a_miniasm/<sample>/<sample>.miniasm.log` is where to look. It carries
miniasm's own per-step counts, the parameters used, the overlap record count
and the number of unitigs, so an empty assembly explains itself without digging
through Nextflow work directories.

### The fallback

Under rapid prep a failed assembly does not drop the sample. Because every read
comes from the same locus, an assembly is not strictly required: a single read
is used as a draft, and racon (twice) and medaka rebuild it base by base from
the full read set. Transposase cutting is random, so the tail of the length
distribution usually holds reads that escaped it and span most of the amplicon.

**Which read is used decides everything that follows**, because neither
polisher ever extends or restructures a draft — it only corrects the bases it
is handed. Up to v1.3.2 the pipeline took the longest read inside the amplicon
window, and that was the wrong rule. In a transposase library the long tail is
enriched for chimeras, concatemers and off-target products, so a length sort
puts the least representative molecules on top. A chimeric backbone produces a
*mosaic* consensus which still contains real sequence in places, so it looks
clean, ITSx finds some regions and not others, and the sequence matches nothing
in a database.

Since v1.5.0 the same selection runs one stage earlier as well: when miniasm
*does* produce contigs, the pipeline no longer takes the longest one but scores
them the same way, writing the result to
`06a_miniasm/<sample>/<sample>.contig_choice.tsv`. Both stages share
`bin/select_draft.sh`.

Since v1.4.0 candidates are **ranked by whether the sample's own reads support
them**. The longest `--backbone_max_candidates` reads of the pool are scored by
mapping every read of the sample onto all of them at once, and the winner is
the longest candidate whose own length the reads cover to at least
`--backbone_min_covered` percent. A chimera fails that test by construction:
its reads cover only the portion that came from the real amplicon, so it scores
roughly the fraction of itself that is genuine. It is the same criterion stage
9 applies to the finished consensus, moved to the point where it can still
change the outcome. Length still decides which candidates get *scored* — a
backbone has to span the amplicon, and cannot be lengthened later — but no
longer which one wins.

**Read support cannot see a repeat, so there is a second test.** An inverted
repeat makes a unitig fold back on itself and a concatemer carries the amplicon
twice; in both cases the candidate is covered end to end by the very reads it
duplicates, so it scores exactly like the genuine sequence — while being longer,
which is how it won under the old rule. Measured on synthetic data, a genuine
1,500 bp contig, an inverted repeat, a full hairpin, a concatemer and a tandem
duplication all scored 98–99 % covered with every read. Each candidate is
therefore also aligned **against itself**: a reverse-strand self-hit of at least
`--backbone_min_repeat_span` is an inverted repeat or hairpin, a forward-strand
one a tandem duplication or concatemer, and either disqualifies the candidate.
Clean sequences produce no self-hit at all.

Two files in `06c_backbone/<sample>/` record it:

- `<sample>.candidate_support.tsv` — every candidate with its length, the
  number of reads supporting it, the percentage of it they cover, its
  `repeat` status (`none`, `inverted`, `tandem` or `inverted+tandem`), whether
  its length falls in the amplicon window, and whether it passed. The candidate the old rule would have taken is the longest one, so
  a glance shows whether the ranking changed anything.
- `<sample>.backbone.txt` — the chosen backbone with its support and coverage,
  the pool it came from, and the sample's read-length distribution.

The other limitation is real and reported rather than hidden: **racon and
medaka correct a draft, they never extend it**, so the consensus can be no
longer than that one read. `06c_backbone/<sample>/<sample>.backbone.txt` states
the backbone length against the expected amplicon size. If it is well short,
the sequence is a fragment of the target, not the whole product — check it
before using it. `--rapid_fallback none` drops such samples instead of building
a consensus for them.

### When no candidate is supported

A `NO CANDIDATE PASSED` verdict in `<sample>.backbone.txt` means no long read in
the sample is representative of the reads around it. That is a different problem
from a chimera, and no choice of backbone fixes it — the assembly is what needs
attention. Read the last three lines of
`06a_miniasm/<sample>/<sample>.miniasm.log`:

- **A high overlap count with zero unitigs** — hundreds of thousands of
  overlaps, no contig — means the reads overlap each other abundantly and the
  graph was too *dense* to resolve, not too sparse. The default minimum overlap
  span is derived from `--rapid_min_length`, which on a deep sample admits
  nearly every pairwise overlap and leaves a graph that graph cleaning
  dissolves entirely. Raise `--miniasm_min_span` — start near half the median
  read length from `02_qc/<sample>/<sample>_NanoStats.txt` and step up — and
  the sample will usually assemble properly, which makes the fallback moot.
- **A low overlap count** means the reads genuinely do not share a molecule.
  The barcode holds background DNA, demultiplexing crosstalk or a heterogeneous
  off-target population, and no parameter will produce a real consensus from
  it.

---

## Versions and reproducing a run

Current release: **v1.1.0**. Releases are git tags, and the version in
`nextflow.config`'s `manifest.version` is kept on the same commit as its tag.

This section answers two questions: *which version produced this result*, and
*how do I run that version again*.

Every run writes a `pipeline_info/` folder into its `--outdir`, so a result
folder on its own answers the first:

| File | Contents |
|---|---|
| `run_manifest.txt` | Pipeline version, git commit, branch and whether the working tree was clean; Nextflow version; the full command line; the library prep and medaka model actually used; and every **effective** parameter after the `.toml` was applied |
| `params.json` | The same parameters, machine-readable |
| `sample_config.used.toml` | A copy of the `.toml` that was passed, so the run does not depend on that file still existing or being unedited |
| `report_<timestamp>.html` | Nextflow's execution report — per-process runtime, CPU and memory |
| `timeline_<timestamp>.html` | When each task ran |
| `trace_<timestamp>.txt` | One row per task: status, exit code, duration, work directory |
| `dag_<timestamp>.html` | The workflow graph as it ran, including which prep route was taken |

The manifest records the parameters **after** `--sample_config` was applied, so
it is also the quickest way to confirm a `.toml` took effect: if it says
`library prep : ligation` while your file says `prep = "rapid"`, the file was
not read.

### The one habit that makes this work

**Commit before a run you intend to keep.** The manifest records a commit; it
cannot record edits sitting on top of one. A run started with a modified
working tree says so twice — in the manifest:

```
working tree       : MODIFIED -- tracked files changed, so this exact code is not
                     recoverable from the commit alone
untracked files    : 0
```

and as a warning on the console as the run starts:

```
WARN: 1 tracked file(s) modified in <projectDir> -- the commit recorded in the
run manifest does NOT contain the code being run. Run `git status --short` to
see them, and commit before a run you intend to keep.
```

`git status --short` then shows what to deal with:

| Marker | Meaning | What to do |
|---|---|---|
| ` M <file>` | A tracked file was edited | `git commit -am "..."` to keep the change, or `git restore <file>` to drop it |
| `?? <file>` | Untracked, not in any commit | Usually harmless — a log or scratch file. Add it to `.gitignore`, delete it, or commit it if it belongs |

**Untracked files do not set the tree to MODIFIED**, since they normally have
no bearing on what ran; they are counted in the manifest instead. The one
exception is an untracked `.nf` or `.config`, which gets its own warning,
because a module can be included from one and it exists in no commit.

If the checkout is clean but sits past the matching tag, the run prints a
quieter note instead, saying it is traceable by commit rather than by version
number. Nothing is blocked in any of these cases; they are there so a run
cannot quietly become unreproducible.

### Which version produced a result

```bash
grep -E "^pipeline|^git|^working tree" <outdir>/pipeline_info/run_manifest.txt
```

```
pipeline           : ONT-ITS-amplicon-sequencing 1.1.0
git commit         : cf34ae4
git describe       : v1.1.0
working tree       : clean
```

`git describe` is the one to read. `v1.1.0` means the code was exactly that
release. `v1.1.0-3-gabc1234` means three commits past it, and `-dirty` on the
end means uncommitted changes — in which case the commit does not capture what
ran.

### Which versions exist

```bash
git tag -l                          # tags in your local checkout
git ls-remote --tags origin         # tags on GitHub (the authoritative list)
git log --oneline -1 v1.1.0         # which commit a tag points at
git tag -l -n9                      # tags with their release notes
```

`git ls-remote` is the one that matters after pushing a tag: it reads the
remote, so a tag only appears there if the push actually succeeded.

### Tagging a release

The pipeline version in `run_manifest.txt` comes from `manifest.version` in
`nextflow.config`. Bump it and tag the same commit, so the version in a result
folder always corresponds to a tag you can check out:

```bash
# 1. set manifest.version in nextflow.config, e.g. 1.2.0
# 2. commit it
git commit -am "Release 1.2.0"
# 3. tag that commit and push both
git tag -a v1.2.0 -m "Release 1.2.0"
git push origin claude/nanopore-amplicon-pipeline-exeple
git push origin v1.2.0
```

Then check it landed — pushing a tag is a separate push from the branch, and
a failure here is easy to miss:

```bash
git ls-remote --tags origin | grep v1.2.0
```

Keeping `manifest.version` and the tag in step is what makes the version
number in a result folder mean something. If they drift, the run says so (see
above) and the commit remains authoritative.

**Pushing needs write access set up**, which pulling does not: GitHub removed
password authentication, so an HTTPS remote prompts for a username and a
*personal access token* (Settings → Developer settings → Personal access
tokens, with the `repo` scope). An SSH remote avoids tokens entirely:

```bash
git remote set-url origin git@github.com:<owner>/<repo>.git
ssh -T git@github.com      # expect: "Hi <user>! You've successfully authenticated"
```

Tags are visible on GitHub under **Releases → Tags**, and you can promote any
tag to a full Release there (title + notes) if you want one.

### Re-running an old version

**Use a worktree.** It checks out the old version into a *separate folder*
without touching your working copy, so your current checkout stays where it is:

```bash
cd ~/projects/ONT-ITS-amplicon-sequencing
git fetch --tags
git worktree add ../pipeline-v1.1.0 v1.1.0

nextflow run ~/projects/pipeline-v1.1.0/main.nf \
  --input_dir ... --outdir ... -work-dir ...
```

Remove it when finished with `git worktree remove ../pipeline-v1.1.0`.

A commit works in place of a tag, which is what the last line of every run
manifest gives you:

```bash
git worktree add ../pipeline-cf34ae4 cf34ae4
```

Two things that do **not** make a run reproducible on their own:

- **`git checkout v1.1.0`** works but moves your main checkout to a detached
  HEAD, which is easy to forget you are in. The worktree avoids that.
- **Conda environments are not pinned by default.** `.conda-envs/` is built
  from unversioned specs like `bioconda::medaka`, so rebuilding it later can
  give newer tool versions even at the same pipeline commit. The existing cache
  keeps old runs consistent, which is another reason not to delete it. See
  [Pinning tool versions](#pinning-tool-versions) to close this gap.

### Pinning tool versions

A commit fixes the pipeline; it does not fix the tools. Two runs of the same
commit, months apart, can use different versions of medaka or cutadapt, because
conda resolves an unversioned spec to whatever is newest when the environment
is first built. That is a property of the machine and the date, not of the
code, and it is invisible in the results.

Pin to the versions you already have, which are the ones that produced the
results on disk:

```bash
cd ~/ONT-ITS-amplicon-sequencing
bin/pin_tool_versions.sh
```

It reads `.conda-envs/*/conda-meta/` and writes `conf/tool_versions.config`,
one `withName:` entry per process. Run the pipeline once first, so every
environment exists — the script names any tool it could not find and leaves it
unpinned. It also warns when a package resolved to different versions in
different environments, since a single pin then changes one of them.

Apply it by adding one flag to every run:

```bash
nextflow run . -c conf/tool_versions.config --input_dir ... --outdir ...
```

Each run's `pipeline_info/run_manifest.txt` records whether pins were in
effect, on a `tool versions` line, so a result folder says which of the two it
was rather than leaving you to guess.

The generated file is **gitignored on purpose**. It records one machine's
environments, and a tracked file that each checkout rewrites would make every
later `git pull` refuse to merge — the failure described under
[`git pull`: "Your local changes..."](#git-pull-your-local-changes-to-the-following-files-would-be-overwritten-by-merge).
Regenerate it after deliberately upgrading a tool.

---

## Troubleshooting

Messages you are likely to meet, and what each one means.

### `nextflow lint .` reports an error, or a run dies with `Unexpected input: ...`

The script does not compile, so nothing ran. Usually it means a pull landed
half-applied or not at all — check you are actually up to date:

```bash
git status --short      # anything listed blocks a pull (see below)
git log --oneline -1
nextflow lint .
```

### `git pull`: "Your local changes to the following files would be overwritten by merge"

A tracked file has been edited locally. `git pull` is all-or-nothing, so **no**
commits are applied — you silently stay on the old code, which then fails in
confusing ways. The usual culprit is editing
`assets/sample_config.example.toml` in place. Keep your settings under a name
of your own instead:

```bash
cp assets/sample_config.example.toml my_run.toml   # untracked, survives pulls
git restore assets/sample_config.example.toml
git pull origin <branch>
```

### Your `--sample_config` changes seem to do nothing

Check the flag is actually being passed — without it the file is never read and
every value silently comes from `nextflow.config`:

```bash
grep -n "sample_config" your_wrapper.sh
```

### `Run name ... has been already used`

Nextflow refuses to reuse a run name unless you also pass `-resume`. Either use
a new `-name`, add `-resume`, or clear the history (`rm -rf .nextflow
.nextflow.log*`), which frees the old names for a clean re-run.

### `Run name ... does not match pattern`

Nextflow run names must start with a letter: `20260910_ITS` is rejected,
`ITS_20260910` is fine.

### `Could not read the basecalling model from the reads in ...`

Neither recognised header convention was found. The message prints the first
header it saw — compare it against the two forms under
[How the medaka model is chosen](#how-the-medaka-model-is-chosen). Pass
`--medaka_model` explicitly to proceed.

### medaka: `not a recognised basecaller model`

Your reads name a basecaller model your installed medaka does not know —
typically one newer than that medaka release. Either update medaka or pass
`--medaka_model` with a model it does ship (`medaka tools list_models`).

### A sample's `06a_miniasm/<sample>.miniasm.fasta` is empty

Expected under ligation prep: that sample took the spoa route, its draft is in
`06b_spoa/<sample>.spoa.fasta`, and it continues through polishing normally.
Under rapid prep there is no spoa route, so its draft is a single read from
`06c_backbone/<sample>/` — check `<sample>.backbone.txt` before trusting the
consensus.

### cutadapt discards almost every read

Check `--library_prep`. On a rapid-prep run (`SQK-RAD*`, `SQK-RBK*`) left at the
default `ligation`, the reads are fragments that carry no primer, and
`--discard-untrimmed` drops them — see
[Library preparation](#library-preparation). Set `--library_prep rapid`
(or `prep = "rapid"` in your `.toml`).

If the prep is genuinely ligation, compare read counts per stage to see whether
the loss is length or primers:

```bash
seqkit stats -T 03_trim_adapters/<sample>/*.fastq.gz \
                04_length_filter/<sample>/*.fastq.gz \
                05_primer_trim/<sample>/*.fastq.gz
grep -E "Reads with adapter|discarded as untrimmed" 05_primer_trim/<sample>/*.cutadapt.log
```

A big drop at `04_length_filter` is fragmentation; a near-100% "discarded as
untrimmed" with reads surviving `04` points at primer sequences that do not
match what was amplified — check that `--sample_config` is actually being
passed and holds the right primers.

### ITSx finds only some regions, and the sequence matches nothing in a database

That combination is the signature of a **mosaic consensus**: real sequence in
places, assembled in an order that does not exist. ITSx locates the fragments
that genuinely resemble rRNA and not the rest, and BLAST finds nothing because
the sequence as a whole is not a real molecule.

Start here:

```bash
cat "$RES"/09_mapping/consensus_qc_flagged.txt
```

A sample listed with `low_pct_mapped` is the confirmation: its own reads do not
fit the sequence that was built from them.

Then, under rapid prep, check where its draft came from:

```bash
cat "$RES"/06c_backbone/<sample>/<sample>.backbone.txt
```

The `verdict` line answers it directly. `NO CANDIDATE PASSED` means no long read
in the sample is representative of the reads around it; a low `backbone covered`
percentage on an accepted backbone means the draft was partly chimeric and the
consensus inherited its structure. A sample whose draft came from `06a_miniasm/` instead, yet still
flags `low_pct_mapped`, points to a genuinely mixed sample — more than one
organism behind one barcode — rather than an assembly artefact.

Either way, treat a flagged sequence as unusable rather than as a poor-quality
result. These are not "ITS sequences with errors"; they are not ITS sequences.

### `DORADO_BASECALL terminated with an error exit status`

First read the task's own error. Nextflow prints the work directory in the
error block:

```bash
cat <work-dir>/.command.err      # dorado's message
cat <work-dir>/.command.sh       # the exact command that ran
```

The usual causes, in order:

- **dorado is not on the task's PATH.** A Nextflow task runs in a
  *non-interactive* shell, which does **not** read `~/.bashrc` — so a dorado
  added to PATH there works in your terminal and is invisible to the task. The
  process checks for this and says so explicitly. Fix it by passing the binary
  itself:
  ```bash
  --dorado_path /full/path/to/dorado-<version>-linux-x64/bin/dorado
  ```
- **No usable GPU.** Under WSL2 this needs working CUDA passthrough. Confirm
  dorado sees a device outside the pipeline first:
  ```bash
  /full/path/to/dorado basecaller --help
  ```
  `--dorado_device cpu` will run without a GPU, but a full run that way takes
  days rather than hours.
- **The model cannot be fetched.** `--dorado_model` names a model dorado
  downloads on first use, which needs network access and a writable model
  directory. Pre-fetch it to separate that from everything else:
  ```bash
  /full/path/to/dorado download --model dna_r10.4.1_e8.2_400bps_hac@v5.2.0
  ```

On a **successful** run, `00_basecall/dorado.log` records dorado's version and
its progress output. Nextflow publishes nothing from a failed task, so when
the process fails that log stays in the work directory — `.command.err` is
what to read.

### `DORADO_DEMUX ... missing output file 'demux_out/*barcode*.fastq'`

dorado exited successfully but wrote nothing matching that pattern. The process
now fails with an explanation instead, and
`01_demux/dorado_demux.log` lists what it actually wrote. The two usual causes:

- **The reads no longer carry barcodes.** `dorado basecaller` trims barcodes,
  adapters and primers **by default**, which leaves demux nothing to classify.
  Fixed in 1.3.0 by passing `--no-trim`; if you are on an earlier version, that
  is the cause. Confirm with `dorado basecaller --help | grep -i trim`.
- **`--barcode_kit` is not the kit that was used**, so nothing matches and every
  read lands in `unclassified`.

If the files it wrote are `.bam` rather than `.fastq`, `--emit-fastq` is not
doing what this module assumes — confirm against `dorado demux --help` for your
installed version.

A third cause applied before 1.3.1: dorado nests its output one directory below
`--output-dir`, and the output glob only looked at the top level, so the
per-barcode files existed but were never matched. If you are on an earlier
version, that is likely what you are seeing — the recursive listing in the
error message shows the files sitting in a subfolder.

Note this path only runs when the input is **not** already split per sample. A
MinKNOW run that already demultiplexed into per-barcode folders never reaches
it.

### A sample has no output at all

Under **ligation** prep it most likely lost every read at primer trimming,
which drops reads whose orientation cannot be established. Confirm in
`05_primer_trim/<sample>/<sample>.cutadapt.log` — look at the "discarded as
untrimmed" count. At or near 100% usually means the primer sequences in your
config do not match what was actually amplified.

Under **rapid** prep it was dropped at the consensus step instead: either fewer
than `--min_reads_for_assembly` reads survived filtering, or overlap assembly
produced no contig. There is no spoa fallback, by design. Both are warnings in
the console output, and both come down to depth — fragments have to overlap one
another to assemble.

Either way the pipeline warns and carries on rather than failing the run.

### `No space left on device`

Nextflow's work directory. See [Disk and re-running](#disk-and-re-running).

---

## Disk and re-running

| What | Where | Safe to delete |
|---|---|---|
| Task scratch + resume cache | `-work-dir` (defaults to `./work`) | **Yes** — this is the bulk of it |
| Run history + resume index | `.nextflow/`, `.nextflow.log*` in the launch directory | **Yes** — also frees used run names |
| Published results | `--outdir` | Yes, but they are the deliverable |
| Conda environments | `.conda-envs/` in the repo | **No** — rebuilding these is the slow first run |
| medaka models | `~/.medaka/` | No |

Published results are copies, not links (every `publishDir` uses
`mode: 'copy'`), so deleting the work directory never breaks them.

You do not need to delete anything to re-run from scratch — just omit
`-resume`. Deleting is for reclaiming disk. For a full clean slate:

```bash
rm -rf "$HOME/nf-work"/*          # or ./work
rm -rf .nextflow .nextflow.log*   # frees your run names for reuse
```

---

## Scope and known caveats

- **Out of scope by design:** chimera detection and taxonomic classification
  (e.g. against UNITE). The pipeline stops at per-sample, ITSx-partitioned FASTA.
- **`porechop` itself is unmaintained**; this pipeline uses the maintained
  `porechop_abi` fork.
- **Dorado flags are worth confirming once** against your installed version
  (`dorado basecaller --help`, `dorado demux --help`) — Dorado's CLI has moved
  between releases, and these two processes only run when the input is not
  already basecalled or not already split per sample, so they see far less use
  than the rest of the pipeline.
  - **Basecalling** runs `dorado basecaller <model> <reads> --no-trim
    --emit-fastq`. `--device` is passed only if `--dorado_device` is set, since
    Dorado already defaults to `cuda:all`.
  - **`--no-trim` is required, not a preference.** Dorado trims barcodes,
    adapters *and* primers by default — "If option is not chosen, trimming of
    all three is enabled". Since basecalling here is always followed by
    `dorado demux`, trimmed barcodes leave demux nothing to classify and no
    per-barcode file is written. Keeping the primers matters too: cutadapt
    needs them to orient reads under ligation prep. Adapters come off later in
    `porechop_abi`, and demux trims the barcodes itself.
  - **Demux** writes into a *nested* folder under `--output-dir` (its own help
    calls that directory "the root of the nested output folder structure"), so
    the output glob is recursive. The `barcodeNN` sample id is extracted from
    the filename by regex, which handles Dorado's `<kit>_barcodeNN.fastq`
    naming.
- **`modules/local/qcat_demux.nf` is kept as a fallback** for environments where
  Dorado cannot be installed (qcat is on Bioconda, needs no external binary).
  It is not exercised by any run, so treat it as untested.
  It is not wired into `main.nf`; swap it in place of `DORADO_DEMUX` if needed.
  Note qcat is deprecated upstream and does not know the newest kits.
- **Non-barcoded runs are not supported.** The pipeline assumes one barcode per
  sample. If a run was sequenced without a barcoding kit, the resolved input
  directory is flat, so the pipeline pools it and calls `dorado demux`, which
  produces no `barcodeNN` files and fails on its missing output. A single-sample
  path would need a flag to distinguish "not barcoded" from "not yet
  demultiplexed"; it isn't implemented.
- **A `fast`-basecalled run cannot be polished.** medaka does not ship models
  for `fast` basecalls and refuses them outright. Re-basecall with `hac` or
  `sup` — there is no workaround at the polishing step.
- **A sample can legitimately yield no output.** Zero reads surviving primer
  trimming drops the sample with a warning; `grep -i warning` in the Nextflow
  console output or `.command.err` to find these. Likewise, racon skips a round
  rather than failing when a low-coverage draft has nothing to polish against,
  so the unpolished draft reaches medaka — also logged as a warning.
