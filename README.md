# ONT-ITS-amplicon-sequencing

Nextflow (DSL2) pipeline for Oxford Nanopore amplicon sequencing: takes
pooled, non-demultiplexed fastq from a MinKNOW run and produces, per
sample, either individual SSU/ITS1/5.8S/ITS2/LSU FASTA files plus two
combined ones -- fullITS (ITS1-5.8S-ITS2) and SSU-LSU (the whole amplicon)
-- (default), or a single primer-trimmed consensus FASTA for other
amplicon regions.

Built and tested around `V9G_ONT_F` / `LR5_ONT_R` primers (partial SSU –
ITS1 – 5.8S – ITS2 – partial LSU, ~1000-2000 bp) with the `SQK-NBD114-24`
barcoding kit — but these, the contig length window, and whether ITSx runs
at all are just the shipped defaults, not fixed to this amplicon. All of
it is configurable per run via `--sample_config` (see below) or individual
CLI flags.

## Pipeline

```
--input_dir
  -> basecalled fastq already present?
       no  -> dorado basecaller (pod5/fast5) -> pooled fastq
       yes -> use it as-is (never re-basecalled)
  -> already split into per-sample subfolders by MinKNOW? (any naming)
       yes -> concat each subfolder's chunks directly             [per sample]
       no  -> concat everything -> dorado demux (--kit-name ...)  [per barcode]
  -> NanoPlot (pre-filter QC)
  -> porechop_abi (adapter trim)
  -> chopper (length + quality filter, window around 1000-2000bp)
  -> cutadapt (primer trim + ORIENT READS, --revcomp)   <- must precede consensus
  -> depth check
       low depth  ----------------------------------\
       high depth -> downsample -> minimap2+miniasm   |
                         \_ (0 contigs) ---------------+--> downsample -> spoa
                         \_ (>=1 contig) --------------|
                                                        v
                                              draft consensus (1 per sample)
  -> racon x2 (minimap2 remap each round, on full trimmed reads)
  -> medaka (model must match your basecaller, see below)
  -> ITSx -> SSU / ITS1 / 5.8S / ITS2 / LSU (individually) + fullITS (ITS1-5.8S-ITS2) + SSU-LSU (whole amplicon)
  -> MultiQC (aggregate NanoPlot + cutadapt reports)
```

**Basecalling:** only runs when `--input_dir` contains raw signal
(`.pod5`, or legacy `.fast5`) and **no** basecalled fastq anywhere under it.
A MinKNOW run that wrote both `pod5/` and `fastq_pass/` uses the existing
fastq and is never re-basecalled. Be aware this step is GPU work in
practice — a `sup`-model basecall on CPU takes days, not hours, so under
WSL2 you need working CUDA passthrough before pointing the pipeline at
pod5. `--dorado_model` must also correspond to `--medaka_model`, or
polishing degrades the consensus silently.

**Why primer trimming comes before consensus building:** nanopore reads come
off the flow cell in both orientations (~50/50), and `spoa`'s partial order
alignment assumes a single orientation — feeding it a mixed-strand pileup
produces a chimeric consensus, in practice *longer than any input read* and
with unrecognizable ends. `cutadapt --revcomp` writes every read out in
canonical forward-primer-first orientation, which is what makes the
consensus step work at all; removing the primers while they're still intact
on the reads is the secondary benefit. Reads where neither primer is found
are discarded, since their orientation can't be established.

Samples with too few reads to build a reliable miniasm overlap graph, and
samples where miniasm still produces zero contigs, automatically fall back
to a direct `spoa` partial-order-alignment consensus.

**Demux detection:** the pipeline checks whether `fastq_pass` already
contains subfolders that directly hold fastq(.gz) files (MinKNOW does this
automatically when a barcoding kit is set for the run, even if you never
ran a separate demux step afterward) — if so, it concatenates each
subfolder's chunks directly, using the subfolder's own name as the
sample/barcode id. No naming convention is assumed for these subfolders
(they don't need to be called `barcodeNN` or follow any pattern) and no
fixed count is assumed for how many there are or how many chunks each
holds — the only folder name treated specially is a literal `unclassified`
(case-insensitive), which is always excluded. Only falls back to pooling
everything and running `dorado demux` if `fastq_pass` is flat (no
subfolders at all).

## Requirements

- Nextflow >= 23.10
- Conda/Mamba (Miniforge recommended) with the `bioconda` + `conda-forge`
  channels configured — Nextflow creates one conda env per process
  automatically via each module's `conda` directive, no manual env setup
  needed.
- `ITSx` requires HMMER, which bioconda pulls in automatically as a
  dependency.
- **Dorado**, installed separately — it is not on Bioconda. Download a
  release from https://github.com/nanoporetech/dorado/releases, unpack it,
  and either put its `bin/` on `PATH` or set `--dorado_path
  /path/to/dorado`. The `DORADO_DEMUX` process calls it directly (no conda
  env). A CPU-only build is enough for demultiplexing (no GPU needed for
  this step).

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

Keep this repo and Nextflow's `work/` directory on the Linux filesystem
(e.g. `~/projects/...`), not under `/mnt/c/...` — cross-filesystem I/O
through the WSL 9p bridge is much slower and Nextflow does a lot of small
file I/O.

## Required parameters

- `--input_dir` — the run directory. Can point directly at a `fastq_pass/`
  folder, or at any parent above it (e.g. the experiment folder MinKNOW
  created) — the pipeline searches recursively for a single `fastq_pass`
  directory and uses that, so you don't need to know the exact
  `<sample_id>/<run_id>/` nesting MinKNOW generates for a given run. Only
  `fastq_pass` reads are used (`fastq_fail` is intentionally ignored even if
  present nearby). Errors out if it finds more than one `fastq_pass`
  directory underneath — point `--input_dir` at the exact folder you mean.
  If there's no basecalled fastq anywhere under it, the pipeline looks for
  raw signal (`.pod5`/`.fast5`) instead and basecalls it with Dorado first;
  see the basecalling note above.
- `--medaka_model` — must match the basecalling model: whatever MinKNOW used
  (find it in the run's `final_summary_*.txt`, basecalling model field), or
  `--dorado_model` if the pipeline did the basecalling. List valid names
  with `medaka tools list_models`. Example: `r1041_e82_400bps_sup_v5.0.0`.

## Configuration file (`--sample_config`)

The settings that actually change per amplicon/project — contig length
window, primers, amplicon region type, barcoding kit — can be bundled into
one `.toml` file instead of passing each as a separate CLI flag. A template
matching this pipeline's current working setup lives at
`assets/sample_config.example.toml`:

```toml
[amplicon]
length_min = 1000
length_max = 2000
region_type = "ITS"

[primers]
fwd_name = "V9G_ONT_F"
fwd_seq  = "TTAAGTCCCTGCCCTTTGTA"
rev_name = "LR5_ONT_R"
rev_seq  = "TCCTGAGGGAAACTTCG"

[barcoding]
kit = "SQK-NBD114-24"
```

Copy it, rename it per project (e.g. `my_16S_run.toml`), edit the values,
and pass it in:
```bash
nextflow run main.nf --sample_config my_16S_run.toml --input_dir ... --medaka_model ...
```

How it works:
- Every key is optional — anything left out keeps `nextflow.config`'s
  default (see the parameter table below).
- `[section]` headers (`[amplicon]`, `[primers]`, `[barcoding]`) are for
  readability only; the parser is a small hand-rolled one built for this
  exact flat schema (double-quoted strings, bare integers, `#` comments),
  not a general-purpose TOML implementation — it won't handle nested
  tables, arrays, or multi-line strings.
- Applied at the very start of the workflow, so a key in the file
  overrides `nextflow.config`'s default **and** takes priority over the
  equivalent `--flag` if you happen to pass both — leave a key out of the
  file if you want a one-off CLI override to stick for that run instead.
- TOML key → pipeline parameter mapping:

  | TOML key                | Pipeline parameter    |
  |--------------------------|------------------------|
  | `length_min`              | `--amplicon_min`        |
  | `length_max`              | `--amplicon_max`        |
  | `region_type`              | `--region_type`          |
  | `fwd_name`                | `--primer_fwd_name`      |
  | `fwd_seq`                  | `--primer_fwd_seq`        |
  | `rev_name`                | `--primer_rev_name`      |
  | `rev_seq`                  | `--primer_rev_seq`        |
  | `kit`                      | `--barcode_kit`           |

## Parameters (see `nextflow.config` for the source of truth)

| Parameter | Default | Set via TOML? | Description |
|---|---|---|---|
| `--input_dir` | *(required)* | no | See "Required parameters" above. |
| `--medaka_model` | *(required)* | no | See "Required parameters" above. |
| `--outdir` | `results` | no | Where published outputs land. |
| `--sample_config` | `null` | — | Path to a `.toml` file, see above. |
| `--region_type` | `ITS` | yes (`region_type`) | `ITS` runs ITSx as the final step; anything else skips it and uses the medaka-polished consensus in `07_medaka/` as the final output. |
| `--samplesheet` | `null` | no | CSV (`barcode,sample_id` header) renaming a barcode/subfolder id to a real sample name; see example below. |
| `--barcode_kit` | `SQK-NBD114-24` | yes (`kit`) | Full ONT kit name passed to `dorado demux --kit-name`, used only when `fastq_pass` isn't already split per-sample. |
| `--dorado_path` | `dorado` | no | Path to the Dorado binary if not on `PATH`. |
| `--dorado_model` | `sup` | no | Basecalling model — dorado shorthand (`fast`/`hac`/`sup`) or a full model name. Only used when basecalling actually runs. Must correspond to `--medaka_model`. |
| `--dorado_device` | `auto` | no | Basecalling device, e.g. `cuda:all` to pin a GPU or `cpu`. CPU basecalling of a full run takes days. |
| `--primer_fwd_name` | `V9G_ONT_F` | yes (`fwd_name`) | Label only, doesn't affect trimming. |
| `--primer_fwd_seq` | `TTAAGTCCCTGCCCTTTGTA` | yes (`fwd_seq`) | Forward primer sequence, 5'→3'. |
| `--primer_rev_name` | `LR5_ONT_R` | yes (`rev_name`) | Label only, doesn't affect trimming. |
| `--primer_rev_seq` | `TCCTGAGGGAAACTTCG` | yes (`rev_seq`) | Reverse primer sequence, 5'→3' (its reverse-complement is what's searched for at the 3' end). |
| `--cutadapt_max_error_rate` | `0.15` | no | Max error rate cutadapt tolerates when matching a primer. |
| `--primer_min_overlap` | `10` | no | Minimum bp of a primer that must match a read for it to count. Reads where neither primer matches are discarded (orientation can't be established). |
| `--amplicon_min` / `--amplicon_max` | `1000` / `2000` | yes (`length_min`/`length_max`) | Expected amplicon size window, used by chopper for length filtering. |
| `--length_pad` | `100` | no | bp added on each side of the amplicon window before filtering, to tolerate residual adapter/barcode ahead of primer trim. |
| `--min_quality` | `10` | no | Minimum mean read quality (chopper `-q`). |
| `--min_reads_for_assembly` | `20` | no | Below this read count, a sample skips miniasm and goes straight to spoa. |
| `--downsample_reads` | `300` | no | Cap on reads fed into assembly/consensus per sample. |
| `--itsx_taxon` | `fungi` | no | ITSx `-t` profile; only relevant when `--region_type` is `ITS`. |
| `--threads` | `4` | no | CPUs per process (also the `process.cpus` default in `nextflow.config`). |

Racon polishing is fixed at 2 rounds (not configurable) — Nextflow's
strict syntax forbids calling a process from inside a Groovy loop/closure,
so the rounds are unrolled as explicit calls in `main.nf` rather than
looped over a parameter.

`--samplesheet` example — the `barcode` column must match exactly whatever
id the pipeline actually used for that sample (the subfolder's own name if
`fastq_pass` was already split per-sample, or the `barcodeNN`-style id
Dorado assigns if it had to run demux itself; check `results/<stage>/`
output folder names if unsure). Unlisted ids keep their original name.
```csv
barcode,sample_id
barcode01,SampleA
barcode02,SampleB
```

## Running

```bash
nextflow run main.nf \
  --input_dir /path/to/experiment_or_fastq_pass_dir \
  --outdir /path/to/results \
  --medaka_model r1041_e82_400bps_sup_v5.0.0 \
  --samplesheet samplesheet.csv \
  -work-dir /path/to/local/scratch \
  -resume
```

`--input_dir` can be the exact `fastq_pass/` folder, or any parent above it
(e.g. the experiment folder MinKNOW created) — see "Required parameters"
below. A WSL2-specific example, matching the local/shared-drive layout
discussed while setting this pipeline up: raw data on a Windows drive,
Nextflow's scratch `work/` dir kept on local Linux disk for speed, results
published to a shared drive:

```bash
RUN_ID=20260713_ITS_run1
nextflow run main.nf \
  --input_dir "/mnt/d/nanopore_raw_data/ampliconrun20260713" \
  --outdir    "/media/share/pipeline_runs/ONT-ITS-amplicon/${RUN_ID}/results" \
  -work-dir   "$HOME/nf-work/${RUN_ID}" \
  --medaka_model r1041_e82_400bps_sup_v5.0.0 \
  -resume
```

Results land in `results/` (override with `--outdir`), organized by
pipeline stage. Final output location depends on `--region_type`: with the
default `ITS`, individual SSU/ITS1/5.8S/ITS2/LSU FASTAs plus the combined
fullITS and SSU-LSU FASTAs are under `results/08_itsx/<sample>/`; for any
other region type, `08_itsx/` is skipped and the medaka-polished consensus
under `results/07_medaka/<sample>/` is the final output instead (it is
already primer-free and correctly oriented, since both happen at the read
level in `05_primer_trim/`).

## Notes / things to verify before trusting results on real data

- Demux uses `dorado demux`, which needs Dorado installed and reachable
  (`--dorado_path`, default assumes `dorado` is on `PATH`). Run `dorado
  demux --help` once to confirm the flags used in
  `modules/local/dorado_demux.nf` match your installed version, and check
  the actual barcode output filenames it produces — the pipeline extracts
  the `barcodeNN` id from the filename via regex, which should be robust to
  Dorado's usual `<kit_name>_barcodeNN.fastq` naming, but verify against a
  real run. A `modules/local/qcat_demux.nf` module is also kept in the repo
  as a Bioconda-only fallback (no external binary needed) if Dorado isn't
  available — swap it back into `main.nf` in place of `DORADO_DEMUX` if so.
- `porechop` itself is unmaintained; this pipeline uses `porechop_abi`.
- Chimera detection and taxonomic classification (e.g. against UNITE) are
  intentionally out of scope for this pipeline — it stops at trimmed,
  ITSx-partitioned FASTA per sample.
