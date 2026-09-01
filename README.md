# ONT-ITS-amplicon-sequencing

Nextflow (DSL2) pipeline for Oxford Nanopore ITS amplicon sequencing: takes
pooled, non-demultiplexed fastq from a MinKNOW run and produces per-sample
ITS1 / 5.8S / ITS2 / full-ITS FASTA files.

Target amplicon: `V9G_ONT_F` / `LR5_ONT_R` primers (partial SSU – ITS1 –
5.8S – ITS2 – partial LSU, ~1000-2000 bp). Barcoding kit: `SQK-NBD114-24`.

## Pipeline

```
fastq_pass/
  -> already split into per-sample subfolders by MinKNOW? (any naming)
       yes -> concat each subfolder's chunks directly             [per sample]
       no  -> concat everything -> dorado demux (--kit-name ...)  [per barcode]
  -> NanoPlot (pre-filter QC)
  -> porechop_abi (adapter trim)
  -> chopper (length + quality filter, window around 1000-2000bp)
  -> depth check
       low depth  ----------------------------------\
       high depth -> downsample -> minimap2+miniasm   |
                         \_ (0 contigs) ---------------+--> downsample -> spoa
                         \_ (>=1 contig) --------------|
                                                        v
                                              draft consensus (1 per sample)
  -> racon x2 (minimap2 remap each round, on full filtered reads)
  -> medaka (model must match your basecaller, see below)
  -> cutadapt (linked primer trim, both orientations)
  -> ITSx -> ITS1.fasta / 5_8S.fasta / ITS2.fasta / full.fasta
  -> MultiQC (aggregate NanoPlot + cutadapt reports)
```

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

- `--input_dir` — directory of pooled, non-demultiplexed fastq/fastq.gz
  files. Can point directly at a `fastq_pass/` folder, or at any parent
  above it (e.g. the experiment folder MinKNOW created) — the pipeline
  searches recursively for a single `fastq_pass` directory and uses that,
  so you don't need to know the exact `<sample_id>/<run_id>/` nesting
  MinKNOW generates for a given run. Only `fastq_pass` reads are used
  (`fastq_fail` is intentionally ignored even if present nearby). Errors
  out if it finds more than one `fastq_pass` directory underneath, or none
  and no fastq files directly in `--input_dir` either — in either case,
  point `--input_dir` at the exact folder you mean.
- `--medaka_model` — must match the basecalling model used in MinKNOW.
  Find it in the run's `final_summary_*.txt` (basecalling model field), or
  list valid names with `medaka tools list_models`. Example:
  `r1041_e82_400bps_sup_v5.0.0`.

## Optional parameters (see `nextflow.config` for full list + defaults)

- `--sample_config` — a `.toml` file bundling the amplicon-specific settings
  below (contig length window, primers, amplicon region type, barcoding
  kit) in one place, instead of passing each as a separate CLI flag. See
  `assets/sample_config.example.toml`. Applied at the very start of the
  workflow: any key it includes overrides `nextflow.config`'s default for
  that setting, and takes priority even over the equivalent `--flag` if you
  also happen to pass both — so if you want a one-off CLI override to
  stick for a given run, leave that key out of the TOML file rather than
  passing both.
  ```bash
  nextflow run main.nf --sample_config my_amplicon.toml --input_dir ... --medaka_model ...
  ```
- `--region_type` — `ITS` (default, case-insensitive) runs ITSx as the
  final step, extracting ITS1/5.8S/ITS2/full into `08_itsx/`. Any other
  value (e.g. `other`, `16S`, `COI`) skips ITSx entirely — the
  primer-trimmed, medaka-polished consensus in `07_primer_trim/` (its fasta
  header already carries the sample id and run name, set in
  `medaka_polish.nf`) becomes the final per-sample output instead.
- `--samplesheet` — CSV with header `barcode,sample_id` to rename a
  barcode/subfolder id to a real sample name. The `barcode` column must
  match exactly whatever id the pipeline actually used for that sample —
  the subfolder's own name if `fastq_pass` was already split per-sample, or
  the `barcodeNN`-style id Dorado assigns if it had to run demux itself.
  Check `results/<stage>/` output folder names, or the pipeline's log, if
  unsure what a given sample's id came out as. Unlisted ids keep their
  original name.
  ```csv
  barcode,sample_id
  barcode01,SampleA
  barcode02,SampleB
  ```
- `--amplicon_min` / `--amplicon_max` — expected amplicon size (default
  1000/2000, matching the V9G/LR5 primers).
- `--min_reads_for_assembly` — read count below which a sample skips
  miniasm and goes straight to spoa (default 20).
- `--downsample_reads` — cap on reads fed into assembly/consensus per
  sample (default 300).
- `--itsx_taxon` — ITSx `-t` profile (default `fungi`).

Racon polishing is fixed at 2 rounds (not configurable) — Nextflow's
strict syntax forbids calling a process from inside a Groovy loop/closure,
so the rounds are unrolled as explicit calls in `main.nf` rather than
looped over a parameter.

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
pipeline stage; final ITS FASTAs are under `results/08_itsx/<sample>/`.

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
