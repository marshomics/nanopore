# Nanopore assembly + annotation pipeline

End-to-end SGE pipeline that takes raw POD5 files and a sample sheet, runs
basecalling → demux → QC → Autocycler 8-assembler consensus → Bakta →
read-mapping → unmapped-read meta-assembly (Flye --meta) → MetaBAT2
binning → CheckM2 → GTDB-Tk, and produces an HTML report with
publication-ready plots and per-sample summary tables.

## Files

- `generate_pipeline.py` — emits all SGE submit scripts for a given run
- `pipeline_config.yaml` — paths, models, conda envs, SGE resources, filter thresholds
- `samplesheet_template.tsv` — fill in one row per barcode
- `build_type_strain_db.py` — run on an internet-connected machine to fetch
  RefSeq type-strain proteomes for `--proteins` (see "Type-strain proteomes")

## One-shot install (all environments)

Every stage runs inside a conda env named in `pipeline_config.yaml`. The
block below creates them all with mamba. You can run it on a fresh
cluster account in one go; each `mamba create` is independent and idempotent
in the sense that re-running with `--yes` upgrades in place. Adjust channel
priority or pin versions to match what your cluster admins want.

```bash
# Pick a location for non-conda software (dorado binary, MIJAMP clone, dbs)
SOFTWARE_DIR=/ebio/abt3_scratch/$USER/software
DB_DIR=/ebio/abt3_scratch/$USER/dbs
mkdir -p "$SOFTWARE_DIR" "$DB_DIR"

# --- Channels ---
# (use --override-channels in calls below to keep the env clean)
CHANNELS="-c bioconda -c conda-forge"

# === 1. nanopore — dorado (external), chopper, flye ===
# Dorado is distributed as a Linux binary by ONT, not on conda.
# Pick the version that matches the basecall model you're using.
DORADO_VER=1.3.1
cd "$SOFTWARE_DIR"
wget "https://cdn.oxfordnanoportal.com/software/analysis/dorado-${DORADO_VER}-linux-x64.tar.gz"
tar -xzf "dorado-${DORADO_VER}-linux-x64.tar.gz"
rm "dorado-${DORADO_VER}-linux-x64.tar.gz"
# dorado now lives at $SOFTWARE_DIR/dorado-${DORADO_VER}-linux-x64/bin/dorado
# Update `dorado_binary:` in pipeline_config.yaml to match.

mamba create -n nanopore $CHANNELS --yes \
    chopper flye minimap2 samtools

# === 2. autocycler — autocycler + 8 assemblers ===
mamba create -n autocycler $CHANNELS --yes \
    autocycler canu flye metamdbg miniasm necat nextdenovo plassembler raven

# === 3. prokka — Bakta annotation ===
# Env name is 'prokka' for back-compat; the actual tool installed is Bakta.
mamba create -n prokka $CHANNELS --yes \
    bakta

# Bakta database (~50 GB; pick `light` to save disk if you don't need all dbs)
mamba run -n prokka bakta_db download \
    --output "$DB_DIR/bakta" --type full
# Update `bakta_db:` in pipeline_config.yaml to:
#   $DB_DIR/bakta/db

# === 4. gtdbtk3 — GTDB-Tk classification ===
mamba create -n gtdbtk3 $CHANNELS --yes \
    gtdbtk
# GTDB-Tk database (~110 GB, R220 release as of this writing).
# The env's `download-db.sh` helper handles it; or set GTDBTK_DATA_PATH manually.
mamba run -n gtdbtk3 download-db.sh "$DB_DIR/gtdbtk"
# Either set GTDBTK_DATA_PATH in the conda env activation, or put the path
# into pipeline_config.yaml under `gtdbtk_data_path:`.

# === 5. mmseqs — minimap2, samtools, metabat2, plotting stack ===
# Everything for s13_map_reads, s15_bin, s17_checkm2 input prep, and s20_report.
mamba create -n mmseqs $CHANNELS --yes \
    minimap2 samtools metabat2 \
    pandas matplotlib numpy

# === 6. checkm2 — genome quality assessment ===
mamba create -n checkm2 $CHANNELS --yes \
    checkm2
# CheckM2 diamond db (~3 GB)
mamba run -n checkm2 checkm2 database \
    --download --path "$DB_DIR/checkm2"
# Set `checkm2_db:` in pipeline_config.yaml to:
#   $DB_DIR/checkm2/CheckM2_database/uniref100.KO.1.dmnd

# === 7. mijamp — methylation analysis (optional) ===
mamba create -n mijamp $CHANNELS --yes \
    pandas meme ont-modkit minimap2 samtools biopython xmltodict
git clone https://code.ornl.gov/alexander-public/mijamp.git "$SOFTWARE_DIR/mijamp"
chmod +x "$SOFTWARE_DIR/mijamp/scripts/preprocess"
# Set `mijamp_dir:` in pipeline_config.yaml to:
#   $SOFTWARE_DIR/mijamp

# === Verify everything is callable ===
for env in nanopore autocycler prokka gtdbtk3 mmseqs checkm2 mijamp; do
    if mamba env list | grep -q "^$env "; then
        echo "[OK]  env $env exists"
    else
        echo "[ERR] env $env not created"
    fi
done
```

Notes / caveats:

- Dorado is a vendor binary; the URL above is for x86_64 Linux. For ARM
  or macOS, grab the right archive from <https://github.com/nanoporetech/dorado>.
- The basecall models referenced in `pipeline_config.yaml` (`dna_r10.4.1_*`)
  must also be downloaded — use `dorado download` after extracting:
  `<dorado_bin> download --model dna_r10.4.1_e8.2_400bps_sup@v5.2.0`.
  The pipeline's `basecall_model` and `mod_models` paths must point to
  wherever you put them.
- `nextdenovo`, `plassembler`, and `metamdbg` are occasionally flaky on
  bioconda — if `mamba create` fails for the `autocycler` env, install the
  difficult tool into its own env or use the upstream install instructions.
- The default `gtdbtk` db is huge. If your `/scratch` quota is tight, use
  the lite db (`download-db.sh --lite`) at the cost of less-precise species
  assignments.
- `mmseqs` is the env name we use, but it's a misnomer — we install
  minimap2 + samtools + metabat2 + plotting libs in it, not mmseqs2 itself.
  Rename in `pipeline_config.yaml` if that bugs you.

## Sample sheet

TSV with these columns (header required, order doesn't matter):

**Required:**

| column              | meaning                                              |
|---------------------|------------------------------------------------------|
| `barcode`           | dorado demux barcode tag, e.g. `barcode01`           |
| `sample`            | output prefix; must be unique                        |
| `genome_length`     | expected genome size in bp (integer; commas allowed) |
| `genus`             | Bakta `--genus`                                      |
| `species`           | Bakta `--species`                                    |
| `strain`            | Bakta `--strain` (also used as `--prefix`)           |

**Optional** (any of these may be absent from the header, or left blank per row):

| column              | meaning                                                            |
|---------------------|--------------------------------------------------------------------|
| `kingdom`           | not used by Bakta; kept for back-compat with old samplesheets       |
| `reference_proteins`| your own `--proteins` reference — see below                        |
| `gram`              | `pos` / `neg` / `unknown` — maps to Bakta `--gram +/-/?`           |
| `plasmid`           | plasmid name — emits `--plasmid <name>` when present               |

### Supplying your own `--proteins` reference

Put an absolute path in `reference_proteins` and it is passed straight to
whichever annotator runs for that sample:

- **Amino-acid FASTA (`.faa`) and GenBank (`.gbk`, `.gbff`, `.gb`) both
  work**, for both Bakta and Prokka — the same column covers bacterial and
  archaeal samples, so you do not need to know in advance which tool will be
  chosen.
- **Plain FASTA headers are fine; the pipeline reformats them if needed.**
  Bakta requires headers shaped `>SeqID gene~~~product~~~dbxrefs` (a space
  after the ID, then three `~~~`-separated fields) and silently discards
  every record that isn't (`skipped incorrectly formatted user proteins: N,
  imported: 0`, followed by a diamond crash). A normal RefSeq header such as
  `>WP_000123456.1 chorismate mutase [Escherichia coli]` therefore has to be
  rewritten. The annotation stage detects this and writes a converted copy to
  `<output>/bakta/proteins_prepared/`, which is cached and reused. Anything
  already in Bakta's format is used as-is, and Prokka gets the file as-is
  because it tolerates plain FASTA.
- **GenBank is converted for Bakta and passed straight to Prokka.** Bakta 1.12
  reads `--proteins` as FASTA first and exits if that fails, and Biopython
  ≥ 1.87 fails on any GenBank file, so a GenBank reference handed directly to
  Bakta dies with `User proteins file Fasta format not valid!` (the stage then
  re-annotates without `--proteins` and logs a `WARN`). For Bakta the
  annotation stage therefore extracts the CDS translations into
  `<output>/bakta/proteins_prepared/<name>.<hash>.bakta.faa`, following the
  same rules as Bakta's own GenBank reader: `/pseudo` and `/pseudogene` CDSs
  are skipped, `/locus_tag`, `/product` and `/translation` are required, and
  `/db_xref` plus `/EC_number` become dbxrefs. The copy is cached per source
  file (path, size and modification time). Prokka converts GenBank itself.
  EMBL files are still passed through unchanged.
- It **overrides** the GTDB-derived RefSeq type-strain proteome. Leave the
  cell blank to let the pipeline pick the type strain automatically.
- The path is on the **cluster**, and is checked at run time. If the file is
  missing the stage logs a warning and annotates without `--proteins` rather
  than failing.

This column is keyed by sample, so it only covers the Autocycler
consensuses. MetaBAT2 bins do not exist until the pipeline has run, so they
always take the automatic type-strain lookup.

## Running

```bash
# 1. Edit pipeline_config.yaml — confirm dorado path, model, kit, conda
#    env names, prokka_db_dir, email.

# 2. Fill out a samplesheet (copy samplesheet_template.tsv and edit).

# 3. Generate submit scripts.
python3 generate_pipeline.py \
    --pod5-dir /ebio/abt3_scratch/jmarsh/nanopore/<run_id>/pod5 \
    --samplesheet /path/to/samplesheet.tsv \
    --output-dir /ebio/abt3_scratch/jmarsh/nanopore/<run_name> \
    --config pipeline_config.yaml

# 4. Submit. Every stage holds on the previous via -hold_jid.
bash <output-dir>/submit_all.sh

# 5. Watch progress.
tail -f <output-dir>/pipeline.log
```

## Pipeline log

Every stage writes `START / OK / SKIP / WARN / FAIL / DONE` events to a
single file at `<output-dir>/pipeline.log`. Each line has an ISO-8601 UTC
timestamp, a level, the stage name, and a message. Example:

```
2026-05-11T08:14:02Z [START] s05_subsample
2026-05-11T08:14:02Z [SKIP] s05_subsample G0224_i1 (4 subsamples already exist)
2026-05-11T08:14:55Z [OK]   s05_subsample V123_i2 subsampled (genome_size=1800000)
2026-05-11T08:15:30Z [WARN] s05_subsample Mmobile: subsample rc=1
2026-05-11T08:15:30Z [DONE] s05_subsample stage finished with 1 per-sample failures
```

Per-sample failures don't abort the stage — they're logged as `WARN` and
the stage exits 0 so downstream stages can still run on the samples that
succeeded. Stage-level crashes (the script itself dying) get an `[ERROR]`
trap-fired `FAIL` event.

At the end, each stage also greps its SGE stdout log for definitive error
markers (`ERROR:`, `Error:`, `FATAL:`, `FAIL:`, `panic:`, segfaults, `Killed`,
minus known benign assembler chatter) and emits the first 20 hits as `[SCAN]`
events, so unusual lines in tool output bubble up to `pipeline.log`
automatically. SGE appends every run of a stage to the same
`stdout/<stage>.log`, so only the lines written by the current run are
scanned; the line number in each `[SCAN]` event refers to the whole file.

`bash <output-dir>/pipeline_status.sh` reports the latest attempt of each
stage (its events from its last `[START]` onwards): stages started but not
yet `DONE` (still running, failed, or killed by SGE), stages whose `DONE`
reports per-sample failures, stage-level `FAIL`s, and per-level event
counts. Events from earlier attempts stay in `pipeline.log` as history but
are not reported again once the stage has been re-run. At the end of each
run `s20_report` writes the same summary to `<output-dir>/pipeline_summary.txt`.
Logs written by earlier versions of the pipeline contain `pipeline summary`
blocks (copies of past `START`/`DONE`/`FAIL` events that `s20_report`
appended to `pipeline.log`); `pipeline_status.sh` ignores them.

## Resume

Every stage checks for existing outputs and skips work that's already
done. Re-running `bash submit_all.sh` after a partial failure picks up
where the previous run stopped.

What each stage looks at to decide whether to skip:

| stage             | skip condition                                                                  |
|-------------------|---------------------------------------------------------------------------------|
| `s01_basecall`    | `basecalls.bam` exists and is non-empty                                         |
| `s02_demux`       | any `*.fastq` / `*.fastq.gz` in `fastq_raw/`                                    |
| `s03_rename`      | `fastq/<sample>.fastq` exists                                                   |
| `s04_filter`      | `fastq_filtered/<sample>.fastq` exists                                          |
| `s05_subsample`   | `autocycler/<sample>/sample_04.fastq` exists (all four subsamples present)      |
| `s06_assemble_*`  | `autocycler/assemblies/<sample>_<asm>_<sub>.fasta` exists per command           |
| `s07_organize`    | `assemblies_fasta/<sample>/<file>.fasta` exists per file                        |
| `s08_compress`    | `autocycler/<sample>/input_assemblies.fasta` exists                             |
| `s09_cluster`     | `autocycler/<sample>/clustering/` exists                                        |
| `s10_trim_resolve`| `cluster_*/5_final.gfa` exists (resolve); trimmed marker (trim)                 |
| `s11_combine`     | `autocycler/<sample>/consensus_assembly.fasta` exists                           |
| `s12_collect`     | `consensus/<sample>.fasta` exists                                               |
| `s13_map_reads`   | `mapping/<sample>/flagstat.txt` + `unmapped.fastq` exist                        |
| `s14_meta_assemble` | `meta_flye/<sample>/assembly.fasta` OR `.skipped_low_reads` sentinel          |
| `s15_bin`         | `bins/<sample>/.binning_done` sentinel                                          |
| `s16_classify`    | any `gtdbtk/output/gtdbtk.*.summary.tsv` exists (consensuses + bins)            |
| `s17_checkm2`     | `checkm2/output/quality_report.tsv` exists                                      |
| `s18_annotate`    | `bakta/<id>/<id>.gff3` (Bakta) or `.gff` (Prokka), per genome                   |
| `s19_aggregate`   | `reports/metrics.tsv` always regenerated (cheap; no skip guard)                 |
| `s20_report`      | `reports/report.html` regenerated each run                                      |
| `s02b_demux_bam`  | any `bams/*.bam` exists                                                         |
| `s21_mijamp`      | `mijamp/<sample>/` exists and non-empty                                         |

To **force** re-run for one sample, delete its output for the stage you
want to redo. For example, to retry compress + everything downstream for
`Mmobile`:

```bash
rm -rf <output-dir>/autocycler/Mmobile/input_assemblies.fasta \
       <output-dir>/autocycler/Mmobile/clustering \
       <output-dir>/autocycler/Mmobile/consensus_assembly.fasta \
       <output-dir>/consensus/Mmobile.fasta \
       <output-dir>/prokka/Mmobile
bash <output-dir>/submit_all.sh
```

The `qsub` calls for stages whose samples are all already done will run
through quickly and just log `SKIP` events.

## Tuning the contig filter (compress threshold)

`autocycler compress` rejects an input set where the mean contigs per
assembly exceeds 25. Fragmented inputs from miniasm / raven / canu on
noisy reads routinely break this. `s07_organize` filters every assembly
to drop contigs shorter than `min_contig_length` (default 1000 bp) before
compress sees them.

If you still hit the error, two knobs in `pipeline_config.yaml`:

- `min_contig_length` — raise this (e.g. 5000 or 10000). Removes more
  short fragments. Risk: small plasmids get dropped.
- `max_contigs` — raise above 25. The flag is only emitted when changed
  from 25 (autocycler's default), so older versions of autocycler that
  don't accept the flag still work at the default.

After changing either, regenerate and resubmit. Already-organized
samples will reorganize against the new threshold because the python
filter respects the existing output and only rewrites missing files —
to apply a stricter threshold to already-filtered samples, delete the
`assemblies_fasta/` subdir for those samples first.

## Output layout

```
<output-dir>/
├── pipeline.log                   # unified event log
├── pipeline_summary.txt           # s20_report — latest attempt of each stage
├── basecalled/basecalls.bam       # s01_basecall
├── fastq_raw/                     # s02_demux
├── bams/                          # s02b_demux_bam — per-barcode BAMs (keep MM/ML tags)
├── fastq/<sample>.fastq           # s03_rename
├── fastq_filtered/<sample>.fastq  # s04_filter
├── autocycler/<sample>/           # s05_subsample, s08_compress, s09_cluster
├── autocycler/assemblies/         # s06_assemble (flat)
├── autocycler/assemblies_fasta/   # s07_organize (per-sample, length-filtered)
├── autocycler/cluster/<sample>/   # s09_cluster (symlink)
├── consensus/<sample>.fasta       # s12_collect
├── mapping/<sample>/              # s13_map_reads — mapped.bam, flagstat.txt, unmapped.fastq
├── meta_flye/<sample>/            # s14_meta_assemble — Flye --meta assembly.fasta
├── bins/<sample>/                 # s15_bin — <sample>_bin.N.fa MetaBAT2 outputs
├── gtdbtk/                        # s16_classify
│   ├── batchfile.tsv              # consensuses + bins
│   └── output/                    # gtdbtk.bac120.summary.tsv, ar53, classify/, etc.
├── checkm2/output/                # s17_checkm2 — quality_report.tsv
├── bakta/                         # s18_annotate
│   ├── <genome_id>/               # Bakta (Bacteria) or Prokka (Archaea) output
│   ├── annotation_plan.tsv        # annotator and --proteins chosen per genome
│   └── proteins_prepared/         # --proteins references converted for Bakta (cached)
├── reports/
│   ├── metrics.tsv                # s19_aggregate — long-format per-assembly metrics
│   ├── plots/*.png                # s20_report — publication-ready figures
│   └── report.html                # s20_report — final HTML report
├── mijamp/<sample>/               # s21_mijamp — MIJAMP preprocessing (mapped.bam, data.bed)
├── submit_scripts/                # generated SGE scripts
├── stdout/                        # SGE per-stage stdout
├── submit_all.sh
└── pipeline_status.sh             # status of the latest attempt of each stage
```

## Stage order and hold dependencies

```
s01_basecall (GPU)
  └─ s02_demux (GPU)
      └─ s03_rename
          └─ s04_filter (chopper)
              └─ s05_subsample
                  └─ s06_assemble_batch_001..NNN  (parallel)
                      └─ s07_organize  (with contig filter)
                          └─ s08_compress
                              └─ s09_cluster
                                  └─ s10_trim_resolve
                                      └─ s11_combine
                                          └─ s12_collect
                                              └─ s13_map_reads (minimap2 → consensus)
                                          # (s02b_demux_bam runs in parallel off s01, feeds s21_mijamp)
                                              └─ s14_meta_assemble (Flye --meta on unmapped)
                                                  └─ s15_bin (MetaBAT2)
                                                      ├─ s16_classify (GTDB-Tk, consensuses + bins)
                                                      │      └─ s18_annotate (Bakta / Prokka)
                                                      └─ s17_checkm2 (consensuses + bins)
                                                                  └─ s19_aggregate (waits on s17 + s18)
                                                                      └─ s20_report (plots + HTML)
                                                                          └─ s21_mijamp (needs s20 done AND s02b_demux_bam done)

GTDB-Tk and CheckM2 both take the raw assemblies and neither needs the other,
so they run in parallel. Annotation genuinely depends on classification —
GTDB-Tk's call decides both which annotator runs and which reference proteome
is passed to `--proteins`.

## Annotation: Bakta, Prokka, and --proteins

After GTDB-Tk classifies every assembly (consensuses and MetaBAT2 bins alike),
`s18_annotate` decides per genome:

| GTDB-Tk domain | annotator | notes                                    |
|----------------|-----------|------------------------------------------|
| Bacteria       | Bakta     | plus `--gram` / `--plasmid` if in sheet  |
| Archaea        | Prokka    | `--kingdom Archaea`                      |
| unclassified   | Bakta     | safer general-purpose default            |

Both tools live in the same conda env (`conda_env_bakta`, default `prokka`).

Every genome gets `--proteins <RefSeq type-strain proteome>` for the species
GTDB-Tk assigned. Resolution cascades:

1. an explicit `reference_proteins` in the samplesheet — your own `.faa` or
   `.gbk`, applied whether the genome is routed to Bakta or Prokka (wins)
2. exact species match in the local type-strain index
3. species match after stripping GTDB placeholder suffixes
   (`Methanobrevibacter_A smithii` → `Methanobrevibacter smithii`)
4. any type strain in the same genus
5. nothing — the genome is annotated without `--proteins`, and the species is
   appended to `bakta/missing_species.txt`

Organism metadata (`--genus` / `--species` / `--strain`) comes from the
samplesheet for isolate consensuses and from GTDB-Tk for bins.

### Type-strain proteomes (offline, two-phase)

The cluster has no internet, so the proteomes have to be fetched elsewhere
and copied in. `build_type_strain_db.py` does that.

**Phase 1 — run the pipeline once.** GTDB-Tk classifies everything;
`s18_annotate` annotates without `--proteins` and writes
`<output>/bakta/missing_species.txt`.

**Phase 2 — build the DB on a machine with internet:**

```bash
python3 build_type_strain_db.py \
    --from-gtdbtk <output>/gtdbtk/output/gtdbtk.bac120.summary.tsv \
    --from-gtdbtk <output>/gtdbtk/output/gtdbtk.ar53.summary.tsv \
    --out-dir ./type_strain_db

# or, driven by what the pipeline said it was missing:
python3 build_type_strain_db.py \
    --species-list missing_species.txt \
    --out-dir ./type_strain_db
```

It parses NCBI's `assembly_summary_refseq.txt`, keeps only assemblies flagged
as type material (preferring `assembly from type material` > synonym >
pathotype > neotype, then Complete Genome > Chromosome > Scaffold > Contig),
and downloads each `*_protein.faa.gz`. Repeat runs are additive, so you can
keep topping the collection up as new species show up.

Then copy it to the cluster:

```bash
rsync -av ./type_strain_db/ <cluster>:/ebio/abt3_scratch/$USER/type_strain_db/
```

**You usually don't need to touch the config.** If `type_strain_db_dir` is
empty, the annotation stage searches these locations at runtime and adopts
the first one containing a valid `index.tsv`:

1. `<output-dir>/type_strain_db` (always tried first)
2. everything in `type_strain_db_search_paths`, which defaults to
   `/ebio/abt3_scratch/$USER/type_strain_db`,
   `/ebio/abt3_projects2/Gut_nanopore/data/type_strain_db`, and
   `~/type_strain_db`

An explicit `type_strain_db_dir` still wins when it's usable; if it points
somewhere without an `index.tsv` the stage logs a warning and falls back to
the search list rather than silently annotating without `--proteins`. The
log records which DB was used and how it was found:

```
[OK] s18_annotate type_strain_db: /ebio/abt3_scratch/jmarsh/type_strain_db (auto-discovered existing DB)
```

Then delete `<output>/bakta/` and re-run; annotation picks up the proteomes.
Everything upstream (assembly, classification) skips.

Re-running `build_type_strain_db.py` against an existing directory is
additive and safe: entries already present are reused, entries whose `.faa`
has gone missing are re-fetched, and only genuinely new species are
downloaded.
```

## Assumptions

- The conda envs named in `pipeline_config.yaml` exist and contain the
  expected tools: `nanopore` → dorado + chopper + flye, `autocycler` →
  autocycler plus every assembler in `assemblers:`, `prokka` → Bakta,
  `gtdbtk3` → GTDB-Tk (with `GTDBTK_DATA_PATH` set), `mmseqs` → minimap2 +
  samtools + metabat2 + pandas/matplotlib, `checkm2` → CheckM2, and (if
  using MIJAMP) `mijamp` → pandas, meme, ont-modkit, minimap2, samtools,
  biopython, xmltodict.

## MIJAMP setup

MIJAMP is optional but enabled when `mijamp_dir` in
`pipeline_config.yaml` points to a valid clone of the MIJAMP repo. Install
once on the cluster:

```bash
git clone https://code.ornl.gov/alexander-public/mijamp.git /path/to/mijamp
mamba create -n mijamp -c bioconda -c conda-forge \
    pandas meme ont-modkit minimap2 samtools biopython xmltodict
```

Then set in `pipeline_config.yaml`:

```yaml
mijamp_dir: /path/to/mijamp
conda_env_mijamp: mijamp
```

Leaving `mijamp_dir` empty makes `s21_mijamp` log a `WARN` and exit
cleanly, so the rest of the pipeline still produces all other outputs.

`s21_mijamp` runs MIJAMP's **preprocessing** step only (`scripts/preprocess`:
minimap2 alignment of each sample's demultiplexed BAM to its genome, then
modkit), leaving `mijamp/<sample>/genome.fasta`, `mapped.bam`,
`mapped.bam.bai` and `data.bed`.

Two settings in `pipeline_config.yaml` prepare the data for MIJAMP's `motif`
step:

- `mijamp_target_depth` (default `100`; `0` keeps all reads): each sample's
  BAM is downsampled to about this read depth before preprocessing.
- `mijamp_filter_threshold` (default `0.9`): passed to modkit as
  `--filter-threshold` (MIJAMP's own default is 0.6).

`motif` sends a site to MEME only if it is ≥ 90 % modified and no read shows
a different base there (`Ndiff` = 0), and it needs more than 100 such sites
per modification type. These filters were set for ~100× data (MIJAMP's test
data are 100×). At several hundred × and above nearly every site has a few
reads with sequencing errors, and with a threshold of 0.6 many fully
methylated 6mA sites stay below 90 %, so `motif` reports no motifs even when
the genome is methylated.

Motif discovery is **not** run by the pipeline, and `motif` is interactive
(it asks you to confirm each motif). Run it per sample when you need it:

```bash
mamba activate mijamp
<mijamp_dir>/scripts/motif -f <output-dir>/mijamp/<sample>/ -t 20
```

MIJAMP writes the motif table to `output.tsv` in the same folder.

- Dorado demux output filenames contain the barcode label. The `s03_rename`
  step matches `*<barcode>*.fastq[.gz]`.
- Autocycler subsample produces 4 subsamples named `sample_01.fastq` …
  `sample_04.fastq`.
- SGE job names need a leading letter — stages are named `s01_*` … `s13_*`
  to satisfy this.
