# Nanopore assembly + annotation pipeline

End-to-end SGE pipeline that takes raw POD5 files and a sample sheet, runs
basecalling → demux → QC → Autocycler 8-assembler consensus → Bakta →
read-mapping → unmapped-read meta-assembly (Flye --meta) → MetaBAT2
binning → CheckM2 → GTDB-Tk → structural-heterogeneity genotyping (two or
more versions of a genome in one sample), and produces an HTML report with
publication-ready plots and per-sample summary tables.

## Files

- `generate_pipeline.py` — emits all SGE submit scripts for a given run
- `pipeline_config.yaml` — paths, models, conda envs, SGE resources, filter thresholds
- `samplesheet_template.tsv` — fill in one row per barcode
- `build_type_strain_db.py` — run on an internet-connected machine to fetch
  RefSeq type-strain proteomes for `--proteins` (see "Type-strain proteomes")
- `sv_genotype.py` — structural-heterogeneity engine run by `s18b_sv` (copied
  into each run's `submit_scripts/`; also usable on its own, see
  "Structural heterogeneity")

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

# === 8. sv — structural heterogeneity (s18b_sv) ===
mamba create -n sv $CHANNELS --yes python=3.12 sniffles mappy pysam samtools

# === Verify everything is callable ===
for env in nanopore autocycler prokka gtdbtk3 mmseqs checkm2 mijamp sv; do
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
├── sv/                            # s18b_sv — structural heterogeneity
│   ├── events.tsv                 # one row per sample x locus: allele fractions, status, genes
│   ├── sample_summary.tsv         # per-sample counts by status + reported events
│   ├── null_loci.tsv              # fake events used for each sample's detection floor
│   ├── summary.json               # everything above, machine-readable
│   ├── sv_genotype.log
│   └── <sample>/                  # sniffles.vcf, alleles.fasta, reads/<locus>.<allele>.txt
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
                                                      │             └─ s18b_sv (needs s13 mapping + s18 annotation)
                                                      └─ s17_checkm2 (consensuses + bins)
                                                                  └─ s19_aggregate (waits on s17 + s18 + s18b)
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

## Structural heterogeneity (s18b_sv)

`s18b_sv` asks, for every sample: is more than one version of this genome
present, and in what proportions? Typical cases are a strain mixed with its
deletion mutant, a subpopulation carrying an inversion, a tandem amplification,
an element that excises and circularises, or an IS element that has moved in
part of the culture. It runs `sv_genotype.py` (copied into
`submit_scripts/_sv_genotype.py`) on each sample's Autocycler consensus and its
s13 read mapping, after s18 so that genes in variable segments can be listed.

### Method

1. **Candidates.** (a) Differences between the genome versions listed in
   `sv_variant_genomes` (single-sequence FASTAs; the first is the base). They
   are found by collinear whole-genome alignment, after rotating and
   reverse-complementing each version to the base. (b) With `sv_discovery`,
   Sniffles2 in mosaic mode (`--mosaic-af-min sv_min_fraction`) on each
   sample's reads. Sniffles2 only proposes candidates; it does not decide
   anything. Calls that span the origin of a circular contig (split reads at
   the contig ends) are skipped. Every locus is placed in every sample's
   consensus through unique 2-kb flank probes, so it is genotyped wherever it
   can be placed, whichever sample it came from. Coordinates are reported on
   each sample's own consensus.
2. **Explicit alleles.** Each locus is a set of full allele sequences: a shared
   left flank, one version of the variable segment per allele, and a shared
   right flank. When a discovered deletion or duplication has its breakpoints
   in a direct repeat pair (IS elements, rRNA operons), the allele that keeps
   one repeat copy at the junction is added next to the allele exactly as
   called. Split alignments in a repeat can overlap in read coordinates, so
   callers often report breakpoints at the outer repeat edges. Reads decide
   between the two, and their counts are summed.
3. **Spanning reads.** Reads at the locus are re-aligned (mappy) to every
   allele. A read counts for an allele only if one alignment covers that
   allele's whole window with ≥ 85 % identity and no internal indel as large as
   the allele difference. Windows are the same length for every allele (the
   shorter allele is padded with flank), so a genome copy carrying either
   version has the same chance of producing a counted read. Both window ends
   carry ≥ `sv_anchor` bp of sequence that is unique in the genome (and within
   each allele), so repeats and tandem copies cannot place a read on the wrong
   allele. A read must also stay collinear with its allele beyond the window:
   a read that leaves the allele inside its flanks (≥ 500 unaligned bp where
   the allele continues) is not counted for any allele. This excludes chimeric
   reads, reads from plasmids carrying homology arms, and reads with another
   difference nearby. Reads are recruited only if their alignments cover both
   anchors, and at most `sv_max_reads` are used (a deterministic subsample).
4. **Junctions, for events longer than the reads.** If fewer than
   `sv_min_spanning` reads span the full windows, or the windows are longer
   than `sv_max_span_window` (20 kb; large deletions, amplifications,
   excisable elements), `sv_junction_mode: auto` makes the breakpoint
   junctions the primary test. Spanning-read counts are still reported. These
   are: left flank|segment start, segment end|right flank, segment
   end|segment start (a tandem copy or a circular form), and left flank|right
   flank (segment absent). For inversions they are the reference and inverted
   junctions at both ends. All junction alleles share one window geometry that
   reaches unique sequence on both sides of any repeat next to the junction.
   Each read region that spans a junction window supports one junction allele.
   Outputs: the fraction of genomes lacking the segment, and end-to-start
   junctions per genome. Junctions alone cannot tell a tandem copy from a
   circle; the coverage ratio of the segment is reported alongside.
5. **Fractions and detection floor.** Allele fractions are shares of genome
   copies, with Wilson 95 % intervals. For each sample and event class (type ×
   size bin), `sv_null_loci` fake events of the same kind and size are
   genotyped at random unique positions of that sample's consensus. The highest
   fake-allele fraction there, but never less than `sv_min_fraction`, is the
   sample's detection floor. An allele is called present when it has ≥
   `sv_min_alt_reads` reads and the lower bound of its interval exceeds the
   floor.

### Outputs and statuses

`sv/events.tsv` has one row per sample × locus: the locus and its source
(`known` / `discovered`), its position in that sample's consensus, which allele
the consensus carries, reads per allele with fractions and intervals, the
floor, the status, flags, genes overlapping the variable segment (from the
s18 GFF), and the junction-mode columns. Statuses:

| status | meaning |
|---|---|
| `mixture` | two or more alleles present above the floor |
| `single:<allele>` | one version only (known loci) |
| `consensus_discrepancy` | discovered locus: reads support only the non-consensus allele (the consensus is probably wrong here, e.g. a collapsed tandem copy) |
| `not_supported` | discovered candidate not confirmed by re-genotyping |
| `insufficient_spanning_reads` / `insufficient_junction_reads` | fewer than `sv_min_spanning` counted reads |
| `repeat_limited` | no unique anchor within reach (e.g. the segment sits inside a repeat longer than the reads) |

The `method` column says whether the status comes from spanning reads or
junctions. With `sv_junction_mode: always` both are computed for every locus.
Flags: `anchor_extended_past_repeat`, `spans_contig_origin`,
`strand_bias:<allele>`, `primary_elsewhere:N` (reads whose primary alignment
lies elsewhere), `divergent_reads:N` (≥ 5 % of reads excluded by the
collinearity check), `consensus_matches_no_allele`. Read names per allele are
in `sv/<sample>/reads/` for inspection in IGV or Geneious.

### Two versions of one strain (e.g. a strain and its deletion mutant)

Put both genome versions in `sv_variant_genomes`. The base is listed first; it
does not need to match the consensus in rotation or strand.

```yaml
sv_variant_genomes:
  - /path/to/T002_i2.fasta
  - /path/to/T002_i2_with_deletion.fasta
```

Each sample then gets a row for the difference, here a 6,527-bp deletion,
with the fraction of genome copies carrying each version. The result does not
depend on which version Autocycler assembled as the consensus: in the
validation below the two choices gave estimates within 0.3 percentage points.

If the mutant was made by allelic exchange, reads from the knock-out
plasmid (or a single-crossover integrant) contain the deletion junction
followed by homology arm and then vector. The collinearity check removes such
reads when the vector starts inside the allele flanks, which reach ≥ 8 kb from
the junction. For extra safety, set `sv_anchor` longer than the homology arms
(e.g. arm length + 500). The `junction` columns use short windows; if they
report a deletion that the spanning columns do not, suspect construct-borne
junctions before a chromosomal subpopulation.

### Running it by hand

```bash
mamba activate sv
printf 'S1\t<consensus.fasta>\t<mapped.bam>\t<annotation.gff>\t<annotation.fna>\n' > samples.tsv
python sv_genotype.py --samples samples.tsv --outdir sv_out --discovery \
    --variant-genomes versionA.fasta versionB.fasta --threads 8
```

The GFF and annotation-FASTA columns are optional; the FASTA maps annotation
contig names to consensus contigs by sequence.

### Validation

Simulated mixtures of *M. smithii* T002 genome versions (Badread 0.4.2, `nanopore2023` error and q-score models,
read identity mean 98 %, sd 2 %, max 99.8 % — lower than this run's reads, median 99.7 % — and mean length
11 kb, this run: 11.5 kb), mapped with minimap2
`-ax map-ont` as in s13. Events: the 6,527-bp deletion of `T002_i2_with_deletion` (genotyped on either version
as the consensus), a synthetic 3-kb inversion and a synthetic 5-kb tandem duplication. Fractions of the
alternative version: 0, 1, 2, 5, 10, 25, 50, 75, 90, 95, 98 and 100 %; read depths 100×, 400× (all events) and
1,000× (deletion). Each condition was run twice: with both genome versions supplied (known locus) and with
discovery only. Truth is the realised share of reads from each version in the mixture.

| event | depth | spanning reads (median) | mean abs. error, 5–95 % (pp) | bias (pp) | 95 % CI contains truth | lowest fraction called | false mixture calls in pure samples | discovered and reported, 5–95 % |
|---|---|---|---|---|---|---|---|---|
| DEL (consensus A) | 100× | 40 | 4.2 | +1.2 | 10/10 | 10% | 0 | 6/7 |
| DEL (consensus A) | 400× | 175 | 0.8 | -0.1 | 10/10 | 5% | 0 | 7/7 |
| DEL (consensus A) | 1000× | 432 | 1.1 | -0.7 | 10/10 | 2% | 0 | 7/7 |
| DEL (consensus B) | 100× | 40 | 4.2 | +1.2 | 10/10 | 10% | 0 | 6/7 |
| DEL (consensus B) | 400× | 175 | 0.9 | -0.2 | 10/10 | 5% | 0 | 7/7 |
| DEL (consensus B) | 1000× | 431 | 1.1 | -0.7 | 10/10 | 2% | 0 | 7/7 |
| DUP | 100× | 31 | 3.7 | +3.4 | 10/10 | 25% | 0 | 5/7 |
| DUP | 400× | 123 | 1.8 | -1.0 | 10/10 | 5% | 0 | 7/7 |
| INV | 100× | 65 | 1.8 | -1.2 | 10/10 | 10% | 0 | 6/7 |
| INV | 400× | 251 | 0.8 | -0.3 | 10/10 | 2% | 0 | 7/7 |

Over all 100 mixtures, the spanning-read 95 % interval contained the true fraction in 100 and the junction interval in 100. No pure sample (20 conditions) was called a mixture, 0 of 21,010 spanning reads were assigned to the wrong version (read names carry the true source), and discovery reported 0 false events. The lowest detectable fraction is set by the number of spanning reads, because an allele needs ≥ 5 reads with its lower bound above the 1 % floor: at 100× from 10 % (deletion, inversion) or 25 % (duplication), at 400× from 2–5 %, and at 1,000× from 2 %. In this run's *M. smithii* samples, about 1,100–1,700 reads span the 6.5-kb deletion window; with that many reads a version is called from about 1.5–1.6 % (≥ 18–25 reads with a lower bound above 1 %).

The 400× and 1,000× mixtures are subsamples of the same simulated read pools, so they are not independent replicates; the analysis scripts and per-condition results are kept with the validation report.

### Limits

- Haploid model: fractions are shares of genome copies. Polyploid archaea or
  bacteria with several chromosome copies per cell give copy fractions, not
  cell fractions.
- An event inside a repeat longer than the reads (e.g. between two copies of a
  > 20-kb repeat) gets `repeat_limited`.
- Junction estimates weight each molecule type by how often its reads span the
  window. Where versions differ in molecule size (a 40-kb circle versus a
  chromosome), they can differ from the coverage ratio, which weights bases.
- Barcode cross-talk between multiplexed samples places reads of one sample in
  another at roughly 0.1–1 %. Keep `sv_min_fraction` at or above the level
  expected for your kit and run.
- Events below `sv_min_len` (500 bp), and short invertible promoters
  (invertons, typically < 500 bp), are not targeted. Use a dedicated tool
  such as PhaVa for those.
- Discovery depends on Sniffles2 proposing the event. Supplying the genome
  versions removes that dependence for known differences.

## Assumptions

- The conda envs named in `pipeline_config.yaml` exist and contain the
  expected tools: `nanopore` → dorado + chopper + flye, `autocycler` →
  autocycler plus every assembler in `assemblers:`, `prokka` → Bakta,
  `gtdbtk3` → GTDB-Tk (with `GTDBTK_DATA_PATH` set), `mmseqs` → minimap2 +
  samtools + metabat2 + pandas/matplotlib, `checkm2` → CheckM2, and (if
  using MIJAMP) `mijamp` → pandas, meme, ont-modkit, minimap2, samtools,
  biopython, xmltodict, and `sv` → python ≥ 3.9, sniffles ≥ 2.2, mappy,
  pysam, samtools.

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
