# Nanopore assembly + annotation pipeline

End-to-end SGE pipeline that takes raw POD5 files and a sample sheet, runs
basecalling → demux → QC → Autocycler 8-assembler consensus → Bakta →
read-mapping → unmapped-read meta-assembly (Flye --meta) → MetaBAT2
binning → CheckM2 → GTDB-Tk → structural-heterogeneity genotyping (two or
more versions of a genome in one sample) → small variants between samples and
against reference genomes → minority variants within samples, and produces an
HTML report: a run overview and one short summary per step, with the long
tables as TSV files beside it (see "Report").
Consensus polishing (dorado polish) sits between assembly and mapping: by
default it polishes, in two passes, the Flye assemblies that the consensus checks
install where Autocycler's consensus is not acceptable; Autocycler consensus
genomes are left as they are, because polishing did not improve them in validation.

## Files

- `generate_pipeline.py` — emits all SGE submit scripts for a given run
- `pipeline_config.yaml` — paths, models, conda envs, SGE resources, filter thresholds
- `samplesheet_template.tsv` — fill in one row per barcode
- `build_type_strain_db.py` — run on an internet-connected machine to fetch
  RefSeq type-strain proteomes for `--proteins` (see "Type-strain proteomes")
- `sv_genotype.py` — structural-heterogeneity engine run by `s18b_sv` (copied
  into each run's `submit_scripts/`; also usable on its own, see
  "Structural heterogeneity")
- `polish_tools.py` — read subsampling, read groups, change tables, passes and
  install steps for `s12b_polish` (see "Consensus polishing")
- `snv_tools.py` — comparison planning, calling, annotation and run tables for
  `s18c_snv` (see "Small variants between samples and references")
- `minor_variants.py` — minority-variant engine run by `s18d_minor` (see
  "Minority variants within samples")
- `min_search.py` — consensus checks and the automatic choice of Autocycler's cluster
  minimum, run by `s11b_consensus_check` (see "Consensus checks and the cluster minimum")
- `bin_consensus.py` — choice of a bin, draft, read selection and records for
  `s17b_bin_consensus` (see "A bin as the consensus")
- `min_search_validation/` — scripts, rules and result tables of the evaluation and tests
  of `s11b_consensus_check` (see "Consensus checks and the cluster minimum")
- `snv_validation/` — scripts, pre-specified decision rules and result tables of
  the validations that set the defaults of these three stages
- `basecall_split_validation/` — scripts, the pre-specified rule and result tables
  of the validation of split basecalling (see "Split basecalling across GPU nodes")
- `demux_cpu_validation/` — scripts, rule and results of the validation of demux on the
  CPU and of the activation prefix (see "Demux resources and conda activation")
- `gpu_host_validation/` — scripts, rule and results of the validation of the GPU-host
  exclusion for basecalling (see "GPU hosts for basecalling")
- `bin_consensus_validation/` — tests, scripts and results of the validation of
  `s17b_bin_consensus` (see "A bin as the consensus")
- `bin_followup_validation/` — tests, scripts and results of MetaBAT2's fixed seed, `s21_mijamp` with linked BAM
  files and the guarded `NOCONS` line (see "Consensus checks and the cluster minimum")
- `barcode_match_validation/` — tests, scripts and results of the barcode-token boundary in the `s03_rename` and
  `s21_mijamp` file lookups (see "Demux output filenames and the barcode token")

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
DORADO_VER=2.2.0
cd "$SOFTWARE_DIR"
wget "https://cdn.oxfordnanoportal.com/software/analysis/dorado-${DORADO_VER}-linux-x64.tar.gz"
tar -xzf "dorado-${DORADO_VER}-linux-x64.tar.gz"
rm "dorado-${DORADO_VER}-linux-x64.tar.gz"
# dorado now lives at $SOFTWARE_DIR/dorado-${DORADO_VER}-linux-x64/bin/dorado
# Update `dorado_binary:` in pipeline_config.yaml to match.

mamba create -n nanopore $CHANNELS --yes \
    chopper flye minimap2 samtools

# === 2. autocycler — Autocycler 0.8.1 and the 8 assemblers of s06 ===
# `autocycler helper <assembler>` stops with "required program '...' not found in $PATH"
# unless every program it calls is installed: miniasm needs minipolish, minimap2 and racon;
# nextdenovo needs nextpolish; plassembler needs dnaapler (not a dependency of the
# plassembler package), chopper, fastp, mash, raven, samtools and unicycler, and its
# database (below). Install the Raven assembler as `raven-assembler`: the conda package
# `raven` is an unrelated Python package whose `raven` command replaces the assembler's.
# Autocycler 0.8.1 (2026-11-12) is the latest release; the other minimum versions are those
# of Autocycler's own environment file for 0.8.1.
mamba create -n autocycler --override-channels -c conda-forge -c bioconda --yes \
    "autocycler>=0.8.1" "canu>=2.3" "flye>=2.9.6" "metamdbg>=1.4" "miniasm>=0.3" \
    "minimap2>=2.31" "minipolish>=0.2.1" "racon>=1.5.0" "necat>=0.0.1_update20200803" \
    "nextdenovo>=2.5.2" "nextpolish>=1.4.1" "plassembler>=1.8.3" dnaapler \
    "raven-assembler>=1.8.3"

# Plassembler's database goes in $CONDA_PREFIX/plassembler_db, where the helper looks for it
# (or set PLASSEMBLER_DB to its folder):
mamba activate autocycler
plassembler download -d "$CONDA_PREFIX/plassembler_db"
# On 2026-12-01 Zenodo refused this download from the institute network (HTTP 403,
# "unusual traffic from your network"). If it does, copy the two database files (461 MB):
#   mkdir -p "$CONDA_PREFIX/plassembler_db"
#   cp /ebio/abt3_scratch/jmarsh/dbs/plassembler_db/plsdb_2023_11_03_v2.* "$CONDA_PREFIX/plassembler_db/"
mamba deactivate

# === 3. prokka — Bakta annotation; prokka_archaea — Prokka annotation ===
# s18_annotate annotates Bacteria with Bakta and Archaea with Prokka, and the two need separate
# envs: Bakta 1.12 requires blast >= 2.17, beside which Prokka 1.15.6's perl-bioperl cannot be
# installed (2026-12: mamba finds no solution for bakta=1.12.2 prokka=1.15.6 with either channel
# order, and an unpinned `bakta prokka` installs Bakta 1.9.4, which cannot read the version 6
# database). The Bakta env keeps the name 'prokka' for back-compat (conda_env_bakta: prokka).
mamba create -n prokka $CHANNELS --yes \
    bakta

# Bakta database (~50 GB; pick `light` to save disk if you don't need all dbs)
mamba run -n prokka bakta_db download \
    --output "$DB_DIR/bakta" --type full
# Update `bakta_db:` in pipeline_config.yaml to:
#   $DB_DIR/bakta/db

# Prokka in its own env; then add `conda_env_prokka: prokka_archaea` to pipeline_config.yaml.
# Without that key Prokka is run from conda_env_bakta, which works only if that env holds both.
mamba create -n prokka_archaea -c conda-forge -c bioconda --yes \
    prokka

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

# === 9. snv — polishing, small variants and minority variants (s12b, s18c, s18d) ===
# (needed by default: s12b_polish polishes Flye assemblies; see "Consensus polishing")
mamba create -n snv $CHANNELS --yes python=3.12 pysam numpy scipy pandas mappy \
    minimap2 samtools bcftools htslib vcfdist

# === 10. clair3 — Clair3 >= 2.0 (PyTorch) for s18c ===
mamba create -n clair3 $CHANNELS --yes "clair3>=2.0.2"
# R10.4.1 sup v5.2.0 model (Rerio model converted to PyTorch by the Clair3 authors):
M=$SOFTWARE_DIR/clair3_models/r1041_e82_400bps_sup_v520; mkdir -p $M
URL=https://www.bio8.cs.hku.hk/clair3/clair3_models_rerio_pytorch/r1041_e82_400bps_sup_v520/
for f in pileup.pt full_alignment.pt; do curl -fsSL -o $M/$f $URL$f; done
# Set `snv_clair3_model:` in pipeline_config.yaml to $M. s12b_polish and s18c_snv run
# `dorado polish --bacteria`, whose model depends on the dorado version (2.1.2 picks
# dna_r10.4.1_e8.2_400bps_polish_bacterial_methylation_v5.0.0, 2.2.0 picks
# dna_r10.4.1_e8.2_400bps_polish_bacterial_methylation@v2.0). It is looked up in
# `polish_models_dir:` (default: the folder holding basecall_model). Once a run is generated,
# `bash <output-dir>/submit_scripts/check_polish_model.sh` names the model your dorado needs and,
# if it is missing, prints the `dorado download --model ... --models-directory ...` command;
# run that on a machine with internet (compute nodes may have none).

# === 11. phava — phase variation (s18e_phava) ===
# (conda-forge before bioconda, as this env was built and tested; PhaVa's own test: `phava test`)
mamba create -n phava -c conda-forge -c bioconda --yes "phava=0.2.3"

# === Verify everything is callable ===
for env in nanopore autocycler prokka prokka_archaea gtdbtk3 mmseqs checkm2 mijamp sv snv clair3 phava; do
    if mamba env list | grep -q "^$env "; then
        echo "[OK]  env $env exists"
    else
        echo "[ERR] env $env not created"
    fi
done

# autocycler env: every program the eight `autocycler helper` assemblers check for, the Raven
# assembler (not the Python package `raven`), and the Plassembler database (submit_all.sh and
# every s06_assemble batch run the same check before they start assemblers)
mamba run -n autocycler bash -c '
    for p in autocycler canu flye metaMDBG miniasm minipolish minimap2 racon necat nextDenovo \
             nextPolish plassembler chopper dnaapler fastp mash raven samtools unicycler; do
        command -v "$p" > /dev/null && echo "[OK]  autocycler: $p" || echo "[ERR] autocycler: $p not found"
    done
    if raven --help 2>&1 | grep -q -- --graphical-fragment-assembly; then
        echo "[OK]  autocycler: raven is the Raven assembler"
    else
        echo "[ERR] autocycler: raven is not the Raven assembler (mamba remove -n autocycler raven; mamba install -n autocycler raven-assembler)"
    fi
    if ls "$CONDA_PREFIX"/plassembler_db/*.msh > /dev/null 2>&1; then
        echo "[OK]  autocycler: Plassembler database in $CONDA_PREFIX/plassembler_db"
    else
        echo "[ERR] autocycler: no Plassembler database in $CONDA_PREFIX/plassembler_db"
    fi'
```

Notes / caveats:

- Dorado is a vendor binary; the URL above is for x86_64 Linux. For ARM
  or macOS, grab the right archive from <https://github.com/nanoporetech/dorado>.
- The basecall models referenced in `pipeline_config.yaml` (`dna_r10.4.1_*`)
  must also be downloaded — use `dorado download` after extracting:
  `<dorado_bin> download --model dna_r10.4.1_e8.2_400bps_sup@v5.2.0`.
  The pipeline's `basecall_model` and `mod_models` paths must point to
  wherever you put them.
- If `mamba create` fails for the `autocycler` env, compare with Autocycler's own
  environment file (`pipelines/Conda_environment_file_by_Ryan_Wick/environment.yml` in
  its repository). Keep every program in the one env: the helpers look for them on the
  PATH of the `autocycler` env, and the check above lists any that are missing.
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
- **Plain FASTA headers are fine; the pipeline reformats them for each tool.**
  Bakta requires headers shaped `>SeqID gene~~~product~~~dbxrefs` (a space
  after the ID, then three `~~~`-separated fields) and silently discards
  every record that isn't (`skipped incorrectly formatted user proteins: N,
  imported: 0`, followed by a diamond crash). Prokka reads
  `>SeqID EC~~~gene~~~product~~~COG` and otherwise takes all the text after the
  ID as the product, so a normal RefSeq header such as
  `>WP_000123456.1 chorismate mutase [Escherichia coli]` would put
  `[Escherichia coli]` into every product it takes from the reference. The
  annotation stage therefore writes a converted copy for the tool that annotates
  the genome: the organism tag (nested brackets included) and RefSeq's
  `MULTISPECIES: ` prefix are removed, and a file in one tool's format is
  rearranged for the other. The copy is
  `<output>/bakta/proteins_prepared/<name>.<hash>.<tool>.faa`, cached per source
  file (path, size and modification time); a file already in the tool's own
  format is used as-is.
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

# 4. Submit. Every stage holds on the previous via -hold_jid. submit_all.sh first checks the
#    autocycler env (submit_scripts/check_autocycler_env.sh, result in autocycler_env_check.txt)
#    and the annotation envs, bakta in conda_env_bakta and prokka in conda_env_prokka
#    (submit_scripts/check_annotation_env.sh, result in annotation_env_check.txt), and, when
#    s12b_polish or s18c_snv will run dorado polish (s12b_polish does by default), that dorado's
#    polishing model is in polish_models_dir (submit_scripts/check_polish_model.sh, result in
#    polish_model_check.txt);
#    it submits nothing if a check finds something missing; SKIP_ENV_CHECK=1 skips the checks.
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
| `s01_basecall` (split, task i) | `basecalls.bam` exists, or `basecalled/chunks/chunk_<i>.bam` with a `.done` record for the same chunk files and basecalling settings |
| `s01b_merge_bam`  | `basecalls.bam` exists and is non-empty (written only after every chunk has been checked) |
| `s02_demux`       | any `*.fastq` / `*.fastq.gz` in `fastq_raw/`                                    |
| `s03_rename`      | `fastq/<sample>.fastq` exists                                                   |
| `s04_filter`      | `fastq_filtered/<sample>.fastq` exists                                          |
| `s05_subsample`   | `autocycler/<sample>/sample_04.fastq` exists (all four subsamples present)      |
| `s06_assemble_*`  | `autocycler/assemblies/<sample>_<asm>_<sub>.fasta` is non-empty, or `<sample>_<asm>_<sub>.done` records an assembly or Plassembler without plasmids (below) |
| `s07_organize`    | `assemblies_fasta/<sample>/<file>.fasta` exists per file (filtered again: a copy with more than `max_contigs` contigs, and a Plassembler copy with contigs of `plassembler_keep_longer_than` bp or less while the sample has no `input_assemblies.gfa`; "Plassembler contigs of 2000 bp or less") |
| `s08_compress`    | `autocycler/<sample>/input_assemblies.gfa` is non-empty                         |
| `s09_cluster`     | `autocycler/<sample>/clustering/` exists                                        |
| `s10_trim_resolve`| `cluster_*/5_final.gfa` exists (resolve); trimmed marker (trim)                 |
| `s11_combine`     | `autocycler/<sample>/consensus_assembly.fasta` exists                           |
| `s11b_consensus_check` | checks every consensus each run; searches a sample once: `min_search/<sample>/decision.tsv` records `installed` or `keep` (CheckM2 values are kept by the FASTA's sha256 in `min_search/checkm2_values.tsv`) |
| `s12_collect`     | `consensus/<sample>.fasta` exists                                               |
| `s12b_polish`     | `polish/<sample>/info.json` shows that `consensus/<sample>.fasta` is already its polished genome (review mode: its draft); an Autocycler consensus is skipped unless `polish_enabled` |
| `s13_map_reads`   | `mapping/<sample>/flagstat.txt` + `unmapped.fastq` exist                        |
| `s14_meta_assemble` | `meta_flye/<sample>/assembly.fasta` OR `.skipped_low_reads` sentinel, which holds the reason that the `SKIP` event repeats: too few unmapped reads, less than 200,000 bp of them (MetaBAT2's smallest bin), Flye assembled nothing, or Flye failed (remove the sentinel to try again); the reads are the unmapped reads of s13 or, for a sample without a consensus, all its filtered reads (`reads.txt`); a missing input (neither a consensus nor reads, or a consensus that s13 has not mapped) is a `WARN` without the sentinel |
| `s15_bin`         | `bins/<sample>/.binning_done` sentinel (also written without running MetaBAT2 when the meta-assembly has less than 200,000 bp in contigs of at least `metabat_min_contig`); without a meta-assembly only when s14 wrote its sentinel, otherwise a `WARN` and no sentinel |
| `s16_classify`    | every genome of `gtdbtk/batchfile.tsv` (consensuses + bins) has a row in a `gtdbtk/output/gtdbtk.*.summary.tsv`; otherwise the output is moved to `gtdbtk/output_incomplete_<date>` and all are classified again (GTDB-Tk writes the archaeal summary before it places the bacteria, so a summary alone does not show that it finished) |
| `s17_checkm2`     | `checkm2/output/quality_report.tsv` exists                                      |
| `s18_annotate`    | `bakta/<id>/<id>.gff3` (Bakta) or `.gff` (Prokka), per genome; stops without annotating when a genome of `gtdbtk/batchfile.tsv` has no row in a GTDB-Tk summary or there is none (s16 did not finish), as the plan would otherwise send such genomes, archaea too, to Bakta |
| `s19_aggregate`   | `reports/metrics.tsv` always regenerated (cheap; no skip guard)                 |
| `s20_report`      | `reports/report.html` regenerated each run                                      |
| `s02b_demux_bam`  | any `bams/*.bam` exists                                                         |
| `s21_mijamp`      | `mijamp/<sample>/` exists and non-empty                                         |

`autocycler helper` exits 0 even when its assembler fails: it prints `<program> failed with
status ...` and carries on. `s06_assemble_*` therefore keeps each run's helper output in
`autocycler/assemblies/<sample>_<asm>_<sub>.helper.log` and writes `<sample>_<asm>_<sub>.done` only
for a usable assembly (the marker says `assembly`) or for Plassembler finding no plasmids
(`no plasmids`). Any other result (a nonzero exit, a failure line, no assembly) gets no `.done`; it
gets a line in `<sample>_<asm>_<sub>.failed` (time, host, exit code, reason) and a `WARN` event, and
a FASTA it left is renamed `.fasta.partial`. The next `submit_all.sh` runs these assemblies
again. A failure that depends on the reads, such as NECAT on reads too short for its overlaps,
fails again within a few minutes; to stop retrying one assembly, write a reason into its marker:
`echo "skipped: <reason>" > <output-dir>/autocycler/assemblies/<sample>_<asm>_<sub>.done`.

Before each batch starts its assemblers it checks the autocycler env (the same check as
`submit_all.sh`). An assembler whose programs are missing is not run: the batch logs a `FAIL` event
naming what is missing and a `WARN` for each assembly it leaves, writes no marker, and runs the other
assemblers. Install what is missing and run `submit_all.sh` again.

`s18_annotate` checks on its node that Bakta and Prokka run before it annotates anything. A genome
whose annotator is missing is reported and left out, and annotating it later means running the stages
that read the annotation again ("Genomes whose annotator is missing" under "Annotation: Bakta, Prokka,
and --proteins").

Versions before this one also wrote an empty `.done` for failed runs. An empty `.done` without an
assembly is therefore run again, except for Plassembler (no plasmids) and assemblies already copied
to `autocycler/assemblies_fasta/<sample>/`.

To **force** re-run for one sample, delete its output for the stage you
want to redo and what later stages made from it. For example, to retry
compress + everything downstream for `Mmobile`:

```bash
rm -rf <output-dir>/autocycler/Mmobile/input_assemblies.gfa \
       <output-dir>/autocycler/Mmobile/input_assemblies.yaml \
       <output-dir>/autocycler/Mmobile/clustering \
       <output-dir>/autocycler/Mmobile/consensus_assembly.* \
       <output-dir>/min_search/Mmobile \
       <output-dir>/consensus/Mmobile.fasta \
       <output-dir>/mapping/Mmobile <output-dir>/meta_flye/Mmobile <output-dir>/bins/Mmobile \
       <output-dir>/bakta/Mmobile <output-dir>/bakta/Mmobile_bin.*
bash <output-dir>/submit_all.sh
```

`s16_classify` skips while every genome has a row in its output (a re-assembled sample keeps its
row), `s17_checkm2` once its output for the whole run exists, and the optional `s18b`-`s18e` and
`s21` keep their per-sample folders: to have them assess the new genome, move `gtdbtk/`,
`checkm2/`, `sv/`, `snv/` and the sample's `minor/`, `phava/` and `mijamp/` folders aside as well
("Consensus smaller than the genome").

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

After changing either, regenerate and resubmit. `s07_organize` keeps a copy that is already in
`assemblies_fasta/<sample>/` (it filters again only a copy with more contigs than `max_contigs`), and
`s08_compress` keeps an existing `autocycler/<sample>/input_assemblies.gfa`. To apply a stricter
`min_contig_length` to samples that were organized already, move aside their `assemblies_fasta/<sample>/`
together with what was made from it (the list under "Applying it to a finished run" below) and submit from
`s07_organize`.

### Plassembler contigs of 2000 bp or less

`s07_organize` keeps only the Plassembler contigs (`<sample>_plassembler_<NN>.fasta`) longer than
`plassembler_keep_longer_than` bp (default 2000; 0 keeps them all) in the copies it makes for compress, before
`min_contig_length` and `max_contigs` apply. The contigs of the other assemblers are filtered as before. The key
is not in the shipped `pipeline_config.yaml`; add it there to change it:

```yaml
plassembler_keep_longer_than: 2000   # bp; s07 drops Plassembler contigs of this length or less (0: none)
```

In four finished runs (`plassembler_filter_validation/`), 19 Plassembler contigs of 1,001 to 1,930 bp reached
compress, in 4 samples (the shorter ones were already dropped by `min_contig_length`). Plassembler put their copy
number at 0.26 to 2.22 times the chromosome's; each ended in a cluster of one or two Plassembler contigs that failed
QC, and their sequence was part of a larger consensus contig or absent from the consensus. Run again from s07 to
s11b without them, the three samples concerned in run 20250430_1510 got the same clusters for all other contigs and
the same consensus, base for base.

For every Plassembler assembly it copies, the stage logs what it dropped, e.g.

```
[OK] s07_organize G0393_i1/G0393_i1_plassembler_04.fasta: Plassembler contigs of 2000 bp or less dropped: 13 of 26 (12451 bp), 5 of them (7653 bp) of 1000 bp or more; 13 kept (2396579 bp)
```

and a summary line (`Plassembler filter (plassembler_keep_longer_than=2000): ...`). The contigs of
`min_contig_length` or more among those dropped are the ones the filter keeps out of compress; the shorter ones were
dropped before as well. A Plassembler assembly
without a contig over the threshold is not copied (an `INFO` line says so), as for a Plassembler run that found no
plasmids: Autocycler 0.8.1 stops `compress` at an empty input file (`... is an empty file`), and earlier versions
of this stage wrote one for a Plassembler assembly whose contigs were all shorter than `min_contig_length`. Such an
assembly no longer counts among the sample's assemblies, so the automatic `--min_assemblies` of `s09_cluster` (a
quarter of the assemblies, rounded) can be one lower: 7 instead of 8 when 4 of 32 assemblies drop out.

An existing copy is kept, with one exception: a Plassembler copy that still holds contigs of the threshold or less
(made by an earlier version) is filtered again while its sample has no `autocycler/<sample>/input_assemblies.gfa`.
Once compress has used it, `s07_organize` keeps it as it is and logs a `WARN` naming it, because the sample's
compress input, clusters and consensus were made from it. To apply the filter to such samples, follow the next
section; to keep a finished run as it is without these warnings, set `plassembler_keep_longer_than: 0` in its
configuration.

#### Applying it to a finished run

The samples concerned are those whose Plassembler copies in `assemblies_fasta/` hold contigs of 2000 bp or less
(once the scripts are regenerated, `s07_organize` names these copies in a `WARN` line each time it runs):

```bash
cd <output-dir>/autocycler/assemblies_fasta && for f in */*_plassembler_*.fasta; do awk -v f="$f" '/^>/{if(n&&n<=2000)c++;n=0;next}{n+=length($0)}END{if(n&&n<=2000)c++;if(c)print f": "c" contigs of 2000 bp or less"}' "$f"; done
```

Wait until no stage of the run is queued or running, then move aside the samples' compress input and everything
made from it; `s07_organize` filters their Plassembler copies again, since their `input_assemblies.gfa` is gone.
As in "Consensus smaller than the genome", GTDB-Tk, CheckM2, SV and SNV results are made again for all samples:

```bash
R=<output-dir>; SAMPLES="<sample> <sample>"
cd $R && A=before_plassembler_filter_$(date +%Y%m%d%H%M%S)
for S in $SAMPLES; do
  for d in autocycler/$S/input_assemblies.gfa autocycler/$S/input_assemblies.yaml autocycler/$S/clustering autocycler/$S/consensus_assembly.* min_search/$S consensus/$S.fasta polish/$S mapping/$S meta_flye/$S bins/$S bakta/$S bakta/${S}_bin.* minor/$S phava/$S mijamp/$S; do
    [ -e "$d" ] && mkdir -p "$A/${d%/*}" && mv "$d" "$A/${d%/*}/"
  done
done
for d in gtdbtk checkm2 sv snv; do [ -e "$d" ] && mv "$d" "$A/"; done
```

Then regenerate the scripts with this version of `generate_pipeline.py` and the same arguments, and submit:

```bash
cd $R/submit_scripts && for s in s07_organize s08_compress s09_cluster s10_trim_resolve s11_combine s11b_consensus_check s12_collect s12b_polish s13_map_reads s14_meta_assemble s15_bin s16_classify s17_checkm2 s18_annotate s18b_sv s18c_snv s18d_minor s18e_phava s19_aggregate s20_report s21_mijamp; do [ -f $s.sh ] && qsub $s.sh; done
```

Each stage is held (`-hold_jid`) until the stages it needs have finished. `s07_organize` logs `... refiltering`
and the contigs it dropped for each copy of these samples, and `s11b_consensus_check` checks (and, where needed,
searches) their new consensus.

These steps were tested on a copy of the three samples concerned in run 20250430_1510, finished with the previous
version (`plassembler_filter_validation/`). With the regenerated scripts alone, `s07_organize` kept their 9
Plassembler copies with such contigs and named them in `WARN` lines, and `s08_compress` skipped the samples; after
the steps, `s07_organize` filtered the 9 copies again, and s08 to s12 made the same consensus as the run had for all
three samples. In that run the filter therefore changes no genome.

## Consensus checks and the cluster minimum

The Autocycler consensus is each sample's genome. `s13_map_reads` maps the reads to it, and only the reads that
do not map go on to the metagenome assembly (`s14_meta_assemble`, Flye `--meta`) and its bins (`s15_bin`), which
show what else is in the culture. A consensus that lacks part of the isolate therefore does harm twice: the
genome is incomplete, and the isolate's own reads of the missing part come back as bins that look like another
organism. In run 20250430_1510, G0317_i1's consensus was a 23 kb element and its genome came out as a bin
(99.21 % complete).

`s11b_consensus_check` runs after `s11_combine` and before `s12_collect`:

1. It measures every consensus: size against `genome_length`, contigs, circular contigs, unitigs, whether every
   cluster resolved, and sequence that is in more than one contig (minimap2 `asm5`, alignments of at least 5 kb
   between two contigs; minimap2 comes from the autocycler env).
2. With `autocycler_min_search: true` (the default), CheckM2 assesses each consensus. A sample is searched when
   its consensus is under `consensus_min_fraction` of `genome_length` (default 0.5) or CheckM2 puts it under
   `consensus_min_completeness` (default 90 %). Samples with an `autocycler_min_assemblies` value are not searched.
3. For a searched sample, every minimum from one below Autocycler's own (a quarter of the assemblies) down to 2
   is built on a copy of the sample's assembly graph, with the commands of s09 to s11
   (`min_search/<sample>/m<n>/`), and CheckM2 assesses the candidates.
4. A candidate is acceptable when its CheckM2 contamination is at most `min_search_max_contamination` (1 %) and
   its completeness at least `consensus_min_completeness` and at least the default's plus `min_search_min_gain`
   (10). Of the acceptable candidates within `min_search_tolerance` (1.0) of the best completeness − 5 ×
   contamination, the stage takes the one Autocycler fully resolved, then the one in fewest contigs, then the
   higher minimum.
5. The chosen candidate's clustering and consensus replace Autocycler's in `autocycler/<sample>/`. Autocycler's
   own result moves to `min_search/<sample>/default/`, and the minimum is written to
   `clustering/pipeline_min_assemblies.txt` and `min_search/<sample>/chosen_min_assemblies.txt`; `s09_cluster`
   then keeps that clustering on later runs. The clustering of the other candidates is removed; their consensus
   files stay. When `consensus/<sample>.fasta` exists already (s12 collected it), nothing is replaced and a `WARN`
   says so; move the sample's outputs aside as in "Consensus smaller than the genome" and submit s09 to s21 to
   use it.
6. A searched sample for which no minimum is acceptable, or there was none to try, gets the fallback, two kinds
   of candidates that then compete:
   - with `min_search_cutoffs` (default `[0.1, 0.15, 0.25, 0.3, 0.4]`; Autocycler's own `autocycler cluster
     --cutoff` is 0.2), every minimum from Autocycler's own down to 2 at each of these cutoffs, built as in step 3
     (`min_search/<sample>/c<cutoff>_m<n>/`); CheckM2 assesses those of at least `consensus_min_fraction` of
     `genome_length`;
   - with `min_search_flye_fallback: true` (the default), a Flye assembly of all its filtered reads
     (`fastq_filtered/<sample>.fastq`; `flye --nano-hq <reads> --threads <sge_pe_parallel>` in
     `conda_env_flye_meta`). When Flye stops with "No disjointigs were assembled", it runs again with
     `--genome-size <genome_length> --asm-coverage 50` (Flye accepts `--asm-coverage` only with `--genome-size`).
     CheckM2 assesses the assembly.

   The rule of step 4 decides, with `min_search_flye_max_contamination` (2 %) instead of
   `min_search_max_contamination` (1 %) for the Flye assembly, and among the acceptable ones the comparison of
   step 4; on a tie Autocycler's candidate comes before Flye's assembly, then the higher minimum, then the cutoff
   nearest 0.2 (`min_search/<sample>/fallback_candidates.tsv`). A candidate of another cutoff is installed as in
   step 5, with its cutoff also in `clustering/pipeline_cutoff.txt` and `min_search/<sample>/chosen_cutoff.txt`.
   A Flye assembly replaces Autocycler's consensus files in `autocycler/<sample>/`, where s12 collects it: its
   contigs by length as `>1 length=<n>` with Autocycler's `circular=true topology=circular` where Flye closed a
   circle, Flye's graph as `consensus_assembly.gfa`, and `consensus_assembly_method: flye` in the yaml.
   Autocycler's consensus files move to `min_search/<sample>/default/`; its clustering stays in
   `autocycler/<sample>/`, so s09 and s10 keep it on later runs. As in step 5, nothing is replaced when
   `consensus/<sample>.fasta` exists already; the chosen candidate or assembly is then kept and installed by the
   first run after that file is moved aside, without building or assembling again. See "The fallback: other
   cutoffs and Flye" below.
7. Every consensus then gets its checks, each a `WARN`: more than `consensus_max_fraction` of `genome_length`
   (1.25), at least `consensus_shared_warn_bp` (20,000) bases in more than one contig, more than
   `consensus_max_unitigs` (100) unitigs, and, where CheckM2 assessed it, completeness under
   `consensus_min_completeness` for a consensus of normal size (a small one gets s12's size `WARN`).

`min_search/summary.tsv` has one row per sample (the checks, whether and why it was searched, the decision, the
CheckM2 values before and after, `method` (`autocycler` or `flye`), `chosen_cutoff` for a minimum at another
cutoff, the verdict of the other cutoffs (`tier_result`) and the Flye assembly's size, contigs, circular contigs,
CheckM2 values and verdict); `min_search/<sample>/candidates.tsv` one row per candidate, with its size, contigs,
unitigs, shared sequence, CheckM2 values and why it was or was not acceptable, and
`min_search/<sample>/fallback_candidates.tsv` the same for the fallback (`method`, `cutoff`). `s19_aggregate` does
not split a Flye assembly into chromosome and plasmids (Autocycler's clusters, which it reads for that, belong to
the consensus that was replaced) and writes the method in the `assembly_method` column of `reports/metrics.tsv`;
the report's main assembly table shows `Flye (s11b)` or the minimum with its cutoff ("Report").

On copies of run 20250430_1510 the stage searched 12 samples, replaced 6 consensus genomes and kept Autocycler's
for the other 6. Among its events (`<run>` is the output folder):

```
G0032_i2: --min_assemblies 3: 2050018 bp in 1 contigs, CheckM2 99.93/0.15 replaces Autocycler's consensus (15070 bp, CheckM2 7.51/0.02); Autocycler's result is kept in <run>/min_search/G0032_i2/default
G0075_i4: no lower --min_assemblies (5 4 3 2) gave a consensus at least 90 % complete with at most 1 % contamination; Autocycler's consensus is kept (211180 bp, CheckM2 12.70/0.00). Candidates: <run>/min_search/G0075_i4/candidates.tsv
Helper_aerob: 35069 bp of the consensus are in more than one contig (3 pairs of contigs; largest 124+33: 21059 bp). See README, Consensus checks and the cluster minimum
```

`s19_aggregate` logs a `WARN` for a consensus under `consensus_min_completeness` whose sample has bins of the same
genus (GTDB-Tk's genus of the consensus, else the samplesheet's): those bins are probably the rest of the isolate,
from its reads that did not map to the consensus, not another organism (`reports/consensus_bin_notes.tsv`).
`s04_filter` warns early when the reads are short ("Read length check" below).

When few reads stay unmapped, as after a good consensus, `s14_meta_assemble` skips Flye `--meta` if the unmapped
reads hold less than 200,000 bp (the smallest bin MetaBAT2 makes). When Flye assembles nothing from them, it logs
Flye's own reason as `INFO` ("No disjointigs were assembled", "No contigs were assembled" or "No reads above
minimum length threshold"; any other Flye failure is a `WARN`). `s15_bin` skips MetaBAT2 if the meta-assembly has
less than 200,000 bp in contigs of at least `metabat_min_contig`. None of these counts as a failure. Before, Flye
failed on 139 such reads and MetaBAT2 crashed on a 21,653 bp meta-assembly.

`s15_bin` gives MetaBAT2 a fixed seed, `metabat_seed` (default 1; 0 lets MetaBAT2 choose a random seed each time, as
every version before this one did), so the same meta-assembly is binned the same way every time. On G0385_i1's
meta-assemblies in two copies of run 20250829_1136 (`bin_followup_validation/`), three runs with seed 1 gave identical
bins on each copy, as did a run with 4 threads instead of 20. With random seeds, one of the two meta-assemblies had
given 4 bins in its s15 run (the 38 *E. coli* contigs in three bins) and gave 2 bins in each of 5 later runs (the 38
in one); seed 1 gives the 4. The seed does not make the meta-assembly reproducible: Flye's meta-assembly differs
between runs, and with seed 1 the two copies' meta-assemblies give 2 and 4 bins. The *M. intestini* genome was the
same bin of 3 contigs in every run. `metabat_seed` is not in the shipped `pipeline_config.yaml`; add it there to
change it.

### Samples without a consensus

When `s12_collect` has no consensus for a sample (no cluster minimum, cutoff or Flye assembly was acceptable, see
above), `s14_meta_assemble` assembles all of its filtered reads with Flye `--meta`, and `s15_bin` bins them with the
same reads for the contig depths (`meta_flye/<sample>/reads.txt` holds the reads s14 assembled). The bins are
classified, assessed and annotated like all others (s16 to s18). `s19_aggregate` logs a `WARN` naming the sample's
bins of the samplesheet's genus, which are probably the isolate (`reports/consensus_bin_notes.tsv`), and the
report's bins table shows "all N (no main assembly)" for its reads. Before, such a sample got neither a
meta-assembly nor bins (s14: "no unmapped reads"), as nothing had been mapped. When exactly one of its bins is the
samplesheet's species with consensus quality, `s17b_bin_consensus` makes it the sample's consensus ("A bin as the
consensus", below).

In run 20250829_1136, G0385_i1 (samplesheet: *Methanocatella intestini*) had no consensus. Its 231,723 filtered
reads gave a meta-assembly of 49 contigs (7.08 Mb) and 4 bins: G0385_i1_bin.2 is *M. intestini* (GTDB-Tk), 99.78 %
complete and 0.21 % contaminated (CheckM2) in 3 contigs, and the other three bins are *Escherichia coli*
(`no_consensus_validation/`).

A missing input no longer leaves a skip marker: `s14_meta_assemble` logs a `WARN` and writes no
`.skipped_low_reads` when a sample has neither a consensus nor filtered reads, or a consensus that `s13_map_reads`
has not mapped, and `s15_bin` logs a `WARN` and writes no `.binning_done` when s14 recorded neither an assembly nor
its sentinel. A later run of the stages then assesses the sample. Before, both markers were written in these
cases too, so a run whose basecalling had failed kept them for every sample after it was repaired.

The stages that call a tool with errexit off (`set +e`) to check its exit status (s13, s14, s15 and
`s21_mijamp`) restore the earlier state afterwards. Before, `set -e` after the first sample's call left errexit on
for the samples after it, and in run 20250829_1136 the genome search of `s21_mijamp` for G0385_i1, which has no
genome, ended the stage: MIJAMP had run for 8 of the 22 samples. In such a run, regenerate the scripts with this
version and submit `s21_mijamp` again; it skips the samples MIJAMP finished. On a copy of that run it skipped the 8,
logged a `WARN` for G0385_i1 and processed the other 13. Submitting the run's own `s21_mijamp.sh` again gave the
same result there, as it reaches G0385_i1 without calling MIJAMP, but would stop again at a second sample without a
genome that follows a processed one.

#### A run made before this version

A sample without a consensus has `meta_flye/<sample>/.skipped_low_reads` ("no unmapped reads") and
`bins/<sample>/.binning_done` from the earlier version. To assemble and bin it, wait until no stage of the run is
queued or running, and move both aside together with the run-wide CheckM2 results (`s17_checkm2` assesses all
genomes again only without `checkm2/output/quality_report.tsv`; `s16_classify` classifies all genomes again by
itself when a bin has no row). The second line lists the samples concerned. The last two lines list every sample
without a consensus and, when there is one, move the SV results aside too: `s18b_sv` genotypes all samples together
and skips a run whose `sv/.complete` exists, so a consensus that `s17b_bin_consensus` installs would be left out. In
a run made with the version before this one, the samples without a consensus have their bins already; the second
line selects none of them, and only the SV results are moved aside:

```bash
R=<output-dir>
SAMPLES=$(for f in $R/meta_flye/*/.skipped_low_reads; do S=$(basename $(dirname $f)); if [ -e $f ] && [ ! -s $R/consensus/$S.fasta ] && [ -s $R/fastq_filtered/$S.fastq ] && grep -qx 'no unmapped reads' $f; then echo $S; fi; done); echo $SAMPLES
cd $R && A=before_no_consensus_$(date +%Y%m%d%H%M%S)
for S in $SAMPLES; do
  for d in meta_flye/$S bins/$S; do
    [ -e "$d" ] && mkdir -p "$A/${d%/*}" && mv "$d" "$A/${d%/*}/"
  done
done
if [ -n "$SAMPLES" ] && [ -e checkm2 ]; then mv checkm2 "$A/"; fi
NOCONS=$(for f in fastq_filtered/*.fastq; do S=$(basename $f .fastq); if [ -e $f ] && [ ! -s consensus/$S.fasta ]; then echo $S; fi; done); echo $NOCONS
if [ -n "$NOCONS" ] && [ -e sv ]; then mkdir -p "$A" && mv sv "$A/"; fi
```

Then regenerate the scripts with this version of `generate_pipeline.py` and the same arguments, and submit, the
report once more after `s21_mijamp`, which waits for it:

```bash
cd $R/submit_scripts && for s in s14_meta_assemble s15_bin s16_classify s17_checkm2 s17b_bin_consensus s18_annotate s18b_sv s18c_snv s18d_minor s18e_phava s19_aggregate s20_report s21_mijamp; do [ -f $s.sh ] && qsub $s.sh; done
qsub -hold_jid s21_mijamp s20_report.sh
```

Each stage is held (`-hold_jid`) until the stages it needs have finished; s14 and s15 skip the other samples,
`s18_annotate` annotates only the new bins and genomes, `s18b_sv` genotypes all samples again, and `s18c_snv`,
`s18d_minor`, `s18e_phava` and `s21_mijamp` add only what is missing (`s18c_snv` leaves its `snv/.complete` unwritten
while a sample has no consensus, so it runs the new sample's comparisons by itself).

These steps were tested on a copy of run 20250829_1136 (`bin_consensus_validation/`). The first block selected
G0385_i1 for both lists. s14 to s17 took 39 minutes, 32 of them GTDB-Tk for 39 genomes. s17b installed the run's
*M. intestini* bin, `G0385_i1_bin.1` (99.78 % complete, 0.21 % contamination, 3 contigs, 2,063,602 bp), polished in
2 passes (308 changes; 2,063,597 bp) in 9 minutes, and CheckM2 gave the installed genome the same 99.78 and 0.21 %.
s18 annotated it with Prokka and the samplesheet's `Mintestini.faa` and left the bin out; s18b took 32 minutes for
all samples, s18c to s18e at most 6 minutes for G0385_i1, and s21 27 minutes for the 14 samples it was missing for
(in the test with the copy's linked BAM files read in the run, see `bin_consensus_validation/README.md`; s21 now
follows such links itself, `bin_followup_validation/`). The other
21 samples kept their consensus, annotation, SV, SNV, minority-variant, PhaVa and MIJAMP results, and every genome
its GTDB-Tk classification and CheckM2 values; `report_validation/check_report.py` passes all 378 checks on the
report.

The steps of the previous version (the first block without its last two lines, then s14 to s20) were tested on a
copy of run 20250829_1136 (`no_consensus_validation/`). They selected G0385_i1 only, and s14 to s20 took 71 minutes, mostly GTDB-Tk for all 41 genomes and the annotation of the 4 new bins.
Compared with a copy given the same steps with the earlier version, where G0385_i1 got "no unmapped reads" again
and no bins, every other genome kept its GTDB-Tk classification, its bins and its row of `reports/metrics.tsv`,
except LL_i39's CheckM2 completeness (99.51 against 99.61 %), which CheckM2 itself gives either way on the same
input.

### A bin as the consensus (s17b_bin_consensus)

A sample that has no consensus but bins gets one of them as its consensus when exactly one bin qualifies.
`s17b_bin_consensus` decides once `s16_classify` and `s17_checkm2` have classified and assessed the bins. A bin
qualifies when GTDB-Tk places it in the samplesheet's genus and, when the samplesheet names a species, in that
species (GTDB suffixes such as `_A` and case are ignored), and CheckM2 finds it at least
`consensus_min_completeness` (90 %) complete and at most `min_search_flye_max_contamination` (2 %) contaminated, the
limits a Flye assembly must meet to become a consensus. For the qualifying bin the stage

1. writes the bin's contigs as the draft, `bin_consensus/<sample>/draft.fasta`, with each contig's length and
   circularity (from the meta-assembly's `assembly_info.txt`) in its header;
2. selects the sample's filtered reads whose primary alignment is on the draft (minimap2 `map-ont`, as s13), so that
   polishing reaches `polish_depth` on the bin itself rather than on all the reads of the culture;
3. polishes the draft with dorado in `bin_consensus_polish_rounds` (2) passes, as `s12b_polish` polishes a Flye
   assembly (`polish/<sample>/`, `assembly_method` `bin` in its `info.json`);
4. installs the polished genome as `consensus/<sample>.fasta` and maps the sample's reads to it as `s13_map_reads`
   does (`mapping/<sample>/`);
5. assesses it with CheckM2 and adds its row `<sample>` to `checkm2/output/quality_report.tsv`, and adds the bin's
   GTDB-Tk row as the sample's, with "classification of <bin> before polishing (s17b_bin_consensus)" before its note;
6. logs a `WARN` naming the bin, its classification, its CheckM2 values and the passes.

The later stages then treat the genome as the sample's consensus: `s18_annotate` annotates it with the samplesheet's
reference proteins and leaves the bin out, and s18b to s18e, `s19_aggregate`, the report and `s21_mijamp` use it.
Nothing is installed when no bin qualifies (`SKIP`, with each bin's reason), when more than one does (`WARN` naming
them), or when a step fails (`WARN`); the sample then keeps no consensus, as before. `bin_consensus/summary.tsv`
records each sample's decision (`has_consensus`, `none`, `ambiguous`, `installed` or `failed`) and
`bin_consensus/<sample>/info.json` the installed bin with its values before polishing. Submitted again, the stage
skips a sample it has installed and only makes up a missing mapping, CheckM2 row or GTDB-Tk row.

The genome's origin is kept in the results: `reports/metrics.tsv` gives `assembly_method` `bin` and, in its last
column `source_bin`, the bin; `s19_aggregate` does not split such a genome into chromosome and plasmids. In the
report, the assembly table shows "bin (s17b)" with the bin, its classification and CheckM2 values before
polishing, the polishing table the passes, the taxonomy table marks the classification as the bin's, and the bins
table marks the bin as installed as the consensus. `report_assembly.tsv` gives the method `bin` and the bin.

s17b's `WARN` for an installed bin is expected: it says that the sample's consensus comes from a bin. On a copy of
run 20250829_1136 (`bin_consensus_validation/`) it read

```
2026-12-16T13:12:11Z [WARN] s17b_bin_consensus G0385_i1: no consensus (s12), so s17b_bin_consensus installed its bin: G0385_i1_bin.1 (Methanocatella intestini, 99.78 % complete, 0.21 % contamination, 2063602 bp) is the only bin of Methanocatella intestini with >= 90 % completeness and <= 2 % contamination; polished in 2 passes (308 changes (COMPLEX 4, DEL 7, INS 5, MNP 17, SNP 275; dorado LowVQ 17, PASS 291) in 2 passes (191 + 117) from 159,616 reads (100.08x); length 2,063,602 -> 2,063,597 bp) in 445 s, now /ebio/abt3_scratch/jmarsh/software/science/recluster/bcrel/e2e/run/consensus/G0385_i1.fasta. See README, A bin as the consensus (s17b_bin_consensus)
```

The stages before s17b still log that the sample has no consensus, for example `s16_classify` ("G0385_i1: missing
consensus (...), excluded from GTDB-Tk"); those `WARN`s are expected too. The reads s17b takes as the bin's include
reads of the genome's own repeats that Flye put into separate contigs; on that copy, 188,861 reads, 1.06 % more
than s15's mapping to the whole meta-assembly placed on the bin, all of them included.

A bin's number can change when s14 and s15 run again: Flye's meta-assembly differs from run to run, and its bins with
it (s15's fixed MetaBAT2 seed makes the binning of one meta-assembly reproducible, not the meta-assembly; "Consensus
checks and the cluster minimum"). s17b chooses by classification and quality, so the number does not matter; the
*M. intestini* genome of G0385_i1 was `G0385_i1_bin.2` on one copy of run 20250829_1136 and `G0385_i1_bin.1` (the
same contigs) on another.

`bin_consensus` and `bin_consensus_polish_rounds` are not in the shipped `pipeline_config.yaml`; add them there to
change their defaults.

| key | default | meaning |
|---|---|---|
| `bin_consensus` | `true` | give a sample without a consensus its one qualifying bin (s17b); with false there is no s17b and `s18_annotate` waits for `s16_classify` alone |
| `bin_consensus_polish_rounds` | `2` | dorado polish passes for an installed bin (1 to 5) |

For a run made before this version, follow "A run made before this version" above; its steps include s17b.

### Read length check

`s04_filter` counts each sample's reads of at least `read_long_length` (10,000 bp) and logs a `WARN` when they
cover `genome_length` less than `read_min_long_depth` (10) times. The counts are kept in
`fastq_filtered/<sample>.read_lengths.tsv` and made again when the FASTQ is newer. With few long reads only some
assemblers build the chromosome in one piece, and Autocycler's own minimum can then reject it. On run
20250430_1510 the stage warned for the 11 isolates whose consensus was under half their `genome_length` and for
3 others (G0333_i1, G0380_i2 and G0393_i1, at 5.5, 7.2 and 2.5 times), for example

```
G0317_i1: reads of at least 10000 bp cover genome_length 2000000 0.1-fold (read_min_long_depth 10); with few long reads Autocycler's default cluster minimum can reject the chromosome; s11b_consensus_check then tries lower minima. See README, Read length check
```

The warning does not tell whether a lower minimum helps: the six isolates that `s11b_consensus_check` recovered
had 0.1 to 8.8 times, the five it could not 0.3 to 0.8 times. Those five got a genome from the fallback instead, as
did G0393_i1: one at another cutoff, four from Flye ("The fallback: other cutoffs and Flye", below).

### Why the minimum is chosen per sample

`autocycler cluster` keeps a cluster only if it holds contigs of at least `--min_assemblies` assemblies (by
default a quarter of them, rounded, at least 2). With short reads only a few assemblers build the chromosome in
one piece; for G0032_i2 three NextDenovo contigs out of 32 assemblies. The chromosome cluster then fails, while a
high-copy element that every assembler builds passes and becomes the whole consensus. In run 20250430_1510, 11
of 24 consensus genomes were under half their `genome_length`, and 8 of them were only 1 or 2 circular elements
of 9 to 247 kb. A lower minimum is not better in general: at 2, 8 of these 11 had 5 to 35 % CheckM2 contamination
(overlapping clusters, sequence twice). The minimum that works differs from sample to sample (2 to 3 for
G0032_i2, only 5 for G0361_i1, none for five of them), so no single value can be set before a run; it has to be
chosen from each sample's clustering, which is what the stage does.

### The fallback: other cutoffs and Flye

For five isolates of run 20250430_1510 no minimum is acceptable (G0075_i4, G0174_i2, V356_i4, G0416_i3,
G0391_i2): their consensus is a 188 to 247 kb element, 12 to 14 % complete, while their Methanocatella bins are
75 to 87 % complete (G0416_i3 26.8 %). Their reads of at least 10 kb cover the genome 0.3 to 0.8 times, and their
assemblers split the chromosome in different places. G0393_i1's consensus is 86.21 % complete in 385 unitigs; its
culture holds a second organism (UBA5409). What Autocycler can still change was tried on copies of their input
assemblies (`flye_fallback_validation/README.md`; 24 to 30 builds per isolate and input set, every
`autocycler cluster --cutoff` of 0.1, 0.15, 0.2, 0.25, 0.3 and 0.4 with every minimum from Autocycler's own down
to 2, on the run's input and on s07 output without the 25-contig cap, without the partial miniasm assemblies, and
both):

- Without the cap or without miniasm, Autocycler's own consensus stays the same small element.
- G0174_i2 is recovered by `--cutoff` 0.25 to 0.4 with minimum 3 (2,056,122 bp in 2 circular contigs, CheckM2
  99.97/0.29). G0391_i2 is recovered only in part by `--cutoff` 0.15 with minimum 3 (93.91/0.40 in 78 contigs).
  V356_i4 is recovered by minimum 2 at `--cutoff` 0.1 to 0.15, and only without miniasm or the cap (99.76/0.13 in
  34 contigs).
- No build of G0075_i4 or G0416_i3 is acceptable; the best were 93.40/1.54 and 92.24/3.09.
- For G0393_i1 `--cutoff` 0.1 with minimum 3 gives 2,147,577 bp in 75 contigs, 99.96/0.71: the methanogen alone.

A Flye assembly of all filtered reads (`flye --nano-hq`, 4 to 13 minutes per isolate on 8 threads) gives G0075_i4,
V356_i4 and G0416_i3 a genome of 99.79 to 99.93 % in 2 to 5 contigs, G0391_i2 one of 99.96 % at 1.22 %
contamination, and G0393_i1 both organisms (3.65 Mb, 30.58 % contamination). No single option recovers all six, so
the fallback builds the other cutoffs and Flye's assembly for such a sample and installs the best acceptable one
(step 6 above). A Flye assembly may have up to `min_search_flye_max_contamination` (2 %): the 11 complete consensus
genomes of the same species in this run have 0.10 to 0.77 %, no contig of G0391_i2's assembly shares 5 kb or more
with another, and a culture of two organisms stays far above it. Minima at other cutoffs keep the 1 % of the
search, as lower minima and other cutoffs make overlapping clusters.

On a copy of the run as 34de4bb left it ("A run made before the fallback" below, 8 slots), the fallback built 155
candidates at the other cutoffs in 2,096 s (75 of them of at least half of `genome_length`, assessed by CheckM2 in
7 minutes), ran Flye for the six in 3,011 s, and chose:

| sample | Autocycler's consensus (CheckM2) | other cutoffs: acceptable of built | Flye assembly of all reads (CheckM2) | chosen (CheckM2) |
|---|---|---|---|---|
| G0075_i4 | 211,180 bp (12.70/0.00) | 0 of 25 | 2,035,161 bp in 3 contigs (99.92/0.14) | Flye |
| G0174_i2 | 191,923 bp (12.09/0.00) | 3 of 25 | 2,063,523 bp in 2 contigs, 1 circular (99.97/0.29) | `--cutoff 0.25 --min_assemblies 3`: 2,056,122 bp in 2 circular contigs, fully resolved (99.97/0.29) |
| V356_i4 | 206,552 bp (12.59/0.00) | 0 of 25 | 1,812,038 bp in 2 contigs (99.79/0.13) | Flye |
| G0416_i3 | 187,576 bp (12.24/0.00) | 0 of 25 | 2,025,600 bp in 5 contigs (99.93/0.40) | Flye |
| G0391_i2 | 246,806 bp (14.03/0.00) | 1 of 25: `--cutoff 0.15 --min_assemblies 3`, 1,971,385 bp in 78 contigs (93.91/0.40) | 2,076,411 bp in 14 contigs (99.96/1.22) | Flye |
| G0393_i1 | 1,722,507 bp in 385 unitigs (86.21/0.02) | 3 of 30 | 3,651,514 bp in 13 contigs (100.00/30.58: both organisms) | `--cutoff 0.1 --min_assemblies 3`: 2,147,577 bp in 75 contigs (99.96/0.71) |

None of these Flye runs stopped with "No disjointigs were assembled", so none needed the second run. Flye's
assemblies vary a little between runs (G0391_i2: 2,076,411 bp in 14 contigs here, 2,085,166 bp in 11 contigs in an
earlier run, the same CheckM2 values). On two complete isolates Flye agrees with Autocycler's consensus:
T002_E_coli base for base (4,757,693 bp, 2 circular contigs), G0349_i1 with 2 indels in 2,047,735 bp, but as one
linear contig where Autocycler's is circular. `s12b_polish` then polishes an installed Flye assembly in two
passes ("Consensus polishing").

The files of the fallback: `min_search/<sample>/c<cutoff>_m<n>/` for each candidate of another cutoff (its
consensus files and `metrics.json`; the clustering only of a chosen one not yet installed), `min_search/<sample>/flye/`
for Flye (its own results and log in `default/`, and `asm_coverage/` for a second run, Flye's intermediate folders,
which hold alignments of all reads, removed; `runs.tsv`, each Flye run with arguments, exit code, seconds and result;
`metrics.json`; `contig_names.tsv`, the contigs' numbers and their names in Flye's assembly), and
`min_search/<sample>/fallback_candidates.tsv`. `min_search/<sample>/decision.tsv` records the method, the minimum and
cutoff of a chosen candidate, the verdicts (`tier_result`; `flye_result`: `installed`, `not acceptable: <reason>`,
`no assembly: <reason>`, `acceptable, not chosen: ...`, `not installed: <reason>`) and `fallback done`;
`min_search/<sample>/assembly_method.txt` records an installed Flye assembly (command, files, where Autocycler's
consensus went). Events in `pipeline.log` (`<run>` is the output folder):

```
G0075_i4: Flye on all its reads (<run>/fastq_filtered/G0075_i4.fastq), 8 threads
G0075_i4: Flye assembled 2035161 bp in 3 contigs (0 circular) in 323 s
G0174_i2: the consensus at --cutoff 0.25 --min_assemblies 3 (2056122 bp in 2 contigs, CheckM2 99.97/0.29) replaces Autocycler's consensus (191923 bp, CheckM2 12.09/0.00; no acceptable candidate); Autocycler's result is kept in <run>/min_search/G0174_i2/default
G0391_i2: the Flye assembly (2076411 bp in 14 contigs, 0 circular; CheckM2 99.96/1.22) replaces Autocycler's consensus (246806 bp, CheckM2 14.03/0.00; no acceptable candidate); Autocycler's consensus files are kept in <run>/min_search/G0391_i2/default
```

The fallback's verdict is final: later runs neither search, build nor assemble such a sample again. A choice that
was not installed because `consensus/<sample>.fasta` existed is installed by the next run once that file is moved
aside, without building or assembling again; a Flye that could not be started (environment, reads missing) is tried
again when no candidate of another cutoff was acceptable. To start a sample over, move `min_search/<sample>` aside.

#### A run made before the fallback

Samples that an earlier version kept (`decision keep` in `min_search/<sample>/decision.tsv`) are not searched
again: the next `s11b_consensus_check` gives them the fallback directly. Their consensus was collected already,
so the fallback first reports what it would install (the `WARN` "... would replace Autocycler's consensus ..., but
consensus/<sample>.fasta was already collected"; `decision not installed` in their `decision.tsv`); move aside
what was made from those consensus genomes and submit `s11b_consensus_check` to `s21_mijamp`:

```bash
R=<output-dir>
# 1. regenerate the scripts with this version (same generate_pipeline.py arguments), wait until no stage of the
#    run is queued or running, then run the checks alone: the samples kept before get the fallback
cd $R/submit_scripts && qsub s11b_consensus_check.sh
# 2. when it has finished: the samples whose fallback result would replace the consensus
SAMPLES=$(awk -F'\t' '$1 == "decision" && $2 == "not installed" {print FILENAME}' $R/min_search/*/decision.tsv | sed 's#/decision.tsv$##; s#.*/##')
echo $SAMPLES
# 3. move aside what was made from their consensus (as in "Consensus smaller than the genome", but their
#    autocycler/ and min_search/ folders stay)
cd $R && A=before_fallback_$(date +%Y%m%d%H%M%S)
for S in $SAMPLES; do
  for d in consensus/$S.fasta polish/$S mapping/$S meta_flye/$S bins/$S bakta/$S bakta/${S}_bin.* minor/$S phava/$S mijamp/$S; do
    [ -e "$d" ] && mkdir -p "$A/${d%/*}" && mv "$d" "$A/${d%/*}/"
  done
done
for d in gtdbtk checkm2 sv snv; do [ -e "$d" ] && mv "$d" "$A/"; done
# 4. submit s11b to s21: s11b installs the fallback's results (without building or assembling again), s12 collects them
cd $R/submit_scripts && for s in s11b_consensus_check s12_collect s12b_polish s13_map_reads s14_meta_assemble s15_bin s16_classify s17_checkm2 s18_annotate s18b_sv s18c_snv s18d_minor s18e_phava s19_aggregate s20_report s21_mijamp; do [ -f $s.sh ] && qsub $s.sh; done
```

### Validation

`min_search_validation/README.md` has the scripts, rules and tables. In short:
- Retrospective, run 20250430_1510 (24 isolates): every minimum of every isolate was built (149 builds) and
  CheckM2 assessed 64 candidates. The rule installs 6 (G0361_i1 5, G0032_i2 3, G0065_i2 3, LL_i39 3, G0317_i1 3,
  Helper_aerob 3; 99.1 to 100 % complete, 0.1 to 0.74 % contamination). It keeps Autocycler's consensus for the
  other five isolates under half their `genome_length`, whose candidates were all at most 62.23 % complete or
  2.63 to 34.77 % contaminated. Helper_aerob's choice covers 99.07 % of the complete genome of the same strain
  (Helper_anaerob) at 0.99993 identity. Of the 13 isolates whose consensus was at least half their
  `genome_length`, only G0393_i1 (86.21 % complete) is searched, by completeness, and its consensus is kept: its
  candidates were 99.97 to 100 % complete with 2.25 to 40.33 % contamination, or at most 22.02 % complete.
- The rule was written after part of these data had been seen (the minima chosen by hand and 13 of the 64
  CheckM2 values), and its tie tolerance was changed from 0.5 to 1.0 after G0065_i2; it is not a blind test.
- The stage on copies of the 24 isolates' Autocycler folders (8 slots, 26 minutes): CheckM2 for the 24 consensus
  genomes (the values of the run's own `s17_checkm2`), 12 samples searched (11 by size, G0393_i1 by
  completeness), 58 candidates built in 1,176 s, and the same 6 minima installed as above with the same CheckM2
  values; the other 18 autocycler folders stayed byte for byte, Autocycler's own results are in `default/`. Run
  again, the stage searched nothing, ran no CheckM2 and changed nothing (30 s); `s09_cluster` kept the six
  clusterings without a `WARN`, and `s12_collect` logged its size `WARN` only for the five samples still small.
  The final code repeated this test with the same decisions, metrics and CheckM2 values (26 minutes, candidates
  built in 1,091 s; run again 22 s, nothing changed).
- The stage on copies of 16 samples of three other runs (E. coli, Segatella, three Methanobrevibacter species,
  Christensenella; 4.5 minutes): none was searched (all at least 93.78 % complete and 0.95 of `genome_length`),
  nothing changed, CheckM2 equal to each run's own values. The checks reported 3 consensus genomes in 272 to 440
  unitigs and 6 with 35 to 203 kb in more than one contig.
- `min_search_validation/checks/test_min_search.py` tests the engine without Autocycler or CheckM2 (29 checks).
- The fallback (`cutoff_tier_validation/README.md`), on a copy of run 20250430_1510 as 34de4bb left it, by the
  steps of "A run made before the fallback" as written (8 slots): step 1, `s11b_consensus_check` alone (94
  minutes), sent the six samples that 34de4bb had kept to the fallback (155 candidates at the other cutoffs, Flye
  for the six) and chose as in the table above, each `decision not installed` with its `WARN`; step 3 moved 2,270
  files of the six aside; step 4 (`s11b_consensus_check` to `s21_mijamp`, 15 stages) installed the six choices
  without building or assembling again (56 s) and finished every stage without `FAIL`. CheckM2 (s17) of the six
  consensus genomes is the fallback's, 84.24 (G0393_i1) to 99.74 % of their reads map to them, and their only bins
  are of the second organism of three cultures (UBA5409 in V356_i4, G0416_i3 and G0393_i1, 39.12 to 97.74 %
  complete); the other 18 samples' outputs stayed as they were, and the report passed
  `report_validation/check_report.py` (333 checks).
- Three times in these tests the scheduler killed GTDB-Tk for its memory: before any summary was written (the
  first attempt of step 4; `s18_annotate` then annotated archaea again with Bakta), and twice while it placed the
  bacteria with the run's reference data, r232, after writing the archaeal summary, which `s16_classify` took for a
  finished run (12 pplacer threads: killed at 481 GB with 8 slots of 40 GB and at 1.02 TB with 8 slots of 100 GB;
  with `gtdbtk_pplacer_cpus: 1` it finished at 310 GB). Now `s16_classify` classifies again unless every genome has
  a row in a summary, and `s18_annotate` stops while one has none (`cutoff_tier_validation/README.md`, 5. and 6.).
- A fresh run of the affected isolates from s07 with the Plassembler filter (the six, G0361_i1 and two complete
  controls; s07 to s12): the same six choices (G0391_i2's Flye assembly 3 bp and G0393_i1's candidate 1 bp
  shorter, with the same CheckM2 values), G0361_i1's minimum 5 and the controls' consensus genomes as in the run.
- The 16 samples of three other runs: none searched, so no fallback, and nothing changed.
- `cutoff_tier_validation/checks/test_cutoff_tier.py` (34 checks) and
  `flye_fallback_validation/checks/test_flye_fallback.py` (35 checks) test the fallback with stand-ins for
  Autocycler, Flye and CheckM2: the choice between the other cutoffs and Flye (ties, the two contamination limits,
  a mixed culture), a collected consensus, samples kept by an earlier version, reruns, a Flye that cannot be
  started, the retry after "No disjointigs were assembled", and the rollback of a failed installation.
- `flye_fallback_validation/README.md` has the tests that led to the fallback: Autocycler's options (773 builds)
  and Flye on copies of the six isolates.

### Settings

| key | default | meaning |
|---|---|---|
| `autocycler_min_search` | `true` | search lower minima where the consensus fails; `false`: the checks only |
| `min_search_cutoffs` | `[0.1, 0.15, 0.25, 0.3, 0.4]` | where no minimum is acceptable, every minimum is also built at these `autocycler cluster --cutoff` values (0.2, Autocycler's own, is left out); `[]`: none |
| `min_search_flye_fallback` | `true` | where no minimum is acceptable, also a Flye assembly of all reads (`conda_env_flye_meta`); the best acceptable candidate or assembly replaces the consensus; `false`: no Flye |
| `min_search_flye_max_contamination` | 2.0 | highest CheckM2 contamination of an acceptable Flye assembly |
| `consensus_min_fraction` | 0.5 | a consensus under this fraction of `genome_length` is searched (and gets s12's `WARN`); 0 turns both off |
| `consensus_min_completeness` | 90 | a consensus under this CheckM2 completeness is searched; a candidate needs at least this |
| `min_search_max_contamination` | 1.0 | highest CheckM2 contamination of an acceptable candidate |
| `min_search_min_gain` | 10 | an acceptable candidate is at least this much more complete than Autocycler's consensus |
| `min_search_tolerance` | 1.0 | candidates within this of the best completeness − 5 × contamination are compared by contiguity |
| `consensus_max_fraction` | 1.25 | `WARN` above this fraction of `genome_length` (0 = off; otherwise at least 1) |
| `consensus_shared_warn_bp` | 20000 | `WARN` when at least this many bases are in more than one contig (0 = off) |
| `consensus_max_unitigs` | 100 | `WARN` above this many unitigs (0 = off) |
| `read_long_length`, `read_min_long_depth` | 10000, 10 | s04's `WARN` when reads of at least this length cover `genome_length` less than this many times (0 = off) |

With the search on, the stage runs CheckM2 (`conda_env_checkm2`, `checkm2_db`, `checkm2_threads`) and takes the
memory of `sge_h_vmem_gtdbtk`. In the retrospective sweep (2 slots per isolate) building all candidates of an
isolate took 15 to 758 s (the most for Helper_aerob, 5 Mb, 6 candidates); CheckM2 comes on top. The fallback
builds its candidates of other cutoffs like those of the search (on 8 slots two at a time: 145 to 1,765 s per
isolate for 25 or 30 candidates in run 20250430_1510, the most for G0393_i1, a two-organism culture) and runs Flye on
`sge_pe_parallel` threads, one sample after another: 4 to 13 minutes per isolate (2 Mb methanogens) on 8 threads
and at most 5.7 GB of memory. For the six isolates of that run the stage took 94 minutes on 8 slots.

### Limits

- The thresholds come from one run: 24 isolates, most of them methanogens of about 2 Mb. The other runs had no
  failed consensus, so how the search does on failures of other genomes is not known yet.
- Sequence in two contigs can be an error (two clusters that overlap) or biology: an element present both in the
  chromosome and as its own circle, or a long repeat shared by two replicons. The `WARN` names the largest shared
  pair; reads spanning the junctions tell the two apart.
- CheckM2's completeness can be less exact for lineages far from its training genomes; the size trigger stays on
  for that reason.
- 1 % contamination still lets some sequence be in two contigs: Helper_aerob's choice has 0.77 % of its genome
  twice (35 kb between contigs, which the checks report). The next candidate, minimum 4, had 0.18 % twice (5 kb
  between contigs) but was 92.35 % complete; completeness was preferred because a missing part also ends up as a misleading bin.
- A chosen consensus can still be in many pieces (G0317_i1 and Helper_aerob: 157 unitigs); the checks report it.
- Where no minimum works (five isolates of 20250430_1510), the reads were short: reads of at least 10 kb covered
  their genomes 0.3 to 0.8 times. Short reads alone do not decide it (G0317_i1 was recovered at 0.1 times), but
  longer reads are what these samples need. The fallback recovered all five (one at another cutoff, four by Flye).
- A Flye assembly comes from one assembler, not from the agreement of several. On the complete isolates
  T002_E_coli and G0349_i1 it differs from Autocycler's consensus by nothing and by 2 indels; on G0174_i2, V356_i4 and
  G0391_i2 it differs from the acceptable Autocycler builds of the option sweep by 3.15 to 10.87 per 100 kb, and
  which of the two is right there is not known. `s12b_polish` polishes it in two passes by default; in the two
  Flye assemblies that could be tested with 100× of reads not used for polishing, that left 6 of 82
  disagreements with those reads ("Consensus polishing").
- A Flye assembly may have up to 2 % contamination where Autocycler's candidates have 1 %. G0391_i2's assembly
  (99.96 % complete, 1.22 %) passes only because of that; where its 1.22 % comes from is not known. A Flye assembly
  of a culture of two organisms holds both (G0393_i1: 1.46 Mb of the second organism, 30.58 % contamination) and is
  rejected; a culture whose second organism makes less than about 2 % contamination would pass with it.
- The other cutoffs cost builds: 155 for the six isolates of 20250430_1510 (2,096 s on 8 slots, 77 to 249 MB per
  sample in `min_search/`), on top of the search of minima. They are built only for samples for which no minimum
  at the default cutoff is acceptable. A mixed culture's methanogen came out in 75 contigs (G0393_i1).
- After a Flye assembly is installed, Autocycler's clustering of the sample is still in `autocycler/<sample>/`.
  `s19_aggregate` therefore does not split a Flye assembly into chromosome and plasmids, and `assembly_method` in
  `reports/metrics.tsv`, `method` in `min_search/summary.tsv` and `consensus_assembly_method: flye` in the yaml say
  that it is Flye's.

## Consensus smaller than the genome

`s12_collect` compares each consensus with the sample's `genome_length`. When the consensus is under
`consensus_min_fraction` of it (default 0.5; 0 turns the check off), the stage logs a `WARN` such as

```
G0032_i2: consensus is 15070 bp in 1 contigs, 0.8 % of genome_length 2000000; Autocycler passed 1 of 82 clusters with min_assemblies 8 (automatic, 32 assemblies); longest failed clusters (median length, assemblies): 2041579 bp in 7, 1995435 bp in 1, 1610799 bp in 1. See README, Consensus smaller than the genome
```

With `autocycler_min_search` on (the default), `s11b_consensus_check` has already tried the lower minima
for such a sample (previous section); the `WARN` then ends with "s11b_consensus_check found no acceptable lower
minimum" and names the table of its candidates, and the minimum it reports is the one in use (`chosen by
s11b_consensus_check` when that stage chose it). Setting `autocycler_min_assemblies` for a sample chooses its
minimum by hand, as below, and the stage then leaves it alone.

The usual cause is Autocycler's cluster QC. `autocycler cluster` keeps a cluster only if it holds contigs
from at least `--min_assemblies` assemblies (by default a quarter of them, rounded, at least 2) and is not
contained in another passing cluster. When the assemblers split the chromosome in different places, no
chromosome cluster reaches that minimum, while a small element that many assemblers built alike passes and
becomes the whole consensus. The clusters are in `autocycler/<sample>/clustering/` (`qc_pass/` and
`qc_fail/`; the lengths of a cluster's contigs are in its `1_untrimmed.yaml`).

If a failed cluster holds the chromosome (a median length near `genome_length`, and contig lengths that
agree), a lower minimum for that sample lets a chromosome cluster pass:

```yaml
autocycler_min_assemblies:
  G0032_i2: 3
```

A single number sets it for every sample; unset keeps Autocycler's own value. The best value has to be
tried. The minimum applies to every cluster of the sample: others found in at least that many assemblies
pass as well, unless they are contained in a passing cluster, and clusters that overlap only in part both
pass, so that the consensus holds the shared sequence twice. Autocycler also keeps splitting clusters while
its clustering score improves, and that score depends on the minimum, so the clusters themselves change
with it. For G0032_i2 above, 4 to 7 passed the cluster of 7 assemblies, whose consensus came out in 19
pieces holding the sample's 15 kb element twice; 3 passed a cluster of 3 assemblies alone, whose consensus
is one circular 2,050,018 bp chromosome carrying the element once. So make the consensus for a few values
on a scratch copy of the sample's assembly graph, in the Autocycler env (a minute or two per value, best in
a `qrsh` session), and set the value whose consensus is closest to `genome_length` in the fewest contigs:

```
T=$(mktemp -d) && cp <output-dir>/autocycler/<sample>/input_assemblies.{gfa,yaml} $T/
autocycler cluster -a $T --min_assemblies 3
for c in $T/clustering/qc_pass/cluster_*; do autocycler trim -c $c && autocycler resolve -c $c; done
autocycler combine -a $T -i $T/clustering/qc_pass/cluster_*/5_final.gfa
grep -E '^consensus_assembly_(bases|unitigs|fully_resolved):' $T/consensus_assembly.yaml
```

`fully_resolved: true` means that every passing cluster resolved into one sequence; the contig lengths are
in the headers of `$T/consensus_assembly.fasta`. A consensus clearly longer than `genome_length` usually
holds overlapping clusters. When no failed cluster is near genome size (the chromosome is in pieces in every
assembly), a lower minimum only adds pieces; such a sample needs longer reads.

`s09_cluster` keeps an existing `clustering/` and logs a `WARN` when it was made with another minimum. To
cluster samples again: set `autocycler_min_assemblies`, wait until no stage of the run is queued or running,
move aside what was made from their old consensus, regenerate the scripts with the same `generate_pipeline.py`
arguments, and submit s09 to s21. Per sample that is its clustering and consensus, mapping, metagenome
assembly and bins (s14 assembles the reads that do not map to the consensus), annotations (also of its
bins), minority variants, PhaVa and MIJAMP results; GTDB-Tk, CheckM2, SV and SNV results are made again
for all samples:

```bash
R=<output-dir>; SAMPLES="<sample> <sample>"
cd $R && A=before_recluster_$(date +%Y%m%d%H%M%S)
for S in $SAMPLES; do
  for d in autocycler/$S/clustering autocycler/$S/consensus_assembly.* min_search/$S consensus/$S.fasta mapping/$S meta_flye/$S bins/$S bakta/$S bakta/${S}_bin.* minor/$S phava/$S mijamp/$S; do
    [ -e "$d" ] && mkdir -p "$A/${d%/*}" && mv "$d" "$A/${d%/*}/"
  done
done
for d in gtdbtk checkm2 sv snv; do [ -e "$d" ] && mv "$d" "$A/"; done
```

Then regenerate, and submit:

```bash
cd $R/submit_scripts && for s in s09_cluster s10_trim_resolve s11_combine s11b_consensus_check s12_collect s12b_polish s13_map_reads s14_meta_assemble s15_bin s16_classify s17_checkm2 s18_annotate s18b_sv s18c_snv s18d_minor s18e_phava s19_aggregate s20_report s21_mijamp; do [ -f $s.sh ] && qsub $s.sh; done
```

Each stage is held (`-hold_jid`) until the stages it needs have finished, and the per-sample stages skip the other
samples.

## Output layout

```
<output-dir>/
├── pipeline.log                   # unified event log
├── pipeline_summary.txt           # s20_report — latest attempt of each stage
├── basecalled/basecalls.bam       # s01_basecall (split basecalling: s01b_merge_bam)
├── basecalled/chunks/             # split basecalling: chunk_<i>.done, summary.tsv, merged_header.sam
│                                  #   (chunk_<i>.bam until s01b_merge_bam has merged them)
├── fastq_raw/                     # s02_demux
├── bams/                          # s02b_demux_bam — per-barcode BAMs (keep MM/ML tags)
├── fastq/<sample>.fastq           # s03_rename
├── fastq_filtered/<sample>.fastq  # s04_filter
├── fastq_filtered/<sample>.read_lengths.tsv  # s04_filter — reads, bases, bases in reads >= read_long_length
├── autocycler/<sample>/           # s05_subsample, s08_compress, s09_cluster (s11b may install a candidate here)
├── autocycler/assemblies/         # s06_assemble (flat)
├── autocycler/assemblies_fasta/   # s07_organize (per-sample, length-filtered; Plassembler contigs > 2000 bp)
├── autocycler/cluster/<sample>/   # s09_cluster (symlink)
├── min_search/                    # s11b_consensus_check
│   ├── summary.tsv                # one row per sample: checks, search, decision, CheckM2
│   ├── consensus_metrics.tsv, checkm2_values.tsv, plan.tsv, engine.log
│   └── <sample>/                  # searched samples: candidates.tsv, decision.tsv, m<n>/ (each candidate's
│                                  #   consensus), default/ (Autocycler's own result, when a candidate replaced it)
├── consensus/<sample>.fasta       # s12_collect (replaced by the polished genome if s12b installs it)
├── polish/<sample>/               # s12b_polish — draft.fasta, polished.fasta, changes.tsv, info.json, round<N>/ (each pass)
├── polish/summary.tsv             # s12b_polish — what it did with each sample (polished, skipped, ...)
├── mapping/<sample>/              # s13_map_reads — mapped.bam, flagstat.txt, unmapped.fastq
├── meta_flye/<sample>/            # s14_meta_assemble — Flye --meta assembly.fasta, reads.txt (the reads it assembled)
├── bins/<sample>/                 # s15_bin — <sample>_bin.N.fa MetaBAT2 outputs
├── gtdbtk/                        # s16_classify
│   ├── batchfile.tsv              # consensuses + bins
│   └── output/                    # gtdbtk.bac120.summary.tsv, ar53, classify/, etc.
├── checkm2/output/                # s17_checkm2 — quality_report.tsv
├── bakta/                         # s18_annotate
│   ├── <genome_id>/               # Bakta (Bacteria) or Prokka (Archaea) output
│   ├── annotation_plan.tsv        # annotator and --proteins chosen per genome
│   └── proteins_prepared/         # --proteins references converted for Bakta or Prokka (cached)
├── reports/
│   ├── metrics.tsv                # s19_aggregate — long-format per-assembly metrics
│   ├── consensus_bin_notes.tsv    # s19_aggregate — bins that are probably the rest of an incomplete isolate
│   ├── report.html                # s20_report — the report (see "Report")
│   ├── report_*.tsv, read_stats.tsv  # s20_report — the report's long tables, linked from report.html
│   └── plots/completeness_vs_long_read_depth.svg  # s20_report — the report's figure
├── sv/                            # s18b_sv — structural heterogeneity
│   ├── events.tsv                 # one row per sample x locus: allele fractions, status, segment, genes
│   ├── sample_summary.tsv         # per-sample counts by status + reported events
│   ├── null_loci.tsv              # fake events used for each sample's detection floor
│   ├── summary.json               # everything above, machine-readable
│   ├── sv_genotype.log
│   └── <sample>/                  # sniffles.vcf, alleles.fasta, reads/<locus>.<allele>.txt
├── snv/                           # s18c_snv — small variants between samples and references
│   ├── comparisons.tsv            # one row per comparison (self / cross / reference)
│   ├── calls.tsv                  # every call: read support, repeat/homopolymer flags, gene effect
│   ├── plan.tsv, similarity.tsv   # chosen comparisons and all measured genome identities
│   └── <comparison>/              # calls.vcf, calls.tsv, assembly_diffs.tsv, aln.bam, ref.fasta
├── minor/                         # s18d_minor — minority variants within samples
│   ├── summary.tsv                # one row per sample: positions assessed, depth, detection floor, counts
│   └── <sample>/                  # sites.tsv, groups.tsv, summary.tsv, null_model.tsv
├── phava/                         # s18e_phava — phase variation (invertons)
│   ├── summary.tsv                # one row per sample: candidates, spanned, called by class
│   ├── invertons_called.tsv       # called invertons of all samples, linked across samples
│   ├── invertons_all.tsv          # every candidate of every sample
│   └── <sample>/                  # invertons.tsv, summary.tsv, phava_ratio.tsv, phava_IRs.tsv, phava_genes.gff
├── mijamp/<sample>/               # s21_mijamp — MIJAMP preprocessing (mapped.bam, data.bed)
├── submit_scripts/                # generated SGE scripts
├── stdout/                        # SGE per-stage stdout
├── submit_all.sh
└── pipeline_status.sh             # status of the latest attempt of each stage
```

## Report

`s20_report` writes `reports/report.html`: one self-contained page (styles and its one figure
inline, nothing loaded from elsewhere) with a run overview and a short summary of each step, one row
per sample where that fits. Tables of single calls, sites and loci are written as TSV files next to
it and linked. For run 20250430_1510 (24 samples; s18b–s18e enabled, s12b_polish not) the page has
12 tables with 218 rows in 91 KB, where the earlier report had 16 tables with 7,186 rows and 14 plots
in 6.2 MB (`report_validation/`).

| section | rows | content | from |
|---|---|---|---|
| Run overview | — | samples, filtered reads and bases, complete and closed main assemblies, samples whose genus differs from the samplesheet, bins, warnings; the key findings of every step; CheckM2 completeness against the depth in reads of at least `read_long_length` (the figure) | the sections below |
| Warnings | message group | WARN, FAIL and SCAN events of the latest attempt of each stage, grouped when they differ only in sample names, numbers or paths; stages whose latest attempt has no end | `pipeline.log` |
| Reads | sample | raw and filtered reads, Gb, depth over genome_length, read N50, depth in reads of at least `read_long_length` (red below `read_min_long_depth`) | `metrics.tsv`, s04, s05 |
| Main assembly | sample | cluster minimum (automatic, set, or chosen by s11b, with its cutoff when s11b's fallback chose another `autocycler cluster --cutoff`; `Flye (s11b)` for a Flye assembly of all reads), assemblies finished of attempted, size and % of genome_length, contigs and circular contigs, the largest contigs, CheckM2, reads mapped, the checks of s11b and s12 (with the fallback's verdict where nothing was acceptable) | `consensus/`, `min_search/summary.tsv`, `autocycler/`, `metrics.tsv` |
| Taxonomy | sample | expected and GTDB-Tk name, ANI and AF to the closest reference, match | samplesheet, `gtdbtk/output/` |
| Annotation | sample | annotator, origin of `--proteins`, CDS and CDS per Mb, pseudogenes and hypothetical proteins (Bakta), tRNA, rRNA, tmRNA, ncRNA, CRISPR | `metrics.tsv`, `bakta/` |
| Bins | sample with bins | unmapped reads, bins of the isolate's own genus (s19's note where they are probably the rest of an incomplete main assembly), other organisms with completeness and contamination | `metrics.tsv`, `consensus_bin_notes.tsv` |
| Variation | sample | counts of s18b (loci, mixtures, consensus discrepancies), s18c (self calls), s18d (sites, groups, sites outside groups, of them protein-changing) and s18e (candidates with inverted reads, called invertons), then each stage's notable calls | `sv/`, `snv/`, `minor/`, `phava/` |

Notable calls, listed on the page (all calls are in the TSV files; a list longer than 60 rows shows
its first 60):

- s18b_sv: loci of known genome versions (`sv_variant_genomes`) and mixtures.
- s18c_snv: protein-changing calls of comparisons between samples or with references that have at most
  25 calls, i.e. near-identical genomes, where each difference may matter. Self comparisons are
  counted per sample (residual consensus errors); the overview names samples with at least 10 self
  calls and more than 10 per Mb.
- s18d_minor: called sites outside any linked group that change a protein. Most minority sites lie in
  groups of sites carried by the same reads (a second version of a region: a collapsed repeat or
  paralog, an inversion, a related strain); groups are counted and the three largest named.
- s18e_phava: every called inverton.
- s12b_polish: one row per polished sample, under the main assembly, with its passes (`2 (96 + 44)`: two
  passes and the changes of each); the lead counts the Autocycler consensus genomes it skipped, or says why
  it polished nothing (`polish/summary.tsv`). `installed` is yes
  when `consensus/<sample>.fasta` is the polished genome, no when it is still the draft (review mode,
  `polish_install: false`, or installing failed) and outdated when it has changed since polishing (the
  row is then of an earlier consensus; the section's lead names these samples).

Files next to `report.html`:

| file | content |
|---|---|
| `read_stats.tsv` | reads, bases, N50 and bases in reads of at least `read_long_length` per sample, with their source |
| `report_assembly.tsv` | the main-assembly table with every value, and the method of each main assembly (`autocycler` or `flye`) |
| `report_warnings.tsv` | every event behind the warnings table |
| `report_sv_events.tsv` | `sv/events.tsv` |
| `report_polish_changes.tsv` | every change made by s12b_polish |
| `report_snv_calls.tsv`, `report_snv_genes.tsv` | every s18c call; one row per comparison and gene |
| `report_minor_sites.tsv`, `report_minor_groups.tsv`, `report_minor_genes.tsv` | every s18d site and group; one row per sample and gene |
| `report_phava_invertons.tsv`, `report_phava_minor_groups.tsv` | the candidate invertons with inverted reads; the s18d groups against the candidate invertons |

A file is written only when its stage is enabled and has results (run 20250430_1510, without
s12b_polish, has the other 11); a file of a stage that is no longer enabled is removed when the report
is written again.

Read numbers come from s04's `fastq_filtered/<sample>.read_lengths.tsv` and s05's
`autocycler/<sample>/subsample.yaml` when neither is older than the FASTQ. Otherwise the report reads
`fastq_filtered/<sample>.fastq` once and keeps the numbers in `read_stats.tsv`; the FASTQ is read again
only when its size or time changes. The 28 GB of run 20250430_1510 took 30 s in the test, with the
files copied shortly before and so partly cached; reading them from disk takes longer.

The report flags with the settings of the stages that check the same thing: `read_long_length` and
`read_min_long_depth` (s04), `consensus_min_completeness`, `consensus_min_fraction`,
`consensus_max_fraction`, `consensus_max_unitigs` and `consensus_shared_warn_bp` (s11b, s12), and
contamination above 5 % (MIMAG high quality). Complete: CheckM2 completeness at least
`consensus_min_completeness` and contamination at most 5 %; closed: complete with every contig
circular (`circular=true` in the consensus FASTA headers). genome_length and the expected taxonomy
come from the samplesheet: the generator writes them to `submit_scripts/report_samples.tsv` (from
`reports/expected_taxonomy.tsv` and s11b's sample table); a missing genome_length is taken from
`min_search/summary.tsv`.

Only `reports/metrics.tsv` (s19_aggregate) is required. An optional stage that is not enabled (s12b,
s18b–s18e) is named in the overview; an enabled stage without results gets a one-line note; a section module that cannot be
loaded is named instead of its section. To write the report again after re-running stages:
`qsub <output-dir>/submit_scripts/s20_report.sh` (after s19_aggregate). Tests: `report_validation/`.

## Stage order and hold dependencies

```
s01_basecall (GPU; basecall_split_jobs > 1: an array, one GPU job per chunk of pod5 files)
  └─ [s01b_merge_bam]  (split only: checks the chunks and concatenates them; s02 and s02b then wait on it)
  └─ s02_demux (CPU)
      └─ s03_rename
          └─ s04_filter (chopper)
              └─ s05_subsample
                  └─ s06_assemble_batch_001..NNN  (parallel)
                      └─ s07_organize  (with contig filter; Plassembler contigs > 2000 bp)
                          └─ s08_compress
                              └─ s09_cluster
                                  └─ s10_trim_resolve
                                      └─ s11_combine → s11b_consensus_check (checks; a lower cluster minimum where needed, else other cutoffs or Flye)
                                          └─ s12_collect
                                              └─ [s12b_polish]  (Flye assemblies by default, polish_flye; every consensus with polish_enabled; s13 then waits on it)
                                              └─ s13_map_reads (minimap2 → consensus)
                                          # (s02b_demux_bam runs in parallel off s01 or s01b, feeds s21_mijamp)
                                              └─ s14_meta_assemble (Flye --meta on unmapped reads; without a consensus, on all reads)
                                                  └─ s15_bin (MetaBAT2)
                                                      ├─ s16_classify (GTDB-Tk, consensuses + bins)
                                                      │      └─ [s17b_bin_consensus] (bin_consensus; waits on s16 + s17: a sample without a consensus gets its one qualifying bin, polished)
                                                      │             └─ s18_annotate (Bakta / Prokka; waits on s16 [+ s17b])
                                                      │                    ├─ s18b_sv (needs s13 mapping + s18 annotation)
                                                      │                    ├─ s18c_snv (optional; needs s13 + s18)
                                                      │                    ├─ s18d_minor (optional; needs s13 + s18)
                                                      │                    └─ s18e_phava (optional; needs s13 + s18)
                                                      └─ s17_checkm2 (consensuses + bins)
                                                                  └─ s19_aggregate (waits on s17 + s18 + s18b [+ s18c + s18d + s18e])
                                                                      └─ s20_report (HTML report)
                                                                          └─ s21_mijamp (needs s20 done AND s02b_demux_bam done)

GTDB-Tk and CheckM2 both take the raw assemblies and neither needs the other,
so they run in parallel. Annotation genuinely depends on classification —
GTDB-Tk's call decides both which annotator runs and which reference proteome
is passed to `--proteins`. `s17b_bin_consensus` needs both (a bin's classification
and quality decide whether it becomes a consensus), so annotation waits for it too.

## Demux resources and conda activation

`s02_demux` (FASTQ) and `s02b_demux_bam` (BAM) run on the CPU. With `--no-classify`, dorado demux only
splits `basecalled/basecalls.bam` by the barcode tags written during basecalling (with
`demux_reclassify: true` it re-classifies the reads, also on the CPU), so demux needs no GPU and
neither stage requests one or sets CUDA paths. Three keys set their resources; the slot count is also
the thread count of `dorado demux` and of `samtools sort` in `s02b_demux_bam`.

| key | shipped | when absent | meaning |
|---|---|---|---|
| `sge_h_rt_demux` | `"24:0:0"` | `"24:0:0"` | run-time limit; up to 24 h admits standard.q as well as long.q |
| `sge_pe_demux` | `6` | `6` | slots, and threads of dorado demux and samtools sort |
| `sge_h_vmem_demux` | `"4G"` | `"4G"` | per slot, both stages |
| `sge_h_vmem_demux_bam` | not set | `sge_h_vmem_demux` | per slot, `s02b_demux_bam` only; the generator prints a note when it is set |

Before this change `s02_demux` asked for a 20 GB GPU, 20 slots × 80G and 200 h, and `s02b_demux_bam`
for 20 slots × 100G and 200 h, so both could start only on a long.q node with 20 free slots, and
`s02_demux` only where a 24 GB card was free as well. The scheduler's records of the earlier runs
here show what they use: `s02_demux` 8 runs, at most 1 h 14 min and 1.6 GB; `s02b_demux_bam` 8 runs, at most 1 h 24 min and 15.2 GB (its `samtools sort` at 20 threads, ~768M each). Configs from before this change still set
`sge_h_vmem_demux_bam: "100G"`, which at 6 slots requests 600G; delete that line to use
`sge_h_vmem_demux`.

Every stage activates its conda environment with
`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 mamba activate <env>`. Activation runs the
environment's `activate.d` hooks, and in environments with R (`nanopore`) one of them runs
`R CMD javareconf`, which starts R. With a small `h_vmem` on a many-core node, R's multi-threaded
OpenBLAS sometimes spins indefinitely before the stage logs anything. On 2026-10-22 an `s02_demux`
at 6 × 2G on node519 (128 cores) spent 43 min 58 s in that step, with 4 h 23 min of CPU on 34 threads and 12.0 GiB reserved, at its 12 GiB address-space limit; in an earlier test on node514, activation
without the prefix did not finish within 300 s and with it took 2 s, in the same job. The
prefix applies to the activation only: bash restores the three variables when `mamba activate`
returns, so each stage's own tools keep their threading.

Rule R6 (`demux_cpu_validation/RULES.md`, fixed before the runs, with one dated amendment) tested both:

| test | result |
|---|---|
| activation on a 128-core node at 6 × 2G | on node519 the generated line activated in 2 s with the thread variables unset and in 2 s with `OMP_NUM_THREADS=3`, and left them as they were. The line without the prefix also finished, in 2 s: the stall is intermittent and did not recur on demand, so this test shows that the prefix is harmless, not that it prevents the stall |
| `s02_demux` and `s02b_demux_bam` on a node without GPUs, on rule R5's S1 basecalls | `s02_demux` ran on node524 (no GPU) in 16 s, peak 0.4 GB; `s02b_demux_bam` ran on node524 (no GPU) in 1 min, peak 1.0 GB; both exited 0 and gave the same 6 FASTQ files (36960 reads) and 6 BAMs (36960 reads), with the same read ids per file, as S1's runs on GPU nodes |

## Split basecalling across GPU nodes (s01_basecall + s01b_merge_bam)

dorado runs on one node, so a single `s01_basecall` job works through the whole run on whatever card
it gets. With `basecall_split_jobs: N` (N > 1), `generate_pipeline.py` divides the pod5 files into N
chunks of similar size, `s01_basecall` becomes an SGE array with one GPU job per chunk, and a new
CPU stage, `s01b_merge_bam`, concatenates the chunk BAMs into `basecalled/basecalls.bam`. Demux and
everything after it are unchanged. The `gpu` complex is 1 per host here, so each job runs on its own
node; as many run at once as there are free GPU nodes, and the rest queue.

1. **Plan, at generate time.** The `*.pod5` files directly inside `--pod5-dir` (the files dorado
   reads; it does not recurse) go largest first to the chunk with the fewest bytes so far, so chunk
   sizes differ by at most one file. The plan is written to `submit_scripts/s01_basecall_chunks.tsv`
   (chunk, file, bytes) and printed; for 20261012_cm_conjugation:
   `s01_basecall: 32 GPU jobs over 83 pod5 files (455.8 GB); chunks of 11.7-17.5 GB`.
2. **Chunk jobs (`s01_basecall`, array task i).** Task i links chunk i's files into
   `basecalled/chunks/pod5_<i>/` and stops if one is missing or has changed size. It runs the
   single job's dorado command (same model, modification models and kit) on that folder into
   `chunk_<i>.bam.partial`, which becomes `chunk_<i>.bam` only when dorado exits 0. Then
   `chunk_<i>.done` records the files, bytes, host, GPUs, run time and a key of the chunk's files and
   the basecalling settings. Each task logs to `pipeline.log` as `s01_basecall.<i>`, so
   `pipeline_status.sh` lists the chunks still running; its SGE log is `stdout/s01_basecall.<i>.log`.
3. **Merge (`s01b_merge_bam`, CPU, holds on `s01_basecall`).** It checks that the pod5 folder holds
   exactly the planned files and that every chunk finished under the current plan and settings and
   passes `samtools quickcheck -u`. It builds the header from chunk 1's `@HD` and `@PG`, the `@RG`
   lines of all chunks (an id must carry the same line in every chunk) and `@CO` lines that record the
   split. It concatenates the chunks in order with `samtools cat`, checks that the record count
   equals the chunks' total, and only then moves the result to `basecalls.bam`. Per-chunk reads, times
   and hosts go to `basecalled/chunks/summary.tsv`. The chunk BAMs duplicate `basecalls.bam` and are
   then deleted, unless `basecall_split_keep_chunks: true`.

| key | shipped | when absent | meaning |
|---|---|---|---|
| `basecall_split_jobs` | `32` | `1` | number of GPU jobs; `1` = one job over the whole folder and no `s01b` |
| `basecall_split_gpumem` | `"12G"` | `sge_gpumem` | `gpumem` request of each job; 12G admits the 12 GB cards as well as the 24 and 80 GB ones (and the 11 GB cards, which advertise 12G; `basecall_exclude_hosts` keeps the jobs off those) |
| `basecall_split_h_rt` | `"24:0:0"` | `sge_h_rt_gpu` | run-time limit of each job; up to 24 h admits standard.q as well as long.q |
| `basecall_split_slots` | `4` | `sge_pe_parallel` | slots of each job; dorado keeps ~4.5 cores busy, and the 12 GB nodes rarely have more free |
| `basecall_split_h_vmem` | `"80G"` | `sge_h_vmem_gpu` | per slot; must stay large (below) |
| `basecall_split_keep_chunks` | `false` | `false` | keep `basecalled/chunks/chunk_*.bam` after the merge |
| `sge_h_vmem_merge_bam` | `"4G"` | `"4G"` | per slot of `s01b_merge_bam` (4 slots) |

### GPU nodes and run time

| nodes | queue | cards per node | pod5 per hour (sup v5.2 + 4mC_5mC + 6mA) | one 14.2 GB chunk |
|---|---|---|---|---|
| node514–519 | long.q | 2 × 24 GB | 20.5 GB/h (run 20261012 on 2 × RTX A5000: 455.8 GB in 22.2 h) | 0.7 h |
| node520–523, node701–705 | long.q | 2–4 × RTX 2080 Ti, 11 GB | 6.8 GB/h with dorado 2.1.2 (run 20261020 on node703, 3 × RTX 2080 Ti: 77.3 GB in 11.4 h); excluded by default, since dorado 2.2.0 does not start there ("GPU hosts for basecalling") | 2.1 h |
| node601–609 | standard.q (≤ 24 h) | 4 × TITAN Xp 12 GB | 2.9 GB/h (measured in the validation) | 4.9 h |
| node527, node528 | standard.q (≤ 24 h) | 1–2 × 80 GB | not measured | |

- For this run's 455.8 GB, `basecall_split_jobs: 32` makes chunks of 11.7–17.5 GB (2–3 pod5
  files each). With enough free GPU nodes the basecalling ends when the slowest chunk does: the largest
  chunk takes about 0.9 h on a 24 GB node, 2.6 h on an RTX 2080 Ti node (excluded by default) and 6.0 h on a
  TITAN Xp node. The production run's single job took 22.2 h on a 24 GB node; on an RTX 2080 Ti node
  one job would take about 67 h.
- On the validation data (6.47 GB, one TITAN Xp node class), one job took 2 h 13 min
  (2.9 GB/h), three jobs 52 min (chunks of 1.7–2.5 GB), and the merge 3 s.
- More chunks than free nodes is fine: the remaining jobs start as nodes free up, and smaller chunks
  keep a chunk on a slow card from holding up the run. The generator warns when the largest chunk
  could take longer than `basecall_split_h_rt` at the slowest measured speed (2.8 GB/h).
- `h_vmem` is enforced as each job's address-space limit, and dorado's CUDA start-up needs far more
  address space than the at most ~26 GB it then uses. At 4 × 10G (40 GB), dorado stopped within
  seconds with "CUDA out of memory" on a TITAN Xp node and on an 11 GB-card node; at 4 × 80G it ran.
  The per-host `h_vmem` pools hold terabytes, so the large request does not delay scheduling.
- To keep fewer GPU nodes busy at once, cap the running tasks with `qalter -tc 8 <job id of s01_basecall>`.

### Resume and failures

| situation | what happens |
|---|---|
| a job is killed (h_rt, node failure, qdel) | it leaves only `chunk_<i>.bam.partial`; the next `submit_all.sh` basecalls that chunk again from the start |
| a pod5 file is missing or has changed size | its job stops before dorado starts (WARN and FAIL in `pipeline.log`) |
| a chunk did not finish | `s01b_merge_bam` names it and stops; `basecalls.bam` is not written |
| a chunk BAM is truncated or corrupt | the merge moves it to `chunk_<i>.bam.bad`, removes its `.done` and stops; the next `submit_all.sh` basecalls it again |
| the pod5 folder has files the plan lacks (for example, the sequencing run was still writing them) | the merge stops, since their reads would be missing. Re-run `generate_pipeline.py` with the same arguments: it keeps the finished chunks and plans only the new files into extra chunks, so the next `submit_all.sh` basecalls just those |
| `submit_all.sh` after a finished run | every job and the merge skip, since `basecalls.bam` exists |

To start over, delete `basecalled/` and `submit_scripts/s01_basecall_chunks.tsv`. While the plan's
files are unchanged, re-generating keeps the plan.

### Validation

Rule R5 (`basecall_split_validation/RULES.md`) was fixed before the runs, with two dated amendments:
A1 sets the shipped resources, A2 raises `h_vmem` after the first submission failed as described
above. It was tested on the four smallest pod5 files of 20261012_cm_conjugation (6.47 GB). Arm
S3 (3 chunks + merge), arm S1 (the single job) and, because some records differed, a second
single-job arm S1′ ran on the same node class (TITAN Xp).

| check | result |
|---|---|
| reads | the same 36960 reads in S3 and S1, each once (0 only in either) |
| records (FLAG, SEQ, QUAL, every tag incl. MM/ML, RG, barcode) | 36916 of 36960 identical; the other 44 differ only in the modification tags: ML in 44 reads (in 42 of them 1–7 per-base probabilities changed, by at most 7 of 255) and MM in 2. The single job run again (S1′) differs from S1 in the same 44 reads and from S3 in none: all 36960 S3 records equal S1′'s. These differences are run-to-run variation of the single job, not the split; R5 criterion 2 (at most 63.9) is met |
| merged file | `samtools quickcheck -u` passes; 36960 records = the 3 chunks' total = S1; all 6 read groups used are declared (the same 25 `@RG` lines as S1); `@PG` ids unique; 4 `@CO` lines |
| demux on the merged BAM | `s02_demux`: 6 FASTQ files with 36960 reads, and `s02b_demux_bam`: 6 BAMs with 36960 reads; the same read ids per file as from S1 |
| failure handling | a missing chunk, a truncated chunk and a pod5 file outside the plan each stopped the merge (FAIL, no `basecalls.bam`); a changed file size stopped its job before dorado; after the truncated chunk, re-submitting re-basecalled only that chunk and restored S1's 36960 reads; after a fifth file was added, re-generating kept chunks 01–03 and re-submitting basecalled only chunk 04, giving S1's 36960 reads plus the fifth file's 13254 (the same parent reads as production); re-submitting the finished run skipped every job and the merge |
| against the production single-job BAM (other hardware) | R5 asks for the same parent reads, and this is not met: 1 parent read is only in S3 (35 bases, mean Q 3.98) and 1 only in production (177 bases, Q 7.45). S1 differs from production in exactly the same reads, parent reads and fields, so the GPU hardware causes this, not the split. Across hardware none of the 36833 shared reads has an identical record (SEQ differs in 35020, QUAL in 36830) |

Scripts, the rule and the result tables are in `basecall_split_validation/`.

## GPU hosts for basecalling

The RTX 2080 Ti hosts (node520–523, node701–705) have 11 GB cards (11,264 MiB) but advertise
`gpumem=12.000G`, like the 12 GB TITAN Xp hosts, so a `gpumem` request cannot keep a job off them.
dorado 2.2.0 does not start the sup v5.2.0 + 4mC_5mC + 6mA model set on these cards: it exits after a
few seconds with `[error] Failed to determine safe batch size. Less than 1GB GPU memory available.`,
although 11,005 MiB are free. In run 20250430_1510, 14 of the 25 chunk jobs failed this way (10 on
node701, 4 on node520); the other 11 ran on TITAN Xp and A100 hosts and finished. In repeated probes
with this model set on node701 and node520 (2026-11-30), dorado 2.2.0 failed 7 of 7 times and 2.1.2 ran
8 of 9 times (once it aborted with exit 134).

`basecall_exclude_hosts` lists the hosts that `s01_basecall` does not run on: the single job and every
chunk job, the only jobs that request a GPU. The generator writes them into the job header,

```
#$ -l h=!node520&!node521&!node522&!node523&!node701&!node702&!node703&!node704&!node705
```

and prints them (`s01_basecall: excluded GPU hosts (basecall_exclude_hosts): node520, ...`). The
shipped config lists these nine hosts, a config without the key gets the same nine, and `[]` lets
basecalling use every GPU host. The exclusion costs capacity. With dorado 2.1.2 (the shipped
`dorado_binary`), the split run of 20261020 basecalled 9 of its 32 chunks on these hosts, all of which
finished, at 5.1–9.0 GB/h against 2.9–3.0 GB/h on the TITAN Xp hosts. If you basecall with 2.1.2,
`basecall_exclude_hosts: []` gets them back, with the occasional abort seen in the probes; in a split
run, `submit_all.sh` then repeats only the failed chunk.

A run generated before this change keeps its old scripts. Once its jobs have left the queue (or after
`qdel`), re-run `generate_pipeline.py` with the same arguments and then `submit_all.sh`: finished
chunks are kept, and only the missing ones are basecalled, now off these hosts.

### Hosts

| hosts | queue | cards | memory per card | `gpumem` advertised | basecalling |
|---|---|---|---|---|---|
| node514–519 | long.q | 2 × RTX A5000 | 24,564 MiB | 24G | yes |
| node520, node523, node703 | long.q | 3 × RTX 2080 Ti | 11,264 MiB | 12G | excluded |
| node521, node522, node701, node702 | long.q | 2 × RTX 2080 Ti | 11,264 MiB | 12G | excluded |
| node704 | long.q | not measured | | 12G | excluded |
| node705 | long.q | 4 × RTX 2080 Ti | 11,264 MiB | 12G | excluded |
| node527 | standard.q (≤ 24 h) | 2 × A100 80GB | 81,920 MiB | 80G | yes |
| node528 | standard.q (≤ 24 h) | 1 × A100 80GB | 81,920 MiB | 80G | yes |
| node601–609 | standard.q (≤ 24 h) | 4 × TITAN Xp | 12,288 MiB | 12G | yes |

The cards are from `nvidia-smi` on each host on 2026-12-01, except node516, node606 and node703, which
were full that day and are taken from the cards that the split run of 20261020 logged on them
(2026-10-22). node704 could not be measured; it advertises the same `gpumem` and queue as its
neighbours and is excluded as a precaution. Delete it from the list if its cards turn out to be larger.
standard.q accepts at most 24 h, so the single job, at `sge_h_rt_gpu: "200:0:0"`, runs only on
node514–519.

### When dorado runs out of GPU memory

When dorado exits with "Less than 1GB GPU memory available" or "CUDA out of memory", `s01_basecall`
adds a WARN line to `pipeline.log` that names the host and its cards:

```
[WARN] s01_basecall.1 dorado could not get enough GPU memory on node523 (3 NVIDIA GeForce RTX 2080 Ti, 11264 MiB): if these cards are too small for the model set, add the host to basecall_exclude_hosts and re-run generate_pipeline.py; on large cards, raise the h_vmem request (README "GPU hosts for basecalling")
```

On cards of 12 GB or more, "CUDA out of memory" came from too small an `h_vmem` in the tests here
(see "GPU nodes and run time").

### Validation

Rule R7 (`gpu_host_validation/RULES.md`) was fixed before the tests, with one dated amendment (A1).
A1 counts the queues' run-time limits in the scheduler check and records a bug that the first run
found: where `nvidia-smi` is missing, the WARN function's call to it ended the script (`set -e`). That
is fixed, and the tests were run again.

| check | result |
|---|---|
| generated scripts | for the run, disabled, split and shipped configs, every file the new generator writes is byte-identical to the merged HEAD's, except `s01_basecall.sh`, which only gains the two header lines, the WARN function (11 lines) and its one call; with `[]` the header lines are absent; all 652 scripts pass `bash -n` |
| scheduler (`qsub -w v`, nothing submitted) | 5 generated `s01_basecall.sh` × 26 GPU queue instances: all 130 verdicts as expected from the exclusion, the queue's `h_rt` and the host's `gpumem`. The two 12G scripts that exclude the nine hosts were refused on each of them with "offers only qf:hostname=<host>" (18 of 18); the run config's 20G single job was refused there for `gpumem` before the exclusion was evaluated (9); the scripts with `[]` were never refused for the host name |
| WARN line | dorado 2.2.0 without exclusion: the single job on node705 and chunk 1 of a split run on node523 exited 1 with "Less than 1GB GPU memory available" and logged the WARN line with host and cards; a single job with a model path that does not exist (dorado 2.1.2, node605, exit 134) logged none; on a log whose GPU-memory message precedes the current run, the function logs nothing |
| hosts | 25 of 26 GPU hosts measured (above); the cards are below 12,288 MiB on exactly the excluded hosts that were measured |

Scripts, the rule and the results are in `gpu_host_validation/`.

## Annotation: Bakta, Prokka, and --proteins

After GTDB-Tk classifies every assembly (consensuses and MetaBAT2 bins alike),
`s18_annotate` decides per genome:

| GTDB-Tk domain | annotator | notes                                    |
|----------------|-----------|------------------------------------------|
| Bacteria       | Bakta     | plus `--gram` / `--plasmid` if in sheet  |
| Archaea        | Prokka    | `--kingdom Archaea`                      |
| unclassified   | Bakta     | safer general-purpose default            |

Bakta runs in `conda_env_bakta` (default `prokka`) and Prokka in `conda_env_prokka`, which
defaults to `conda_env_bakta`. Current releases of the two cannot share an env (install step 3),
so a new install sets `conda_env_prokka: prokka_archaea`; an older env that holds both tools
keeps working without the key.

Every genome gets `--proteins <RefSeq type-strain proteome>` for the species
GTDB-Tk assigned. Resolution cascades:

1. an explicit `reference_proteins` in the samplesheet — your own `.faa` or
   `.gbk`, applied whether the genome is routed to Bakta or Prokka (wins)
2. exact species match in the local type-strain index
3. species match after stripping GTDB's alphabetic genus/species suffixes
   (`Methanobrevibacter_A smithii` → `Methanobrevibacter smithii`)
4. any type strain in the same genus
5. nothing — the genome is annotated without `--proteins`, and the species is
   appended to `bakta/missing_species.txt`

Without a type-strain DB, `s18_annotate` logs how many genomes go without `--proteins` (those without
`reference_proteins` in the samplesheet; a `WARN`), or an `OK` line when every genome has one.

Organism metadata (`--genus` / `--species` / `--strain`) comes from the
samplesheet for isolate consensuses and from GTDB-Tk for bins.

### Genomes whose annotator is missing

`submit_all.sh` checks at submission that `bakta` runs in `conda_env_bakta` and `prokka` in
`conda_env_prokka` (`check_annotation_env.sh`, see "Running"). Before the first genome,
`s18_annotate` repeats the check on its node and logs the versions. If one is missing it logs a
`WARN` once, for example `prokka is not installed in conda env 'prokka' (conda_env_prokka unset, so
conda_env_bakta): the 25 genomes routed to Prokka (Archaea) are not annotated ...`, and
`<genome>: not annotated, ...` for each of its genomes, which count as per-sample failures and are not
attempted. A tool that cannot be started (exit 126 or 127) is not retried without `--proteins` either,
since that cannot help; other failures with `--proteins` still are.

To annotate those genomes once the tool is installed:

1. Install it (install step 3; for Prokka also set `conda_env_prokka`), regenerate the scripts with
   the same `generate_pipeline.py` arguments, and check both annotators:
   `bash <output-dir>/submit_scripts/check_annotation_env.sh` prints an `[OK]` line for each.
2. Move aside the results of the stages that read the annotation, so they are made again with it.
   `s18b_sv` and `s18c_snv` skip while `sv/` and `snv/` hold finished results (`events.tsv` or
   `comparisons.tsv` with `.complete`), and `s18d_minor` and `s18e_phava` skip every sample with
   `minor/<sample>/.done` or `phava/<sample>/.done`:
   `mkdir <output-dir>/before_reannotation && mv <output-dir>/{sv,snv,minor,phava} <output-dir>/before_reannotation/`
   (leave out a folder whose stage is disabled).
3. Submit annotation and those stages; `s18_annotate` skips the genomes already annotated, and each
   stage waits for the ones it holds on:
   `cd <output-dir>/submit_scripts && for s in s18_annotate s18b_sv s18c_snv s18d_minor s18e_phava s19_aggregate s20_report; do [ -f $s.sh ] && qsub $s.sh; done`

`s21_mijamp` takes the annotation's `.fna`, or the consensus (the same sequences) when the `.fna` is
missing, so it need not run again.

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
floor, the status, flags, genes overlapping the variable segment
(`genes_in_consensus_segment`, from the s18 GFF; a segment that runs across the
origin of a circular contig counts the genes on both sides), the junction-mode
columns, and two columns that place the event among the genes:

| column | content |
|---|---|
| `consensus_segment` | the event's variable sequence in this sample's consensus as `contig:start-end` (1-based, inclusive; start > end runs across the origin), or `contig:p^q` when the consensus lacks that sequence (an insertion carried by part of the population, or a consensus that is the deleted version): the junction between consensus bases p and q where the sequence joins |
| `breakpoint_genes` | for a segment `start contig:S <context> \| end contig:E <context>`, for a junction `junction contig:p^q <context>`. Context: `in locus_tag(gene):product` for each gene containing the site, with ` [cut]` when the gene extends beyond the segment at that end (the breakpoint splits it); otherwise `intergenic (left <gene>, n bp; right <gene>, m bp)`: the nearest gene on each side and the number of bases between it and the site (wrapping around circular contigs) |

Genes are the GFF features other than `gene`, `region` and `source` lines (CDS, tRNA, rRNA, …), the
same features in all three columns. The report lists the loci of known genome versions and the
mixtures with their segment, genes and breakpoint genes, and counts the other statuses per sample;
every locus is in `reports/report_sv_events.tsv`.

Statuses:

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

## Consensus polishing (s12b_polish)

`s12b_polish` runs `dorado polish --bacteria` on consensus genomes after `s12_collect`, before any read
mapping or annotation uses them. Which genomes it polishes depends on how s11b obtained each one
(`consensus_assembly_method` in `autocycler/<sample>/consensus_assembly.yaml`, as s19's `assembly_method`):

- **Flye assemblies are polished by default, in two passes** (`polish_flye: true`, `polish_flye_rounds: 2`).
  s11b installs one where Autocycler's consensus is not acceptable and Flye's assembly is the best acceptable
  replacement ("The fallback: other cutoffs and Flye"). It comes from one assembler, not from the agreement
  of several. In the two Flye genomes of a copy of run 20250430_1510 with 100× of reads left over for testing,
  those reads disagreed with the drafts at 82 sites, after one pass at 14 and after two at 6 (Validation).
- **Autocycler consensus genomes are polished only with `polish_enabled: true`** (default false), in one
  pass. In the validation of that setting (rule R1, fixed before any result was seen), polishing this
  pipeline's Autocycler consensus genomes at the depth the rule selects (100×) left the differences to the
  independent references unchanged or one higher (131 → 132 summed over 4 genomes), raised the residual
  errors seen by hold-out reads from 0 to 2 (8 at 50×) and the disagreement between replicate genomes from
  7 to 8 sites. The polisher itself works: it repaired all injected errors (300/300 SNPs and 300/300
  homopolymer indels in every sample at every depth). Autocycler consensus genomes from deep sup reads had
  nothing left for it to fix. Turn it on (and re-validate with the scripts in `snv_validation/`) for drafts
  from shallower data, or run it in review mode to see where dorado disagrees with a consensus.

With the defaults the stage is part of every run and s13 waits for it. In a run without Flye assemblies it
polishes nothing, and `polish/summary.tsv` and the report say so. It needs the `snv` env (install step 9)
and dorado's polishing model in `polish_models_dir`, which `submit_all.sh` checks before it submits
anything (`check_polish_model.sh`); the shipped configuration already needs both for `s18c_snv`
(`snv_caller: INT`). `polish_flye: false` leaves Flye assemblies as they are.

### Method

1. **Genomes and passes.** When the stage runs (s11b may install a Flye assembly after the scripts were
   written), each sample's `consensus_assembly_method` decides: `flye` gets `polish_flye_rounds` passes,
   any other consensus one pass with `polish_enabled: true` and none otherwise.
2. **Reads.** A deterministic subsample of `fastq_filtered/<sample>.fastq` at `polish_depth`-fold coverage of
   the draft: a read is kept when a keyed hash of its name falls below the target fraction, so the choice
   does not depend on file order. Every pass uses the same reads.
3. **Mapping.** Pass N maps the reads to the genome of pass N−1 (pass 1: the draft) with
   `minimap2 -ax lr:hq -y`, which keeps each read's `RG` tag, and the BAM header gets one `@RG` line per read
   group with `DS:basecall_model=...`; dorado picks its polishing model from it (here the bacterial
   methylation-aware model for sup v5 reads). Reads without `RG` tags are given one read group built from
   `basecall_model`.
4. **Polishing.** `dorado polish --bacteria --any-bam --vcf` on `polish_device` (CPU by default: 276–288 s
   for both passes of a 1.8–2.1 Mb genome at 100× with 16 threads in the test below). Before the first
   sample it polishes, the stage checks that the model dorado picks is in `polish_models_dir` (as
   `check_polish_model.sh` does at submission). A missing model is downloaded once into that folder, as
   dorado would; if that fails (no internet) the stage logs one `WARN` with the `dorado download` command
   and leaves the consensus genomes unpolished.
5. **Change table.** Every record of dorado's VCF (PASS and LowQual: dorado applies both; dorado 2.2 writes
   it as `variants.vcf.gz`, earlier versions as `variants.vcf`, and both are read) is listed in the pass's
   `changes.tsv`, and applying the table to the pass's input must reproduce dorado's consensus exactly;
   otherwise nothing is installed. For each change, the table gives the reads whose sequence over the
   change ±5 bp (widened to whole homopolymer runs) matches the input (`ref_reads`) or the polished version
   (`alt_reads`). The sample's `changes.tsv` lists the changes of every pass, with the pass in a `round`
   column and positions on that pass's input.
6. **Install.** The genome of the last pass replaces `consensus/<sample>.fasta` with the same contig names
   and FASTA headers (`length=` updated) once the checksums show that each pass polished the genome of the
   pass before, unless its length differs from the draft by more than `polish_max_length_change` (in any
   pass or over all passes). A consensus that s13 mapping or annotation has already used is never replaced
   unless `polish_replace_existing: true`; move those outputs aside and re-run from s12b instead. With
   `polish_install: false` (review mode) everything is written but the consensus is kept. A re-run skips
   samples whose consensus is already the installed polished genome.

### Outputs

`polish/<sample>/`: `draft.fasta` (the consensus before polishing), `polished.fasta` (after the last pass),
`changes.tsv` (the changes of every pass, column `round`), `info.json` (depth, reads used, passes, changes
per pass in `round_changes`, checksums of the draft and the final genome), `round<N>/` for each pass (its
input `draft.fasta`, `polished.fasta`, `changes.tsv`, dorado's `variants.vcf`, `info.json`,
`minimap2.log`, `dorado_polish.log`), `stats.json`, `sub.subsample.json`, `polish.log`.
`polish/summary.tsv`: one row per sample with its assembly method, the passes and the result (`polished`,
`skipped`, `review`, `not_replaced` or `failed`) with a detail. In `pipeline.log` (test below; `<run>` is
the run folder; one `SKIP` line for each of the 20 Autocycler consensus genomes):

```
[OK] s12b_polish dorado 2.2.0+645d4e4; polishing consensus genomes from Flye in 2 passes, at 100x on cpu with 16 threads
[SKIP] s12b_polish G0174_i2 (Autocycler consensus; with polish_enabled: false only consensus genomes from Flye are polished)
[OK] s12b_polish G0416_i3 polished at 100x in 2 passes (Flye assembly): 140 changes (COMPLEX 9, DEL 19, INS 13, MNP 15, SNP 84; dorado LowVQ 14, PASS 126) in 2 passes (96 + 44) from 150,545 reads (99.91x); length 2,025,600 -> 2,025,587 bp in 288 s; draft kept as <run>/polish/G0416_i3/draft.fasta
[DONE] s12b_polish stage finished successfully
```

### Validation

**Flye assemblies (`polish_flye`).** On a copy of run 20250430_1510 whose consensus genomes of G0075_i4,
V356_i4, G0416_i3 and G0391_i2 are Flye assemblies (s11b's fallback), the generated `s12b_polish` with the
default settings polished those four in two passes each, installed the final genomes, kept the drafts and
left the other 20 consensus genomes unchanged (`flye_polish_validation/`). For each of the four, hold-out
reads (filtered reads outside the polishing subsample, the other end of the same keyed hash; up to 100×)
were mapped to the draft and to the genomes of pass 1 and pass 2, and **H**, the Clair3 PASS calls
(`--haploid_precise`), counts the sites where they disagree with the genome, as in rule R1 below. A third
pass on the same reads, outside the pipeline, shows how much the passes still change.

| sample | hold-out reads | changes, pass 1 + pass 2 | H draft | H pass 1 | H pass 2 | a third pass would change |
|---|---|---|---|---|---|---|
| G0075_i4 | 15× | 1 + 0 | 0 | 0 | 0 | 0 |
| G0391_i2 | 4× | 141 + 30 | 111 | 53 | 50 | 11 |
| G0416_i3 | 100× | 96 + 44 | 38 | 9 | 0 | 3 |
| V356_i4 | 100× | 52 + 11 | 44 | 5 | 6 | 13 |
| sum | | 290 + 85 | 193 | 67 | 56 | 27 |

G0416_i3 and V356_i4 have 321× and 254× of filtered reads, so 100× were left for hold-out: their 82
disagreements with the drafts fell to 14 after one pass and 6 after two. The second pass removed the last 9
of G0416_i3 and moved V356_i4 from 1 SNP and 4 indels to 5 SNPs and 1 indel. The other two have few reads
beyond the 100× that polishing uses: G0391_i2 105× in all, so 4× for hold-out, which still disagreed with
its draft at 111 sites, with pass 1 at 53 and pass 2 at 50 (44 of them SNPs; its assembly has 1.22 % CheckM2
contamination, and where these calls come from was not examined); G0075_i4 116×, so 15×, at which Clair3
called nothing in any version, and dorado changed one base. Over all four, two passes left 56 of the drafts'
193 disagreements and one pass 67. A second run of the test gave the same numbers.

**Autocycler consensus genomes (`polish_enabled`).** All four samples of run `20261012_cm_conjugation` (C.
minuta DSM 22607 replicates Cminuta01/02 and M. smithii T002 conjugation tubes Tube14/15; 2,491–5,074×
filtered sup reads) were polished at 50, 100, 200 and 400×. For the drafts and each depth: **Dref**, SNPs +
indels ≤ 50 bp to an independent reference (NCBI NZ_CP029256; the user's T002_i2); **Drep**, the same
between the two replicates; **H**, Clair3 PASS calls from 100× hold-out reads (disjoint from every
polishing subsample) mapped to the genome; **E**, repair of 300 injected SNPs and 300 homopolymer ±1
indels. Rule R1 picks the smallest depth within 1 of the minimum ΣDref and within 2 of the minimum ΣH, and
enables polishing only if, at that depth, ΣDref, ΣDrep and ΣH are all no worse than for the drafts.

| consensus | ΣDref | ΣDrep | ΣH | injected errors repaired | new differences after repair |
|---|---|---|---|---|---|
| draft | 131 | 7 | 0 | — | — |
| polished 50× | 131 | 7 | 8 | 2,400/2,400 | 0 |
| polished 100× | 132 | 8 | 2 | 2,400/2,400 | 0 |
| polished 200× | 139 | 11 | 1 | 2,400/2,400 | 8 |
| polished 400× | 139 | 13 | 1 | 2,400/2,400 | 10 |

Rule R1 gives `polish_depth: 100` and `polish_enabled: false`; the M. smithii pair alone fails as
well (Dref 14 vs 13, Drep 8 vs 7). Polishing changes fell into two groups: clusters of low-quality
changes that no read in the subsample supports (Cminuta02 at 50–100×: 22 and 16 changes within
1,992,128–1,992,236, QUAL 1–8; Cminuta01 at 200–400×: 4–6 changes near 1,164,700; 117–280 reads
match the draft over each window, 0–2 the polished sequence), and flips at sites where reads are
split roughly evenly between two versions (e.g. Tube15 566,069 G>A, 55 vs 45 reads). The scripts,
the pre-specified rules (`snv_validation/RULES.md`) and the result tables are in `snv_validation/`.

### Settings

`polish_flye` and `polish_flye_rounds` are not in the shipped `pipeline_config.yaml`; add them there to
change their defaults.

| key | default | meaning |
|---|---|---|
| `polish_flye` | `true` | polish the consensus genomes that s11b took from Flye; with this and `polish_enabled` false there is no s12b |
| `polish_flye_rounds` | `2` | dorado polish passes for a Flye assembly (1 to 5) |
| `polish_enabled` | `false` | also polish every Autocycler consensus genome, in one pass (default false: see Validation) |
| `polish_depth` | `100` | fold coverage of the read subsample used for polishing (rule R1: 100) |
| `polish_device` | `cpu` | `cpu`, or `cuda:all` on a GPU node (the job then requests a GPU) |
| `polish_threads` | `16` | threads for minimap2 and dorado polish (SGE slots) |
| `polish_models_dir` | `""` | folder with the dorado polishing models; empty = the folder holding `basecall_model`; must hold the model your dorado picks (`check_polish_model.sh`) |
| `polish_max_length_change` | `0.001` | refuse a polished genome whose length differs from the draft by more than this fraction (in any pass or over all passes) |
| `polish_install` | `true` | `false` = review mode: write polished genome and change table, keep the consensus |
| `polish_replace_existing` | `false` | allow replacing a consensus that s13 mapping or annotation already used |
| `sge_h_vmem_polish` | `6G` | memory per slot |
| `conda_env_snv` | `snv` | env for s12b, s18c and s18d (python ≥ 3.9, mappy, pysam, numpy, scipy, minimap2, samtools, bcftools) |

### Limits

- Flye: four genomes of one run, all of them archaea (Methanocatella intestini, V356_i4 M. smithii, by GTDB-Tk),
  polished with dorado's bacterial model; no independent reference exists for these isolates, so H counts
  disagreement with reads that polishing did not use, not errors against a known genome. The default of two
  passes rests on these four; the second pass did not help every one (V356_i4: 5 → 6).
- The passes do not converge: a third pass would still change 27 sites in the four genomes (V356_i4 13).
- Hold-out reads were 100× for two genomes only: G0391_i2 had 4× and G0075_i4 15×, too few to count small
  differences; a sample with little more than `polish_depth` of reads cannot be tested this way.
- Autocycler: one run of two species with very deep reads; drafts from shallower data may carry errors that
  polishing fixes. Re-validate before enabling.
- NZ_CP029256 differs from both C. minuta consensus genomes at 59 sites whatever the polishing, and
  whether T002_i2 was assembled independently of this run is not known; Dref measures change, not
  absolute accuracy. H and Drep alone already rule out polishing Autocycler genomes at the selected depth.
- Polishing ignores circularity: reads crossing the start of a circular contig are split, so a few
  hundred bases at contig ends get slightly lower depth.

## Small variants between samples and references (s18c_snv)

`s18c_snv` finds SNPs and short indels (i) between each sample's reads and its own consensus (`self`:
residual consensus errors and majority/minority swaps), (ii) between samples of the run whose
consensus genomes are near-identical (`cross`: replicates, a parent and its mutants) and (iii)
against external genomes listed in `snv_references` (`reference`). The caller configuration and read depth were chosen by validation (rule R2, fixed before any result): **INT** (Clair3 ∩ dorado polish) at **25×** found 3,599/3,600 variants introduced into the tuning genomes and 3,600/3,600 in the held-out genomes, with 0 false positives.

### Method

1. **Plan.** Every pair of consensus genomes (and every sample against every reference) is first
   compared by k-mer containment; plausible pairs are aligned (minimap2 asm5) to get the identity
   over small differences (mismatches and indels ≤ 50 bp; larger indels count as unaligned) and the
   aligned fraction of both genomes. Samples with identity ≥ `snv_cross_min_identity` (0.999) over
   ≥ `snv_cross_min_aligned` (0.9) of both genomes form groups; within a group, the first sample in
   samplesheet order is the reference for the others. A reference genome is used for a sample whose
   consensus matches it at ≥ `snv_ref_min_identity` (0.99) over ≥ `snv_ref_min_aligned` (0.8) of the
   sample. All measured values, used or not, are in `snv/similarity.tsv`.
2. **Reads.** For each comparison, a deterministic `snv_depth`-fold subsample (relative to the
   comparison genome) of the sample's filtered reads, mapped with `minimap2 -ax lr:hq` keeping the
   read groups (as in s12b).
3. **Calling.** The configuration in `snv_caller`: `C3P` = Clair3 `--haploid_precise`; `C3AF` =
   Clair3 diploid model, a heterozygous call becomes the ALT allele if its allele fraction is
   ≥ `snv_clair3_min_af` (0.65) and is dropped otherwise; `DP` = `dorado polish --bacteria --vcf`;
   `INT` / `UNI` = intersection / union of C3AF and DP. PASS calls only, normalised with
   `bcftools norm -m -any`. With `DP`, `INT` or `UNI` the polishing model is checked before the first
   comparison, as in s12b: when it is missing and cannot be downloaded on the node, one `WARN` gives the
   `dorado download` command and no comparison is run.
4. **Annotation.** For every call: reads supporting the reference and the alternative allele on each
   strand (exact match of the read over the call ±5 bp, widened to whole homopolymer runs), whether it
   lies in a repeat (self-alignment ≥ 300 bp at ≥ 85 % identity), the homopolymer length, the gene and
   its effect (translation table 11; `self`/`cross`: the reference sample's Bakta/Prokka annotation;
   `reference`: the reference's own GFF if given, otherwise the sample's annotation lifted over by
   whole-genome alignment), and `assembly_diff`: whether the two assemblies themselves differ at that
   position. A call where the assemblies agree, or an assembly difference without a call, marks a
   site to inspect.

### Outputs

`snv/comparisons.tsv` (one row per comparison: kind, depth, calls by type, protein-changing calls,
agreement with assembly differences, identity), `snv/calls.tsv` (all calls, columns as above),
`snv/plan.tsv`, `snv/similarity.tsv`, and per comparison `snv/<comparison>/` with `calls.vcf`,
`calls.tsv`, `assembly_diffs.tsv`, `aln.bam` (the subsampled reads; open in IGV with `ref.fasta`),
`info.json` and logs.

Every call carries the gene it falls in, or for an intergenic call the nearest gene and its distance
(`locus_tag`, `gene`, `product`, `effect`, `aa_change`); on a contig without annotated features (a
sample without annotation) the effect is `no_annotation`. The report shows the comparisons between
samples and with references, the number of self calls per sample, and the protein-changing calls of
comparisons with at most 25 calls (near-identical genomes). Every call is in
`reports/report_snv_calls.tsv`, and `reports/report_snv_genes.tsv` has one row per comparison and gene
with the number of calls, their effects and the protein changes.

### Validation

Truth came from mutated references: each sample's genome received 1,500 SNPs and 300 indels
(1–20 bp; half change a homopolymer by ±1–2 bp; 10 % in repeat-masked regions), and the sample's own
reads were mapped to the mutated genome at 10, 25, 50 and 100-fold, so every introduced change is a
variant carried by all reads. Five configurations were scored with vcfdist (PASS calls; SNPs and
indels together). Tuning samples Cminuta01/02 chose the configuration; held-out samples Tube14/15
were never used for a choice. Rule R2: highest pooled tuning F1 at 50×, ties (|ΔF1| < 0.0005) to
higher precision, then to a single caller; `snv_depth` = smallest depth within 0.001 of the 100× F1.

| configuration | tuning F1 10× | 25× | 50× | 100× | held-out F1 10× | 25× | 50× | 100× | tuning FP at 50× |
|---|---|---|---|---|---|---|---|---|---|
| C3P (Clair3 haploid_precise) | 0.9978 | 1.0000 | 0.9999 | 0.9997 | 0.9944 | 1.0000 | 1.0000 | 1.0000 | 1 |
| C3AF (Clair3, AF ≥ 0.65) | 0.9985 | 1.0000 | 0.9999 | 0.9997 | 0.9943 | 1.0000 | 1.0000 | 1.0000 | 1 |
| DP (dorado polish) | 0.9602 | 0.9947 | 0.9935 | 0.9976 | 0.9727 | 0.9997 | 0.9997 | 0.9997 | 46 |
| **INT (C3AF ∩ DP), chosen** | 0.9979 | 0.9999 | 0.9999 | 1.0000 | 0.9946 | 1.0000 | 1.0000 | 1.0000 | 0 |
| UNI (C3AF ∪ DP) | 0.9610 | 0.9949 | 0.9935 | 0.9974 | 0.9724 | 0.9997 | 0.9997 | 0.9997 | 47 |

C3P, C3AF and INT tie at 50× (F1 0.99986); INT has the highest precision, so R2 selects
`snv_caller: INT` and `snv_depth: 25`. dorado polish alone makes false positives at every depth
(37 in the tuning samples at 25×); they cluster in the two C. minuta regions where
polishing also changed the drafts without read support (1,150–1,200 kb of Cminuta01, which also
carries many minority variants, and 1,950–2,000 kb of Cminuta02). Requiring both callers removes them.
At 25× and above, INT found every introduced SNP and indel inside repeat-masked regions. Below 25×,
every configuration misses variants. Scripts, rules and tables: `snv_validation/`.

### Settings

| key | default | meaning |
|---|---|---|
| `snv_enabled` | `true` | run s18c_snv |
| `snv_caller` | `INT` | `C3P`, `C3AF`, `DP`, `INT` or `UNI` (rule R2: `INT`) |
| `snv_depth` | `25` | fold coverage of the read subsample per comparison (rule R2: 25) |
| `snv_self` | `true` | compare each sample with its own consensus |
| `snv_cross` | `true` | compare samples whose consensus genomes are near-identical |
| `snv_cross_min_identity` | `0.999` | identity over small differences needed to group samples |
| `snv_cross_min_aligned` | `0.9` | aligned fraction of both genomes needed to group samples |
| `snv_references` | `[]` | external genomes: FASTA paths or `{fasta, gff, name}` entries |
| `snv_ref_min_identity` | `0.99` | identity needed to use a reference for a sample |
| `snv_ref_min_aligned` | `0.8` | aligned fraction of the sample needed to use a reference |
| `snv_clair3_min_af` | `0.65` | C3AF/INT/UNI: allele fraction at which a Clair3 heterozygous call becomes the ALT allele |
| `conda_env_clair3` | `clair3` | env name or absolute prefix holding Clair3 ≥ 2.0 |
| `snv_clair3_model` | `/tmp/global2/jmarsh/code/conda_envs/clair3_models/r1041_e82_400bps_sup_v520` | Clair3 model folder (r1041_e82_400bps_sup_v520) |
| `snv_threads` | `16` | threads per comparison (SGE slots) |
| `sge_h_vmem_snv` | `6G` | memory per slot |

### Limits

- Haploid calling: a site carried by part of the population is reported only once it is the
  majority in the subsample (C3P) or above `snv_clair3_min_af` (C3AF). Minority variants are the job
  of s18d_minor.
- Repeats longer than the reads (rRNA operons, IS copies) are flagged (`in_repeat`), not resolved.
- The repeat search (also behind the s18d_minor and s18b_sv masks) maps 1 kb windows, 500 bp apart,
  back to the genome: repeat copies shorter than about 1 kb are mostly not flagged (none of 600 bp or
  less in `topology_repeat_validation`), and longer copies can lose up to about 500 bp at their edges.
- Contig topology comes from the FASTA header, here and in s18b_sv, s18d_minor and s18e_phava:
  `circular=true` (or `topology=circular`), which Autocycler writes for every circular contig,
  makes the repeat search wrap round the origin; any other header, including an external genome
  without such a field, is linear. Put `circular=true` in a `snv_references` header to treat
  that genome as circular.
- Liftover covers genes in alignable regions only; genes absent from the sample are not annotated on
  the reference.

## Minority variants within samples (s18d_minor)

`s18d_minor` looks for single-nucleotide variants carried by part of a sample's population, using
the reads of the s13 mapping. Each sample is tested against its own error profile, learned from the
same reads, so systematic basecalling errors of a sequence context are absorbed into the error model
instead of being reported as variants.
Defaults were fixed before validation and accepted by rule R3 in all 48 spike-in conditions (two samples, 100–2,000×, 0.25–40 %): at most 6 false calls per condition, the 95 % interval contained the true fraction for 6,941 of 6,942 called spiked sites (true fraction ≥ 1 %), and no site inside a masked repeat was called. At ~2,000× most minority variants are found from 2 %, at ~500× from 5 %.

### Method

1. **Counts.** Bases per position and strand from reads with MAPQ ≥ `minor_min_mapq` (20) and base
   quality ≥ `minor_min_baseq` (10). Positions in repeats (self-alignment ≥ 300 bp at ≥ 85 %
   identity; round the origin of circular contigs), within `minor_end_mask` of either contig end,
   or with fewer than
   `minor_min_strand_depth` reads on either strand are not assessed.
2. **Error model.** For each strand, alternative base and sequence context (7-mer, 5-mer, 3-mer and
   1-mer, each combined with the homopolymer length), a beta-binomial error rate is fitted to all
   assessed positions of the sample after trimming outlying positions; the most specific context
   with enough positions is used.
3. **Test.** A position-base pair is a candidate when both strands are significant (p = the larger of
   the two one-sided beta-binomial p-values) and each strand carries ≥ `minor_min_alt_per_strand`
   ALT reads. Benjamini-Hochberg over all positions × 3 bases, q ≤ `minor_fdr`. Candidates with strong
   strand imbalance, or in a context enriched in candidates genome-wide (a systematic error motif),
   are removed.
4. **Fraction.** Error-corrected fraction with a Wilson 95 % interval; the detection floor is the
   smallest fraction that would reach significance at a typical assessed position.
5. **Linkage.** Sites carried by the same reads (odds ratio ≥ 20, Fisher p ≤ 1e-8, ≤ 50 kb apart)
   form groups; weaker sites on the reads of a group are reported as `linked`. A group's fraction and
   interval come from the reads covering its sites.
6. **Known versions.** If `sv_variant_genomes` lists two or more genome versions, their SNP
   differences are genotyped in every sample (`known_sites.tsv`, `known_versions.tsv`).

### Outputs

`minor/<sample>/sites.tsv` (one row per site: fraction and 95 % interval, raw fraction, background
error rate, ALT reads and depth per strand, q, context, homopolymer length, group, gene and effect;
the effect is `no_annotation` on a contig without annotated features, and s18d_minor logs a `WARN` for
a sample without an annotation GFF),
`groups.tsv` (one row per group of linked sites, last column `genes`: span, sites, reads, fraction
and interval, positions, and the genes of the group's sites as `locus_tag(gene):product [class xN, …]`
joined by ` | `, where class is the site effect or `intergenic`, an intergenic site counting for its
nearest gene), `summary.tsv` (positions assessed and masked, median depth, detection floor, counts),
`null_model.tsv` (error rates per context level), and `minor/summary.tsv` for all samples.

The report counts sites, groups and sites outside groups per sample, names the three largest groups,
and lists the called sites outside any group that change a protein. Every site is in
`reports/report_minor_sites.tsv`, every group with its genes in `reports/report_minor_groups.tsv`, and
`reports/report_minor_genes.tsv` has one row per sample and gene with the number of sites (called and
linked), their effects, the highest fraction and each protein change with its fraction (intergenic
sites count for the nearest gene).

### Validation

Real reads of Cminuta01 and Tube14 (mapped as in s13) were subsampled to 100, 500 and 2,000×. A
minor haplotype (a random set of reads, 0.25–40 % of all reads) received a non-reference base at 300
sites (200 isolated, 20 clusters of 5) plus 30 sites in masked repeats; each condition and the
unmodified reads were analysed with the production defaults. Rule R3 (RULES.md): false calls
(non-spiked positions not called in the unmodified reads) ≤ 5 % of calls (≤ 1 when fewer than 20
calls), ≥ 90 % interval coverage for spiked sites ≥ 1 %, no masked site called. Spiked sites
reported (called or linked):

| sample | depth | 0.25 % | 0.5 % | 1 % | 2 % | 5 % | 10 % | 20 % | 40 % | false calls (max per condition) | background calls in control |
|---|---|---|---|---|---|---|---|---|---|---|---|
| C. minuta 01 | 100× (median 96×) | 0/300 | 0/300 | 0/300 | 0/300 | 3/300 | 120/300 | 287/300 | 300/300 | 1 | 101 |
| C. minuta 01 | 500× (median 462×) | 0/300 | 2/300 | 3/300 | 54/300 | 268/300 | 296/300 | 300/300 | 300/300 | 0 | 277 |
| C. minuta 01 | 2,000× (median 1,848×) | 0/300 | 3/300 | 103/300 | 255/300 | 296/300 | 298/300 | 300/300 | 300/300 | 6 | 374 |
| M. smithii Tube14 | 100× (median 94×) | 0/300 | 0/300 | 0/300 | 0/300 | 6/300 | 89/300 | 283/300 | 299/300 | 0 | 1 |
| M. smithii Tube14 | 500× (median 485×) | 0/300 | 0/300 | 1/300 | 48/300 | 277/300 | 299/300 | 299/300 | 299/300 | 0 | 3 |
| M. smithii Tube14 | 2,000× (median 1,945×) | 0/300 | 21/300 | 183/300 | 280/300 | 297/300 | 299/300 | 299/300 | 299/300 | 1 | 10 |

R3 holds in all 48 conditions: 42 false calls in total (≤ 6 per condition,
false-discovery proportion ≤ 3.1 %), interval coverage 6,941/6,942, masked spiked sites
called 0/1,440, fraction error ≤ 0.22 percentage points. The unmodified reads already
carry minority variants (Cminuta01: 101–374 sites in seven linked clusters; Tube14: 1–10); these are
reported, not counted as false. Production runs subsample deeper samples to `minor_max_depth`
(2,000×), the top of the validated range. Scripts, rules and tables: `snv_validation/`.

### Settings

| key | default | meaning |
|---|---|---|
| `minor_enabled` | `true` | run s18d_minor (rule R3 met: true) |
| `minor_fdr` | `0.01` | Benjamini-Hochberg q threshold |
| `minor_min_alt_per_strand` | `3` | ALT reads needed on each strand |
| `minor_min_strand_depth` | `20` | reads needed on each strand for a position to be assessed |
| `minor_min_baseq` | `10` | minimum base quality counted |
| `minor_min_mapq` | `20` | minimum mapping quality counted |
| `minor_end_mask` | `500` | bases masked at each end of every contig |
| `minor_max_depth` | `2000` | deeper samples are read-subsampled to this mean depth (top of the validated range; 0 = all reads) |
| `minor_parallel` | `4` | samples analysed at the same time (one SGE slot each) |
| `sge_h_vmem_minor` | `8G` | memory per slot |

### Limits

- SNVs only; minority indels are dominated by homopolymer errors in nanopore reads and are not
  called.
- Barcode cross-talk places 0.1–1 % of another sample's reads in each sample: a minority variant
  near that level that matches another sample of the run should be treated as possible cross-talk.
- Repeats and contig ends are masked, so variants there are not assessed.

## Phase variation (s18e_phava)

`s18e_phava` finds invertible DNA segments (invertons): stretches between inverted repeats that part
of a population carries in the opposite orientation, such as invertible promoters that switch genes
on and off (phase variation). It measures the inverted fraction in every sample with PhaVa 0.2.3
(Chanin, West et al. 2024, *Nature* 634: 234–242, doi:10.1038/s41586-024-07970-4) and gives each inverton the genes it lies in, cuts or
could drive. The stage is optional (`phava_enabled`; off when the key is absent, on in the shipped
config).
Defaults were fixed before validation and accepted by rule R4 in both samples: at 5, 20 and 50 % inverted reads all 20 spiked invertons of each sample were called, every fraction was within 0.05 of the truth (median error at most 0.008), and the unspiked invertons called were exactly those of the control. PhaVa's own joint counts overestimated 6 of the 40 spiked invertons by 0.06–0.43, which is why every candidate with an inverted read is re-counted (step 5).

### Method

1. **Annotation for PhaVa.** `phava_tools.py gff` turns the sample's Bakta or Prokka GFF into the
   GFF that PhaVa 0.2.3 reads (`phava_genes.gff`): a `region` line per consensus contig, every
   non-pseudo CDS on its consensus contig name (contigs matched by sequence, so Bakta's renamed
   contigs are found), `locus_tag` and `transl_table` (11 when absent) on every CDS, and no FASTA
   section. PhaVa stops with an error on the unconverted Bakta and Prokka files.
2. **Reads.** The filtered reads (`fastq_filtered/<sample>.fastq`) are subsampled by a keyed hash
   of the read name to `phava_max_depth` when the sample is deeper (`subsample.json`; the method of
   s12b, s18c and s18d). PhaVa's alignment file and run time grow with depth.
3. **Candidates.** PhaVa runs EMBOSS einverted twice on the consensus (thresholds 51 and 75, repeat
   arms up to 750 bp, gaps up to 100 bp) and keeps the inverted repeats with at least 30 bp between
   them. For every candidate it builds the reference and the inverted orientation (the segment
   between the repeats reverse-complemented) with 1 kb of flank on each side.
4. **Counting.** minimap2 maps the reads to both orientations of all candidates. A read counts for
   an orientation when it aligns there with MAPQ above 2 and at most 15 % mismatches in the segment
   and in the flanks, does not also align to the other orientation, and spans the whole inverton
   with more than 20 bp on each side. `variation_wf --reportAll` reports every candidate.
5. **Re-count** (`phava_tools.py genotype`). PhaVa maps the reads to the references of all
   candidates at once. Where candidates are close, their references share flank sequence: a read
   in the reference orientation then fits two references equally well (MAPQ 0) and is not
   counted, while a read with the inverted segment fits only one. The inverted fraction is then
   inflated. In Cminuta01, PhaVa counted 23 of 89 reads inverted at 1:246,611 (25.8 %), against
   24 of 808 (3.0 %) for the same reads counted at that inverton alone; the s18d minority group
   there gives 3.0 %. Inverted reads are not lost this way, so every candidate with at least one
   PhaVa inverted read is re-counted against its own two references only. The re-count uses
   PhaVa's references, minimap2 command and counting rules, and the same reads, which are found
   through the s13 mapping (`genotype.tsv`). Calls and fractions use these counts
   (`counts_from` = `regenotyped`); PhaVa's joint counts are kept (`phava_forward_reads`,
   `phava_reverse_reads`). Without an s13 mapping the stage keeps PhaVa's counts and logs a
   warning.
6. **Call.** An inverton is **called** by either of two routes, and `call_basis` records which.
   - **Fraction rule** (PhaVa's recommended filter, unchanged): at least `phava_min_reverse_reads`
     reads carry the inverted orientation and they make up at least `phava_min_reverse_fraction`
     of the counted reads.
   - **Background test** (`phava_background_test`): the inverted reads beat the sample's own rate
     of inverted reads. That rate is estimated over every candidate from PhaVa's joint counts,
     dropping candidates significant against the running rate and recomputing, at most 5 times;
     the value used is the upper limit of the one-sided 95 % Clopper-Pearson interval on what is
     left, so a sample with no inverted read anywhere still gets a positive rate (about 3/n), and
     because joint counting inflates inverted fractions (step 5) the estimate is an over-estimate
     and the test conservative. Each spanned candidate gets the one-sided binomial tail
     `p_background`, Benjamini-Hochberg adjusted over the sample to `q_background`. The route
     calls a candidate when `q_background` is at most `phava_background_alpha`, it has at least
     `phava_min_reverse_reads` inverted reads, and `segment_copies` is 1.
   - **Why the second route.** Past about 100 counted reads the read minimum stops binding, so the
     fraction rule's floor is flat at `phava_min_reverse_fraction` however deep the library: depth
     buys precision but no sensitivity. The test reaches below it. Accepted under rule R9: at
     spiked fractions of 1 % and 2 %, 20 of 20 spiked invertons were called in every condition and
     every fraction came within 0.002 of the truth, while the fraction rule called none of them;
     in two controls never inspected beforehand every call was confirmed by an independent count
     and 40 deep candidates the pipeline calls empty came back empty. A call the fraction rule makes is
     never taken away, so turning the test off with `phava_background_test: false` reproduces the
     earlier output exactly.
   - `segment_copies`: minimap2 hits of the segment against the consensus at 90 % identity over
     90 % of its length, and exact occurrences of it and its reverse complement, whichever is
     greater. More than one means a near-identical copy elsewhere could supply the inverted reads
     by mismapping, which a genome-wide rate cannot see, so such a candidate is reported but not
     called by this route. `NA` where minimap2 could not run, which does not block a call.

   The inverted fraction is reverse / (forward + reverse) with a Wilson 95 % interval. A candidate
   that no read spans gets `NA` (PhaVa's own table writes 1 there).
7. **Gene context** (`phava_tools.py annotate`; features are all GFF lines except gene, region and
   source, labelled `locus_tag(gene):product` as in the other stages):
   - `class`: the segment against the CDS, as PhaVa does: `intragenic` (inside one CDS; the
     inversion recodes or truncates it), `gene_boundary` (overlaps a CDS in part), `intergenic`.
   - `genes_in_segment` (every feature overlapping the segment) and `breakpoint_genes` (the
     features at both ends of the segment, in the notation of s18b:
     `start C:S in X [cut] | end C:E intergenic (left A, n bp; right B, m bp)`; `[cut]` = the
     feature extends beyond the segment).
   - `left_gene` and `right_gene`: the nearest gene (CDS, tRNA, rRNA, ncRNA, tmRNA) entirely
     outside the inverton on each side, with strand and the bases between it and the inverton
     (wrapping round circular contigs).
   - `promoter_targets`: for an intergenic inverton, a flanking gene whose 5′ end faces the inverton
     within 300 bp (right gene on +, left gene on −), i.e. a gene an invertible promoter in the
     segment could switch. This is position only, not evidence of a promoter.
8. **Across samples.** `sequence_key` identifies the segment sequence in either orientation, so
   the same inverton is linked between samples even when one assembly is rotated or reverse
   complemented (`in_other_samples` of `invertons_called.tsv`).

### Outputs and statuses

Per sample, `phava/<sample>/`:

- `invertons.tsv`: one row per PhaVa candidate, in contig order.
- `genotype.tsv`: the re-count of the candidates with PhaVa inverted reads (`reads_tested`, re-counted
  and PhaVa forward and reverse reads).
- `summary.tsv`: counts for the sample.
- `phava_ratio.tsv`: PhaVa's own table.
- `phava_IRs.tsv`: the candidates with their repeat and segment sequences.
- `phava_genes.gff`: the GFF PhaVa used.
- `phava_genes.json`: the conversion counts.
- `subsample.json`: the reads used.
- `phava.log`: PhaVa's log.

Run level: `phava/summary.tsv` (all samples), `phava/invertons_called.tsv` (the called invertons of
all samples, plus `in_other_samples`) and `phava/invertons_all.tsv` (every candidate of every sample).

| column | meaning |
|---|---|
| `sample` | sample |
| `inverton` | PhaVa identifier `contig:a-b-c-d` (0-based starts, 1-based ends: left repeat a+1..b, segment b+1..c, right repeat c+1..d) |
| `contig`, `start`, `end` | the inverton, repeats included (1-based, inclusive) |
| `left_ir`, `right_ir`, `segment` | the two inverted repeats and the invertible segment between them |
| `segment_bp`, `ir_bp` | lengths of the segment and of the left repeat |
| `forward_reads`, `reverse_reads`, `counted_reads` | reads PhaVa counted in the reference and the inverted orientation, and both |
| `reverse_fraction`, `ci_low`, `ci_high` | inverted fraction and Wilson 95 % interval (`NA` without counted reads) |
| `status` | `called` (by either route); `below_filter` (inverted reads, but called by neither); `no_reverse_reads`; `not_spanned` (no read counted) |
| `call_basis` | `fraction`, `background`, `both`, or empty when not called |
| `background_rate` | the sample's estimated rate of reads in the inverted orientation (the same on every row) |
| `p_background`, `q_background` | the one-sided binomial tail at that rate, and its Benjamini-Hochberg adjusted value over the sample |
| `background_significant` | `yes` when `q_background` is at or below `phava_background_alpha`, whatever the read count |
| `segment_copies` | places the segment is found in the consensus, for the candidates the background test could call; `NA` without minimap2 |
| `counts_from` | `regenotyped` (re-counted alone, step 5) or `phava` (PhaVa's joint count; candidates without a PhaVa inverted read) |
| `phava_forward_reads`, `phava_reverse_reads` | PhaVa's own joint counts |
| `class` | `intragenic`, `gene_boundary` or `intergenic` (segment against the CDS) |
| `genes_in_segment`, `breakpoint_genes` | features overlapping the segment; features at its two ends |
| `left_gene`, `left_strand`, `left_distance` | nearest gene left of the inverton, its strand and the bases in between |
| `right_gene`, `right_strand`, `right_distance` | the same on the right |
| `promoter_targets` | flanking genes whose 5′ end faces an intergenic inverton within 300 bp, with strand and distance |
| `phava_gene_overlaps`, `phava_upstream`, `phava_downstream` | PhaVa's own gene columns (effect class of intragenic invertons; nearest genes by coordinate) |
| `sequence_key`, `key_copies` | segment sequence identifier (either orientation) and the number of candidates of the sample with it |
| `overlapping_candidates` | other candidates of the sample whose span overlaps this one (one inversion can be reported at more than one candidate) |
| `in_other_samples` | (`invertons_called.tsv`) the same segment in the other samples: status, fraction and reads |

`summary.tsv` columns: `sample`, `candidates`, `spanned` (at least one counted read),
`with_reverse_reads`, `regenotyped` (candidates re-counted), `phava_called` (calls PhaVa's joint
counts would give), `called`, `called_intergenic`, `called_gene_boundary`, `called_intragenic`,
`called_with_promoter_target`, `median_counted_reads`, `reads_used`, `depth_used`, `subsampled`,
`min_reverse_reads`, `min_reverse_fraction`, `annotation` (the GFF used or `none`),
`phava_version` and `tools_version`.

The report counts the candidates with inverted reads and the called invertons per sample and lists
every called inverton with PhaVa's joint counts beside the re-count and the genes it may act on (genes
in the segment, promoter targets, and for other intergenic invertons the nearest gene on each side).
The candidates with inverted reads (called and below the thresholds) are in
`reports/report_phava_invertons.tsv`; with s18d enabled, every s18d group with the candidate holding
most of its sites is in `reports/report_phava_minor_groups.tsv`, and the report says how many groups
lie mostly inside a candidate or a called inverton.

Reads carrying an inverted segment differ from the consensus at many linked positions inside it, so
an s18d group inside a candidate inverton may be that inversion rather than point mutations.

### Validation

Real reads of Cminuta01 and Tube14 (the production subsample at 1,000×) were analysed unmodified
(control) and with 20 invertons per sample spiked. In 5, 20 or 50 % of the reads whose s13 alignment spans an
inverton with 50 bp to spare, the bases aligned to the segment were reverse-complemented and their qualities
reversed, which is the inverted orientation PhaVa tests. The spiked invertons were drawn (seed 1) from the
control candidates with no inverted read, at least 100 counted reads and a 30–2,000 bp segment, overlapping
no other candidate, and at least 10 kb from each other and from any candidate with inverted reads. Each read
set was analysed like production, with PhaVa in its own directory. Rule R4 (`phava_validation/RULES.md`):

- at least 19 of 20 spiked invertons are called in every condition;
- the inverted fraction is within 0.05 of the truth for at least 90 % of them, with a median error of at
  most 0.02;
- the called unspiked invertons equal the control's;
- no spiked inverton has inverted reads in the control.

| sample | inverted reads spiked | called | within 0.05 | median error | largest error | PhaVa joint count within 0.05 | other invertons called (control) |
|---|---|---|---|---|---|---|---|
| C. minuta 01 | 5% | 20/20 | 20/20 | 0.0004 | 0.0020 | 19/20 | 3 (3) |
| C. minuta 01 | 20% | 20/20 | 20/20 | 0.0023 | 0.0300 | 19/20 | 3 (3) |
| C. minuta 01 | 50% | 20/20 | 20/20 | 0.0054 | 0.0301 | 19/20 | 3 (3) |
| M. smithii Tube14 | 5% | 20/20 | 20/20 | 0.0007 | 0.0035 | 15/20 | 0 (0) |
| M. smithii Tube14 | 20% | 20/20 | 20/20 | 0.0035 | 0.0064 | 15/20 | 0 (0) |
| M. smithii Tube14 | 50% | 20/20 | 20/20 | 0.0077 | 0.0190 | 15/20 | 0 (0) |

R4 holds in all six conditions. PhaVa's joint counts alone would have failed the accuracy criterion in
Tube14 (15 of 20 within 0.05). At the 6 invertons it
overestimated (1 in C. minuta 01, 5 in M. smithii Tube14), PhaVa counted only 133–662 reads, against a
median of 908 in the re-count: reads in the reference orientation were lost in its joint mapping. At every
re-counted inverton of the run, the re-count also agrees to within 0.0014 with an independent count of the
same reads (mappy, one mismatch rule over the alignment). The stage takes about 1 h per sample at 1,000×
with 4 threads (2.2 GB memory, 9–11 GB temporary alignment file per sample). Scripts, rules and tables are
in `phava_validation/`.

### Settings

| key | default | meaning |
|---|---|---|
| `phava_enabled` | `true` | run s18e_phava (off when the key is absent) |
| `conda_env_phava` | `phava` | conda env with phava 0.2.3 (bioconda; brings EMBOSS einverted and minimap2) |
| `phava_max_depth` | `1000` | deeper samples are read-subsampled to this mean depth (0 = all reads) |
| `phava_min_reverse_reads` | `3` | inverted reads needed for a call |
| `phava_min_reverse_fraction` | `0.03` | inverted / counted reads needed for a call |
| `phava_threads` | `4` | threads per sample |
| `phava_parallel` | `4` | samples analysed at the same time (the stage requests threads × parallel slots) |
| `sge_h_vmem_phava` | `4G` | memory per slot |

### Limits

- einverted searches the linear sequence, so an inverton across the origin of a circular contig is
  not found, and only repeats einverted finds are candidates (arms up to 750 bp, segments of at
  least 30 bp).
- A read must span the whole inverton plus 20 bp on each side, so segments approaching the read
  length get few or no counted reads (`not_spanned`).
- An inverted fraction below `phava_min_reverse_fraction` (3 %) is not called, whatever the depth;
  barcode cross-talk (0.1–1 % of another sample's reads) stays below it.
- PhaVa keeps overlapping candidates (in *M. smithii* about one in eight), so one inversion can be
  called at two candidates; `overlapping_candidates` names them.

## Assumptions

- The conda envs named in `pipeline_config.yaml` exist and contain the
  expected tools: `nanopore` → dorado + chopper + flye, `autocycler` →
  autocycler plus every assembler in `assemblers:`, `prokka` → Bakta,
  `conda_env_prokka` (`prokka_archaea` in install step 3; default `conda_env_bakta`) → Prokka,
  `gtdbtk3` → GTDB-Tk (with `GTDBTK_DATA_PATH` set), `mmseqs` → minimap2 +
  samtools + metabat2 + pandas/matplotlib, `checkm2` → CheckM2, and (if
  using MIJAMP) `mijamp` → pandas, meme, ont-modkit, minimap2, samtools,
  biopython, xmltodict, and `sv` → python ≥ 3.9, sniffles ≥ 2.2, mappy,
  pysam, samtools; `snv` → python ≥ 3.9, mappy, pysam, numpy, scipy,
  minimap2, samtools, bcftools (vcfdist only for re-running the validation);
  `clair3` → Clair3 ≥ 2.0 with the model in `snv_clair3_model`.

## Demux output filenames and the barcode token

`s03_rename` and `s21_mijamp` locate a sample's demultiplexed file by the
barcode label in the filename, accepting both spellings the samplesheet may use
(`barcode13` and `NB13`; `NB5` also matches `barcode05`). The match is the
barcode token followed by a character that is not a digit, so `NB1` no longer
also matches `NB10`-`NB19`, and `barcode01` no longer matches `barcode010`. The
extension is tested as a separate `find` group, so a token sitting directly
before the extension (`run_NB1.fastq`) still matches.

Before this version the patterns were `*NB1*.fastq` and `*barcode01*.bam`. With
dorado's own naming (`..._barcode01_...`) nothing was mis-selected, because the
zero-padded label never collides. With `NB`-style names it did: `s03_rename`
concatenated `NB1` and `NB10`-`NB19` into the `NB1` sample's FASTQ (eleven
barcodes in one file), and `s21_mijamp` took `head -1` of the matches, whose
order is the directory's, so which barcode it analysed varied between runs.
`s03_rename` now also sorts the matches, so the FASTQ of a barcode split over
several files is assembled in the same order every time.

Checked in `barcode_match_validation/`: every barcode of 1-24 matches exactly
its own file in three naming layouts, and the `s21_mijamp` lookup reports one,
two, or no matching BAMs correctly, with links and a broken link.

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
`mapped.bam.bai` and `data.bed`. A sample without a genome (no annotation and no
consensus) gets a `WARN`, and the samples after it are processed as usual
("Samples without a consensus"). It finds a sample's demultiplexed BAM in `bams/`
(or a folder below it) by the barcode in the file name and follows links, so a
copy of a run whose `bams/` links to the original's BAM files works too; a
broken link is not taken. Before this version it did not follow links, and in
such a copy logged `no demux BAM matching any of: ...` for every sample
(`bin_followup_validation/`). One BAM per barcode is expected: when several
match, the sample gets a `WARN` naming them and is skipped, rather than one of
them being analysed as if it held the barcode's reads.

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

- Dorado demux output filenames contain the barcode label; `s03_rename` and
  `s21_mijamp` find a sample's file by that label (see "Demux output filenames
  and the barcode token").
- Autocycler subsample produces 4 subsamples named `sample_01.fastq` …
  `sample_04.fastq`.
- SGE job names need a leading letter — stages are named `s01_*` … `s13_*`
  to satisfy this.
