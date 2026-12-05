# The fallback of s11b_consensus_check: other cutoffs and Flye

Tests of the fallback that `s11b_consensus_check` (`min_search.py`) gives a sample for which no `--min_assemblies`
at Autocycler's own cutoff is acceptable (README "Consensus checks and the cluster minimum", "The fallback: other
cutoffs and Flye"): every minimum at the cutoffs of `min_search_cutoffs` (default 0.1, 0.15, 0.25, 0.3 and 0.4) and a
Flye assembly of all reads (`min_search_flye_fallback`), judged by the rule of the candidates (the Flye assembly with
up to `min_search_flye_max_contamination`, default 2 %), the best acceptable one installed.

Why: in run 20250430_1510 six isolates kept a consensus of 12 to 14 % (five of them) or 86 % (G0393_i1) after the
search of minima. `flye_fallback_validation/` tried Autocycler's options on copies (773 builds) and Flye on all
reads: no single Autocycler option recovers the six, other cutoffs recover G0174_i2 (2 circular contigs) and the
methanogen of the mixed culture G0393_i1 (75 contigs), Flye recovers G0075_i4, V356_i4 and G0416_i3, and G0391_i2's
Flye assembly is 99.96 % complete at 1.22 % contamination. The fallback therefore builds the other cutoffs and Flye
for such a sample and lets them compete; the Flye limit of 2 % (the candidates keep 1 %) admits G0391_i2's assembly,
while a Flye assembly of a mixed culture stays far above it (G0393_i1: 30.58 %).

## The rule

For a sample in `min_search/fallback_plan.tsv` (no acceptable minimum at the default cutoff, or kept by a version
without the fallback):

1. `tier` (autocycler env): `autocycler cluster --cutoff <c> --min_assemblies <m>` for every `c` of
   `min_search_cutoffs` and every `m` from Autocycler's own minimum down to 2, then trim, resolve and combine, on a
   copy of the sample's assembly graph (`min_search/<sample>/c<c>_m<m>/`; the copy is removed once built; a
   candidate built by an earlier run is used again). Candidates under `consensus_min_fraction` of `genome_length`
   are not given to CheckM2.
2. `flye` (`conda_env_flye_meta`): as before (`flye_fallback_validation/`).
3. `phase4`: each candidate is judged by the rule of step 4 of the README (CheckM2 contamination at most
   `min_search_max_contamination`, completeness at least `consensus_min_completeness` and the default's plus
   `min_search_min_gain`), the Flye assembly with `min_search_flye_max_contamination` instead. Of the acceptable
   ones within `min_search_tolerance` of the best completeness − 5 × contamination: fully resolved first, then fewer
   contigs, then Autocycler's candidate before Flye's assembly, then the higher minimum, then the cutoff nearest 0.2.
   The chosen one is installed unless `consensus/<sample>.fasta` exists; then it is kept (its candidate folder
   whole) and installed by the first run after that file is moved aside, without building or assembling again.
   `decision.tsv` records `fallback done` with the verdicts `tier_result` and `flye_result`; a sample whose Flye
   could not be started and has no acceptable candidate is tried again on the next run.

## Local tests

`checks/test_cutoff_tier.py [minimap2]` (Python 3.6+, standard library; stand-ins for autocycler, which records every
call with its `--cutoff`, for flye and for CheckM2's quality_report.tsv) runs the phases in the order of the generated
stage on a made-up run of eight samples (genome_length 200 kb, 24 assemblies, Autocycler's minimum 6):

| sample | case | expected |
|---|---|---|
| T | candidate at cutoff 0.1 (m3, fully resolved, 99.6/0.2) and Flye 99.5/0.3 | the candidate (contiguity on a tie) |
| W | best candidate 93.9/0.4 at cutoff 0.3; Flye 99.96/1.22 | Flye (acceptable only with the 2 % limit) |
| X | candidate at cutoff 0.1 (75 contigs, 99.96/0.71); Flye 100/30.58 (both organisms) | the candidate |
| N | nothing acceptable at other cutoffs; Flye 98/4 | kept, verdict final |
| P | as T, consensus already collected | not installed, candidate folder kept; installed after the move-aside without building or assembling again |
| K | kept by 34de4bb (decision without the fallback's keys) | not searched again; its candidate at cutoff 0.3 (m2) |
| Q | candidate at cutoff 0.3 (m4) and Flye both 99.5/0.3 in 2 contigs, neither fully resolved | the candidate (Autocycler before Flye) |
| E | a minimum at the default cutoff acceptable | installed by phase3, no fallback |

and then a rerun (nothing built or assembled), the Flye limit set to 1 (W gets its candidate), a Flye that cannot be
started (T installed, final; N kept and tried again, then assembled on the next run without rebuilding anything),
the tier alone, neither tier nor Flye (phase3 makes the checks, as before), `--cutoffs 0.3,0.1,0.2,0.1` (built at 0.1
and 0.3 only), and `install()` of a candidate of another cutoff with its rollback; P's build at cutoff 0.3, minimum 6
has no passing cluster (recorded as no consensus, not built again by later runs). Result: PASS 34 checks (Python
3.11 locally, 3.10 on the cluster). Changes of the engine were each caught: Flye before Autocycler on a tie (2 checks
fail), one contamination limit for both (5 fail), the default cutoff not left out (1 fails), and the engine of the
stage tests below (`01f6ef4d21a00c0f`, which builds a candidate without a passing cluster again on every run: 4
fail).

With `--cutoffs` empty the engine runs the Flye fallback as before: `flye_fallback_validation/checks/
test_flye_fallback.py` PASS 35 checks and `min_search_validation/checks/test_min_search.py` PASS 29 checks
unchanged, apart from the plan's new name (`fallback_plan.tsv`) and the Flye limit of 2 % in one expected reason.

## The stage on copies of run 20250430_1510

Everything below ran under `/ebio/abt3_scratch/jmarsh/software/science/recluster/release` on copies; the run itself
(`<user>` is the colleague's account) was only read. Its fingerprint (path, size and modification time of every file
in the run, the colleague's software folder and the run's pod5 folder, and the number of files owned by the tester)
was the same before the copy, after it and after all tests: 38,414 files, `efa6a274bf87ee0b`, 0
(`results/fingerprints.txt`). The scripts are in `cluster/`.

### 1. The colleague's procedure (README "A run made before the fallback") on a copy of the run

`cluster/copy.sge` copied the run as 34de4bb left it (131 GB: everything but `fastq_raw/`, `basecalled/`, the
`before_*` folders and the subsampled reads in `autocycler/<sample>/`; the 147 symlinks into the run were pointed
into the copy). The scripts were generated with the tree of these tests (`cluster/generate_runC.sh`; sections 4
and 5 have what changed after them; `cfg_ms.yaml`: the colleague's settings with the tester's environments and 8
slots; the colleague's samplesheet, copied byte for byte), and the README block ran verbatim with `R` set to the copy
(`cluster/readme_fallback_block.sh`):

- Step 1, `s11b_consensus_check` alone (94 minutes): the 12 samples searched by 34de4bb were not searched again;
  the six it had kept (`decision keep`) went to the fallback: 155 candidates at cutoffs 0.1 to 0.4 built in 2,096 s
  (75 of at least half of `genome_length`, assessed by CheckM2 in 7 minutes), Flye for the six in 3,011 s, CheckM2
  for the six assemblies in 75 s. Six `WARN`s "... would replace Autocycler's consensus ..., but
  consensus/<sample>.fasta was already collected" and `decision not installed` for all six; no `autocycler/` file
  changed; only `min_search/`, `pipeline.log` and the stage's log were written (`results/runC/step1_*`).

| sample | other cutoffs: acceptable of built (assessed) | Flye (CheckM2) | chosen | score |
|---|---|---|---|---|
| G0075_i4 | 0 of 25 (22) | 2,035,161 bp, 3 contigs (99.92/0.14) | Flye | 99.22 |
| G0174_i2 | 3 of 25 (23) | 2,063,523 bp, 2 contigs, 1 circular (99.97/0.29), acceptable | cutoff 0.25, minimum 3: 2,056,122 bp, 2 circular contigs, fully resolved (99.97/0.29) | 98.52 (Flye 98.52) |
| V356_i4 | 0 of 25 (23) | 1,812,038 bp, 2 contigs (99.79/0.13) | Flye | 99.14 |
| G0416_i3 | 0 of 25 (24) | 2,025,600 bp, 5 contigs (99.93/0.40) | Flye | 97.93 |
| G0391_i2 | 1 of 25 (19): cutoff 0.15, minimum 3, 1,971,385 bp in 78 contigs (93.91/0.40) | 2,076,411 bp, 14 contigs (99.96/1.22) | Flye | 93.86 (candidate 91.91) |
| G0393_i1 | 3 of 30 (27) | 3,651,514 bp, 13 contigs (100.00/30.58): not acceptable | cutoff 0.1, minimum 3: 2,147,577 bp, 75 contigs (99.96/0.71) | 96.41 |

  Score: completeness − 5 × contamination; G0174_i2's two are within the tolerance and the candidate is fully
  resolved. G0393_i1's builds at minimum 7 with cutoffs 0.1 and 0.15 had no passing cluster (no consensus).
- Steps 2 and 3: `SAMPLES` was the six; 2,270 files moved to `before_fallback_<date>/` (their consensus, mapping,
  meta-assembly, bins, annotation of consensus and bins, minor, phava and mijamp folders, and `gtdbtk/`,
  `checkm2/`, `sv/`, `snv/`).
- Step 4, `s11b_consensus_check` to `s21_mijamp` (15 jobs; `s12b_polish` is not enabled). The first attempt stopped
  at `s16_classify`: the test config gave GTDB-Tk 16 GB per slot (128 GB), and the scheduler killed it at 175.7 GB
  (the colleague's config gives 100 GB per slot). A killed job writes no `FAIL`, so its hold on `s18_annotate` was
  released, and without GTDB-Tk's classification the annotation plan sent every genome to Bakta: it annotated again
  with Bakta three archaea that Prokka had annotated (G0032_i2, G0065_i2, and part of G0317_i1), and two of the six,
  before the remaining jobs were deleted. Those annotation folders were restored from the run (`bakta/` of the 18
  other samples then equal to the state before step 1, by path, size and modification time), GTDB-Tk's memory was
  raised to 40 GB per slot, and the loop was submitted again from `s16_classify`, as README "Resume" describes for a
  failed stage. This version therefore also stops `s18_annotate` without annotating while a genome has no row in a
  GTDB-Tk summary (section 5).

  In the second attempt every stage finished without `FAIL` (`results/runC/step4_events.log`,
  `results/runC/step4_evidence.txt`): s11b installed the six choices in 56 s, without building or assembling again,
  and s12 collected them; s16 took 13 minutes, s18 36, s18c (the SNV comparisons) 98 and s21 6. The `WARN`s are those
  of the run: s11b's unitig and shared-sequence checks for G0354_i4, G0317_i1 and Helper_aerob (G0393_i1's 385
  unitigs went with its consensus) and s18's two on the missing type-strain DB.
  - The six: `consensus/<sample>.fasta` is the installed choice, with the fallback's CheckM2 values in
    `s17_checkm2` (table above); of their reads 98.99 (G0075_i4), 99.49 (G0174_i2), 95.18 (V356_i4), 97.76
    (G0416_i3), 99.74 (G0391_i2) and 84.24 % (G0393_i1) map to it; their only bins are of the second organism of three
    cultures (UBA5409: V356_i4 77.57/2.80, G0416_i3 39.12/0.10, G0393_i1 97.74/0.09), where the run had bins of the
    methanogen itself in all six; each was annotated by Prokka and has its minor, phava and mijamp results.
  - `reports/metrics.tsv` (s19): `assembly_method` `flye` for G0075_i4, V356_i4, G0416_i3 and G0391_i2, and no
    plasmids split off their assemblies (`plasmid_count` 0); `consensus_bin_notes.tsv` empty.
  - The other 18 samples: the 11,786 files of their consensus, mapping, meta-assembly, bins, annotation, minor,
    phava, mijamp and autocycler folders as before step 1 (path, size and modification time).
  - The report: 95,104 bytes and 14 tables as TSV files; `report_validation/check_report.py` PASS 333 checks
    (`results/runC/check_report.tsv`).

  The test's GTDB-Tk was the tester's, 2.7.2 with reference data r220, which names the run's methanogens
  Methanobrevibacter_A smithii_A and Methanobrevibacter_A smithii (r232: Methanocatella intestini and Methanocatella
  smithii); section 6 has the classification with the run's reference data.

### 2. A fresh run of the affected isolates (s07 to s12)

`cluster/fresh.sge`: `plassembler_filter_validation/rerun_arm.sh`, with the filtered reads copied as well (Flye needs
them), on copies of the s06 assemblies of the six isolates, G0361_i1 (the third isolate whose Plassembler contigs
of 1,001 to 2,000 bp reached compress) and two complete controls (G0349_i1, T002_E_coli), then `s12_collect`; the
run's CheckM2 values of unchanged FASTA files were used again. s07 dropped 38 Plassembler contigs (24,120 bp, 10 of
them of at least 1,000 bp) from 5 of the 12 Plassembler assemblies (three of G0393_i1, two of G0361_i1). s11b (100 minutes on 8 slots) built 31 candidates of lower minima
for 7 samples, installed G0361_i1's minimum 5 (1,953,623 bp in 15 contigs, 99.10/0.10, as in the run), sent the
six to the fallback, and installed the same choices as in 1. (G0391_i2's Flye assembly 2,076,408 bp in 14 contigs,
3 bp shorter; G0393_i1's candidate at cutoff 0.1, minimum 3, 2,147,576 bp: its input lost 8 short Plassembler
contigs to the filter, 1 bp less, the same CheckM2 values). The controls' consensus genomes are those of the run
(G0349_i1 2,047,735 bp in 1 contig, T002_E_coli 4,757,693 bp in 2) (`results/fresh/`).

### 3. Other runs (held out)

The 16 isolates of three other runs (`min_search_validation/README.md`, held-out test), with the tree of the stage
tests (`cluster/heldout.sge`): no
sample searched, so no fallback; the autocycler folders unchanged; CheckM2 of each consensus equal to its run's own
`s17_checkm2` value (4 of 4 checks; the stage took 258 s; `results/heldout/`).

### 4. The engine after these tests

After the stage tests, `tier` was changed to use again a build whose clustering had no passing cluster (instead of
building it again on every run while its sample waits to be installed) and to report per sample how many candidates
it built now and how many came from an earlier run. The stage tests above ran the engine before that change
(`min_search.py` sha256 `01f6ef4d21a00c0f`); the final engine (`f1329d99072477e0`) passed the local tests (34
checks) and, on copies of G0393_i1's 30 candidate records of the stage test, used again both builds without a
passing cluster.

### 5. An unfinished GTDB-Tk: s16_classify and s18_annotate

In these tests the scheduler killed GTDB-Tk three times for its memory; a killed job writes no `FAIL`, so its hold
on `s18_annotate` is released:
- the first attempt of step 4 (8 slots of 16 GB, killed at 175.7 GB) before any summary was written: the annotation
  plan sent every genome to Bakta (section 1);
- GTDB-Tk with the run's reference data (section 6), 8 slots of 40 GB, killed at 481.2 GB while placing the
  bacteria: `gtdbtk.ar53.summary.tsv` was written, `gtdbtk.bac120.summary.tsv` not. 34de4bb's `s16_classify` takes
  any summary for a finished run and would have skipped GTDB-Tk when submitted again, and a guard that looked only
  for a summary let `s18_annotate` go on (it skipped every genome, all annotated already);
- the same with 8 slots of 100 GB, killed at 1.023 TB, again while placing the bacteria with 12 pplacer threads; this
  time with this version (below).

Once it finishes, GTDB-Tk 2 has a row in its summaries for every genome of its batchfile, those it cannot classify as
`Unclassified` (`add_failed_genomes_to_summary` in its `classify.py`): 43 of 43 in the copy's first GTDB-Tk run,
50 of 50 in the run's own. Both stages now count the genomes of `gtdbtk/batchfile.tsv` without a row
(`gtdbtk_missing` in the generated scripts). `s16_classify` skips only when there is none; otherwise it moves the
output to `gtdbtk/output_incomplete_<date>` and classifies all again, and a GTDB-Tk that finishes without a row for
a genome is a `WARN` and a failure of the stage. `s18_annotate` stops (`WARN`, `FAIL`, exit 1) when there is no
summary or a genome without a row.

`cluster/gtdbtk_resume.sh`: a scratch pipeline of three samples of the run (G0349_i1, Helper_aerob, T002_E_coli; 5
genomes with G0349_i1's two bins), generated with this version, and the generated `s16_classify.sh` with a stand-in
for gtdbtk first on `PATH` (`results/logs/gtdbtk_resume.log`):

| state of `gtdbtk/output` | `s16_classify` |
|---|---|
| none | GTDB-Tk once, `classification complete` |
| complete (run again) | `SKIP`, no GTDB-Tk |
| the bacterial summary removed, as by a kill while placing the bacteria | `WARN ... has no row for 4 of the 5 genomes ...: moved to .../output_incomplete_<date>, classifying all again`, then complete |
| none, and a GTDB-Tk that ends without the bacteria | `WARN GTDB-Tk finished, but 4 of the 5 genomes ... have no row in a summary`; the stage ends with 1 failure |
| none, and a GTDB-Tk that fails | `WARN gtdbtk classify_wf rc=1`; 1 failure (as before) |

The generated `s18_annotate.sh` on the archaeal summary alone logged `WARN ... has no row for 4 genomes of
.../batchfile.tsv (s16_classify did not finish), so no genome is annotated ...` and `FAIL ... stage exited with code
1` and wrote no annotation plan. Its guard lines (with the function), run alone, let it go on with a row for every
genome (one of them only in `identify/gtdbtk.failed_genomes.tsv`) and with no consensus, and stop it with the
archaeal summary alone and with no summary. All 54 generated scripts pass `bash -n`; with the copy's configuration
and samplesheet all 222 do. A first version of the guard, which looked only for a summary, had been tested in the
same way (`cluster/s18guard.sh`, `results/s18guard/`).

On the copy (`cluster/gtdbtk_r232.sh`, `results/runC_r232/`), with the output of the killed run: `s18_annotate`
logged `WARN ... has no row for 26 genomes of <test>/runC/gtdbtk/batchfile.tsv (s16_classify did not finish) ...`
and `FAIL`, and `bakta/` was unchanged (path, size, modification time). Then `s16_classify` (8 slots of 100 GB)
logged `WARN ... has no row for 26 of the 43 genomes ...: moved to
<test>/runC/gtdbtk/output_incomplete_20261205120742, classifying all again` and was killed at 1.023 TB while placing
the bacteria; `s18_annotate`, submitted after it, stopped again (`WARN ... has no row for 26
genomes ...`, `FAIL`) without annotating, and `s19_aggregate` and `s20_report` ran. With one pplacer thread
`s16_classify` moved that output aside in the same way and finished (section 6). A first submission of this
`s16_classify`, deleted at its start to change the wording of its `WARN`, had already moved the killed run's output
aside; it was moved back for the `s18_annotate` test above (`results/runC_r232/events_since_1022.log`).

### 6. GTDB-Tk with the run's reference data

The run classified its genomes with GTDB-Tk 2.8.0 and reference data r232; the tester's GTDB-Tk is 2.7.2, which
the tests of section 1 ran with r220. On the copy after step 4, with `gtdbtk_data_path` set to the run's r232 data and
the final generator, `s16_classify`, `s18_annotate`, `s19_aggregate` and `s20_report` were run again
(`cluster/gtdbtk_r232.sh`, `results/runC_r232/`). With 12 pplacer threads (`gtdbtk_pplacer_cpus`, the colleague's
setting) GTDB-Tk was killed while placing the bacteria at 8 slots of 40 GB (at 481.2 GB) and of 100 GB (at 1.023 TB;
section 5); the colleague's config gives it 20 slots of 100 GB. With `gtdbtk_pplacer_cpus: 1` and 8 slots of 100 GB
it finished in 34 minutes at 310.3 GB:
- all 43 genomes classified (`GTDB-Tk classification complete`). Against the run's own classification the 24
  consensus genomes (the six new ones too: *Methanocatella intestini*, V356_i4 *Methanocatella smithii*) and 17 bins
  of the same name (the 16 of the other samples, unchanged, and G0416_i3_bin.1, UBA5409 in both) are the same. The
  six's bins changed with their genomes: the run had bins of the methanogen for each of the six and of UBA5409 for
  V356_i4, G0416_i3 and G0393_i1; now only the three of UBA5409 are made, so V356_i4_bin.1 and G0393_i1_bin.1,
  methanogen bins in the run, are UBA5409, and 7 bin names of the run are not made any more (`class_joined.tsv`);
- `s18_annotate` skipped all 43 genomes, annotated already; of `bakta/` only the plan's files were written again;
- the report: 90,678 bytes (the run's, of 34de4bb: 6,188,456) with 14 tables as TSV files, and
  `report_validation/check_report.py` PASS 333 checks (`results/runC_r232/check_report.tsv`).

The fingerprint of the run, the colleague's software folder and the run's pod5 folder, taken after this and the
final tests of the committed tree (`results/logs/tests_final.log`), was still 38,414 files, `efa6a274bf87ee0b`, 0
files of the tester.

### 7. README "Resume": the example of a forced re-run

34de4bb's example removed `autocycler/<sample>/input_assemblies.fasta` (compress writes `.gfa` and `.yaml`), only
`consensus_assembly.fasta`, and `prokka/<sample>` (the annotations are in `bakta/`), and left `min_search/<sample>`
and what s13 to s18 made from the consensus. On an empty-file replica of the copy's tree after step 1 (24,477 files,
G0075_i4 named Mmobile; `cluster/resume_check.py`), the command of this version (`cluster/readme_resume_rm.sh`)
removed 952 files, all of Mmobile: 695 of `autocycler/Mmobile` (its input assemblies' graph, clustering and
consensus), 169 of `min_search/Mmobile`, its consensus, mapping, meta-assembly, bins and the annotations of its
consensus and bins; its subsample record and s06 assemblies stayed (`results/logs/resume_check.log`).

## Scripts (`cluster/`)

| script | ran |
|---|---|
| `copy.sge` | the copy of the run as 34de4bb left it, its symlinks pointed into the copy, fingerprints before and after |
| `generate_runC.sh` | the copy's scripts, with the tree of the stage tests |
| `readme_fallback_block.sh` | the README block "A run made before the fallback" as tested (`R=<output-dir>`) |
| `step1_run.sh`, `steps23_run.sh`, `step4_run.sh` | its steps 1, 2 and 3, and 4, verbatim with `R` set to the copy |
| `evidence_step1.sh`, `evidence_step4.sh` | the evidence after step 1 and after step 4 (`results/runC/`) |
| `restore_after_s16_kill.sh` | after the first attempt of step 4: the annotations of the aborted s18 restored, GTDB-Tk's memory raised, s16 to s21 submitted again |
| `fresh.sge` | section 2 |
| `heldout.sge` | section 3 |
| `reuse_check.sh` | section 4: the final engine's tier on copies of G0393_i1's candidate records |
| `s18guard.sh`, `gtdbtk_resume.sh` | section 5, on scratch pipelines |
| `gtdbtk_r232.sh`, `gtdbtk_r232_restore.sh`, `gtdbtk_r232_one_thread.sh`, `evidence_r232.sh` | sections 5 and 6, on the copy |
| `resume_check.py`, `resume_check.sge`, `readme_resume_rm.sh` | section 7 |
| `tests.sge`, `tests_final.sge` | the local tests and the s07 fixtures (`plassembler_filter_validation/s07_test.py`) on the cluster's Python 3.10, with the tree of the stage tests and then with the committed tree, which `tests_final.sge` also generated with the colleague's configuration (222 scripts, all pass `bash -n`) and gave to `gtdbtk_resume.sh` (`results/logs/tests_final.log`) |
| `pack_evidence.sh` | `results/`, with the colleague's account written as `<user>` and the test folder as `<test>` |
