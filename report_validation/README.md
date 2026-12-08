# Report validation

Tests of the report written by `s20_report` (README "Report"), run on 2026-12-04 on copies of run
20250430_1510 (24 isolates; s18b–s18e enabled, s12b_polish not;
`/ebio/abt3_scratch/<user>/output/20250430_1510`) and of the no_sample_id run (8 isolates, written
before s11b and s18b–s18e existed). The copies hold
what the report reads (not the mapping BAMs or mijamp/); run 20250430_1510's filtered reads were
copied (28 GB, same names and sizes), the no_sample_id run's (295 GB) were not, so its read numbers
come from s05's `subsample.yaml` and its long-read depth is missing.

Run 20250430_1510 has no s12b_polish output. The polishing part was tested on a third copy, runRp:
the copy of run 20250430_1510 generated with `polish_enabled: true`, with the `polish/` folder
(`info.json`, `changes.tsv`) of follow-up test run pol_t3, in which two samples of the December run
were polished in review mode on 2026-12-03 (`followup_validation/`). G0349_i1's consensus is still
the draft that was polished (installed: no); Helper_aerob's consensus has changed since (draft
1,690,658 bp, current consensus 5,352,609 bp), so its row is marked outdated.

| file | what it does |
|---|---|
| `run_cluster_test.sh` | the steps of the test: copies, the 34de4bb report as baseline, generation with this tree, `bash -n` and `py_compile` of every generated script, `qsub s20_report.sh` in the three copies, then the checks below |
| `check_report.py` | recomputes the report's values from the run's files with its own code (standard library) and compares them with the page and its TSV files |
| `test_report_unit.py` | unit and degradation tests on synthetic inputs |
| `report_stats.py` | size, sections, tables and rows of report.html files |

## Results

| check | result |
|---|---|
| generation for the three copies; `bash -n` on 224 + 92 + 225 scripts; `py_compile` (Python 3.10) on 10 + 5 + 10 scripts | all pass (`results/generation_and_syntax.log`) |
| `s20_report.sh` submitted with `qsub` in the three copies | rc 0, `stage finished successfully`; run 20250430_1510 in 30 s and 12 s while counting the 28 GB of FASTQ (the second time with the files in cache), 5 s with `read_stats.tsv` from an earlier run; the no_sample_id run in a few seconds; the 34de4bb report took 366 s on the same copy |
| `check_report.py`, run 20250430_1510 | 304 of 304 pass (`results/check_runR.tsv`) |
| `check_report.py`, no_sample_id run | 59 of 59 pass (`results/check_nosid.tsv`) |
| `check_report.py`, runRp (with s12b_polish) | 323 of 323 pass (`results/check_runRp.tsv`) |
| `test_report_unit.py` | 29 of 29 pass (`results/unit_tests.log`) |
| `check_report.py`, a copy of 20250430_1510 after s12b_polish polished its 4 Flye genomes in 2 passes (2026-12-08) | 248 of 248 pass (`../flye_polish_validation/results/check_report_copy.tsv`) |
| `test_report_unit.py` with s12b_polish in passes (2026-12-08) | 45 of 45 pass (`../flye_polish_validation/results/tests_release.log`) |
| baseline: 34de4bb's report on the copy | the same text and tables as run 20250430_1510's own report.html once the run path is replaced (16 tables, 7,186 rows); only the PNG bytes differ (another matplotlib) |

`check_report.py` compares, per sample: reads, bases and N50 with s05's `subsample.yaml` (counted by
Autocycler from the same FASTQ); bases in reads of at least 10 kb with an awk count
(`results/long_counts_awk.tsv`); the depths shown; contigs, circular contigs and size with the
consensus FASTA; CheckM2 completeness with `quality_report.tsv`; finished and attempted assemblies with
the s06 markers; the samples whose cluster minimum s11b chose; the samples whose GTDB-Tk genus differs
from the samplesheet; bins per sample; SV mixtures, SNV self calls and their median, minority sites outside groups that
change a protein and called invertons with the stage files; the assembly differences without a call
of the near-identical pairs with s18c's `comparisons.tsv`; the number of warnings with a count of the
log read backwards; the optional stages named as not enabled with the stage folders given in
`s20_report.sh`; with s12b_polish, each row of the polishing table with `info.json`, `changes.tsv`
(changes, kinds and dorado filters counted from it) and the sha256 of the consensus, and
`report_polish_changes.tsv` row by row with the `changes.tsv` files; and that the page has no embedded
image or external resource and that every linked file exists.

Size, tables and rows (`results/report_stats.tsv`; rows are all `<tr>`, header rows included):

| report | bytes | tables | rows | images |
|---|---|---|---|---|
| 34de4bb, run 20250430_1510 (its own file) | 6,188,456 | 16 | 7,186 | 14 PNG |
| 34de4bb, on the copy | 6,541,852 | 16 | 7,186 | 14 PNG |
| this version, run 20250430_1510 | 92,862 | 12 | 218 | 1 inline SVG |
| this version, no_sample_id run (no s11b, s12b, s18b–s18e) | 20,005 | 6 | 48 | — |
| this version, runRp (run 20250430_1510 with s12b_polish of 2 samples) | 94,338 | 13 | 221 | 1 inline SVG |

## What changed in the report

`results/inventory_before.tsv` lists every section and table of the earlier report with its rows in
run 20250430_1510, its source and what became of it.

- Removed: the 24 per-sample cards (their "plasmid" lists counted every contig of a fragmented
  consensus, 240 for G0354_i4) and 13 of the 14 plots, each of which repeated a table column (one was
  a table drawn as an image).
- Merged: the per-sample count tables of s18b, s18c (self comparisons), s18d and s18e into one
  variation table; the genes at called invertons into the called-inverton table; the two tabular
  summaries into the main-assembly and bins tables; the summary cards into the run overview.
- New: run overview with key findings; warnings of pipeline.log grouped; reads (N50, depth in reads
  of at least 10 kb); main assembly with cluster minimum, assemblies, size against genome_length,
  circular contigs and the checks of s11b/s12; taxonomy against the samplesheet with ANI; annotation;
  one figure (CheckM2 completeness against long-read depth).
- Moved to TSV files next to report.html: every SV locus, SNV call and gene table, minority site, group
  and gene table, PhaVa candidates with inverted reads and the minority-group overlaps, polishing
  changes, every warning; listed on the page are only the notable calls (README "Report").
