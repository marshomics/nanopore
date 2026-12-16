# Samples without a consensus, and errexit after tool calls

Tests of two changes. `s14_meta_assemble` assembles all filtered reads of a sample without a consensus with Flye
`--meta`, and `s15_bin` bins them with the same reads for the contig depths; a missing input no longer leaves a skip
marker. `s13_map_reads`, `s14_meta_assemble`, `s15_bin` and `s21_mijamp` restore errexit after the tool calls whose
exit status they check, so that `s21_mijamp`'s genome search for a sample without a genome cannot end the stage. The
main README ("Samples without a consensus") summarises the results.

## Files

| file | what it does |
|---|---|
| `checks/test_no_consensus.py` | s14, s15 and s21 of the tree under test with stub tools for every input case, run twice, and of an earlier tree as control (21 checks) |
| `cluster/tests_release.sge` | the release's regression run: the stub tests, the suites of earlier releases, and generation with copies of a colleague's config and with the test config compared with the earlier tree's |
| `cluster/gen_diff.py` | that comparison: both trees write into the same folder in turn; only the scripts of s13, s14, s15, s19 and s21 and the report code may differ, and each must; every script passes `bash -n` |
| `cluster/mijamp_replicas.sh` | three copies of run 20250829_1136 for `s21_mijamp`: a, the run's own script submitted again with its 8 finished samples present; b, the tree under test; c, the earlier tree |
| `cluster/mijamp_arm_d.sh` | a fourth copy, d: the tree under test's s21 with the 8 finished samples present (a run's scripts regenerated with this version and s21 submitted again) |
| `cluster/mijamp_compare.py` | per arm the samples skipped, processed and warned and how the stage ended; per sample the sha256 of `data.bed` and `genome.fasta` |
| `cluster/mijamp_repeat.sge` | MIJAMP's last command, `modkit pileup`, twice on one `mapped.bam` for the 8 samples of arm c; for every sample processed in two arms, the `data.bed` lines found in only one of them and whether the `mapped.bam` records are the same |
| `cluster/consensus_path.sh`, `cluster/consensus_arm.sge` | s13, s14 and s15 for G0354_i4 of that run (a consensus and 13,232 unmapped reads), tree under test and earlier tree, each twice |
| `cluster/consensus_compare.py` | per arm the exit codes, events and sha256 of what the three stages wrote |
| `cluster/earlier_run_copy.sge`, `cluster/earlier_run_submit.sh` | README "A run made before this version" on a full copy of run 20250829_1136, and the same steps with the earlier tree on a second copy (control) |
| `cluster/earlier_run_compare.py` | the claims checked on the two copies after s14 to s20 (18 claims); given `checkm2_repeat.sge`'s log, a genome's CheckM2 values may differ between the copies only if two CheckM2 runs on the same input also give them differently |
| `cluster/report_diff.py` | the two copies' reports compared piece by piece |
| `cluster/checkm2_repeat.sge` | `s17_checkm2`'s command twice on each copy's input |
| `results/` | what these produced (below) |

The cluster scripts use the paths of the test folders on the cluster (`NC=...` at their top); `<user>` stands for
the colleague's account in the paths of the colleague's run, which the tests only read.

```
python3 no_consensus_validation/checks/test_no_consensus.py --tree . --old <earlier tree>
qsub no_consensus_validation/cluster/tests_release.sge
bash no_consensus_validation/cluster/mijamp_replicas.sh                 # then the three qsub commands it prints
bash no_consensus_validation/cluster/mijamp_arm_d.sh
python3 no_consensus_validation/cluster/mijamp_compare.py $NC/r1 <run folder>
qsub no_consensus_validation/cluster/mijamp_repeat.sge
bash no_consensus_validation/cluster/consensus_path.sh; bash no_consensus_validation/cluster/consensus_path.sh new_rep old_rep
python3 no_consensus_validation/cluster/consensus_compare.py $NC/r2 <run folder> new old new_rep old_rep
qsub no_consensus_validation/cluster/earlier_run_copy.sge
bash no_consensus_validation/cluster/earlier_run_submit.sh              # on a submit host; then wait for s20_report
python3 no_consensus_validation/cluster/report_diff.py $NC/r3/old/run/reports/report.html $NC/r3/new/run/reports/report.html
qsub no_consensus_validation/cluster/checkm2_repeat.sge                 # then
python3 no_consensus_validation/cluster/earlier_run_compare.py $NC/r3 <run folder> G0385_i1 $NC/logs/checkm2_repeat.log
```

## Stub tests (`results/test_no_consensus.log`, 21 checks, all pass)

Six samples cover the inputs of s14: C1 with a consensus and unmapped reads, C2 without a consensus, C3 without a
consensus or reads, C4 with a consensus s13 has not mapped, C5 mapped without an unmapped read, C6 without a
consensus and with 50 reads. With the tree under test, C1 assembles its unmapped reads as before, C2 all its filtered
reads (`reads.txt` names them and s15 maps them for depth), C3 and C4 are `WARN`s without a skip marker and are
assessed again by the next run, and C3 is assembled and binned once its reads appear; C5 and C6 keep the `INFO` and
marker of before. Three samples cover s21: M1 and M3 with a genome, M2 without; the stage processes M1 and M3, warns
for M2 and exits 0, also under `bash -e`. The earlier tree, as control, writes "no unmapped reads" for C2, skip
markers for C3 and C4, and ends s21 with exit 2 after M1.

## Regression (`results/tests_release.log`)

On the final tree (`generate_pipeline.py` f18c253a4743201c), with the earlier tree 6ca41c3 as control: the stub
tests (21 of 21), cutoff tier (34 checks), Flye fallback (35), min_search (29), report unit (45 of 45), polish passes
(13 of 13), polish generation (17 of 17), the s07 fixtures against 34de4bb, the version before the Plassembler
filter (31 PASS, 0 FAIL), and the GTDB-Tk resume cases (6) pass. Generation with copies of the colleague's config
and with the test config writes the same 241 files with both trees; the 6 that differ are the scripts of s13, s14,
s15, s19 and s21 and the report code (`submit_scripts/_report.py`), and every script passes `bash -n`
(`results/gen_jkgen_pipeline_config.log`, `results/gen_recluster_cfg_runC.log`). The logs of SGE jobs (this one,
`mijamp_repeat.log`, `checkm2_repeat.log`, `earlier_run_copy.log`) begin with two lines from the test account's
login profile (a missing `brew`), not from the tests.

## MIJAMP with real data (`results/mijamp_replicas.log`, `results/mijamp_compare.tsv`, `results/mijamp_repeat.log`)

Run 20250829_1136 (22 samples): its `s21_mijamp` ended with exit 2 at G0385_i1, which has no genome, after 8
samples. The copies hold copies of the genomes the stage reads; the demux BAMs are read in the run folder. The
earlier tree with a copy of the run's config writes the run's `s21_mijamp.sh` exactly (0 lines differ once the folder
is replaced). The scripts the arms ran differ from these only in the folder (the run's BAM folder is kept) and in the
SGE dependency, mail and name lines and the memory per slot (4G instead of 20G, 20 slots).

| arm | script | skipped | processed | G0385_i1 | end |
|---|---|---|---|---|---|
| a | the run's own, submitted again | the 8 finished | the other 13 | `WARN` (no genome) | `[DONE] ... with 1 per-sample failures` |
| b | tree under test | — | all 21 with a genome | `WARN` | `[DONE] ... with 1 per-sample failures` |
| c | earlier tree | — | the 8 before G0385_i1 | — | `[FAIL] stage exited with code 2` |
| d | tree under test, submitted again | the 8 finished | the other 13 | `WARN` | `[DONE] ... with 1 per-sample failures` |

The outputs are the same up to MIJAMP's last step: for all 21 samples processed in two of the arms a to c (b and c:
the 8 first; a and b: the 13 others) the `mapped.bam` records, tags included, are identical. That last step, `modkit pileup` (modkit 0.6.4, 20 threads), does not give
the same `data.bed` twice: run twice on one `mapped.bam`, 6 of 8 samples differ by 4 to 34 lines on each side (of 2.7
to 3.4 million), and between the arms `data.bed` differs by 0 to 47 lines on each side (at most 94 lines in all,
0.003 %). In G0075_i4 the 8 lines that differ on each side between arms b and c are four positions (two
modification codes each) in the last 21 kb of its 2,034,932 bp contig, where one read is counted as a valid call in
one arm and as a failed call in the other.

## The consensus path with real data (`results/consensus_compare.tsv`)

G0354_i4 of run 20250829_1136, both trees, each twice: s13, s14 and s15 exit 0 in all four arms; flagstat,
`unmapped.fastq` (13,232 reads, 30,487,353 bp; the same file as the run's) and Flye's command and parameters are the
same, and s15 maps the unmapped reads for depth with the message of before. The tree under test also writes
`reads.txt`. Flye `--meta` with 20 threads does not give the same assembly twice: 53 contigs (2,516,103 and
2,516,143 bp) in the two runs of the tree under test, 51 and 49 contigs (2,528,238 and 2,539,687 bp) in the two of
the earlier tree, and the bins follow.

## README "A run made before this version" on a copy of run 20250829_1136

Results: `results/earlier_run_copy.log`, `results/earlier_run_submit.log`, `results/earlier_run_compare.txt`,
`results/report_diff.txt`.

Two copies of the run (folders and files up to 50 MB copied, larger files as links to the run's, which s14 to s20
only read), with a copy of the run's config in which two values name this account's tools (`conda_env_prokka`, and
`gtdbtk_data_path` for GTDB-Tk 2.7.2's reference data r232). In "new" the README's blocks ran as written (the
second with `qsub`) with the tree under test; the control "old" had the same steps with the earlier tree and
`gtdbtk/` moved aside too, so that GTDB-Tk classified all genomes again with the same version.

- The first block listed G0385_i1 only and moved its two markers and `checkm2/` aside.
- s14 assembled its 231,723 filtered reads (324,585,142 bp) into 49 contigs (7,078,220 bp); s15 mapped the same
  reads and made 4 bins. s16 found 4 of its 41 genomes without a row, moved the earlier output aside and classified
  all again; s17 assessed them; s18 annotated the 4 bins and skipped the 37 other genomes.
- G0385_i1_bin.2 is *Methanocatella intestini* (the samplesheet's species), 99.78 % complete and 0.21 %
  contaminated in 3 contigs (2,063,602 bp); bins 1, 3 and 4 are *Escherichia coli* (14.68, 52.73 and 33.47 %
  complete). s19 names bin.2 as probably the isolate; the report's bins row reads "all 231,723 (no main assembly)".
- In the control, G0385_i1 got "no unmapped reads" again and no bins.
- Both copies: s14 to s20 finished without a `FAIL`; the 37 other genomes have the same GTDB-Tk classification; the
  16 bins of the other samples are the run's; the run itself is unchanged (29,270 entries before and after).
- The reports differ in 10 places, all from G0385_i1's bins (counts, two more `WARN`s and the genome count of a
  third, its row and the explanation) except one value of the main-assembly table: LL_i39's completeness, 99.61 %
  in the control and 99.51 % in the new copy. CheckM2 1.1.0 gave either value in two runs on each copy's identical
  input, and every other genome the same values in all six results (`results/checkm2_repeat.log`). Without that
  log, `earlier_run_compare.py` fails its CheckM2 and metrics claims for LL_i39
  (`results/earlier_run_compare.without_repeat.txt`); with it, all 18 claims pass (`results/earlier_run_compare.txt`).
- s14 to s20 took 71 minutes (GTDB-Tk 32, s18 25). As in the run itself, s18 found no type-strain database, so the
  bins were annotated without `--proteins`.
