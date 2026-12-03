# Validation of the consensus checks and the cluster minimum search

**The change.** In run 20250430_1510 (December 2026), 11 of 24 isolate consensus genomes were fragments: Autocycler's
automatic `--min_assemblies` (a quarter of the assemblies, 6 to 8 there) had rejected the chromosome cluster where the
assemblers split the chromosome in different places (`consensus_validation/`). The per-sample
`autocycler_min_assemblies` added then has to be chosen by hand for every sample of every run. Now:

- `s11b_consensus_check` (engine `min_search.py`) runs CheckM2 on every consensus. A sample whose consensus is under
  `consensus_min_fraction` of `genome_length` or under `consensus_min_completeness` is clustered again with each lower
  minimum, on copies of its `input_assemblies`; the candidate chosen by the rule is installed, and Autocycler's own
  result is kept in `min_search/<sample>/default/`. The checks also log a `WARN` for a consensus above
  `consensus_max_fraction` of `genome_length`, sequence in more than one contig, many unitigs and low completeness.
  `s09_cluster` keeps a clustering chosen by s11b, and `s12_collect` names s11b in its size `WARN`.
- `s04_filter` counts the bases in reads of at least `read_long_length` and logs a `WARN` when they cover
  `genome_length` less than `read_min_long_depth` times.
- `s14_meta_assemble` and `s15_bin` skip Flye and MetaBAT2 when too little unmapped sequence is left for a bin
  (MetaBAT2's smallest bin, 200,000 bp), and `s14` logs Flye's own reason when Flye assembles nothing; these are
  `INFO`, not failures, and a rerun repeats the reason.
- `s19_aggregate` writes `reports/consensus_bin_notes.tsv`: when a consensus is under `consensus_min_completeness`,
  bins of its genus are probably the rest of the isolate, not another organism.

The main README describes the stage ("Consensus checks and the cluster minimum").

## Layout

- `rules.md`: the choice rule as fixed before the CheckM2 results of the candidates were read, what was known then,
  and what was changed afterwards.
- `analysis/`: `autoeval_analyse.py` (size rule A and its variants B, C) and `autoeval_rules.py` (rules A, Q and
  Q_tol1), run locally on `results/retrospective_sweep/` and the CheckM2 tables. Their outputs,
  `results/retrospective_rule_A.tsv` and `results/retrospective_decisions.tsv`, are made again byte for byte from
  the files here (pandas for the second).
- `checks/test_min_search.py`: local tests of the engine (29 checks; minimap2 for the last two).
- `cluster/`: the scripts that made `results/` on the SGE cluster. Paths in the colleague's folders are written as
  `<user>`, so these copies have other checksums than the scripts as they ran. Two docstrings were corrected
  afterwards: `analysis/autoeval_analyse.py` (rule A is not pre-registered in the strict sense; `rules.md`) and
  `cluster/t3.py` (which reads Helper_plus gets).
- `results/`: what the tests wrote, with the same path rewriting.

The cluster tests ran working trees labelled ms1 to ms4 (first 16 hex digits of the sha256):

| tree | `generate_pipeline.py` | `min_search.py` | changed from the tree before |
|---|---|---|---|
| ms1 | 70f797e01f68bfc7 | 3ecc0e458b777d6a | |
| ms2 | 7102e719ece6eff3 | 275fbe035f18041a | candidates reported per sample as they finish; s11b passes events to `pipeline.log` as they come |
| ms3 | f92877b1a9a6ed98 | 275fbe035f18041a | s14 writes the reason for a skip into its sentinel |
| ms4 | 21c9ec911002ceb2 | 275fbe035f18041a | s14 treats each of Flye's "nothing assembled" exits as `INFO`; the error scan ignores those lines |

ms4 is the code of this commit.

## Tests

### Retrospective, run 20250430_1510

- `cluster/autoeval.py`, `autoeval.sge`: for each of the 24 isolates, Autocycler 0.8.1 `cluster` with every minimum
  from 2 to the automatic one, then the s10 and s11 commands, on copies of the assembly graphs (149 builds). At the
  automatic minimum the rebuild gave the December consensus for 24 of 24. Per isolate, with the read statistics
  of its filtered reads: `results/retrospective_sweep/`; per build: `results/retrospective_candidates.tsv` (size,
  contigs, circular, fully resolved, pairs of contigs sharing at least 5 kb by minimap2 asm5, seconds).
- `cluster/autokeep3.sge`, `autokeep3_checkm2.sge` (with `autokeep2.py`): CheckM2 1.1.0 on the 64 candidates below
  the automatic minimum of the 11 isolates under half their `genome_length` and of G0354_i4 and G0393_i1 (241 and
  385 unitigs) -> `results/candidates_checkm2.tsv`; the December values -> `results/december_checkm2.tsv`.
  `autokeep.py`/`.sge` and `autokeep2.sge` assessed the first 8 of them; `sweep3.sge` and `llcheck.sge` were
  exploratory (G0174_i2, V356_i4 and LL_i39 at 2 and 3). The values known before rule Q was fixed are listed in
  `rules.md`.
- Rules (`rules.md`, `analysis/`). Rule A, by size, written before the sweep's results were read, installs 5 minima
  (G0361_i1 5, G0032_i2 3, G0065_i2 3, G0317_i1 3, LL_i39 3) and misses Helper_aerob. Without its trigger (variant B)
  it would also re-cluster 10 isolates whose consensus was already fine; accepting from 0.6 of `genome_length`
  (variant C) it takes a part of G0174_i2's genome and smaller choices for G0361_i1 and Helper_aerob. Rule Q, by
  CheckM2, installs 6, but with its first tie tolerance (0.5) gives G0065_i2 2: 7 contigs, not fully resolved, where
  3 gives 2 circular contigs. Q_tol1 (tolerance 1.0, contiguity first), changed after this was seen, installs
  G0361_i1 5, G0032_i2 3, G0065_i2 3, G0317_i1 3, LL_i39 3 and Helper_aerob 3 (99.1 to 100 % complete, 0.1 to
  0.74 % contamination) and keeps Autocycler's consensus elsewhere. It is not a blind test.
- `cluster/helpercheck.sge` -> `results/helper_aerob_vs_helper_anaerob.tsv`: Helper_aerob's candidates against the
  complete consensus of Helper_anaerob, the same strain. The chosen minimum 3 covers 99.07 % of it at 0.99993
  identity, 0.77 % of it twice; minimum 4 covers 91.71 %, 0.18 % twice (CheckM2 92.35 % complete).
- `cluster/g0333check.sge` -> `results/g0333_i1_check.txt`: G0333_i1, not triggered, at 3 (variant B's choice) and
  at its automatic 7. Both keep the 11,452 bp circular element.

### The stage on the 24 isolates

- `cluster/setup_ms.py`, `setup_ms.sge`, `verify_ms.py`, tree ms1 -> `results/stage_ms1/`: a test run holding
  copies of the 24 isolates' Autocycler folders, s11b with 8 slots (26 minutes). CheckM2 for the 24 consensus
  genomes; 12 samples searched (11 by size, G0393_i1 by completeness), 58 candidates built in 1,176 s, 49 assessed
  by CheckM2 (`s11b_events.log`). `verify_after_s11b.txt` (22 of 22): the six Q_tol1 minima installed, each
  consensus the candidate's (sha256) with its stamp; Autocycler's consensus and clustering in `default/`, equal to
  the December run's; no other candidate clustering left; the 18 other Autocycler folders unchanged; CheckM2 of the
  24 consensus genomes equal to the December run's `s17_checkm2`. `events_rerun.log`: s11b, s09 and s12 again. s11b
  needed no CheckM2 and skipped the 12 searched samples with their decision, and no file changed; s09 kept the six
  clusterings ("chosen by s11b_consensus_check") without a `WARN`; s12 logged its size `WARN` for the five samples
  still small.
- `cluster/setup_ms.py` (run label `fin`), `setup_fin.sge`, `verify_ms.py`, tree ms4 -> `results/stage_final/`:
  the same test with the final code (26 minutes; candidates built in 1,091 s). `verify.txt` 22 of 22; `summary.tsv`
  byte for byte the ms1 test's, and the events the same apart from
  times and the shorter install message of ms2 (`s11b_events.log`); `candidates/` has each searched sample's
  candidates with their CheckM2 values and why they were or were not acceptable. Run again (`events_rerun.log`,
  22 s): no CheckM2, the 12 searched samples skipped with their decision, no file changed (`rerun_unchanged.txt`),
  s09 kept the six clusterings without a `WARN`, s12 warned for the five samples still small.
- `cluster/setup_ho.py`, `verify_ho.py`, `heldout_survey.sh`, tree ms2 -> `results/heldout/`: copies of the 16
  samples with an Autocycler consensus in three other runs (*E. coli*, *Segatella bryantii*, *Methanobrevibacter
  millerae*, *M. wolinii*, *M. smithii* and *Christensenella minuta* by their samplesheets; `genome_length` 1.8 to
  4.7 Mb, `survey.txt`). None was
  searched (each at least 93.78 % complete and 0.95 of `genome_length`), nothing changed, and CheckM2 equalled each
  run's own value (`verify.txt`, 4 of 4). The checks logged 272 to 440 unitigs for 3 samples and 35 to 203 kb in
  more than one contig for 6 (`s11b_events.log`). These runs had no failed consensus, so the search itself was not
  tested on them.

### Other stages

- `cluster/t3.py` part A, `t3.sge`, tree ms3 (its s04 is ms4's) -> `results/s04_read_lengths.txt`,
  `results/s04_read_lengths/`: s04 on copies of the December run's 24 filtered FASTQ files. It warned for exactly
  the 14 isolates whose reads of at least 10 kb cover `genome_length` less than 10 times in `autoeval.py`'s own count
  (`results/retrospective_rule_A.tsv`, column `depth_ge10kb`), with the same values; the counts of all 24 equal that
  count. Run again, s04 reused the counts (3 s against 54 s) and logged the same warnings.
- `cluster/t3.py` part B, `t3b.sge`, tree ms4 -> `results/s14_s15_small_unmapped.txt` (12 of 12): s14 and s15 on
  copies of the unmapped reads of LL_i39, G0317_i1 and Helper_aerob after re-clustering (below), and two made-up
  samples, 110 sparse *E. coli* reads (267,257 bp) and Helper_aerob's 139 reads with 5 of the sparse reads (210,089 bp, as s14 counted them). The
  stage output went to the stage log as with SGE, so the error scan ran. Helper_aerob (197,723 bp) was skipped by
  the 200,000 bp limit; Flye ran on the two made-up samples and stopped with "No contigs were assembled" and "No
  disjointigs were assembled", logged as `INFO`; G0317_i1's 21,653 bp meta-assembly was not binned; LL_i39 got its
  bin. Both stages finished without a failure or a `SCAN`, and a rerun repeated each reason. With tree ms3, Flye's
  "No contigs" exit was still a failure (`t3.sge`), which is why ms4 matches all of Flye's "nothing assembled"
  messages (flye 2.9.5: `main.py` raises "No disjointigs were assembled" and "No contigs were assembled",
  `configurator.py` "No reads above minimum length threshold").
- `cluster/s19test.py`, tree ms2 (its s19 is ms4's) -> `results/s19_consensus_bin_notes_december.tsv`,
  `results/s19_bin_notes_test.txt`: s19's Python block on copies of the December run's CheckM2 report, GTDB-Tk
  summaries, consensus genomes and bins, before any re-clustering. 10 notes, each naming only bins of the consensus's
  genus (*Methanocatella*, *Escherichia* for Helper_aerob): among them G0317_i1_bin.1 (99.21 %), LL_i39_bin.2
  (81.92 %) and Helper_aerob_bin.1 and .2. Not named: LL_i39's *Sphaerochaeta* and unclassified bins and G0361_i1's
  UBA5409 bin; G0032_i2 had no bins. The expected notes follow from `results/december_checkm2.tsv` and
  `results/december_gtdbtk.tsv` (the December run's GTDB-Tk classifications).
- `cluster/setup2.py`, `setup2.sge`, `step2.sh`, `collect_rc2.py`, pushed tree c2b8919 -> `results/optional_samples/`:
  the README procedure for re-clustering a finished run, s09 to s21, with `autocycler_min_assemblies` 3 for
  G0317_i1, Helper_aerob and LL_i39 (the minima s11b chooses) in a test copy of their files. Every stage finished;
  the consensus genomes are the candidates' (2,018,135, 5,352,609 and 1,917,671 bp; CheckM2 99.82/0.41,
  100.0/0.74, 99.77/0.32), annotated with 1,856, 5,075 and 1,810 CDS; the bins that were the isolates themselves in
  December are gone and LL_i39 keeps its *Sphaerochaeta* bin. With c2b8919, s14 failed on Helper_aerob's 139
  unmapped reads and MetaBAT2 crashed on G0317_i1's meta-assembly, the cases the s14 and s15 changes handle.
- `cluster/fingerprint2.sh` -> `results/fingerprints.tsv`: path, size and modification time of every file of the
  December run, the colleague's software folder and the run's pod5 folder, nine times from before the first
  re-clustering test (after the retrospective sweep) to after the last test: 20,250 files with the same list each
  time, and no file there owned by the tester (`results/fingerprints_owned.txt` has eight of the counts; the
  ninth went to the terminal only). The lists are compared sorted in the C locale; the first ones were sorted
  in the node's locale, which differs between queues.

## Test environment

Cluster: Autocycler 0.8.1, minimap2 2.31, Python 3.12.15 for the engine (Autocycler environment), CheckM2 1.1.0
(`uniref100.KO.1.dmnd`), Flye 2.9.5, MetaBAT 2.12.1, samtools 1.23, Python 3.10 for the generator and the test
scripts. Locally: `checks/test_min_search.py` with Python 3 and minimap2.

## Not tested

The search in a run from s01 on (only on copies, stage by stage), other Autocycler versions, and failed consensus
genomes of other genomes than the ones above: the thresholds come from one run (main README, "Limits").
