# Validation of the follow-up fixes: MetaBAT2's fixed seed, s21 with linked BAM files, the guarded NOCONS line

The change (one commit on d5a8edd):

- **`s15_bin`** passes `--seed <metabat_seed>` to MetaBAT2. `metabat_seed` is a new config key: default 1, 0 is
  MetaBAT2's own random seed, and a value that is not a whole number of at least 0 stops `generate_pipeline.py`.
  Before, s15 ran MetaBAT2 without `--seed`, so MetaBAT2 drew a random seed each time (README "Consensus checks and
  the cluster minimum").
- **`s21_mijamp`** looks for a sample's demultiplexed BAM with `find -L`, so a BAM in `bams/` that is a link to the
  file is found, and a broken link is not. Before, `find -type f` skipped links: in a copy of run 20250829_1136 whose
  `bams/` links to the run's BAM files, s21 logged `no demux BAM matching any of: ...` for each of the 14 samples it
  had to process (`bin_consensus_validation/README.md`, "MIJAMP in the copy").
- **README, "A run made before this version", block 1:** the `NOCONS` line has the `[ -e $f ] &&` test that the
  `SAMPLES` line has. Before, in a run without `fastq_filtered/*.fastq`, the unmatched pattern made the line list the
  run folder's entries as samples without a consensus, print them, and move `sv/` aside when it existed.
- `bin_consensus_validation/cluster/snapshot.sge`: its comment names the files it writes (`entries.tsv`,
  `sha256.tsv`) instead of `listing.tsv`.

## Files

| file | what |
|---|---|
| `checks/test_followup.py` | part 1: generation by d5a8edd and by the tree under test into the same folder, file by file; `metabat_seed` values; `bash -n`. Part 2: s21's BAM lookup line of both trees on fixture folders. Part 3: the README's block 1 of both trees, run verbatim on three fixture runs; the README's code blocks compared |
| `cluster/tests_followup.sge` | the regression run: `test_followup.py` with copies of the colleague's config and of the test config, and the suites of earlier releases |
| `cluster/seed_repeat.sge` | MetaBAT2 with s15's options, with and without a fixed seed, on G0385_i1's meta-assembly in the two test copies of run 20250829_1136 |
| `cluster/s21_link_test.sh` | s21 on the `bin_consensus_validation` copy of run 20250829_1136 (its `bams/` holds links): regenerates the copy's scripts, moves G0385_i1's MIJAMP output aside, submits s21 and the comparison |
| `cluster/s21_link_compare.sge` | the copy's s21 events since the test started, and `mijamp_compare.py` |
| `cluster/mijamp_compare.py` | two MIJAMP outputs of one sample: genome, `mapped.bam` records, `data.bed` lines on one side only (at most 0.01 % of each side, the bound of `bin_consensus_validation/cluster/e2e_compare.py`) |
| `results/tests_followup.log`, `results/t_followup.log` | the regression run and the output of `test_followup.py` |
| `results/seed_repeat.log`, `results/seed_bins.tsv` | the seed runs: one row per bin (copy, run, seed, threads, bin, contigs, bp, sha256, contig names) |
| `results/s21_link_test.log`, `results/s21_link_compare.log` | the s21 test |

## Commands (SGE cluster, as run on 16 December 2026)

```bash
FX=/ebio/abt3_scratch/jmarsh/software/science/recluster/fxrel     # tree/ = the tree under test, old_tree/ = d5a8edd
qsub -o $FX/logs/seed_repeat.log -v OUT=$FX/seed $FX/cluster/seed_repeat.sge
qsub -o $FX/logs/tests_followup.log $FX/tree/bin_followup_validation/cluster/tests_followup.sge
T=$FX/tree L=$FX/logs bash $FX/tree/bin_followup_validation/cluster/s21_link_test.sh   # on the login node
```

The first submission of `seed_repeat.sge` (job 6650034) stopped at `conda activate`: an activation script of the
environment reads `JAVA_HOME`, which is unset, and the job had `set -u` on. The script now activates the
environment first; job 6650035 ran it.

## Results

**MetaBAT2's seed** (`results/seed_bins.tsv`; MetaBAT2 2.12.1, the version in the colleague's s15 log; `-m 1500
-t 20` as s15; 16:17:07 to 16:17:17 UTC for all 18 runs). G0385_i1's meta-assembly has 49 contigs in both copies,
but the two differ (sha256 9a070b99c4130b2c and 24fca3c35074c28c): Flye assembled the same reads twice.

| meta-assembly of | s15 at d5a8edd (random seed) | `--seed 1`, 3 runs | `--seed 1`, 4 threads | random seed, 5 runs |
|---|---|---|---|---|
| `bin_consensus_validation` copy | 2 bins | 2 bins, identical | the same 2 bins | 2 bins each, the same |
| `no_consensus_validation` copy | 4 bins | 4 bins, identical, the same as s15's | the same 4 bins | 2 bins each |

Identical means the same contigs in every bin and the same bin files (sha256). The *M. intestini* genome was the
same bin of 3 contigs (2,063,602 bp), with no other contig, in every run on both copies. The 38 *E. coli* contigs
were one bin in every 2-bin result (4,766,101 and 4,766,259 bp) and three bins (6, 14 and 18 contigs; 776,031,
2,484,520 and 1,505,708 bp) in every 4-bin result. So the seed makes the binning of one meta-assembly reproducible,
also with another thread count. It does not pick the better binning: on the second copy seed 1 gives the 4-bin
result, which MetaBAT2's random seed gave in 1 of 6 runs. Nor does it make the meta-assembly reproducible: with seed
1 the two copies' meta-assemblies give 2 and 4 bins.

**s21 with linked BAM files.** On fixtures (`results/t_followup.log`, part 2), the new lookup finds a BAM that is a
regular file, a link in `bams/` and a link in a folder below `bams/`, and finds nothing for a broken link; d5a8edd's
lookup finds only the regular file. On the copy of run 20250829_1136 (`results/s21_link_test.log`,
`results/s21_link_compare.log`), whose `bams/` holds 23 links to BAM files (and 2 regular BAM files), the
regenerated s21 skipped the 21 samples with MIJAMP output and processed G0385_i1 from its linked BAM (read depth
308x, downsampled to about 100x) in 57 seconds, without a `no demux BAM` warning. Against the output moved aside
(made in the earlier test with the BAM paths pointed at the run's own files): the same `genome.fasta`, the same
456,148 `mapped.bam` records, and of 3,150,072 `data.bed` lines 12 on each side only (0.0004 %; bound 0.01 %).

**The guarded `NOCONS` line** (`results/t_followup.log`, part 3). The README's code blocks differ from d5a8edd's
only in that line. Block 1, run verbatim: on a mock of run 20250829_1136 it lists G0385_i1 twice and moves
`meta_flye/G0385_i1`, `bins/G0385_i1`, `checkm2` and `sv` aside, as d5a8edd's does; in a run whose
`fastq_filtered/` has no `.fastq` it prints two empty lines and leaves `sv/` in place, where d5a8edd's printed the
run folder's five entries and moved `sv/` aside; with every sample having a consensus both leave `sv/` in place.

**Generation** (`results/t_followup.log`, part 1), with a copy of the colleague's config (sha256 19d892a32d247e9b,
his current one) and with the test config: both trees write the same 243 files; only `s15_bin.sh` (one
`--seed 1` line added to each of its 24 `metabat2` calls) and `s21_mijamp.sh` (each of its 24 lookups `find -L`,
with two comment lines) differ. `metabat_seed` 0 and 7 give `--seed 0` and `--seed 7`; -1, 1.5, `x` and `true` stop
the generator with a message naming `metabat_seed`. All 226 shell scripts pass `bash -n`.

**Regression** (`results/tests_followup.log`): follow-up tests 39 of 39; bin-consensus tests 46 of 46; no-consensus
stub tests 21 of 21; cutoff tier 34; Flye fallback 35; min_search 29; report unit 45 of 45; polish passes 13 of 13;
polish generation 17 of 17; s07 fixtures 31 PASS, 0 FAIL; GTDB-Tk resume 6 cases, as with d5a8edd.

Lines in the logs that look like problems:

- `.bash_profile: line 12/13: .../brew: No such file or directory`: printed by the tester's login profile in each
  job shell; not part of the tests.
- `README block 1, earlier tree (control), run without fastq_filtered/*.fastq: prints the folder's names and moves
  sv aside`: the PASS of a control; it shows the behaviour that the guard removes.
- The `[SKIP] s21_mijamp ... (MIJAMP output dir not empty)` lines: the 21 samples whose MIJAMP output the copy
  already had.
