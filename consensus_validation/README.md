# Validation of the consensus size check and the per-sample Autocycler minimum

The change (commits 2ba5ee1 and 61ee567 on d4c3ed2): in a run of December 2026, 11 of 24 isolate consensus genomes
were fragments (9 kb to 1.7 Mb of 2 to 5 Mb) and every stage logged `OK`. `autocycler cluster` keeps a cluster only if
it holds contigs from at least `--min_assemblies` assemblies (by default a quarter of them, 6 to 8 here); where the
assemblers split the chromosome in different places, no chromosome cluster reached that, while small elements that many
assemblers built alike passed and became the whole consensus. Now:

- `s12_collect` compares each consensus with the samplesheet's `genome_length` and logs a `WARN` below
  `consensus_min_fraction` of it (default 0.5; 0 turns it off), naming the clusters passed, the minimum the clustering
  was made with (as `s09_cluster` recorded it in `clustering/pipeline_min_assemblies.txt`; none recorded: automatic)
  and the longest failed clusters with the number of assemblies they are in.
- `autocycler_min_assemblies` (a number, or sample -> number) is passed to `autocycler cluster` as `--min_assemblies`;
  invalid values stop the generator before it writes anything. `s09_cluster` keeps an existing `clustering/` and logs a
  `WARN` when it was made with another minimum.
- README, "Consensus smaller than the genome": the cause, how to compare values on a scratch copy of a sample's
  assembly graph, and how to cluster samples of a finished run again.

## Tests

`checks/` holds the assertions, `results/consensus.json` what they read, `results/test_elementcheck.log` a local test,
and `cluster/` what produced the results (SGE cluster). In `cluster/` and the results, paths in the colleague's folders
are written as `<user>`; the results record the sha256 of each script as it ran (`scripts`), so the copies here whose
paths were rewritten have other checksums. Every test records the git blob of the generator it ran, and
`cluster/collect_consensus.py` regenerates each stage script that ran from its tree and compares it byte for byte
(`bind`). The cluster tests ran a tree labelled `5ec8316`: 61ee567 before one README sentence (on the stages'
`-hold_jid`) was reworded; `k2` compares its generator with 61ee567's, `k8` its README commands block by block.

- `checks/k1_settings.py` (local): the setting unset, empty, per sample and global; nine invalid values; the value
  of `consensus_min_fraction` in s12; s12 the same with and without the setting; the size check, run with bash on a
  fake clustering, reporting the recorded minimum (no stamp, `automatic`, `5`, ` 7 ` with CR, `seven`); d4c3ed2
  ignoring the setting (positive control).
- `cluster/regen.sge` -> `regen` (k2): the December run generated from its own pod5 folder, sample table and config
  by d4c3ed2 and the candidate, and by the candidate with `autocycler_min_assemblies` G0032_i2 3, G0065_i2 3,
  G0361_i1 5.
- `cluster/setup.py`, `setup.sge`, `step.sh sw` -> `sw` (k3): s12 of both commits on copies of the run's 24 consensus
  genomes and clustering summaries; the check rebuilds every expected `WARN` from the copies.
- `step.sh k4` -> `k4` (k4): a test run holding copies of G0032_i2, G0065_i2, G0361_i1 and G0349_i1 (control), s09
  with the setting and the old `clustering/` in place.
- `cluster/sweep.sge`, `precheck.sge`, `precheck2.sge`, `elementcheck.py` + `elementcheck.sge`, and locally
  `test_elementcheck.py` -> `values`, `test_elementcheck.log` (k5): Autocycler 0.8.1 on copies of the three samples'
  assembly graphs with minimums 2 to 8, then the s10/s11 commands, overlap checks of the consensus genomes, and the
  reads across the junctions of the mobile elements of G0032_i2 (15 kb) and G0065_i2 (57 kb) in their integrated,
  excised (empty site) and circular forms, with synthetic positive-control reads; `test_elementcheck.py` runs the
  element script on a synthetic genome with the element integrated on either strand. `readcheck.sge` ->
  `readcheck_superseded`: a first version of the read test, not used by the checks (its empty site lacked the att
  core and its circle junction lay inside the element).
- `step.sh proc` (the README's move and submit blocks, extracted by `readme_blocks.py`), `mijamp_rerun.sh`,
  `step.sh after` -> `procedure`, `consensus`, `downstream` (k6, k7): the README procedure in the same test run,
  s09 to s21. The test run's `bams/` held no per-barcode BAMs at first, so s21_mijamp skipped the three samples; it
  ran again after their BAMs were copied in (`mijamp_rerun.sh`).
- `cluster/readme_scratch.py`, `k6.sge` -> `readme_scratch` (k8): the README's scratch-copy commands as written, for
  G0032_i2 with 3 to 7, G0065_i2 with 3 and 4, G0361_i1 with 4 to 6. These two scripts and their evidence folder
  (`k6/`) carry the label K6 from before the checks were renumbered; the check is `k8_readme.py`.
- `cluster/fingerprint.sh` -> `fingerprint` (k9 in the ledger): size and modification time of every file of the
  December run's folders that the tests read, its software and its pod5 folder, before (two baselines) and after
  all tests, and the files in the run owned by the tester.

Test environment: Autocycler 0.8.1 (with the automatic minimum it gives the December run's passing clusters for the
three samples), minimap2 2.30, Prokka 1.15.6 and Bakta 1.12.2; GTDB-Tk 2.7.2 with release r220, older than the
December run's (2.8.0, r232): it names the archaea `Methanobrevibacter_A smithii_A`, r232 `Methanocatella intestini`. A first
procedure run with minimums 7, 7 and 6 was stopped when the sweep showed better values; it is not part of these results.
`setup.sge` prints `rc=$?` after `$(date)`, which resets it, so its END line reads `rc=0` whatever happened (the checks
read the files setup made, not that line); `collect.sge` takes the exit code first.

## Results

| sample | consensus before | `autocycler_min_assemblies` | consensus after | CheckM2 |
|---|---|---|---|---|
| G0032_i2 | 15,070 bp (1 element) | 3 | 2,050,018 bp, 1 circular contig | 99.93 % |
| G0065_i2 | 61,202 bp (2 elements) | 3 | 2,119,217 + 4,082 bp, circular | 99.89 % |
| G0361_i1 | 8,798 bp (1 element) | 5 | 1,953,623 bp: 1,585,265 + 366,419 bp and 13 unitigs under 600 bp, covering 94.7 % of its one complete assembly contig once | 99.1 % |

- G0032_i2 with 4 to 7 resolved into 19 contigs holding its 15 kb element twice. Reads cross both junctions of the
  integrated element (37 and 20) and never an empty site (0); synthetic control reads are counted 25 of 25.
- G0065_i2 with 4 gives its chromosome without the 57 kb element, which 61 and 53 reads show integrated and 8 show
  excised.
- G0361_i1 with 4 holds about 0.5 Mb twice (1.24 times the covered bases), with 6 it covers 77.4 %.
- The eight other small consensus genomes were not clustered again here. Their `WARN` (results `sw`) names their
  longest failed clusters: G0174_i2, LL_i39 and V356_i4 have one of 1.69 to 1.85 Mb, in two assemblies each; the
  longest of G0075_i4, G0317_i1, G0391_i2 and G0416_i3 is 0.78 to 1.07 Mb (genome_length 2 Mb), of Helper_aerob
  1.49 Mb (5 Mb).
