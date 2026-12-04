# Validation of the Plassembler contig filter (s07_organize)

`s07_organize` now keeps only the Plassembler contigs longer than `plassembler_keep_longer_than` bp (default 2000;
0 keeps them all) in the copies it makes for `autocycler compress`, logs per Plassembler assembly how many contigs
and bp it dropped, and does not copy a Plassembler assembly left without contigs (Autocycler 0.8.1 stops compress at
an empty file). Other assemblers are filtered as before. README, "Plassembler contigs of 2000 bp or less".

Runs: 20250430_1510 (`/ebio/abt3_scratch/<user>/output/20250430_1510`, 24 isolates of 2026-12, re-run from s09 on
2026-12-04 with 34de4bb), and meghna_june, no_sample_id and 20261012_cm_conjugation (`/ebio/abt3_scratch/jmarsh/
nanopore/...`). Everything ran on copies in a folder of our own; the runs were only read (the fingerprint of
`/ebio/abt3_scratch/<user>/` was the same before and after each job: 38414 files, sha256 efa6a274bf87ee0b, no file of
ours). Autocycler 0.8.1, minimap2 2.28, CheckM2 1.1.0; Python 3.10 for the scripts, the system's Python 3.13 for the
generated s07.

## Scripts

- `copy_survey_inputs.sh <run> <dest>`: copies what the survey reads (Plassembler assemblies and markers, their
  organized copies, clustering tables, consensus files, s11b decisions).
- `survey_short_contigs.py --run LABEL=DIR ... --out-prefix P`: every Plassembler contig of at most 2000 bp, whether
  it entered compress, its cluster and the cluster's QC, and whether its sequence is in the final consensus
  (minimap2 `-x map-ont`); `P.contigs.tsv`, `P.assemblies.tsv`, `P.samples.tsv`.
- `s07_test.py`: synthetic assemblies through the s07 of this version and of 34de4bb (cases below), and
  `autocycler compress` on both organized folders.
- `generation_test.sh`: both generators on the 24-isolate samplesheet; `bash -n` on every generated script and on
  this folder's scripts; generated scripts compared with the output folder written as RUN.
- `rerun_arm.sh`: copies a run's flat assemblies (s06 output) of some samples and its CheckM2 values (keyed by the
  FASTA's sha256) into a new pipeline and runs s07, s08, s09, s10, s11 and s11b with bash.
- `copy_rerun_reference.sh`, `compare_consensus.py`: the finished run's state of those samples, and the comparison
  of organized copies, clusters (without the short Plassembler contigs), cluster QC, Autocycler's own consensus, the
  s11b decision and the final consensus, with the consensus contigs lost or gained (minimap2 `-x asm5`).
- `candidate_diff.py`: where two consensus FASTAs differ, and whether given contigs align there.
- `recipe_test.sh`, `readme_block.py`, `recipe_check.py`: README "Applying it to a finished run" on a copy (below).

## Results

### Short Plassembler contigs in four runs (`results/survey.*.tsv`)

| run | samples with Plassembler output | contigs of at most 2000 bp | under min_contig_length (dropped before) | beyond max_contigs (dropped before) | entered compress (1001-2000 bp) | samples affected |
|---|---|---|---|---|---|---|
| 20250430_1510 | 19 of 24 | 105 (71,727 bp) in 5 samples | 76 | 12 (Helper_aerob) | 17 (24,849 bp) | 3: G0361_i1 (2), G0393_i1 (8), G0411_i1 (7) |
| meghna_june | 4 | 2 (3,293 bp) | 0 | 0 | 2 (3,293 bp) | 1: BW29427_Wtara_C01 (2) |
| no_sample_id | 8 | 4 (1,847 bp) | 4 | 0 | 0 | 0 |
| 20261012_cm_conjugation | 4 | 0 | 0 | 0 | 0 | 0 |

The filter changes the compress input only for the 19 contigs of 1001-2000 bp (1,001 to 1,930 bp); the others were
already dropped by `min_contig_length` (1000) or `max_contigs` (25). No Plassembler assembly is left without contigs
in these runs, so no sample's assembly count or automatic `--min_assemblies` changes. All 19 were in clusters that
failed QC, each made of 1 (11 contigs) or 2 (8) Plassembler contigs and nothing else. Their sequence in the final
consensus: G0361_i1 2 within a 366,419 bp contig; G0411_i1 7 absent; BW29427_Wtara_C01 2 within a 1,096,458 bp
contig; G0393_i1 (385-unitig consensus) 2 within contigs of 7,022 and 1,189,897 bp, 4 partly (62-90 % of their
length) in contigs of 1,328 and 7,022 bp, 2 at 85 % identity in a 2,220 bp contig. In run 20250430_1510, 5 samples have no Plassembler output at all: all four runs
of G0075_i4, V356_i4, G0416_i3, G0391_i2 and G0317_i1 failed ("No chromosome was identified").

All Plassembler contigs by length (`results/survey.length_bins.tsv`): no contig of 1001-2000 bp is in a passing
cluster in any of the four runs, while 17 of the 59 of 2001-5000 bp are (9 of 9 in meghna_june, 4 of 14 in
no_sample_id, 4 of 33 in 20250430_1510). A higher threshold would therefore remove members of clusters that pass
QC; whether those clusters would still pass without them was not tested.

`results/plassembler_short_contigs_and_consensus_changes.tsv` lists the 111 contigs with what the filter does to
each (19 dropped from the compress input, 80 under `min_contig_length` and 12 beyond `max_contigs` already) and the
measured change of their sample's consensus.

### Rerun of s07-s11b for the three affected samples of 20250430_1510 (`results/consensus_compare*.tsv`)

Two arms on copies of the same flat assemblies, with Autocycler 0.8.1 and the run's CheckM2 values: control (s07 of
34de4bb) and filter (s07 of this version), then s08, s09, s10, s11, s11b.

| sample | control vs run | filter vs control: organized copies | clusters of the other contigs, QC | Autocycler's consensus | s11b | final consensus |
|---|---|---|---|---|---|---|
| G0361_i1 | identical at every step | 29 same, 2 Plassembler copies without 2 contigs | identical | identical (8,798 bp) | installed m5 in both | identical: 15 contigs, 1,953,623 bp |
| G0393_i1 | identical at every step | 24 same, 3 without 8 contigs | identical | identical (385 unitigs, 1,722,507 bp) | kept in both (no acceptable candidate) | identical |
| G0411_i1 | identical at every step | 28 same, 4 without 7 contigs | identical | identical (2 circular contigs, 2,086,368 bp) | not searched in both | identical |

No consensus contig disappears or appears. The only difference past s07: G0393_i1's lower-minimum candidates m6, m4
and m3 (not chosen in either arm: completeness under 90 % or contamination over 1 %, the same values in both) are 2,
2 and 1 bp shorter. In each, 6, 6 and 3 unitigs are 1 bp longer or shorter than in the control; the longest 3, 3
and 2 of them (636 to 1,814 bp) align end to end, at 100 % identity, to dropped contigs, while the shorter ones (19
to 547 bp) gave no alignment (`results/candidate_diff_G0393_i1.txt`).

### README "Applying it to a finished run" on a copy (`results/recipe_*`, 14 checks, all pass)

The finished run: a copy of the control arm (s07 of 34de4bb, then s08 to s11b) of the three samples, with
`s12_collect` run and stand-ins for the outputs of s12b to s21 (polish, mapping, meta_flye, bins, bakta and the bins'
bakta, minor, phava and mijamp folders of each sample; gtdbtk, checkm2, sv, snv). This version was generated over it
with the same arguments.

- `s07_organize` and `s08_compress` alone: no file changed (3,648 files); s07 kept the 9 Plassembler copies with
  contigs of 2000 bp or less and logged a `WARN` for each (G0393_i1 3, G0361_i1 2, G0411_i1 4); s08 skipped the
  three samples.
- The README's move-aside block (R and SAMPLES set; `results/recipe_move_aside_as_run.sh`) moved the 48 listed items
  that existed (`min_search/G0411_i1` does not: that sample was not searched) and left the other 283 files alone.
- The README's submit list, run with bash in its order up to `s12_collect` (`s12b_polish` is not generated with
  `polish_enabled: false`; s13 to s21 not run): s07 filtered the 9 copies again (`refiltering`, then 59 contigs of
  2000 bp or less dropped, 17 of them, 24,849 bp, of 1000 bp or more); the 11 Plassembler copies equal the filter
  arm's and the 79 copies of other assemblers are unchanged; s11b installed m5 for G0361_i1 again; the consensus of
  each sample, in `autocycler/` and `consensus/`, equals the filter arm's and so the run's; the stand-ins of the later
  stages are in the archive folder, so those stages would run again.

### s07 on synthetic assemblies (`results/s07_fixture_checks.tsv`, 31 checks, all pass on the cluster)

Other assemblers' copies byte-identical to 34de4bb's (including the cap and an empty copy with its `WARN`);
Plassembler contigs of 2001 bp kept, of 2000, 1999, 1500 and 999 bp dropped, with the per-assembly line and the
summary line; a Plassembler assembly left without contigs (1500 + 1200 bp; 900 + 500 bp) not copied, where 34de4bb
copied it or wrote an empty file; an older copy with a short contig filtered again while the sample has no
`input_assemblies.gfa`, kept with a `WARN` once it has; an older empty copy removed; a second run changes nothing;
`plassembler_keep_longer_than: 0` gives 34de4bb's Plassembler copies except the empty one; -1, abc, true and 2000.5
stop the generator; a crash of s07's python logs a `WARN` and a per-sample failure (34de4bb logged success);
`autocycler compress` runs on the new folder and stops with "is an empty file" on 34de4bb's.

### Read-only checks (`results/fingerprints.txt`)

`fingerprint2.sh` before and after each of the five cluster jobs (survey, both rerun arms, comparison and recipe
test, s07 tests): 38414 files, sha256 efa6a274bf87ee0b, 0 files of ours, every time.

### Generation (`results/generation_test.txt`)

Both generators on the 24-isolate samplesheet: rc 0, 222 stage scripts each; `bash -n` passes on 229 scripts
(generated and this folder's); the Python scripts compile; of the generated scripts only `s07_organize.sh` differs.
