# Validation of s18e_phava

Two rules apply. **R4** (`RULES.md`) accepted the stage's integration of PhaVa and its fraction
filter at spiked fractions of 0.05, 0.20 and 0.50. **R8** (`RULES_R8.md`) accepts the second route
to a call added later, an exact binomial test of a candidate's inverted reads against the sample's
own background rate, at spiked fractions of 0.01 and 0.02 on candidates with at least 500 forward
reads. R8 reuses R4's workspace read-only and writes under `val_r8/`, so R4's evidence is untouched.

The settings of the phase-variation stage (PhaVa 0.2.3, read cap, call thresholds) were tested
under rule R4, fixed in `RULES.md` before any spiked result was seen. The amendments are dated
there: A1 before any PhaVa run, A2 after the two control runs. The gate checks that recomputed
every number from the raw PhaVa tables are kept with the session notes. Data: run
`20261012_cm_conjugation` (Cminuta01: *Christensenella minuta* DSM 22607; Tube14_T002_conj:
*Methanobrevibacter smithii* T002), sup v5.2.0 reads, minimap2 2.31, EMBOSS einverted 6.6.0.0,
pysam 0.24.1.

| file | what it does |
|---|---|
| `time_phava.sge` | timing run at the read cap: GFF conversion, read subsample, `phava variation_wf --reportAll`, annotation (time, memory and disk recorded); its PhaVa run is the R4 control |
| `val_prep_from_timing.sge` | rule R4 per sample: takes the control from the timing run, draws the 20 spiked invertons and writes the edited read sets |
| `val_prep.sge` | the same with its own control run (for re-running from scratch) |
| `val_cond.sge` | PhaVa on one spiked read set, in its own directory |
| `geno_val.sge` | re-count (`phava_tools.py genotype`) and annotation of one condition, as in production |
| `spike_inv.py` | the draw (`select`) and the read edits (`edit`): in a seeded fraction of the reads whose s13 alignment spans an inverton with 50 bp to spare, the bases aligned to the segment are reverse-complemented and their qualities reversed |
| `val_metrics.py` | metrics per sample and fraction (`results/metrics.tsv`) and per spiked inverton (`results/val_invertons.tsv`) |
| `plot_accuracy.py` | the figure `results/phava_validation_accuracy.png` |
| `inv_regeno.py`, `regeno.sge` | independent count of an inverton's two orientations with mappy (cross-check of the re-count) |
| `test_phava_stats.py` | unit checks of the background-rate route: the binomial tail (against scipy where installed), the Clopper-Pearson limit, Benjamini-Hochberg, the rate estimator, the whole call table, and `segment_copies` |
| `r8_prep.sge` | rule R8: reuses R4's workspace read-only, re-annotates the control with and without the route, draws 20 invertons with at least 500 forward reads and writes the 1 % and 2 % read sets under `val_r8/` |
| `r8_cond.sge` | rule R8: PhaVa on one spiked read set, then the production re-count and annotation, and again with the route off for criterion 6 |
| `r8_metrics.py` | rule R8 metrics and verdict (`metrics_r8.tsv`, `val_invertons_r8.tsv`, `control_r8.tsv`) |

Paths at the top of each script point to the cluster locations used here; change them to re-run
on other data. The engine (`phava_tools.py`) is the one next to `generate_pipeline.py`.

Results (`results/`):

- `metrics.tsv`: one row per sample and fraction, giving called spiked invertons, how many are within 0.05,
  the median and largest error, the same for PhaVa's joint count, and the unspiked calls against the
  control.
- `val_invertons.tsv`: every spiked inverton and fraction, with truth, re-counted and PhaVa counts.
- `spiked_*.tsv`, `truth_*.tsv`: the draw and the edited reads.
- `design.json`: the settings, written before the first spiked run.
- `timing.json`: run time, memory and disk at the cap.

## Rule R9: the background-rate route, 1 % and 2 % (accepted)

**R9 holds in every criterion** (`results/metrics_r9.tsv`, `results/blind_r9.tsv`,
`results/guard_r9.tsv`, `results/r9_verdict.log`). Seed 9 throughout, so no inverton and no edited
read set of R8 is reused, and specificity moved to two controls never opened beforehand.

| criterion | result |
|---|---|
| 1 detection | 20 of 20 in every condition; none fell under the read minimum |
| 2 accuracy | median absolute difference 0.0001-0.0002, largest 0.0020 |
| 3 no spill-over | the called undrawn invertons equal the control's in every condition |
| 4 clean control | no drawn inverton has an inverted read in its control |
| 5 independent confirmation | Cminuta02's 4 background-only calls all confirmed, 3 exactly and 1 within 0.0011; Tube15_T002_conj called none; 40 deep empty candidates returned 0 inverted reads |
| 6 fraction route unchanged | 0 calls lost and 0 fractions moved, spiked and blind |
| 7 the guard fires | all 20 guard rows have a duplicated segment and none was called by the route |

In all four spiked conditions the fraction rule called none of the 80 spiked invertons the
background route called. Tube15_T002_conj is the cleanest specificity evidence in the set: 1,941
spanned candidates, no inverted read anywhere, no call by either route. Cminuta02 carries calls at
0.45 % and 0.55 %, below anything the fraction rule can reach, in the organism whose sibling
library carries three between 2.92 % and 2.99 %.

## Rule R8: the background-rate route, 1 % and 2 % (superseded by R9)

**R8 does not hold as written: criterion 5 fails.** Criteria 1, 2, 3, 4 and 6 hold in all four
conditions (`results/metrics_r8.tsv`, `results/r8_verdict.log`).

- **Detection** 19 of 20, 19 of 20, 20 of 20, 20 of 20; every spiked inverton carried at least 3
  inverted reads, so none was excluded. All 78 were called by the background route alone: at 1 %
  and 2 % the fraction rule calls none of them.
- **Accuracy** median absolute difference from the truth 0.0001 to 0.0003, largest 0.0076, against
  limits of 0.01 and 0.02.
- **The one miss**, `1:2008304-2008317-2008796-2008809` in Cminuta01 at both fractions, is the
  segment-copy guard doing its job: that segment has a near-identical copy elsewhere
  (`segment_copies` 2), so the route refused it although its tail was 3e-27. The draw inherits
  amendment A1, which excludes candidates overlapping another *candidate*, but not segments with a
  copy elsewhere in the genome.
- **Criterion 5 fails**: the Cminuta01 control has 3 candidates called by the background route
  alone, against a pre-registered bound of 2. They are 24/808 (2.97 %), 29/969 (2.99 %) and
  35/1200 (2.92 %), all intergenic, all with `segment_copies` 1, all with tails from 1e-85 to
  1e-124. The first is the inverton named in amendment A2, which the s18d minority-variant groups
  put at 3.0 % by a different method. An independent count with `inv_regeno.py` (mappy, its own
  templates, reads from the BAM) reproduces all six Cminuta01 control calls to within 0.001 in
  fraction, with identical inverted-read counts, and finds 0 inverted reads at each of five deep
  candidates the pipeline calls empty (`results/regeno_r8_Cminuta01.tsv`).

  So the three are real invertons that sit just under 3 %, not false calls. The criterion encoded
  the wrong prior: its bound was argued from 81 libraries of methanogens and *E. coli*, where
  low-frequency invertons are rare, and applied to a *Christensenella minuta* genome that carries
  at least six, three of them between 2.92 % and 2.99 %. `RULES.md` does not allow a rule to be
  changed after a result is seen, so R8 stands as failed and the route is **not** accepted under
  it. Accepting it needs a criterion that tests specificity against an independent count rather
  than an assumed abundance, fixed before a fresh run.

Rule R4 holds in all six conditions. All 20 spiked invertons are called in each, every re-counted
fraction is within 0.05 of the truth (median error 0.0004–0.0077), and the unspiked calls equal the
control's (Cminuta01: the same 3; Tube14: none). PhaVa's joint counts were off by more than 0.05 at 6 of
the 40 spiked invertons (overestimates of 0.06–0.43). With them, Tube14 would have failed the accuracy
criterion (15 of 20 within 0.05); this is amendment A2's re-count.

