# Rule R9: acceptance of the background-rate call route of s18e_phava (fixed 2026-12-18, before any R9 result)

R8 (`RULES_R8.md`) tested the route at spiked fractions of 0.01 and 0.02. Detection, accuracy,
spill-over, the clean control and the fraction route being unchanged all held. Its specificity
criterion failed: it allowed at most 2 candidates called by the background route alone in a
control, and the Cminuta01 control has 3. Those three were then shown to be real invertons at
2.92 %, 2.97 % and 2.99 %, one of them the inverton of amendment A2 that s18d puts at 3.0 % by a
different method, all three reproduced by an independent count. The criterion was therefore
testing the wrong thing: it bounded **how many** invertons a genome may carry, a quantity argued
from methanogens and *E. coli* and not applicable to *Christensenella minuta*.

R9 replaces that criterion with one that asks whether each call can be **confirmed independently**,
sets no bound on how many a control may contain, and re-tests everything else on a fresh seed and,
for specificity, on two samples whose PhaVa tables have never been inspected in this work.

## What changes from R8

- **Fresh seed.** The draw and the read edits use seed 9; R8 used seed 1. No drawn inverton and no
  edited read set of R8 is reused.
- **A blind specificity arm.** Specificity is judged on the controls of **Cminuta02** and
  **Tube15_T002_conj**, whose `phava_ratio.tsv`, `genotype.tsv` and `subsample.json` already exist
  from the production run of `20261012_cm_conjugation` at the validated cap, and which have not been
  opened during this work. They are replicate libraries of the same two organisms as the spiked
  samples, so similar invertons are expected; what has not been observed is whether the route's
  calls there are independently confirmable, which is what criterion 5 tests.
- **The segment-copy guard becomes a designed test.** R8's single detection miss was a drawn
  inverton whose segment has a near-identical copy elsewhere, which the guard refused on purpose.
  R9 draws those separately as guard controls and requires the guard to fire on them.

## Design

- Samples, spiked arm: Cminuta01 (Bakta GFF3) and Tube14_T002_conj (Prokka GFF).
- Samples, blind specificity arm: Cminuta02 (Bakta GFF3) and Tube15_T002_conj (Prokka GFF),
  controls only, not spiked.
- Reads, control and annotation: as R4 and R8.
- **Draw** (seed 9), from control invertons with 0 reverse reads, at least 500 forward reads, a
  segment of 30-2,000 bp, at least 10 kb from each other and from every inverton with a reverse
  read in the control, and overlapping no other candidate (amendment A1):
  - **20 test invertons** per sample whose `segment_copies` is 1.
  - **5 guard controls** per sample whose `segment_copies` is greater than 1. If fewer than 5
    qualify, the draw takes what there is and the number is recorded; if none qualifies,
    criterion 7 is reported as not evaluable for that sample and the others still bind.
- Edit: as R4, `spike_inv.py edit`, seed 9, fractions f = 0.01 and 0.02, applied to the test
  invertons and the guard controls alike.
- Truth per inverton: f_real = edited spanning reads / spanning reads, k_real = edited spanning reads.
- **Independent count**: `inv_regeno.py` (mappy, its own two templates, reads taken from the s13
  BAM, PhaVa's rules applied to the primary hit), at the same subsample fraction.

## Acceptance (all must hold in both samples of the arm concerned)

1. **Detection.** Among the 20 test invertons with k_real at least 3, at least 95 % are called in
   every spiked condition. Those with k_real below 3 are excluded and counted: neither route can
   call fewer than `phava_min_reverse_reads` inverted reads by design.
2. **Accuracy.** For the called test invertons of a condition, |reverse_fraction - f_real| is at
   most 0.02 for at least 90 % of them, and the median absolute difference is at most 0.01.
3. **No spill-over.** In every spiked condition the set of called invertons that were neither
   drawn as test invertons nor as guard controls equals the control's.
4. **Clean control.** No drawn inverton, test or guard, has a reverse read in its control.
5. **Independent confirmation, on the blind arm.** In the Cminuta02 and Tube15_T002_conj controls:
   - every candidate called by the background route alone is confirmed by the independent count,
     which must report an inverted fraction within 0.01 absolute of the pipeline's and at least
     `phava_min_reverse_reads` inverted reads;
   - every such candidate has `segment_copies` of 1;
   - of the 20 deepest candidates the pipeline reports with no inverted read, the independent count
     reports no inverted read for all 20.

   **R9 sets no bound on how many candidates a control may call by either route.** A genome may
   carry as many invertons as it carries; what must hold is that each call survives an independent
   count and that candidates the pipeline calls empty are empty.
6. **The fraction route is unchanged.** In every condition and both blind controls, every inverton
   the fraction rule alone would call is still called, with `call_basis` of `fraction` or `both`,
   and its `reverse_fraction`, `ci_low` and `ci_high` equal the values the unmodified code produces
   on the same inputs.
7. **The guard fires.** Every guard control has `segment_copies` greater than 1 and is not called
   by the background route in any spiked condition, whatever its tail.

If R9 fails, the cause is found and fixed in the integration (rate estimator, multiple-testing
step, segment check, parsing) and the whole validation is re-run; the rule is not changed.

## What R9 does not test

- einverted candidate finding, the read subsample and the re-count, accepted under R4.
- Fractions below 0.01, and candidates with fewer than 500 forward reads.
- Overlapping candidates, excluded by amendment A1.
- **Data independence.** `inv_regeno.py` and the production re-count are independent
  implementations, in different libraries, with different read-selection and alignment-parsing
  code, but both take their reads from the same s13 mapping. Criterion 5 therefore tests whether a
  call survives a second implementation, not whether it survives a second experiment. The
  experiment-level check available in this repo is the s18d minority-variant groups, which are
  reported alongside but are not part of acceptance because s18d output does not exist for every
  validation sample.
