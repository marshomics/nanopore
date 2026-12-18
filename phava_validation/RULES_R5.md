# Rule R5: acceptance of the background-rate call route of s18e_phava (fixed 2026-12-18, before any R5 validation result)

R4 accepted PhaVa's recommended report filter, at least 3 reads in the inverted orientation and
at least 3 % of the reads counted there, at spiked fractions of 0.05, 0.20 and 0.50. Above about
100 counted reads the read minimum never binds, so that filter's detection floor is flat at 3 %
however deep the library, and the band between the floor and R4's lowest spike was never tested.
R5 accepts a **second route to a call**: an exact binomial test of a candidate's inverted read
count against a background inverted-read rate estimated from the same sample. R5 does not re-test
the fraction route, whose thresholds are unchanged.

## The route under test

- **Background rate.** Over every candidate of the sample, summed from PhaVa's joint counts
  (the only measure applied uniformly to all candidates), candidates significant at the same
  alpha are excluded and the rate recomputed, for at most 5 rounds or until the excluded set
  stops growing. The rate used in the test is the upper limit of the one-sided 95 %
  Clopper-Pearson interval on the retained totals, found by bisection on the same binomial
  tail, so a sample with no inverted read anywhere still gets a positive, finite rate (about
  3/n), floored at `phava_background_min_rate`. PhaVa's joint counting loses
  reference-orientation reads where candidates sit close together (amendment A2), so this
  estimate is an over-estimate of the true error rate and the test is conservative.
- **Per candidate.** The one-sided binomial tail P(X >= reverse_reads) at counted_reads trials
  and that rate, then Benjamini-Hochberg over the sample's spanned candidates, giving `q_background`.
- **Segment copies.** For each candidate the test alone would call, its segment is aligned back to
  the consensus with minimap2; hits of at least 90 % identity over at least 90 % of its length are
  counted, together with exact occurrences of the segment and its reverse complement, which
  catch identical copies too short for minimap2 to seed. More than one means a near-identical
  copy elsewhere could supply the inverted reads by mismapping, which a genome-wide background
  rate cannot see. Where minimap2 cannot be run the field is `NA`, which does not block a call,
  and the stage logs a warning; the stage already requires minimap2 and skips the sample without it.
- **The call.** The background route calls a candidate when `q_background` is at most
  `phava_background_alpha`, it has at least `phava_min_reverse_reads` inverted reads, and
  `segment_copies` is 1. `called` is the fraction route OR this route, and `call_basis` records
  which of the two, or both, applied.

## Design

- Samples: Cminuta01 (Bakta GFF3) and Tube14_T002_conj (Prokka GFF), as in R4.
- Reads: all primary and unmapped reads of the sample's s13 mapping, subsampled by read name
  (seeded) to `phava_max_depth`; the same reads in every condition of a sample, as in R4.
- Control: PhaVa (`variation_wf --reportAll`) on the unmodified reads, re-analysed with the
  background route on.
- Spiked invertons: 20 per sample, drawn with seed 1 from the control invertons with 0 reverse
  reads, **at least 500 forward reads**, a middle segment of 30-2,000 bp, at least 10 kb from each
  other and from every inverton with a reverse read in the control, and overlapping no other
  candidate (amendment A1, carried over). The read floor is new to R5: at f = 0.01 a candidate with
  500 spanning reads carries about 5 inverted reads, and a shallower one would fall under the
  3-read minimum that both routes keep. If fewer than 20 candidates qualify, the draw takes what
  there is and the number is recorded.
- Edit: as in R4, `spike_inv.py edit`. Fractions f = 0.01 and 0.02.
- Truth per inverton: f_real = edited spanning reads / spanning reads, and k_real = edited
  spanning reads.
- Each spiked read set is analysed like the control, in its own PhaVa directory, at production
  settings.

## Acceptance (all must hold in both samples)

1. **Detection.** Among spiked invertons with k_real at least 3, at least 95 % are called in every
   spiked condition. Invertons with k_real below 3 are excluded from this criterion and their
   number is reported: neither route can call fewer than 3 inverted reads by design, so a draw
   that lands below it is a property of the draw, not a failure of the test.
2. **Accuracy.** For the called spiked invertons of a condition, |reverse_fraction - f_real| is at
   most 0.02 for at least 90 % of them, and the median absolute difference is at most 0.01.
3. **No spill-over.** In every spiked condition the set of called unspiked invertons equals the
   control's.
4. **Clean control.** No spiked inverton has a reverse read in the control (checks the draw).
5. **Specificity of the new route.** In each sample's control, at most 2 candidates are called by
   the background route alone, and every one of them is listed in the results. Rationale, fixed
   before the result: across the 81 libraries of six nanopore runs examined on 2026-12-18, outside
   the *E. coli* fim switch, only 3 of 200,184 spanned candidates carried 2 or more inverted reads
   after re-counting. Genuine low-frequency invertons therefore occur at well under one per
   library, and a control in which the new route calls more than 2 would point to a miscalibrated
   background rather than to biology.
6. **The fraction route is unchanged.** In every condition, every inverton the fraction rule alone
   would call is still called, with `call_basis` of `fraction` or `both`, and its
   `reverse_fraction`, `ci_low` and `ci_high` equal the values the unmodified code produces on the
   same inputs.

If R5 fails, the cause is found and fixed in the integration (rate estimator, multiple-testing
step, segment check, parsing) and the whole validation is re-run; the rule is not changed. If it
fails at f = 0.01 but holds at f = 0.02, the background route ships unchanged and the README
records 0.02 as the lowest validated fraction.

## What R5 does not test

- einverted candidate finding, the read subsample and the re-count, all accepted under R4.
- Fractions below 0.01, and candidates with fewer than 500 forward reads.
- Overlapping candidates, excluded by amendment A1: editing one changes the bases of the others,
  so criterion 3 cannot be evaluated for them. In production every inverton still lists its
  `overlapping_candidates`, and the segment-copy check above covers the related artefact.
