# Validation of the barcode-token boundary in the demux file lookups

The change (one commit on `fbb0309`):

- **`generate_pipeline.py`, `barcode_find_clauses`** (new): builds the `find -name` clauses that match a
  samplesheet barcode in a demux filename. The barcode token must be followed by a character that is not a digit
  (`[!0-9]`), so `NB1` no longer also matches `NB10`-`NB19` and `barcode01` no longer matches `barcode010`. The
  extension is tested as a separate `find` group, so a token directly before the extension (`run_NB1.fastq`) still
  matches. `s03_rename` and `s21_mijamp` both use it; before, each built its own `*<token>*.<ext>` patterns.
- **`s03_rename`** sorts the matched files before concatenating them, so a barcode split over several FASTQ files
  gives the same `fastq/<sample>.fastq` every time.
- **`s21_mijamp`** counts the matching BAMs instead of taking `head -1`. With exactly one it proceeds as before;
  with several it logs a `WARN` naming them and skips the sample, because taking one would analyse part of the
  barcode's reads without saying so and `find`'s order is the directory's.

Nothing in the six runs of `/ebio/abt3_scratch/jkisker/output` was mis-selected by the old patterns: dorado wrote
`..._barcode01_...` names there, whose zero-padded labels do not collide, and each barcode's glob matched exactly
one file. The fix removes the hazard for `NB`-style names and for a barcode with more than one BAM.

## Files

| file | what |
|---|---|
| `checks/test_barcode_match.py` | part 1: generation by `fbb0309` and by the tree under test into the same folder, file by file, for two configs and both samplesheet spellings; `bash -n`. Part 2: the `s03_rename` lookup line taken verbatim and run on fixture folders in three naming layouts. Part 3: the `s21_mijamp` lookup block run on BAM fixtures (one match, two matches, a link, a nested link, a broken link, none) |
| `cluster/tests_barcode_match.sge` | the regression run: `test_barcode_match.py` plus the suites of earlier releases on the tree under test |
| `results/tests_barcode_match.log`, `results/t_barcode_match.log` | the regression run and the output of `test_barcode_match.py` |

## Result

`test_barcode_match.py`: 48 of 48 checks passed. Generation differs from `fbb0309` in `s03_rename.sh` and
`s21_mijamp.sh` only, in the intended lines only, for both configs and both samplesheet spellings; all 226
generated scripts pass `bash -n`.

The lookup on fixtures, per barcode of 1-24:

| layout | example filename | old pattern | new pattern |
|---|---|---|---|
| dorado | `PAY88360_pass_barcode01_a545_00000000_0.fastq` | 1 file | 1 file |
| `NB` before the extension | `run_NB1.fastq` | 11 files for NB1, 6 for NB2 | 1 file |
| `NB` with a suffix | `run_NB1_0.fastq` | 11 files for NB1, 6 for NB2 | 1 file |

The `s21_mijamp` lookup: one regular BAM, a link and a link below `bams/` give that file; a broken link and no file
give none; two BAMs for one barcode give `n_bam=2` and no `bam_file`, where `fbb0309` returned the first of the two.

The suites of earlier releases pass unchanged on this tree: bin consensus 46 of 46, no-consensus stubs 21 of 21,
cutoff tier 34, Flye fallback 35, `min_search` 29, report unit 45 of 45, polish passes 13 of 13, polish generation
17 of 17, s07 fixtures 31 pass and 0 fail, `gtdbtk_resume` 6 cases. `bin_followup_validation/checks/test_followup.py`
is not re-run: it is a pinned comparison of `d5a8edd` with `fbb0309` that any later tree fails by construction, and
the link behaviour it covered is now part 3 of this suite.

## Commands (SGE cluster, 17 December 2026)

```bash
BM=/ebio/abt3_scratch/jmarsh/software/science/recluster/bmrel   # tree/ = the tree under test, old_tree/ = fbb0309
qsub -o $BM/logs/tests_barcode_match.log $BM/tree/barcode_match_validation/cluster/tests_barcode_match.sge
```
