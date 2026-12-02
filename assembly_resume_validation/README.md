# Validation of s06 resubmission markers and the autocycler env check

The change: `autocycler helper` exits 0 when its assembler fails (it prints `<program> failed with
status ...`), and `s06_assemble_*` wrote a `.done` marker for the empty result, so a resubmission
skipped the assembly. In a run of December 2026, Raven installed as the Python package `raven` failed
this way 96 times, and NECAT 31 times with "No overlaps were loaded" (in the three of its six
samples that were checked, only 14-16 % of the read bases were in reads of 3 kb or more). Now
`.done` marks only an assembly or Plassembler without plasmids; any other result gets a line in
`<prefix>.failed`, and the next `submit_all.sh` runs it again (README "Resume"). Each batch first checks the env for what the
helper needs (the `check_requirements` lists of Autocycler 0.8.1, the Raven assembler rather than the
Python package, Plassembler's database) and does not run an assembler with something missing;
`submit_all.sh` runs the same check (`submit_scripts/check_autocycler_env.sh`) before it submits
anything.

## Tests

- `stub_test.py <generator> <config> <pod5 dir> <work dir> <out.json>`: generates a one-sample
  pipeline and runs its 8 s06 batches, `check_autocycler_env.sh` and `submit_all.sh` against stub
  programs; only the two lines that activate the conda env are replaced (by a PATH holding the stub
  env; the replaced lines are recorded in the output). Four scenarios: A, eight outcome kinds (an
  assembly, Plassembler without plasmids, six kinds of failure); B, the same batches again, with four
  kinds of `.done` left by the earlier logic; C, minipolish missing, the Python package raven, no
  Plassembler database; D, `submit_all.sh` with a stub `qsub`.
- `real_s06.sh` and `real_s06_collect.py`: the 8 s06 batches of a one-sample pipeline (Tube15_T002_conj,
  the four subsamples of the Autocycler 0.8.1 test of 2026-12-01) as SGE jobs with the real
  Autocycler 0.8.1 env, then the same batches again.

Results: `results/stub.json`, `results/real_s06.json`.

## Results

| check | result |
|---|---|
| A outcomes | 21 assemblies with `.done` (`assembly`), 1 Plassembler without plasmids with `.done` (`no plasmids`), 10 failures of 6 kinds (helper exit 1; failure line with an empty FASTA; with a non-empty FASTA; killed by a signal; output not FASTA; no output) with no `.done`, one `.failed` line, a `WARN` event and no FASTA under the `.fasta` name; each batch's DONE line counts its failures |
| B resubmission | exactly the 10 failures and the 1 empty `.done` without an assembly ran again; 21 assemblies skipped, among them an empty Plassembler `.done`, an empty `.done` with an organized copy and a `.done` written by hand |
| C env check | the 12 miniasm, raven and plassembler assemblies were not run (no marker, one `WARN` each), 12 `FAIL` events named what was missing, and the other 20 assembled |
| D submit_all.sh | incomplete env: exit 1, none of the 34 stage scripts submitted, `FAIL` in pipeline.log; `SKIP_ENV_CHECK=1` and complete env: all 34 submitted once |
| real data | the 8 batches as SGE jobs with the Autocycler 0.8.1 env on the four Tube15_T002_conj subsamples: 29 assemblies with `.done` (`assembly`) and Plassembler without plasmids for subsamples 01, 02 and 04, as in the earlier run on the same subsamples; no failure; the same batches submitted again skipped all 32; `check_autocycler_env.sh`: autocycler and the 8 assemblers OK |
