# Validation of the annotation fixes: Prokka's env, Prokka's `--proteins` headers, a missing annotator

The change (commits ce293cc, 4ccfb18, 74ed52a and 2af3af2 on 950593b): in a run of December 2026,
`s18_annotate` annotated none of the 25 genomes routed to Prokka (16 isolates and 9 bins, all
Archaea). `conda_env_bakta` named an env that held only Bakta, as the README's install recipe made
it, so `prokka` was not found (exit 127); the stage then logged `prokka failed (rc=127) with
--proteins; retrying without it` and failed again, which read like a problem with the samplesheet's
`reference_proteins`. The genomes routed to Bakta did use them. Now:

- Prokka runs from `conda_env_prokka` (unset: `conda_env_bakta`, as before), because Bakta 1.12 and
  Prokka 1.15.6 can no longer be installed in one env (README install step 3); `s18_annotate`
  activates that env in a subshell for each Prokka call.
- Prokka gets its `--proteins` reference in its own header format (`>ID EC~~~gene~~~product~~~COG`),
  without the organism tag and RefSeq's `MULTISPECIES: `; before, a RefSeq reference put
  `[Methanobrevibacter intestini]` into the products. Converted copies are cached per source file
  (path, size, modification time) instead of per file name.
- `s18_annotate` checks both annotators before the first genome and logs their versions; a genome
  whose annotator is missing is reported (`<genome>: not annotated, ...`, a per-sample failure)
  instead of retried without `--proteins`, and a tool that cannot be started (exit 126 or 127) is
  not retried.
- `submit_all.sh` runs `submit_scripts/check_annotation_env.sh` before it submits anything and stops
  when `bakta` or `prokka` is missing (`SKIP_ENV_CHECK=1` skips the checks).

## Tests

`checks/` holds the assertions, `results/` what they read, `cluster/` what produced it (SGE cluster;
the env builds and solves ran on the login node, as the compute nodes have no internet).

- `checks/g1_prepare.py`: the reference preparation of 2af3af2 and 950593b on synthetic files
  (RefSeq headers with plain and nested organism tags and `MULTISPECIES: `, Prokka and Bakta format,
  GenBank, a FASTA without headers, a missing file, two files of the same name, an edited file).
- `cluster/regen.sge`, `cluster/collect_gen.py` → `results/gen.json`: the December run's pipeline
  generated from its own pod5 folder, sample table and config by each commit and by 950593b, without
  and with `conda_env_prokka` (g2).
- `cluster/build_envs.sh` → `results/envbuild_summary.txt`: the Bakta env and the Prokka env built
  with the README's commands; dry-run solves of this script, of 2026-12-02 and of
  `blast>=2.17 prokka=1.15.6` collected by `cluster/collect_solves.py` → `results/solves.json`
  (two logs of a compute-node attempt without DNS are listed there as excluded); the database check
  of Bakta 1.9.4, read from its wheel, and the database's `version.json` → `results/bakta194_schema.txt`.
- `cluster/gate_case.sh`, `cluster/collect_gates.py` → `results/gates.json`:
  `check_annotation_env.sh` in five env cases, and `submit_all.sh` with a stub `qsub` (g7, g8).
- `cluster/mini_setup.sge`, `cluster/step.sh`, `cluster/ctrl.sge`, `cluster/collect_scenario.py` →
  `results/scenario.json`: two samples of the December run in a test run with copies of their
  consensus, reads, mapping and GTDB-Tk results: G0349_i1 (archaeon, Prokka, samplesheet reference
  Mintestini.faa) and Helper_aerob (*E. coli*, Bakta, Ecoli.faa). A: 950593b's `s18_annotate` with
  `conda_env_bakta` set to the Bakta env; A2: 950593b's `s18b_sv`, `s18d_minor`, `s18e_phava`;
  B: 2af3af2's `s18_annotate` without `conda_env_prokka`; C: regenerated with `conda_env_prokka`,
  then `check_annotation_env.sh`; C2: `s18d_minor` again without moving its results (control);
  C3: the README procedure for genomes whose annotator was missing; D: `s18_annotate` again. Control
  for the header conversion: Prokka 1.15.6 on G0349_i1 with the unconverted reference.
  `cluster/fingerprint.sh` recorded size and modification time of every file in the December run's
  output, software and pod5 folders before and after all tests (g3 to g6, g9).
- `checks/g10_readme.py`: the README's statements against the code and these results.

Run a check from the repository root, e.g. `python3 annotation_validation/checks/g5_separate_env.py`
(Python 3; g1 imports the generator, which needs PyYAML). The checks read both commits through git.
Paths in the December run's folders are written `/ebio/abt3_scratch/<user>/...`.

## Results

| check | result |
|---|---|
| g1 reference preparation | RefSeq headers (8, plain and nested organism tags, `MULTISPECIES: `) converted for Prokka to `>ID ~~~~~~product~~~` with sequences and order unchanged, while 950593b passed them as-is; Prokka-format and GenBank files passed to Prokka unchanged; a Bakta-format file rearranged for Prokka with the EC number from its dbxrefs, and a Prokka-format file for Bakta keeping gene, product and EC; Prokka's own header rule reads the cleaned product from every converted header; Bakta copies of the RefSeq file without nested tags and of the GenBank file byte-identical to 950593b's; same-named files in two folders and an edited file get their own copies (950593b shared one); a FASTA without headers is reported unusable for Prokka |
| g2 generation | the December run: only `submit_all.sh`, `s18_annotate.sh`, `_resolve_annotation_plan.py` and the new `check_annotation_env.sh` differ from 950593b's (221 scripts, `bash -n` clean); without `conda_env_prokka`, Prokka runs in the stage env; with it, in that env in a subshell |
| g3 before (A) | G0349_i1: `prokka failed (rc=127) with --proteins; retrying without it`, then `prokka failed (rc=127)`; Helper_aerob annotated by Bakta, 1,109 of 1,550 CDS from the reference (UserProtein) |
| g4 Prokka missing (B) | Bakta's version logged; one `WARN` naming the env, the key (`conda_env_prokka unset, so conda_env_bakta`) and the 1 genome routed to Prokka; `G0349_i1: not annotated, ...`; no retry; the stage ends with 1 per-sample failure |
| g5 Prokka env (C3) | `prokka 1.15.6 (conda env .../prokka_archaea)`, G0349_i1 with `proteins=samplesheet+reformatted` (`Mintestini.<hash>.prokka.faa`): 1,712 of 1,831 CDS from the reference, as with the unconverted reference, and 0 products with an organism tag against 1,603 |
| g6 resume (D) | both genomes skipped, no annotator started, the stage ends successfully |
| g7 env check | both envs right: `[OK]` for each, exit 0; Prokka env without prokka, Prokka env missing, Bakta env without bakta, `conda_env_prokka` unset with a Bakta-only env: one `[ERR]` line naming key, env and problem, exit 1 |
| g8 submit gate | annotation check failing: exit 1, nothing submitted, one `FAIL` event naming `annotation_env_check.txt`; both checks passing: all 42 stages submitted in order; `SKIP_ENV_CHECK=1`: all submitted, also with a failing env; only the Autocycler check failing: exit 1, nothing submitted |
| g9 rerun procedure | before (A2): PhaVa candidates of G0349_i1 with a left gene 0 of 2,429, minority-variant sites with a locus tag 0 of 364, no GFF in the SV sample table, `no annotation` WARNs of `s18b_sv` and `s18e_phava`; without moving the folders aside `s18d_minor` skipped both samples (C2); after the procedure (C3): 2,429 of 2,429, 364 of 364, G0349_i1's Prokka GFF, no such WARN, each stage started after `s18_annotate` had finished; 18,189 files of the December run's folders unchanged |
| g10 README | install commands equal to those that built the test envs; the solver statements match the logs (no solution for `bakta=1.12.2 prokka=1.15.6` in either channel order; unpinned `bakta prokka` gives Bakta 1.9.4, whose database schema is 5 where the database's major version is 6; `blast>=2.17` with `prokka=1.15.6` has no solution because of perl-bioperl); four stale statements of 950593b gone |
