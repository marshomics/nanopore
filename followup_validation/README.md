# Validation of the follow-up fixes: the dorado polishing model, dorado 2.2's compressed VCF, the type-strain DB message, minority variants without annotation

The change (commits e7cbe7b, 975bde0, ff04049, 7eb6945 and 2bb89f4 on 9c08bb4): in a run of December 2026,
`s18c_snv` failed all 27 comparisons. Its dorado (2.2.0) picks the polishing model
`dna_r10.4.1_e8.2_400bps_polish_bacterial_methylation@v2.0`, which is not in the shared models folder, and every
comparison tried to download it on a compute node without internet (`curl: (6) Could not resolve host`). The README's
download command named the model dorado 2.1.2 picks (`..._v5.0.0`). In the same run `s18_annotate` logged
`no type-strain DB found — annotating WITHOUT --proteins` although every genome had `reference_proteins` from the
samplesheet, and `s18d_minor` called every site of a genome without annotation `intergenic`. Now:

- `s12b_polish` and `s18c_snv` check the polishing model before the first sample or comparison that runs
  `dorado polish`. `polish_tools.py model` hands dorado a BAM header carrying the reads' basecall model and a
  read-only empty models folder, so dorado names the model it would pick but cannot download it; the stage then looks
  for that model in `polish_models_dir`. A missing model is downloaded once into that folder, as dorado polish itself
  would do; when that fails, the stage logs one `WARN` with the download's last message (without curl's progress
  meter) and the download command, and stops instead of failing every sample or comparison on the same download.
- `submit_all.sh` runs `submit_scripts/check_polish_model.sh` (written only when dorado polish will run) before it
  submits anything, and stops when the model is missing (`SKIP_ENV_CHECK=1` skips the checks); the check never
  downloads.
- dorado 2.2 writes `variants.vcf.gz` where 2.1.2 wrote `variants.vcf`; both stages read either. Without this the SNV
  stage failed with the model in place, too.
- Without a type-strain DB, `s18_annotate` says how many genomes go without `--proteins` (an `OK` line when every
  genome has `reference_proteins` from the samplesheet).
- Minority variants on a contig without annotated features read `no_annotation`, and `s18d_minor` logs a `WARN` for
  a sample without an annotation GFF.

## Tests

`checks/` holds the assertions, `results/followup.json` what they read, `cluster/` what produced it (SGE cluster; the
compute nodes have no internet, the login node has). Every test run records the git blob of the generator that wrote
it, and `cluster/collect_followup.py` regenerates each submitted stage script from its commit's tree and compares it
byte for byte with the script that ran (`bind` in the results); the checks compare those blobs with the commits read
through git.

- `checks/h1_model_probe.py`: `polish_tools.py model` of the tip against stub dorado programs (missing, incomplete,
  empty and complete model; the arguments dorado gets; the read-only empty probe folder and its removal; no resolved
  model, dorado missing, dorado past the timeout).
- `cluster/probe3.sge`, `cluster/login_probe.sh` → `probe_compute_t3`, `probe_login_t3`: the tip's probe with real
  dorado 2.2.0 and 2.1.2 on a compute node and with dorado 2.2.0 on the login node; `models_shared`: the entries of
  the shared models folder before and after all tests (h2). `probe_compute` and `probe_login` hold the same probes
  run earlier with ff04049's `polish_tools.py` (`cluster/probe2.sge`); the checks read the tip's.
- `cluster/regen4.sge` → `gen`: the December run generated from its own pod5 folder, sample table and config by
  9c08bb4 and by each commit, also with `polish_enabled: true` and with `snv_caller: C3P` (h3).
- `cluster/setup.py`, `setup2.py`, `setup3.py`, `step.sh` → `steps`, `bind`, `attempts`, `snv`, `polish`, `plans`,
  `minor_stage`: two samples of the December run in test runs with copies of their consensus, reads, mapping and
  GTDB-Tk results: G0349_i1 (archaeon, Prokka, without annotation where noted) and Helper_aerob (*E. coli*, Bakta).
  One stage per step: `s18c_snv` and `s12b_polish` (review mode) with dorado 2.2.0 and the shared models folder,
  with a folder holding the `@v2.0` model, and with dorado 2.1.2 and the shared folder; `s18_annotate` without a
  type-strain DB, with and without Helper_aerob's `reference_proteins`; `s18d_minor` with G0349_i1 unannotated.
  SA, PA and TA ran 9c08bb4; SB, SC, PB, PC, TB, TC and MB ff04049 (SC and PC are the positive controls for the VCF
  reading); TB2, TC2, SB2, SC2, PB2, PC2, MB2, SD and PD 7eb6945 (SB2 and PB2 the positive controls for the WARN's
  reason); the steps ending in 3 the tip 2bb89f4 (h4 to h6, h8, h9).
- `cluster/reason_test.sh` → `reason_test`: the `ensure_polish_model` function of the saved `s18c_snv.sh` of SB2
  (7eb6945) and SB3 (2bb89f4), run with a stub dorado whose download writes a given log and fails: the real log of
  the offline node, curl's meter followed by a timeout, a dorado error line, an empty log, a 300-character line and
  the meter alone (h4).
- `cluster/minor_engine.sge` → `minor_engine`: the minority-variant engine of 9c08bb4 and ff04049 (the tip's is the
  same file) on G0349_i1 with and without its Prokka GFF (h9).
- `cluster/chk.sh` → `checks`, `submit`, `chk_summary`: `check_polish_model.sh` written by the tip on the login node
  for dorado 2.2.0 with the shared folder (also generated from the December run's own config), with the `@v2.0`
  folder, and for dorado 2.1.2; `submit_all.sh` with a stub `qsub` (h7).
- `checks/h10_readme.py`: the README's statements against the code and these results.
- `cluster/fingerprint.sh` → `fingerprint`: size and modification time of every file in the December run's output,
  software and pod5 folders before and after all tests.

Run a check from the repository root, e.g. `python3 followup_validation/checks/h4_snv_missing.py` (Python 3; h9
needs pandas). Paths in the December run's folders are written `/ebio/abt3_scratch/<user>/...`.

## Results

| check | result |
|---|---|
| h1 model probe | against stub dorado programs: `MISSING <model> <dir>` (exit 1) for a missing model and for one without `weights.pt`, `OK <model> <dir>/<model>` (exit 0) with `config.toml` and `weights.pt`; dorado gets `polish <bam> <fasta> --bacteria --any-bam -v` with a read-only empty `--models-directory` inside the probe's own temporary folder, which is removed afterwards; `ERROR ...` (exit 2) when dorado names no model, is missing or runs past the timeout |
| h2 real dorado | compute node without DNS: dorado 2.2.0 picks `dna_r10.4.1_e8.2_400bps_polish_bacterial_methylation@v2.0`, MISSING from the shared folder (2.02 s); dorado 2.1.2 picks `..._v5.0.0`, OK there (1.95 s); dorado 2.2.0 with the `@v2.0` folder OK (0.68 s); dorado missing: `ERROR` (exit 2); the probe BAM is a header-only BAM samtools reads (0 records), and no temporary folder is left. Login node with internet: MISSING in 0.76 s, the empty writable folder still empty. The shared folder's 6,073 entries are unchanged; only the folder's own modification time changed (11:01:09 UTC, SB3's download attempt) |
| h3 generation | the December run (221 scripts at 9c08bb4; `bash -n` clean in all 10 generations): the tip changes only `submit_all.sh`, `s18c_snv.sh`, `s18_annotate.sh`, `s18d_minor.sh`, `_resolve_annotation_plan.py`, `_polish_tools.py`, `_snv_tools.py`, `_minor_variants.py` and adds `check_polish_model.sh` (222 scripts); with `polish_enabled: true` also `s12b_polish.sh` (223); with `snv_caller: C3P` no check and no probe (221); each of the five commits generates the run |
| h4 missing model, SNV | 9c08bb4: both comparisons failed on `Failed to download polish model`. The tip: one `WARN` naming `@v2.0`, the shared folder, the reason `curl: (6) Could not resolve host: cdn.oxfordnanoportal.com` and the download command; no comparison started, 12 s, no carriage return in `pipeline.log`, where 7eb6945 wrote curl's progress meter and a carriage return into the `WARN`. With stub download logs the tip gives the message for all 6 kinds (`curl: (28) ... Timeout was reached` after a meter, a dorado error line with whitespace squeezed, 200 characters of a 300-character line, `no message, see <run>/polish_model_download.log` for an empty log and for a meter alone); 7eb6945 kept the meter in 3, cut the timeout error to `curl: (28) Failed to connect to cdn.oxford` and gave an empty reason for an empty log |
| h5 model present, SNV | ff04049 with the `@v2.0` folder: both comparisons failed opening `variants.vcf`, as dorado 2.2.0 wrote `variants.vcf.gz`. The tip: model OK, both comparisons `ok` from `variants.vcf.gz` (G0349_i1 0 calls, Helper_aerob 162), `.complete` written, 6.9 min; dorado 2.1.2 with the shared folder: `..._v5.0.0` OK, both `ok` from `variants.vcf` (0 and 164 calls) |
| h6 polishing (review mode) | 9c08bb4: both samples failed on the download. The tip without the model: one `WARN` (reason `curl: (6) ...`), no sample polished. ff04049 with the `@v2.0` folder: G0349_i1's change table from the alignment, then `cp: cannot stat .../variants.vcf`; Helper_aerob without a change table (its polished contig aligns to the draft in 2 pieces). The tip with the `@v2.0` folder: both polished with change tables from dorado's VCF (G0349_i1 7 changes, Helper_aerob 562), `variants.vcf` written; dorado 2.1.2 (`..._v5.0.0`): both polished (2 and 533 changes) |
| h7 submit check | `check_polish_model.sh`: `[ERR]` with the download command (exit 1) for dorado 2.2.0 with the shared folder, also when generated from the December run's own config; `[OK]` (exit 0) for the `@v2.0` folder and for dorado 2.1.2; about 4 s each. `submit_all.sh` with a stub `qsub`: on `[ERR]` nothing submitted and one `FAIL` event naming `polish_model_check.txt`; all 42 stages in order when the check passes or with `SKIP_ENV_CHECK=1` |
| h8 type-strain message | 9c08bb4: `annotating WITHOUT --proteins` although both genomes have `reference_proteins`. The tip: `type_strain_db: none found` and `no type-strain DB found; all 2 genomes have reference_proteins from the samplesheet` (`OK`); with Helper_aerob's reference removed, a `WARN` that the 1 of 2 genomes without `reference_proteins` is annotated without `--proteins` |
| h9 minority variants | the engine on G0349_i1 without its GFF: 364 sites `intergenic` at 9c08bb4, `no_annotation` in ff04049 (engine 1.1 → 1.2; groups `unannotated [no_annotation xN]`); with the Prokka GFF `sites.tsv` and `groups.tsv` byte-identical. The tip's `s18d_minor`: `WARN` `G0349_i1: no annotation GFF; effects will read no_annotation` for G0349_i1 only; its 364 sites `no_annotation`, none of Helper_aerob's 5,128; the report's gene table shows `no_annotation` |
| h10 README | the 9 statements (polishing model per dorado version, as the probes measured; `check_polish_model.sh` and `polish_model_check.txt`; the stage checks; dorado 2.2's `variants.vcf.gz`; the type-strain DB lines; `no_annotation`) are in the README; the fixed `..._v5.0.0` download command of 9c08bb4 is gone |

The 18,189 files of the December run's output, software and pod5 folders kept their size and modification time
through all tests, and none is owned by the tester.
