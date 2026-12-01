# Validation of the GPU-host exclusion for basecalling (rule R7)

The change: `basecall_exclude_hosts` keeps `s01_basecall` (the single job and every chunk job) off the
RTX 2080 Ti hosts, and `s01_basecall` logs a WARN line naming the host and its cards when dorado
reports too little GPU memory (README, "GPU hosts for basecalling"). `RULES.md` holds the pass
criteria, written before any test job; `results/rules_record.txt` holds its sha256 and time, and those
of amendment A1.

## Runs

| run | generator | what it covered |
|---|---|---|
| 1 | first version | criteria 2-4 (generation, scheduler, unit test of the WARN function). The unit test exited 127: where `nvidia-smi` is missing, the function's call to it ended the `set -e` / `pipefail` shell. Outputs in `results/run1/` |
| A1 | | amendment, before any job: criterion 3 counts the queues' run-time limits; the bug is fixed |
| 2 | fixed | criteria 2-4; the three test pipelines of criterion 4 were generated and their `s01_basecall` jobs run with this generator. Outputs in `results/run2/` |
| 3 | final (run 2's plus comment changes) | criteria 2 and 3 again (`results/generate/`, `results/scheduler/`); the test pipelines of criterion 4 regenerated with it are byte-identical to the ones the jobs ran (`results/hint/regen_hint_scripts.txt`) |

## Results

| criterion | result | files |
|---|---|---|
| 1 hosts | 25 of 26 GPU hosts: the cards are below 12,288 MiB on exactly the excluded hosts. 22 hosts from `nvidia-smi` on 2026-12-01; node516, node606 and node703 were full and are taken from the cards that an `s01_basecall` chunk job logged on them on 2026-10-22; node704 was full and is not measured | `results/inventory/` |
| 2 scripts | for the run, disabled, split and shipped configs, every file is byte-identical to the merged HEAD's except `s01_basecall.sh`, which gains exactly the 2 header lines, the 11-line WARN function and 1 call; with `[]` the header lines are absent; 652 scripts pass `bash -n` | `results/generate/` |
| 3 scheduler | 5 scripts × 26 GPU queue instances (`qsub -w v`): 130 of 130 verdicts as expected from the exclusion, the queue's `h_rt` and the host's `gpumem`; the nine hosts refused with "offers only qf:hostname=<host>" by the shipped split script and by the single job at 12G (18 of 18); no refusal for the host name with `[]` | `results/scheduler/` |
| 4 WARN line | dorado 2.2.0 without exclusion: the single job on node705 and chunk 1 of a split run on node523 exited 1 with "Less than 1GB GPU memory available" and logged the WARN line with host and cards; a single job with a model path that does not exist (dorado 2.1.2, node605) aborted with exit 134 and logged none; the unit test logs the WARN line only for a message after the current run's start line | `results/hint/` |

Where the results fall short of the rule as written:

- Criterion 1 asks for `nvidia-smi` on every GPU host. node704 was not measured, and three hosts come
  from a pipeline log of 2026-10-22 rather than from the probe.
- A1 asks that every script that excludes the nine hosts be refused there for the host name. The run
  config's single job asks for 20G, and the scheduler refuses it on the 12G hosts for `gpumem` before
  it evaluates the host list, so for that script (9 cases) the exclusion is not reached. The
  exclusion was observed for both job forms in the two 12G scripts.

## Files

| file | what it is |
|---|---|
| `RULES.md` | rule R7 and amendment A1 |
| `gen_tests_gph.sh` | criteria 2 and 3 and the unit test of criterion 4: generates with the merged HEAD's and the new generator, runs `bash -n` and `qsub -w v` (paths are those of the test environment) |
| `check_regression.py`, `check_scheduler.py`, `check_inventory.py` | the checks of criteria 2, 3 and 1, run on the outputs of `gen_tests_gph.sh`; their outputs are the `check_*.out` and `.tsv` files in `results/` |
| `hint_jobs.sh` | criterion 4: generates three small pipelines and submits their `s01_basecall` jobs. The run used a dorado 2.2.0 binary in another user's folder; this copy takes its path from `DORADO_2_2_0` |
| `inventory.sge` | the `nvidia-smi` probe of criterion 1 (`qsub -q <queue>@<host> -o results/inventory/<host>.log`) |
| `dorado_probe_repeat.sge`, `dorado_probe_versions.sge` | the probes of 2026-11-30 that compared dorado 2.1.2 and 2.2.0 on node701 and node520 (before R7; the basis of the change). They take the 2.2.0 binary from `DORADO_2_2_0` |
| `results/dorado_probes/` | their logs: `rep701.log`, `rep520.log` (3 attempts per version each), `ver701.log` (the 2.1.2 abort, exit 134), `dor701.log`, `dor520.log` (2.1.2, 3,000 reads, exit 0) |
| `results/inventory/` | probe logs, the pipeline-log records, `run20261020_chunks_summary.tsv` (per-chunk host, cards and speed of the split run of 20261020, dorado 2.1.2) and `gpu_inventory.tsv` |
| `results/scheduler/` | `queue_limits.txt` and `qhost_gpu.txt` (snapshots), `qsubv/` (the scheduler's full answer per script and host), `qsubv.tsv`, `scheduler_matrix.tsv` |
| `results/hint/` | the jobs (`jobs.tsv`, `hint_jobs_qacct.txt`), their `pipeline.log` and SGE logs, the generator logs, the unit test |
