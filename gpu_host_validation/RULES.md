# Rule R7: keeping s01_basecall off GPU hosts whose cards are too small

Written 2026-12-01 (UTC), before any validation job of this change was submitted. The write time and sha256
of this file are recorded in `results/rules_record.txt`.

## Question

Does `basecall_exclude_hosts` keep every s01_basecall job (the single job and each chunk job) off the
listed hosts, without changing anything else the generator writes, and does s01 explain a failure
caused by too little GPU memory?

## Pass criteria (all required)

1. **Hosts.** `nvidia-smi` run on every GPU host shows cards below 12,288 MiB on each of the nine
   default hosts (node520-523, node701-705) and on no other GPU host.
2. **Scripts.** For the merged HEAD's run, disabled, split and shipped configs, every file the new
   generator writes is byte-identical to the HEAD generator's, except `s01_basecall.sh`, which differs
   only by the two header lines of the exclusion and by the hint function and its one call. With
   `basecall_exclude_hosts: []` the header lines are absent. `bash -n` passes for every script.
3. **Scheduler.** `qsub -w v` (nothing is submitted) of generated `s01_basecall.sh` scripts, each
   pinned to every GPU host in turn with `-q <queue>@<host>`, reports "found suitable queue(s)" exactly
   on the hosts that the script does not exclude and that advertise at least the script's `gpumem`
   request (from `qhost -F gpumem`), and "no suitable queues" on all others. Scripts: the shipped
   config (split, 12G), the same with `basecall_exclude_hosts: []`, a single job at `sge_gpumem: "12G"`
   with and without `[]`, and the run config without the key (single job at its own request). So each
   of the nine hosts must be refused by every script that excludes it, and accepted by the 12G
   scripts with `[]`.
4. **Hint.** With dorado 2.2.0 and no exclusion, the single job and chunk task 1 of a split run, each
   run on one of the nine hosts, fail and log the GPU-memory WARN naming the host and its cards; a
   single job that fails for another reason (a model path that does not exist, on a TITAN Xp host) logs
   no such WARN. The hint function, run on a log with the message only before the current run's
   start line, logs nothing.

## Amendment A1 (2026-12-01, after the first generator and scheduler run, before any validation job)

- Criterion 3 did not count the queues' run-time limits. The single-job scripts keep `h_rt=200:0:0`,
  which standard.q (at most 24 h) refuses on every host, excluded or not. Criterion 3 is restated: the
  scheduler's reason is recorded for every refusal. Each of the nine hosts must be refused, with the
  reason "offers only qf:hostname=<host>", by every script that excludes it. No host may be refused for
  that reason by the scripts with `basecall_exclude_hosts: []`. Every other host must be accepted
  unless the scheduler names another of the script's requests.
- The unit test of criterion 4 found a bug: where `nvidia-smi` is missing, the hint function's
  assignment ended a `set -e` / `pipefail` shell (exit 127). The assignment now falls back to an empty
  value. Criteria 2-4 are run again on the fixed generator; the first run's outputs are kept in
  `results/run1/`.
