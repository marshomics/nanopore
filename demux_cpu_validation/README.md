# Validation of demux on the CPU and of the activation prefix (rule R6)

Rule, scripts and results of the validation described in the main README ("Demux resources and conda
activation"). `RULES.md` (rule R6) was written before the first job and amendment A1 before the
repeated test A; `results/rules_record.txt` holds the sha256 and write time of each version
(R6 at 2026-10-22T16:06:04Z, with A1 at 2026-10-22T16:10:31Z).

| test | result | files in `results/` |
|---|---|---|
| A, first run (job 6284853, node514, 6 × 2G) | confounded: `OMP_NUM_THREADS=3` was set for both lines, and OpenBLAS then uses 3 threads; the new line took 8 s, the old one 6 s | `act_compare.log` |
| A, repeated after A1 (job 6284923, node519, 6 × 2G) | criterion 1 **not met**: on node519 the generated line activated in 2 s with the thread variables unset and in 2 s with `OMP_NUM_THREADS=3`, and left them as they were. The line without the prefix also finished, in 2 s: the stall is intermittent and did not recur on demand, so this test shows that the prefix is harmless, not that it prevents the stall | `act_compare2.log` |
| B: `s02_demux` and `s02b_demux_bam` on a node without GPUs | criterion 2 met: `s02_demux` ran on node524 (no GPU) in 16 s, peak 0.4 GB; `s02b_demux_bam` ran on node524 (no GPU) in 1 min, peak 1.0 GB; both exited 0 and gave the same 6 FASTQ files (36960 reads) and 6 BAMs (36960 reads), with the same read ids per file, as S1's runs on GPU nodes | `cpu1_vs_S1.json`, `cpu1_pipeline.log`, `cpu1_outputs_ls.txt`, `qacct_*.txt`, `qhost_ngpu.txt` |

## Scripts, in the order they ran

1. `val_setup.sh` – a pipeline from the new generator for rule R5's four-file test folder
   (`../basecall_split_validation/`), with S1's `basecalls.bam` linked in, and test copies of
   `s02_demux.sh` and `s02b_demux_bam.sh` that differ only in the job name and the removed hold.
2. `val_submit.sh` – records the rule, then submits test A (`act_compare.sge`, node514–519), the two
   test-B jobs (GPU-less nodes only) and `compare_cpu.sge`, which compares the outputs with S1's using
   `../basecall_split_validation/demux_compare.py` and collects the accounting records.
3. `act_compare2.sge` – test A repeated after amendment A1.
