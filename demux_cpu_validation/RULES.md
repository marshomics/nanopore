# Rule R6: demux on the CPU, and conda activation with one BLAS thread

Written 2026-10-22, before any validation job of this change was submitted. The write time and
sha256 of this file are recorded in `results/rules_record.txt`.

## Questions

1. Does the generated activation line
   (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 mamba activate nanopore`) finish
   where the old one (`mamba activate nanopore`) stalls, and leave the three variables as they were?
2. Do the new `s02_demux` and `s02b_demux_bam` (no GPU request; 6 slots x 4G, 24 h, 6 threads) give
   the same demultiplexed reads on a node without GPUs as the GPU-node runs of rule R5's arm S1?

## Tests

- **A.** One job on a 128-core node (long.q node514–519) with 6 slots x 2G, the `h_vmem` of the
  `s02_demux` job that stalled on 2026-10-22 (6280725): first the new line, then the old line, each
  in a fresh bash that sources `~/.bashrc`.
- **B.** The new generator's `s02_demux` and `s02b_demux_bam` for rule R5's four-file test folder,
  run on S1's `basecalls.bam` on a node with `ngpu` = 0 (node524, node525, node526, node529 or
  node610). The test copies differ from the generated scripts only in the job name and the removed
  hold on `s01_basecall`, which is not run here.

## Pass criteria (all required)

1. A: the old line does not finish within 120 s (timeout, rc 124); the new line finishes within
   30 s with rc 0; after it, `OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS` and `MKL_NUM_THREADS` have
   the values they had before it.
2. B: both jobs run on a node with `ngpu` = 0 and exit 0, and per output file the FASTQs
   (`fastq_raw/`) and the BAMs (`bams/`) hold the same read ids as S1's; `maxvmem` stays below the
   request (6 x 4G) and the run time below 24 h.

## Amendment A1 (2026-10-22, after the first run of test A and before its second)

- In the first run of test A (job 6284853, node514) the old line finished in 6 s. That run was
  confounded: to test that the prefix restores earlier values, it exported `OMP_NUM_THREADS=3`
  before both lines, and OpenBLAS takes its thread count from `OMP_NUM_THREADS` when
  `OPENBLAS_NUM_THREADS` is unset, so the old line ran with 3 BLAS threads. The stalled job had
  none of the three variables set.
- Test A is repeated (`act_compare2.sge`) with `OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS`,
  `MKL_NUM_THREADS` and `GOTO_NUM_THREADS` unset for the old line and for a first run of the new
  line, and with `OMP_NUM_THREADS=3` only for a second run of the new line, which tests the
  restoration. Criterion 1 is unchanged and applies to the repeated run; the first run is reported
  as confounded. Test B is unchanged.
