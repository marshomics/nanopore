#!/bin/bash
# README "A run made before this version" (Samples without a consensus) with real data, part 2 of 2, on a submit host
# after earlier_run_copy.sge: the README's second block as it is, with R set to the copy.
set -uo pipefail
E=/ebio/abt3_scratch/jmarsh/software/science/recluster/bcrel/e2e
[ -f "$E/ready" ] || { echo "earlier_run_copy.sge has not finished"; exit 1; }
X=$E/run
( export R=$X; bash -e "$E/block2.sh" ) > "$E/block2.out" 2>&1; echo "README block 2 rc=$?"; cat "$E/block2.out"
