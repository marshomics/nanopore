#!/bin/bash
# README "A run made before this version" (Samples without a consensus) with real data, part 2 of 2, on a submit host
# after earlier_run_copy.sge: "new" runs the README's second block as it is (R set to the copy); the control "old"
# submits the same stages (job names ending in _ctl).
set -uo pipefail
NC=/ebio/abt3_scratch/jmarsh/software/science/recluster/ncrel
T3=$NC/r3
[ -f "$T3/ready" ] || { echo "earlier_run_copy.sge has not finished"; exit 1; }
X=$T3/new/run
( export R=$X; bash -e "$T3/new/block2.sh" ) > "$T3/new/block2.out" 2>&1; echo "new: README block 2 rc=$?"; cat "$T3/new/block2.out"
X=$T3/old/run
STAGES=$(grep -o 'for s in [^;]*;' "$T3/new/block2.sh" | sed 's/^for s in //; s/;$//')
cd "$X/submit_scripts" && for s in $STAGES; do [ -f $s.sh ] && qsub $s.sh; done
