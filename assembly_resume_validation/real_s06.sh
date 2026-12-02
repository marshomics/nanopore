#!/bin/bash
# Real-data check of s06: generate a one-sample pipeline, link the four subsamples of an earlier run,
# run check_autocycler_env.sh, and submit the s06 batches as SGE jobs named <prefix>_<batch>.
# A second call with the same work dir resubmits the batches (resume).
# usage: real_s06.sh <generator> <config> <samplesheet> <pod5 dir> <earlier run root> <work dir> <python with yaml> <job prefix>
set -euo pipefail
GEN=$1; CFG=$2; SS=$3; POD5=$4; SRC=$5; W=$6; PY=$7; PRE=$8
S=$(tail -n +2 "$SS" | cut -f2 | head -1)
if [ ! -e "$W/out" ]; then
    mkdir -p "$W"
    "$PY" "$GEN" --pod5-dir "$POD5" --samplesheet "$SS" --output-dir "$W/out" --config "$CFG" > "$W/generate.log" 2>&1
    mkdir -p "$W/out/autocycler/$S"
    for n in 01 02 03 04; do ln -s "$SRC/autocycler/$S/sample_$n.fastq" "$W/out/autocycler/$S/sample_$n.fastq"; done
    rc=0; bash "$W/out/submit_scripts/check_autocycler_env.sh" > "$W/env_check.txt" 2>&1 || rc=$?
    echo "exit $rc" >> "$W/env_check.txt"
fi
cd "$W/out/submit_scripts"
for b in s06_assemble_batch_*.sh; do
    id=$(qsub -terse -N "${PRE}_${b%.sh}" "$b")
    printf '%s\t%s\t%s\n' "${PRE}_${b%.sh}" "${id%%.*}" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$W/jobs.tsv"
done
tail -n 8 "$W/jobs.tsv"
