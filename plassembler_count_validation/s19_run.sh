#!/bin/bash
# Run the s19_aggregate.sh of a freshly generated pipeline on the samples of a finished run: the sample
# folders under autocycler/ and the consensus files are linked from the finished run, not copied.
# usage: s19_run.sh <generator> <config> <samplesheet> <pod5 dir> <finished run root> <new work dir> <python with yaml>
set -euo pipefail
GEN=$1; CFG=$2; SS=$3; POD5=$4; SRC=$5; W=$6; PY=$7
[ ! -e "$W" ] || { echo "STOP: $W exists"; exit 2; }
mkdir -p "$W"
"$PY" "$GEN" --pod5-dir "$POD5" --samplesheet "$SS" --output-dir "$W/out" --config "$CFG" > "$W/generate.log" 2>&1
mkdir -p "$W/out/autocycler" "$W/out/consensus"
for s in $(tail -n +2 "$SS" | cut -f2); do
    rm -rf "$W/out/autocycler/$s"
    ln -s "$SRC/autocycler/$s" "$W/out/autocycler/$s"
    ln -s "$SRC/consensus/$s.fasta" "$W/out/consensus/$s.fasta"
done
set +e
bash "$W/out/submit_scripts/s19_aggregate.sh" > "$W/s19.out" 2>&1
echo $? > "$W/s19.exit"
echo "s19 exit $(cat "$W/s19.exit")"
