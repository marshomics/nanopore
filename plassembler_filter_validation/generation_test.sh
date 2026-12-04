#!/bin/bash
# Generation test: the candidate and the base generator write a pipeline for the same samplesheet and config;
# bash -n on every generated shell script and on this folder's scripts; the generated scripts of both, with the
# output folder written as RUN, compared file by file (only s07_organize.sh should differ).
# usage: generation_test.sh <candidate tree> <base tree> <samplesheet> <config> <pod5 stub> <work dir> <python>
set -u
NEW=$1; OLD=$2; SS=$3; CFG=$4; STUB=$5; W=$6; PY=$7
rm -rf "$W"; mkdir -p "$W"
for t in new old; do
    tree=$NEW; [ $t = old ] && tree=$OLD
    "$PY" "$tree/generate_pipeline.py" --pod5-dir "$STUB" --samplesheet "$SS" --output-dir "$W/$t" --config "$CFG" > "$W/generate_$t.log" 2>&1
    echo "GENERATE $t rc=$? scripts=$(ls "$W/$t/submit_scripts"/*.sh | wc -l)"
done
n=0; bad=0
for f in "$W"/new/submit_scripts/*.sh "$W"/new/*.sh "$NEW"/plassembler_filter_validation/*.sh; do
    n=$((n + 1)); bash -n "$f" 2> "$W/bash_n.err" || { bad=$((bad + 1)); echo "BASH_N_FAIL $f: $(head -n 2 "$W/bash_n.err")"; }
done
echo "BASH_N checked=$n failed=$bad"
for f in "$NEW"/plassembler_filter_validation/*.py; do "$PY" -m py_compile "$f" && echo "PY_COMPILE ok $(basename "$f")" || echo "PY_COMPILE_FAIL $f"; done
diffs=""
for f in "$W"/new/submit_scripts/* "$W"/new/*.sh; do
    rel=${f#$W/new/}
    if [ ! -e "$W/old/$rel" ]; then diffs="$diffs $rel(new only)"; continue; fi
    cmp -s <(sed "s#$W/new#RUN#g" "$f") <(sed "s#$W/old#RUN#g" "$W/old/$rel") || diffs="$diffs $rel"
done
for f in "$W"/old/submit_scripts/*; do rel=${f#$W/old/}; [ -e "$W/new/$rel" ] || diffs="$diffs $rel(old only)"; done
echo "GENERATED_DIFFER:${diffs:- none}"
