#!/bin/bash
# Test of README "Applying it to a finished run" on a copy. The finished run is a copy of a run made by the base
# version for the samples (rerun_arm.sh with the base tree: s07-s11b; s12_collect runs here), with stand-ins for the
# outputs of s12b-s21. The new version is generated over it and s07+s08 run without moving anything aside; then the
# README's move-aside block runs (its R and SAMPLES set), and the stages of the README's submit block run in order
# with bash (the README uses qsub) up to s12_collect. recipe_check.py compares the result with the filter arm.
# usage: recipe_test.sh <base-version run> <new tree> <samplesheet> <config> <pod5 stub> <work dir> <python> "<samples>"
set -u
BASE=$1; TREE=$2; SS=$3; CFG=$4; STUB=$5; W=$6; PY=$7; SAMPLES=$8
V=$TREE/plassembler_filter_validation
RUN=$W/run
rm -rf "$W"; mkdir -p "$W"
cp -a "$BASE" "$RUN"
sed -i "s#$BASE#$RUN#g" "$RUN"/submit_scripts/*.sh "$RUN"/submit_scripts/*.tsv 2>/dev/null
bash "$RUN/submit_scripts/s12_collect.sh" >> "$RUN/stdout/s12_collect.log" 2>&1
echo "BASE s12_collect rc=$?"
for S in $SAMPLES; do
    for d in polish/$S mapping/$S meta_flye/$S bins/$S bakta/$S bakta/${S}_bin.1 minor/$S phava/$S mijamp/$S; do
        mkdir -p "$RUN/$d" && echo stand-in > "$RUN/$d/stand_in.txt"
    done
done
for d in gtdbtk checkm2 sv snv; do mkdir -p "$RUN/$d" && echo stand-in > "$RUN/$d/stand_in.txt"; done
snap() { ( cd "$RUN" && find . -type f ! -path './submit_scripts/*' ! -path './stdout/*' ! -name 'pipeline.log*' \
           ! -name 'pipeline_status.sh' ! -name 'submit_all.sh' | LC_ALL=C sort | xargs sha256sum ) > "$W/snap_$1.txt"; }
snap finished
"$PY" "$TREE/generate_pipeline.py" --pod5-dir "$STUB" --samplesheet "$SS" --output-dir "$RUN" --config "$CFG" > "$W/generate.log" 2>&1
echo "GENERATE new version rc=$?"
L0=$(wc -l < "$RUN/pipeline.log")
for s in s07_organize s08_compress; do
    bash "$RUN/submit_scripts/$s.sh" >> "$RUN/stdout/$s.log" 2>&1; echo "STAGE without moving aside: $s rc=$?"
done
tail -n +$((L0 + 1)) "$RUN/pipeline.log" > "$W/events_without_move.log"
snap without_move
"$PY" "$V/readme_block.py" "$TREE/README.md" "Applying it to a finished run" 2 \
    | sed "s#^R=<output-dir>; SAMPLES=\"<sample> <sample>\"#R=$RUN; SAMPLES=\"$SAMPLES\"#" > "$W/move_aside.sh"
"$PY" "$V/readme_block.py" "$TREE/README.md" "Applying it to a finished run" 3 > "$W/submit_block.sh"
( bash -e "$W/move_aside.sh" ); echo "MOVE ASIDE rc=$?"
ls -d "$RUN"/before_plassembler_filter_* > "$W/archive_dir.txt"
( cd "$(cat "$W/archive_dir.txt")" && find . | LC_ALL=C sort ) > "$W/archive_listing.txt"
snap moved
STAGES=$(grep -o 'for s in [^;]*;' "$W/submit_block.sh" | sed 's/^for s in //; s/;$//')
echo "README submit block stages: $STAGES"
L1=$(wc -l < "$RUN/pipeline.log")
for s in $STAGES; do
    [ -f "$RUN/submit_scripts/$s.sh" ] || { echo "STAGE $s: no script"; continue; }
    case $s in s07_organize|s08_compress|s09_cluster|s10_trim_resolve|s11_combine|s11b_consensus_check|s12_collect) ;; *) echo "STAGE $s: not run in this test"; continue ;; esac
    t0=$(date +%s); bash "$RUN/submit_scripts/$s.sh" >> "$RUN/stdout/$s.log" 2>&1; echo "STAGE $s rc=$? $(( $(date +%s) - t0 )) s"
done
tail -n +$((L1 + 1)) "$RUN/pipeline.log" > "$W/events_after_move.log"
snap after
