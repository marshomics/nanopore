#!/bin/bash
# One arm of the rerun of s07-s11b on copies of a finished run's assemblies.
# usage: rerun_arm.sh <tree with generate_pipeline.py> <finished run> <samplesheet of the samples> <config>
#                     <pod5 stub> <arm dir> <python>
# Generates a pipeline in <arm dir>/run, copies the samples' flat assemblies (autocycler/assemblies/<sample>_*;
# s06 output) and the run's CheckM2 values (min_search/checkm2_values.tsv, keyed by FASTA sha256) into it, and runs
# s07_organize, s08_compress, s09_cluster, s10_trim_resolve, s11_combine and s11b_consensus_check one after another
# with bash (stage output in <arm dir>/run/stdout/<stage>.log, as under SGE). The finished run is only read.
set -u
TREE=$1; SRC=$2; SS=$3; CFG=$4; STUB=$5; ARM=$6; PY=$7
RUN=$ARM/run
rm -rf "$ARM"; mkdir -p "$ARM"
"$PY" "$TREE/generate_pipeline.py" --pod5-dir "$STUB" --samplesheet "$SS" --output-dir "$RUN" --config "$CFG" > "$ARM/generate.log" 2>&1
echo "GENERATE rc=$? ($(tail -n 1 "$ARM/generate.log"))"
mkdir -p "$RUN/autocycler/assemblies" "$RUN/min_search"
for S in $(tail -n +2 "$SS" | cut -f2); do
    for f in "$SRC"/autocycler/assemblies/"${S}"_*; do
        case "$f" in *.fasta|*.done|*.failed) cp -p "$f" "$RUN/autocycler/assemblies/" ;; esac
    done
done
[ -f "$SRC/min_search/checkm2_values.tsv" ] && cp -p "$SRC/min_search/checkm2_values.tsv" "$RUN/min_search/"
echo "COPIED $(ls "$RUN/autocycler/assemblies" | wc -l) files; checkm2_values: $(wc -l < "$RUN/min_search/checkm2_values.tsv" 2>/dev/null || echo 0) lines"
for s in s07_organize s08_compress s09_cluster s10_trim_resolve s11_combine s11b_consensus_check; do
    t0=$(date +%s)
    bash "$RUN/submit_scripts/$s.sh" >> "$RUN/stdout/$s.log" 2>&1
    echo "STAGE $s rc=$? $(( $(date +%s) - t0 )) s"
done
grep -E "\[(DONE|FAIL|WARN)\]" "$RUN/pipeline.log" | tail -n 30
