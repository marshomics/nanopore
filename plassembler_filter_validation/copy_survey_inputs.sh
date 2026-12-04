#!/bin/bash
# Copy what the survey of short Plassembler contigs reads from one finished run into a folder of your own
# (plain copies, no links; the run is only read).
# usage: copy_survey_inputs.sh <run dir> <destination dir>
# Copies: autocycler/assemblies/*_plassembler_*.{fasta,done}, autocycler/assemblies_fasta/<sample>/*_plassembler_*,
# autocycler/<sample>/clustering/{clustering.tsv,pipeline_min_assemblies.txt}, autocycler/<sample>/consensus_assembly.fasta,
# consensus/<sample>.fasta, min_search/<sample>/{decision.tsv,chosen_min_assemblies.txt} and Autocycler's own result
# that s11b kept in min_search/<sample>/default/, and submit_scripts/s07_organize.sh.
set -euo pipefail
R=$1; D=$2
[ -d "$R/autocycler/assemblies" ] || { echo "no $R/autocycler/assemblies" >&2; exit 2; }
mkdir -p "$D/autocycler/assemblies" "$D/autocycler/assemblies_fasta" "$D/consensus" "$D/min_search" "$D/submit_scripts"
cp_if() { [ -e "$1" ] && { mkdir -p "$(dirname "$2")"; cp -p "$1" "$2"; } || true; }
for f in "$R"/autocycler/assemblies/*_plassembler_*.fasta "$R"/autocycler/assemblies/*_plassembler_*.done; do
    [ -e "$f" ] && cp -p "$f" "$D/autocycler/assemblies/"
done
for sd in "$R"/autocycler/assemblies_fasta/*/; do
    S=$(basename "$sd")
    mkdir -p "$D/autocycler/assemblies_fasta/$S"
    for f in "$sd"*_plassembler_*.fasta; do [ -e "$f" ] && cp -p "$f" "$D/autocycler/assemblies_fasta/$S/"; done
    ls "$sd" > "$D/autocycler/assemblies_fasta/$S/.listing"
    A="$R/autocycler/$S"
    cp_if "$A/clustering/clustering.tsv" "$D/autocycler/$S/clustering/clustering.tsv"
    cp_if "$A/clustering/pipeline_min_assemblies.txt" "$D/autocycler/$S/clustering/pipeline_min_assemblies.txt"
    cp_if "$A/consensus_assembly.fasta" "$D/autocycler/$S/consensus_assembly.fasta"
    cp_if "$R/consensus/$S.fasta" "$D/consensus/$S.fasta"
    M="$R/min_search/$S"
    cp_if "$M/decision.tsv" "$D/min_search/$S/decision.tsv"
    cp_if "$M/chosen_min_assemblies.txt" "$D/min_search/$S/chosen_min_assemblies.txt"
    cp_if "$M/default/clustering/clustering.tsv" "$D/min_search/$S/default/clustering/clustering.tsv"
    cp_if "$M/default/consensus_assembly.fasta" "$D/min_search/$S/default/consensus_assembly.fasta"
done
cp_if "$R/submit_scripts/s07_organize.sh" "$D/submit_scripts/s07_organize.sh"
echo "copied $(find "$D" -type f | wc -l) files from $R to $D"
