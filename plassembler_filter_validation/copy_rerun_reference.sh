#!/bin/bash
# Copy what compare_consensus.py reads of some samples of a finished run (plain copies; the run is only read):
# autocycler/assemblies_fasta/<sample>/, autocycler/<sample>/{input_assemblies.yaml, clustering/clustering.tsv,
# clustering/pipeline_min_assemblies.txt, consensus_assembly.fasta}, min_search/<sample>/{decision.tsv,
# candidates.tsv, chosen_min_assemblies.txt, default/consensus_assembly.fasta, default/clustering/clustering.tsv}
# and consensus/<sample>.fasta.
# usage: copy_rerun_reference.sh <run dir> <destination dir> <sample>...
set -euo pipefail
R=$1; D=$2; shift 2
cp_if() { if [ -e "$1" ]; then mkdir -p "$(dirname "$2")"; cp -p "$1" "$2"; fi; }
for S in "$@"; do
    mkdir -p "$D/autocycler/assemblies_fasta/$S"
    cp -p "$R/autocycler/assemblies_fasta/$S/"*.fasta "$D/autocycler/assemblies_fasta/$S/"
    for f in input_assemblies.yaml clustering/clustering.tsv clustering/pipeline_min_assemblies.txt consensus_assembly.fasta; do
        cp_if "$R/autocycler/$S/$f" "$D/autocycler/$S/$f"
    done
    for f in decision.tsv candidates.tsv chosen_min_assemblies.txt default/consensus_assembly.fasta default/clustering/clustering.tsv; do
        cp_if "$R/min_search/$S/$f" "$D/min_search/$S/$f"
    done
    cp_if "$R/consensus/$S.fasta" "$D/consensus/$S.fasta"
done
echo "copied $(find "$D" -type f | wc -l) files of $# samples from $R to $D"
