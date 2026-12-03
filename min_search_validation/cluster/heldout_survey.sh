#!/bin/bash
# Read-only survey of runs (other than 20250430_1510) with Autocycler output: per sample, whether clustering/ and
# input_assemblies.gfa exist, the consensus size, the genome_size its s05 script used, and its CheckM2 values.
for R in /ebio/abt3_scratch/jmarsh/nanopore/meghna_june/output /ebio/abt3_scratch/jmarsh/nanopore/no_sample_id/output \
         /ebio/abt3_scratch/jmarsh/nanopore/20261012_cm_conjugation/no_sample_id/output \
         /ebio/abt3_scratch/jmarsh/nanopore/20261020_Jan_Conjugation/output /ebio/abt3_scratch/jmarsh/nanopore/20261020_Jan_Conjugation/output2; do
    [ -d "$R/autocycler" ] || { echo "RUN $R no autocycler/"; continue; }
    echo "RUN $R"
    for d in "$R"/autocycler/*/; do
        s=$(basename "$d")
        case "$s" in assemblies|assemblies_fasta|cluster) continue ;; esac
        [ -s "$d/input_assemblies.gfa" ] || continue
        gs=$(grep -A3 "out_dir $d\\|out_dir ${d%/}" "$R/submit_scripts/s05_subsample.sh" 2>/dev/null | grep -oE 'genome_size [0-9]+' | head -1 | cut -d' ' -f2)
        bp=$(awk '!/^>/ {b += length($0)} END {print b + 0}' "$d/consensus_assembly.fasta" 2>/dev/null)
        nc=$(grep -c '^>' "$d/consensus_assembly.fasta" 2>/dev/null)
        na=$(awk -F'\t' 'NR > 1 && !($5 in a) {a[$5] = 1; n++} END {print n + 0}' "$d/clustering/clustering.tsv" 2>/dev/null)
        q=$(awk -F'\t' -v s="$s" '$1 == s {print $2 "/" $3}' "$R/checkm2/output/quality_report.tsv" 2>/dev/null)
        echo -e "S\t$s\tclustering=$([ -d "$d/clustering" ] && echo y || echo n)\tassemblies=$na\tgenome_size=${gs:-?}\tconsensus_bp=${bp:-0}\tcontigs=${nc:-0}\tcheckm2=${q:-?}"
    done
done
