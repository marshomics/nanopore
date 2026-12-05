#!/bin/bash
# manifest of the copy, then README step 1 verbatim
set -e
C=/ebio/abt3_scratch/jmarsh/software/science/recluster/release/runC
find $C -path $C/submit_scripts -prune -o -type f -printf '%P\t%s\t%T@\n' | LC_ALL=C sort > /ebio/abt3_scratch/jmarsh/software/science/recluster/release/logs/manifest_before_step1.tsv
wc -l < /ebio/abt3_scratch/jmarsh/software/science/recluster/release/logs/manifest_before_step1.tsv
for S in $(cut -f2 /ebio/abt3_scratch/jmarsh/software/science/recluster/release/ss_jk.tsv | tail -n +2 | tr -d '\r'); do printf '%s\t%s\n' $S $(sha256sum $C/autocycler/$S/consensus_assembly.fasta | cut -c1-16); done > /ebio/abt3_scratch/jmarsh/software/science/recluster/release/logs/consensus_sha_before.tsv
wc -l < /ebio/abt3_scratch/jmarsh/software/science/recluster/release/logs/consensus_sha_before.tsv
# README "A run made before the fallback", step 1, verbatim (R set to the copy)
R=$C
cd $R/submit_scripts && qsub s11b_consensus_check.sh
date -u +%FT%TZ
