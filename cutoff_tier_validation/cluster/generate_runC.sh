#!/bin/bash
# the pipeline generated for the copy with this version (the tree before the reuse change and the s18 guard)
set -e
cd /ebio/abt3_scratch/jmarsh/software/science/recluster/release && rm -rf tree && mkdir tree && tar -xzf tree_release_202612050500.tgz -C tree
sha256sum tree/generate_pipeline.py tree/min_search.py tree/README.md | cut -c1-16
C=/ebio/abt3_scratch/jmarsh/software/science/recluster/release/runC
/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python tree/generate_pipeline.py --pod5-dir /ebio/abt3_scratch/jmarsh/software/science/annot_fix/mini/pod5_stub --samplesheet /ebio/abt3_scratch/jmarsh/software/science/recluster/release/ss_jk.tsv --output-dir $C --config /ebio/abt3_scratch/jmarsh/software/science/recluster/cfg/cfg_ms.yaml > /ebio/abt3_scratch/jmarsh/software/science/recluster/release/logs/gen_runC.log 2>&1; echo "gen rc=$?"
n=0; f=0; for x in $C/submit_scripts/*.sh; do n=$((n+1)); bash -n "$x" || f=$((f+1)); done; echo "bash -n: $n scripts, $f failed"
grep -c . $C/submit_scripts/s11b_samples.tsv
grep -o -- '--cutoffs [0-9.,]*\|--flye-max-contamination [0-9.]*' $C/submit_scripts/s11b_consensus_check.sh | sort -u
