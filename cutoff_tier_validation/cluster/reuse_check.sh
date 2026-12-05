#!/bin/bash
# the final engine's tier phase on copies of G0393_i1's 30 candidate records of the copy (no autocycler: a rebuild would show)
set -u
T=/ebio/abt3_scratch/jmarsh/software/science/recluster/release/reuse_check; rm -rf $T; mkdir -p $T/autocycler/G0393_i1 $T/min_search/G0393_i1 $T/consensus
C=/ebio/abt3_scratch/jmarsh/software/science/recluster/release/runC
cp -p $C/min_search/G0393_i1/../../autocycler/G0393_i1/input_assemblies.yaml $T/autocycler/G0393_i1/ 2>/dev/null || true
for d in $C/min_search/G0393_i1/c0.*; do cp -rp $d $T/min_search/G0393_i1/; done
ls -d $T/min_search/G0393_i1/c0.* | wc -l
printf 'sample\tgenome_length\treads\tdefault_bases\tdefault_completeness\tdefault_contamination\tautocycler\tauto_min\nG0393_i1\t2000000\t\t1722507\t86.21\t0.02\tno acceptable candidate\t7\n' > $T/min_search/fallback_plan.tsv
printf 'sample\tgenome_length\texplicit_min\nG0393_i1\t2000000\t\n' > $T/samples.tsv
/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python /ebio/abt3_scratch/jmarsh/software/science/recluster/release/scripts/min_search_final.py tier --samples $T/samples.tsv --autocycler $T/autocycler --search-dir $T/min_search --consensus-dir $T/consensus --search --cutoffs 0.1,0.15,0.25,0.3,0.4 --autocycler-bin /nonexistent/autocycler --threads 8 2>&1 | cut -c1-260
echo "rc=$?"
ls $T/min_search/checkm2_tier/input | wc -l
