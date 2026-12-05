#!/bin/bash
# s18_annotate's GTDB-Tk guard: a scratch pipeline without GTDB-Tk output, and two positive controls
set -u
cd /ebio/abt3_scratch/jmarsh/software/science/recluster/release && rm -rf tree_final && mkdir tree_final && tar -xzf tree_final_202612050742.tgz -C tree_final
sha256sum tree_final/generate_pipeline.py tree_final/min_search.py | cut -c1-16
G=/ebio/abt3_scratch/jmarsh/software/science/recluster/release/s18guard; rm -rf $G; mkdir -p $G
/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python tree_final/generate_pipeline.py --pod5-dir /ebio/abt3_scratch/jmarsh/software/science/annot_fix/mini/pod5_stub --samplesheet /ebio/abt3_scratch/jmarsh/software/science/recluster/release/ss_jk.tsv --output-dir $G/run --config /ebio/abt3_scratch/jmarsh/software/science/recluster/release/cfg_runC.yaml > $G/gen.log 2>&1; echo "gen rc=$?"
n=0; f=0; for x in $G/run/submit_scripts/*.sh; do n=$((n+1)); bash -n "$x" || f=$((f+1)); done; echo "bash -n: $n scripts, $f failed"
for x in $G/run/submit_scripts/*.py; do /tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python -m py_compile "$x" || echo "pyc FAIL $x"; done
mkdir -p $G/run/consensus && cp /ebio/abt3_scratch/jmarsh/software/science/recluster/release/runC/consensus/T002_E_coli.fasta $G/run/consensus/
set +e; bash $G/run/submit_scripts/s18_annotate.sh > $G/s18_neg.out 2>&1; echo "negative: s18 rc=$?"; set -e
grep 's18_annotate' $G/run/pipeline.log | cut -c1-260
echo "annotation_plan written: $(ls $G/run/bakta/annotation_plan.tsv 2>/dev/null | wc -l); bakta entries: $(ls $G/run/bakta 2>/dev/null | wc -l)"
# positive controls: the guard lines of the generated script, with a GTDB-Tk summary present, and with no consensus
awk '/^# Without GTDB-Tk/{f=1} f{print} f && /^fi$/{exit}' $G/run/submit_scripts/s18_annotate.sh > $G/guard.sh
wc -l < $G/guard.sh
for case in with_summary no_consensus; do
  P=$G/pos_$case; rm -rf $P; mkdir -p $P
  sed "s#$G/run#$P#g" $G/guard.sh > $P/guard.sh
  mkdir -p $P/consensus $P/gtdbtk/output
  [ $case = with_summary ] && cp $G/run/consensus/T002_E_coli.fasta $P/consensus/ && : > $P/gtdbtk/output/gtdbtk.bac120.summary.tsv
  ( log_event() { echo "EVENT $*"; }; STAGE_FAIL_COUNT=0; source $P/guard.sh; echo "$case: passed the guard" ) 2>&1 | tail -2
done
