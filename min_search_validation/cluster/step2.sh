#!/bin/bash
# usage: step2.sh proc|after
# rc2: the optional re-clustering of G0317_i1, Helper_aerob and LL_i39 by the README procedure of the pushed tree
# (c2b8919), run in the test copy rc2/run. proc: snapshot, the README's move-aside block, regeneration with
# autocycler_min_assemblies for the three, the README's submit block. after: snapshot and pipeline.log copy.
set -u
W=/ebio/abt3_scratch/jmarsh/software/science/recluster; NPY=/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python
E=$W/evidence2; LOG=$E/steps.log; RUN=$W/rc2/run; TREE=c2b8919
STUB=/ebio/abt3_scratch/jmarsh/software/science/annot_fix/mini/pod5_stub
SAMPLES="G0317_i1 Helper_aerob LL_i39"
STAGES="s09_cluster s10_trim_resolve s11_combine s12_collect s12b_polish s13_map_reads s14_meta_assemble s15_bin s16_classify s17_checkm2 s18_annotate s18b_sv s18c_snv s18d_minor s18e_phava s19_aggregate s20_report s21_mijamp"
mkdir -p $E $W/logs
gen() {  # cfg tag
    $NPY $W/trees/$TREE/generate_pipeline.py --pod5-dir $STUB --samplesheet $W/ss/ss_rc2.tsv --output-dir $RUN --config $W/cfg/$1.yaml > $W/logs/gen2_$2.log 2>&1
    local rc=$?
    echo "STEP $2 gen tree=$TREE cfg=$1 rc=$rc blob=$(git hash-object $W/trees/$TREE/generate_pipeline.py)" >> $LOG
}
snap() {  # sha256 of the three samples' clustering, consensus and per-sample outputs
    ( cd $RUN && find autocycler/*/clustering autocycler/*/consensus_assembly.* consensus mapping meta_flye bins bakta minor phava mijamp \
          -type f 2>/dev/null | sort | xargs -r sha256sum ) > $E/snap_$1.txt
    echo "STEP snap $1 files=$(wc -l < $E/snap_$1.txt)" >> $LOG
}
case "$1" in
  proc) snap proc_before; cp $RUN/pipeline.log $E/pipeline_proc_before.log
        $NPY $W/scripts/readme_blocks.py $W/trees/$TREE/README.md $RUN "$SAMPLES" $E >> $LOG
        bash $E/proc_move.sh > $E/proc_move.out 2>&1; echo "STEP proc move rc=$?" >> $LOG
        snap proc_moved
        gen cfg_rc2_set proc
        for s in $STAGES; do [ -f $RUN/submit_scripts/$s.sh ] && cp $RUN/submit_scripts/$s.sh $E/rc2__${s}__proc.sh; done
        bash $E/proc_submit.sh > $E/proc_submit.out 2>&1
        echo "STEP proc submit rc=$? jobs=$(grep -c 'has been submitted' $E/proc_submit.out)" >> $LOG ;;
  after) snap after; cp $RUN/pipeline.log $E/pipeline_after.log ;;
  *) echo "unknown step $1"; exit 2 ;;
esac
tail -n 4 $LOG
