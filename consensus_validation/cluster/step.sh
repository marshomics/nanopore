#!/bin/bash
# usage: step.sh sw|k4|k4after|proc|after
set -u
W=/ebio/abt3_scratch/jmarsh/software/science/recluster; NPY=/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python
E=$W/evidence; LOG=$E/steps.log; RUN=$W/rc/run
STUB=/ebio/abt3_scratch/jmarsh/software/science/annot_fix/mini/pod5_stub
STAGES="s09_cluster s10_trim_resolve s11_combine s12_collect s12b_polish s13_map_reads s14_meta_assemble s15_bin s16_classify s17_checkm2 s18_annotate s18b_sv s18c_snv s18d_minor s18e_phava s19_aggregate s20_report s21_mijamp"
gen() {  # tree cfg tag
    $NPY $W/trees/$1/generate_pipeline.py --pod5-dir $STUB --samplesheet $W/ss/ss_rc.tsv --output-dir $RUN --config $W/cfg/$2.yaml > $W/logs/gen_$3.log 2>&1
    echo "STEP $3 gen tree=$1 cfg=$2 rc=$? blob=$(git hash-object $W/trees/$1/generate_pipeline.py)" >> $LOG
}
snap() {  # sha256 of the four samples' clustering and consensus, and of the control's per-sample outputs
    ( cd $RUN && find autocycler/*/clustering autocycler/*/consensus_assembly.* consensus mapping/G0349_i1 meta_flye/G0349_i1 bins/G0349_i1 \
          bakta/G0349_i1 bakta/G0349_i1_bin.* minor/G0349_i1 phava/G0349_i1 mijamp/G0349_i1 -type f 2>/dev/null | sort | xargs -r sha256sum ) > $E/snap_$1.txt
    echo "STEP snap $1 files=$(wc -l < $E/snap_$1.txt)" >> $LOG
}
case "$1" in
  sw) for t in d4c3ed2 5ec8316; do cp $W/sw/$t/submit_scripts/s12_collect.sh $E/sw_${t}__s12_collect.sh
        echo "STEP sw $t $(cd $W/sw/$t/submit_scripts && qsub s12_collect.sh)" >> $LOG; done ;;
  k4) gen 5ec8316 cfg_rc_set k4; snap k4_before; cp $RUN/submit_scripts/s09_cluster.sh $E/rc__s09_cluster__k4.sh
      echo "STEP k4 $(cd $RUN/submit_scripts && qsub s09_cluster.sh)" >> $LOG ;;
  proc) snap proc_before; cp $RUN/pipeline.log $E/pipeline_proc_before.log
        $NPY $W/scripts/readme_blocks.py $W/trees/5ec8316/README.md $RUN "G0032_i2 G0065_i2 G0361_i1" $E >> $LOG
        bash $E/proc_move.sh > $E/proc_move.out 2>&1; echo "STEP proc move rc=$?" >> $LOG
        snap proc_moved
        gen 5ec8316 cfg_rc_set proc
        for s in $STAGES; do [ -f $RUN/submit_scripts/$s.sh ] && cp $RUN/submit_scripts/$s.sh $E/rc__${s}__proc.sh; done
        bash $E/proc_submit.sh > $E/proc_submit.out 2>&1
        echo "STEP proc submit rc=$? jobs=$(grep -c 'has been submitted' $E/proc_submit.out)" >> $LOG ;;
  k4after) snap k4_after; cp $RUN/pipeline.log $E/pipeline_k4.log ;;
  after) snap after; cp $RUN/pipeline.log $E/pipeline_after.log ;;
  *) echo "unknown step $1"; exit 2 ;;
esac
tail -n 3 $LOG
