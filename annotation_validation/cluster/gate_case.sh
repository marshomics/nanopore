#!/bin/bash
# usage: gate_case.sh <case>   (run on the login node, as jmarsh)
# Generates the two-sample pipeline with the candidate generator for one config case, runs its
# check_annotation_env.sh, and (cases b, ok_all, auto_fail) its submit_all.sh with qsub replaced by
# a recorder. Results: annot_fix/gates/<case>/result.txt
AF=/ebio/abt3_scratch/jmarsh/software/science/annot_fix
M=$AF/mini; NPY=/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python
TREE=$AF/trees/2af3af2; AUTO=/ebio/abt3_scratch/jmarsh/software/science/autocycler_env_test/env
case=$1; D=$AF/gates/$case; rm -rf $D; mkdir -p $D
sed '/^conda_env_prokka:/d' $M/cfg_C.yaml > $D/cfg.yaml          # cfg_A plus nothing
set_key() { if grep -q "^$1:" $D/cfg.yaml; then sed -i "s#^$1: .*#$1: $2#" $D/cfg.yaml; else echo "$1: $2" >> $D/cfg.yaml; fi; }
set_key conda_env_autocycler $AUTO   # complete autocycler env, so only the annotation check can fail
case $case in
  ok)            set_key conda_env_prokka $AF/envs/prokka_archaea ;;
  prokka_none)   set_key conda_env_prokka $AF/envs/bakta ;;
  prokka_absent) set_key conda_env_prokka $AF/envs/does_not_exist ;;
  bakta_none)    set_key conda_env_bakta $AF/envs/prokka_archaea; set_key conda_env_prokka $AF/envs/prokka_archaea ;;
  unset)         : ;;
  auto_fail)     set_key conda_env_prokka $AF/envs/prokka_archaea; set_key conda_env_autocycler $AF/envs/bakta ;;
esac
$NPY $TREE/generate_pipeline.py --pod5-dir $M/pod5_stub --samplesheet $M/ss.tsv --output-dir $D/run --config $D/cfg.yaml > $D/gen.log 2>&1
echo "GEN rc=$? blob=$(git hash-object $TREE/generate_pipeline.py)" > $D/result.txt
{ echo "KEYS $(grep -E '^conda_env_(bakta|prokka|autocycler):' $D/cfg.yaml | tr '\n' ' ')"
  bash $D/run/submit_scripts/check_annotation_env.sh > $D/check.out 2>&1; echo "CHECK rc=$?"
  sed 's/^/CHECKLINE /' $D/check.out | grep -E '^CHECKLINE \[(OK|ERR)\]'
} >> $D/result.txt
if [ "${2:-}" = submit ]; then
  mkdir -p $D/stub; printf '#!/bin/bash\necho "$*" >> %s/qsub_calls.txt\necho "Your job 1 (\\"stub\\") has been submitted"\n' $D > $D/stub/qsub; chmod +x $D/stub/qsub
  : > $D/qsub_calls.txt
  for mode in checked skip; do
    rm -f $D/run/annotation_env_check.txt $D/run/autocycler_env_check.txt; : > $D/qsub_calls.txt
    before=$(wc -l < $D/run/pipeline.log)
    if [ $mode = skip ]; then SKIP_ENV_CHECK=1 PATH=$D/stub:$PATH bash $D/run/submit_all.sh > $D/submit_$mode.out 2> $D/submit_$mode.err; rc=$?
    else PATH=$D/stub:$PATH bash $D/run/submit_all.sh > $D/submit_$mode.out 2> $D/submit_$mode.err; rc=$?; fi
    echo "SUBMIT $mode rc=$rc qsub_calls=$(wc -l < $D/qsub_calls.txt) expected=$(grep -c '^qsub ' $D/run/submit_all.sh) in_order=$( [ "$(sed 's/^/qsub /' $D/qsub_calls.txt)" = "$(grep '^qsub ' $D/run/submit_all.sh)" ] && echo yes || echo no) annot_txt=$([ -e $D/run/annotation_env_check.txt ] && echo yes || echo no) auto_txt=$([ -e $D/run/autocycler_env_check.txt ] && echo yes || echo no)" >> $D/result.txt
    tail -n +$((before+1)) $D/run/pipeline.log | sed "s/^/LOG $mode /" >> $D/result.txt
    sed "s/^/ERR $mode /" $D/submit_$mode.err >> $D/result.txt
  done
fi
echo "DONE" >> $D/result.txt
