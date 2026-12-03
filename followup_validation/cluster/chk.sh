#!/bin/bash
# usage: [TIP=<tree>] chk.sh gen|check|submit ; login-node tests of check_polish_model.sh and submit_all.sh (stub qsub)
AF2=/ebio/abt3_scratch/jmarsh/software/science/followup_fix; NPY=/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python
POD5=/ebio/abt3_scratch/jmarsh/software/science/annot_fix/mini/pod5_stub; E=$AF2/evidence
DPOD5=/ebio/abt3_projects2/Gut_nanopore/data/raw_data/20250430_1510_P2S-02398-B_PAY77961_c7fdc6c5/pod5
DSS=/ebio/abt3_scratch/<user>/software/metadata_tables/Nanopore_20250430_Table.tsv
DCFG=/ebio/abt3_scratch/<user>/software/nanopore/pipeline_config.yaml
G=$AF2/trees/${TIP:-7eb6945}/generate_pipeline.py
case "$1" in
gen)
  AUTO=/ebio/abt3_scratch/jmarsh/software/science/autocycler_env_test/env   # complete env: only the polish check can fail
  for v in S0 S1 D21; do
    sed "s|^conda_env_autocycler:.*|conda_env_autocycler: $AUTO|" $AF2/cfg/cfg_$v.yaml > $AF2/cfg/chk_$v.yaml
    rm -rf $AF2/chk/$v; $NPY $G --pod5-dir $POD5 --samplesheet $AF2/ss.tsv --output-dir $AF2/chk/$v --config $AF2/cfg/chk_$v.yaml > $AF2/logs/gen_chk_$v.log 2>&1
    echo "GEN chk $v rc=$? $(grep -E '^(conda_env_autocycler|polish_models_dir|dorado_binary):' $AF2/cfg/chk_$v.yaml | tr '\n' ' ')"
  done
  rm -rf $AF2/chk/dec; $NPY $G --pod5-dir $DPOD5 --samplesheet $DSS --output-dir $AF2/chk/dec --config $DCFG > $AF2/logs/gen_chk_dec.log 2>&1; echo "GEN chk dec rc=$?"
  echo "BLOB $(git hash-object $G)" ;;
check)
  for v in S0 S1 D21 dec; do
    a=$(date +%s.%N); bash $AF2/chk/$v/submit_scripts/check_polish_model.sh > $E/chk_$v.txt 2>&1; rc=$?; b=$(date +%s.%N)
    printf 'CHK %s rc=%s secs=%.1f :: %s\n' $v $rc $(echo "$b - $a" | bc) "$(grep -E '^\[(OK|ERR|WARN)\]' $E/chk_$v.txt | tr '\n' ' ')"
  done ;;
submit)
  mkdir -p $AF2/stubbin
  printf '#!/bin/bash\necho "$PWD $*" >> "$QSUB_LOG"\necho "Your job 1 (\\"$1\\") has been submitted"\n' > $AF2/stubbin/qsub; chmod +x $AF2/stubbin/qsub
  for case in S0 S0skip S1; do
    v=${case%skip}; : > $E/qsub_$case.log; L=$AF2/chk/$v/pipeline.log
    nb=$(grep -c '\[FAIL\] submit_all' $L 2>/dev/null); nb=${nb:-0}
    if [ $case = S0skip ]; then
      QSUB_LOG=$E/qsub_$case.log PATH=$AF2/stubbin:$PATH SKIP_ENV_CHECK=1 bash $AF2/chk/$v/submit_all.sh > $E/submit_$case.txt 2>&1; rc=$?
    else
      QSUB_LOG=$E/qsub_$case.log PATH=$AF2/stubbin:$PATH bash $AF2/chk/$v/submit_all.sh > $E/submit_$case.txt 2>&1; rc=$?
    fi
    na=$(grep -c '\[FAIL\] submit_all' $L 2>/dev/null); na=${na:-0}
    newfail=""; [ "$na" -gt "$nb" ] && newfail=$(grep '\[FAIL\] submit_all' $L | tail -n $((na - nb)) | cut -c22- | tr '\n' ' ')
    io=$( [ "$(awk '{print $2}' $E/qsub_$case.log)" = "$(grep '^qsub ' $AF2/chk/$v/submit_all.sh | awk '{print $2}')" ] && echo yes || echo no )
    echo "SUBMIT $case rc=$rc in_order=$io calls=$(wc -l < $E/qsub_$case.log) expected=$(grep -c '^qsub ' $AF2/chk/$v/submit_all.sh) new_fail_events=$((na - nb)) [$newfail]"
  done ;;
esac
