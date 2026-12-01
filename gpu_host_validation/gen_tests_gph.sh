#!/bin/bash
# Rule R7 criteria 2 and 3: generate with the merged HEAD generator and the new one for several configs
# into the same output path, keep the scripts, check bash syntax, then ask the scheduler (qsub -w v,
# nothing is submitted) whether the generated s01_basecall.sh could run on each GPU host.
set -euo pipefail
G=/ebio/abt3_scratch/jmarsh/software/science/gpuhost_fix
SB=/ebio/abt3_scratch/jmarsh/software/science/split_build
NPY=/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python
PROJ=/ebio/abt3_scratch/jmarsh/nanopore/20261012_cm_conjugation/no_sample_id
POD5=$PROJ/20261008_1522_P2S-02398-A_PBM28996_eebc9374/pod5
SHEET=$PROJ/20261008_1522_P2S-02398-A_PBM28996_eebc9374/samplesheet_template.txt
cd $G
[ ! -e $G/out ] || { echo "$G/out exists; refusing to overwrite"; exit 4; }
rm -rf head_tree new_tree gen && mkdir -p head_tree new_tree gen
git -C $G/repo archive main | tar x -C head_tree
git -C $G/repo archive main | tar x -C new_tree && tar xzf new_tree.tgz -C new_tree
cp $SB/gen/cfg_run.yaml $SB/gen/cfg_disabled.yaml $SB/gen/cfg_run_split.yaml gen/
cp head_tree/pipeline_config.yaml gen/cfg_shipped_head.yaml
cp new_tree/pipeline_config.yaml gen/cfg_shipped_new.yaml
sed 's/^basecall_exclude_hosts: .*/basecall_exclude_hosts: []/' new_tree/pipeline_config.yaml > gen/cfg_new_empty.yaml
sed -e 's/^basecall_split_jobs: .*/basecall_split_jobs: 1/' -e 's/^sge_gpumem: .*/sge_gpumem: "12G"/' new_tree/pipeline_config.yaml > gen/cfg_new_single12.yaml
sed 's/^basecall_exclude_hosts: .*/basecall_exclude_hosts: []/' gen/cfg_new_single12.yaml > gen/cfg_new_single12_empty.yaml
grep -q '^basecall_exclude_hosts: \[\]$' gen/cfg_new_empty.yaml
grep -q '^sge_gpumem: "12G"$' gen/cfg_new_single12.yaml
grep -q '^basecall_exclude_hosts: \[\]$' gen/cfg_new_single12_empty.yaml
gen() {
  local tree=$1 cfg=$2 label=$3
  $NPY $tree/generate_pipeline.py --pod5-dir $POD5 --samplesheet $SHEET --output-dir $G/out --config $cfg > gen/$label.log 2>&1 \
    || { echo "generation failed: $label"; tail -5 gen/$label.log; rm -rf $G/out; exit 3; }
  mkdir -p gen/$label
  cp -a $G/out/submit_scripts $G/out/submit_all.sh $G/out/pipeline_status.sh gen/$label/
  rm -rf gen/$label/submit_scripts/__pycache__ $G/out
}
for c in run disabled run_split; do gen head_tree gen/cfg_$c.yaml head_$c; gen new_tree gen/cfg_$c.yaml new_$c; done
gen head_tree gen/cfg_shipped_head.yaml head_shipped
gen new_tree gen/cfg_shipped_new.yaml new_shipped
gen new_tree gen/cfg_new_empty.yaml new_empty
gen new_tree gen/cfg_new_single12.yaml new_single12
gen new_tree gen/cfg_new_single12_empty.yaml new_single12_empty
nbad=0
for f in $(find gen -name '*.sh'); do bash -n "$f" || { echo "bash -n failed: $f"; nbad=$((nbad+1)); }; done
echo "scripts=$(find gen -name '*.sh' | wc -l) bash_n_failures=$nbad" > gen/bash_n.txt
# Scheduler verification of the generated s01 scripts on every GPU host.
hosts="long.q:node514 long.q:node515 long.q:node516 long.q:node517 long.q:node518 long.q:node519 long.q:node520 long.q:node521 long.q:node522 long.q:node523 long.q:node701 long.q:node702 long.q:node703 long.q:node704 long.q:node705 standard.q:node527 standard.q:node528 standard.q:node601 standard.q:node602 standard.q:node603 standard.q:node604 standard.q:node605 standard.q:node606 standard.q:node607 standard.q:node608 standard.q:node609"
printf 'script\thost\tqueue\tverdict\n' > gen/qsubv.tsv
for lab in new_shipped new_empty new_single12 new_single12_empty new_run; do
  for qh in $hosts; do
    q=${qh%%:*}; h=${qh##*:}
    mkdir -p gen/qsubv; o=gen/qsubv/${lab}_$h.txt
    qsub -w v -N gphv -q $q@$h gen/$lab/submit_scripts/s01_basecall.sh > $o 2>&1 || true
    v=$(grep -E '^verification' $o | head -1 || true)
    printf '%s\t%s\t%s\t%s\n' "$lab" "$h" "$q" "${v:-<no verdict>}" >> gen/qsubv.tsv
  done
done
qhost -F ngpu,gpumem > gen/qhost_gpu.txt 2>&1
# Rule R7 criterion 4, last part: the hint function from a generated script, on synthetic logs.
awk '/^gpu_memory_hint\(\) \{/,/^\}/' gen/new_shipped/submit_scripts/s01_basecall.sh > gen/hint_fn.sh
{
  echo 'set -eo pipefail'
  echo 'log_event() { echo "EVENT $*"; }'
  cat gen/hint_fn.sh
  echo 'STAGE_LOG=$(mktemp); STAGE_LOG_START_LINE=1'
  echo 'printf "earlier run\n[error] Failed to determine safe batch size. Less than 1GB GPU memory available.\n" > $STAGE_LOG; echo "case match_in_current_run:"; gpu_memory_hint'
  echo 'printf "earlier run\nsome other error\n" > $STAGE_LOG; echo "case other_error:"; gpu_memory_hint'
  echo 'printf "[error] Less than 1GB GPU memory available.\nthis run: other error\n" > $STAGE_LOG; echo "case match_only_before_start_line:"; gpu_memory_hint'
  echo 'printf "earlier run\nCUDA out of memory. Tried to allocate 2.67 GiB\n" > $STAGE_LOG; echo "case cuda_oom:"; gpu_memory_hint'
  echo 'rm -f $STAGE_LOG; echo "end rc=$?"'
} > gen/hint_unit.sh
bash gen/hint_unit.sh > gen/hint_unit.out 2>&1 || echo "hint unit rc=$?" >> gen/hint_unit.out
{ echo "head_tree = git archive of the merge commit $(git -C $G/repo rev-parse --short main)"; sha256sum new_tree.tgz new_tree/generate_pipeline.py new_tree/pipeline_config.yaml head_tree/generate_pipeline.py; } > gen/inputs.sha256
tar czf gen_evidence.tgz gen
cat gen/bash_n.txt; grep -h '^s01_basecall: excluded\|^s01_basecall: no GPU' gen/*.log | sort | uniq -c; cut -f1,4 gen/qsubv.tsv | sort | uniq -c; cat gen/hint_unit.out
