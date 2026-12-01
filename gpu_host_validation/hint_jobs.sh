#!/bin/bash
# Rule R7 criterion 4: three pipelines from the new generator, then only their s01 jobs:
#   t1  single job, dorado 2.2.0, no exclusion, on one of the nine 11 GB hosts -> fails; GPU-memory WARN expected
#   t3  split into 2 chunks, dorado 2.2.0, no exclusion, task 1 on one of the nine hosts -> fails; WARN expected
#   t2  single job, dorado 2.1.2, a model path that does not exist, on a TITAN Xp host -> fails; no WARN expected
# Job names start with gph_, so no hold of another pipeline (holds are by job name) can match them.
set -euo pipefail
G=/ebio/abt3_scratch/jmarsh/software/science/gpuhost_fix
V=$G/val
NPY=/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python
PROJ=/ebio/abt3_scratch/jmarsh/nanopore/20261012_cm_conjugation/no_sample_id
POD5=$PROJ/20261008_1522_P2S-02398-A_PBM28996_eebc9374/pod5
SHEET=$PROJ/20261008_1522_P2S-02398-A_PBM28996_eebc9374/samplesheet_template.txt
D22=${DORADO_2_2_0:?path of a dorado 2.2.0 binary}
D21=/ebio/abt3_scratch/jmarsh/software/dorado_212/dorado-2.1.2-linux-x64/bin/dorado
mkdir -p $V && cd $V
[ ! -s jobs.tsv ] || { echo "jobs.tsv exists; refusing to resubmit"; exit 4; }
[ -s results/rules_record.txt ] || { echo "rule R7 not recorded"; exit 4; }
find $POD5 -maxdepth 1 -name '*.pod5' -printf '%s %f\n' | sort -n | head -2 > small.txt
f1=$(sed -n 1p small.txt | cut -d' ' -f2); f2=$(sed -n 2p small.txt | cut -d' ' -f2)
rm -rf pod5_one pod5_two t1 t2 t3; mkdir -p pod5_one pod5_two
ln -s $POD5/$f1 pod5_one/$f1; ln -s $POD5/$f1 pod5_two/$f1; ln -s $POD5/$f2 pod5_two/$f2
mk() {  # label split_jobs dorado model
  sed -e "s/^basecall_split_jobs: .*/basecall_split_jobs: $2/" -e 's/^basecall_exclude_hosts: .*/basecall_exclude_hosts: []/' \
      -e "s#^dorado_binary: .*#dorado_binary: $3#" -e "s#^basecall_model: .*#basecall_model: $4#" \
      -e 's/^sge_pe_parallel: .*/sge_pe_parallel: 4/' -e 's/^sge_h_rt_gpu: .*/sge_h_rt_gpu: "1:0:0"/' \
      -e 's/^sge_gpumem: .*/sge_gpumem: "12G"/' $G/new_tree/pipeline_config.yaml > cfg_$1.yaml
}
M=$(awk '/^basecall_model:/ {print $2}' $G/new_tree/pipeline_config.yaml)
mk t1 1 $D22 $M
mk t2 1 $D21 /ebio/abt3_scratch/jmarsh/software/science/gpuhost_fix/val/no_such_model
mk t3 2 $D22 $M
$NPY $G/new_tree/generate_pipeline.py --pod5-dir $V/pod5_one --samplesheet $SHEET --output-dir $V/t1 --config cfg_t1.yaml > gen_t1.log 2>&1
$NPY $G/new_tree/generate_pipeline.py --pod5-dir $V/pod5_one --samplesheet $SHEET --output-dir $V/t2 --config cfg_t2.yaml > gen_t2.log 2>&1
$NPY $G/new_tree/generate_pipeline.py --pod5-dir $V/pod5_two --samplesheet $SHEET --output-dir $V/t3 --config cfg_t3.yaml > gen_t3.log 2>&1
grep -h 's01_basecall:' gen_t*.log
SMALL=long.q@node520,long.q@node521,long.q@node522,long.q@node523,long.q@node701,long.q@node702,long.q@node703,long.q@node704,long.q@node705
TXP=standard.q@node601,standard.q@node602,standard.q@node603,standard.q@node604,standard.q@node605,standard.q@node606,standard.q@node607,standard.q@node608,standard.q@node609
sub() { local name=$1; shift; local id; id=$(qsub -terse -N "$name" "$@"); id=${id%%.*}; printf '%s\t%s\t%s\n' "$name" "$id" "$(date -u +%FT%TZ)" >> jobs.tsv; }
sub gph_t1 -q $SMALL t1/submit_scripts/s01_basecall.sh
sub gph_t3 -t 1 -q $SMALL t3/submit_scripts/s01_basecall.sh
sub gph_t2 -q $TXP t2/submit_scripts/s01_basecall.sh
cat jobs.tsv
