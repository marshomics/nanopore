#!/bin/bash
# Rule R6 test B set-up: a pipeline from the new generator for rule R5's four-file test folder, S1's
# basecalls.bam linked in, and test copies of s02_demux / s02b_demux_bam (own job names, no hold).
set -euo pipefail
DF=/ebio/abt3_scratch/jmarsh/software/science/demux_fix
V=$DF/val
VS=/ebio/abt3_scratch/jmarsh/software/science/split_build/val
NPY=/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python
SHEET=/ebio/abt3_scratch/jmarsh/nanopore/20261012_cm_conjugation/no_sample_id/20261008_1522_P2S-02398-A_PBM28996_eebc9374/samplesheet_template.txt
cd $V
[ ! -e cpu1 ] || { echo "cpu1 exists"; exit 4; }
sed 's/^basecall_split_jobs: .*/basecall_split_jobs: 1/' $DF/new_tree/pipeline_config.yaml > cfg_cpu1.yaml
$NPY $DF/new_tree/generate_pipeline.py --pod5-dir $VS/pod5_test --samplesheet $SHEET --output-dir $V/cpu1 --config cfg_cpu1.yaml > gen_cpu1.log 2>&1
mkdir -p cpu1/basecalled && ln -s $VS/S1/basecalled/basecalls.bam cpu1/basecalled/basecalls.bam
for s in s02_demux s02b_demux_bam; do
  sed -e "s/^#\\\$ -N $s\$/#\$ -N dfx_$s/" -e '/^#\$ -hold_jid /d' cpu1/submit_scripts/$s.sh > test_$s.sh
  diff cpu1/submit_scripts/$s.sh test_$s.sh | grep '^[<>]' | sed "s/^/$s: /" || true
done
