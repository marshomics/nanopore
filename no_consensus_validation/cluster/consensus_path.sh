#!/bin/bash
# The consensus path with real data (README "Samples without a consensus", Validation): s13_map_reads,
# s14_meta_assemble and s15_bin of the tree under test ("new") and of the earlier tree 6ca41c3 ("old") for G0354_i4
# of run 20250829_1136, a sample with a consensus and reads that do not map to it. Each arm is generated with copies
# of the run's config and of its samplesheet's row of G0354_i4, holds a copy of the consensus, and reads the filtered
# reads in the run folder (a link; the stages only read it). consensus_arm.sge runs the three stage scripts in order.
# Arms whose name starts with "new" use the tree under test, "old" the earlier tree; new_rep and old_rep repeat them
# (Flye with several threads need not give the same assembly twice).
# Usage: consensus_path.sh [arm ...]   (default: new old; sets up the arms and submits one job each; on a submit host)
set -euo pipefail
NC=/ebio/abt3_scratch/jmarsh/software/science/recluster/ncrel
RUN=/ebio/abt3_scratch/<user>/output/20250829_1136
CFG=/ebio/abt3_scratch/jmarsh/software/science/recluster/release/jkgen/cfg/pipeline_config.yaml
POD5=/ebio/abt3_scratch/jmarsh/software/science/annot_fix/mini/pod5_stub
PY=/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python
S=G0354_i4
T2=$NC/r2
ARMS=${*:-new old}
mkdir -p "$T2"
awk -F'\t' -v s=$S 'NR == 1 || $2 == s' $NC/r1/samplesheet.tsv > "$T2/samplesheet.tsv"
for arm in $ARMS; do
  X=$T2/$arm; case $arm in new*) G=$NC/tree ;; old*) G=$NC/old_tree ;; *) echo "arm $arm: name must start with new or old"; exit 1 ;; esac
  rm -rf "$X"
  $PY $G/generate_pipeline.py --pod5-dir $POD5 --samplesheet "$T2/samplesheet.tsv" --output-dir "$X" --config $CFG > "$T2/gen_$arm.log" 2>&1
  mkdir -p "$X/consensus" "$X/fastq_filtered" "$X/stdout"
  cp -p "$RUN/consensus/$S.fasta" "$X/consensus/"
  ln -s "$RUN/fastq_filtered/$S.fastq" "$X/fastq_filtered/$S.fastq"
  echo "$arm: generator $(sha256sum $G/generate_pipeline.py | cut -c1-16), $(wc -l < "$T2/samplesheet.tsv") samplesheet lines"
  qsub -N ncr2_$arm -o "$T2/$arm.job.log" $NC/cluster/consensus_arm.sge "$X"
done
