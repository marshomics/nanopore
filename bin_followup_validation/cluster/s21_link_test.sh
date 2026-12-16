#!/bin/bash
# s21 with linked BAM files on real data: the bin_consensus_validation copy of run 20250829_1136, whose bams/ holds
# links to the run's BAM files. Regenerates the copy's scripts with the tree under test (the copy's own arguments),
# moves G0385_i1's MIJAMP output aside and submits the copy's s21_mijamp.sh; s21_link_compare.sge, held on it, compares
# the new output with the moved-aside one. Run on the login node (it submits): T=<tree> bash s21_link_test.sh
set -u
E=/ebio/abt3_scratch/jmarsh/software/science/recluster/bcrel/e2e
T=${T:-/ebio/abt3_scratch/jmarsh/software/science/recluster/fxrel/tree}
L=${L:-/ebio/abt3_scratch/jmarsh/software/science/recluster/fxrel/logs}
PY=/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python
POD5=/ebio/abt3_projects2/Gut_nanopore/data/raw_data/20250829_1136_P2S-02398-A_PBG05250_b822268f/pod5
X=$E/run; S=G0385_i1; B=$E/mijamp_before_followup
SINCE=$(date -u +%FT%TZ)
echo "START $SINCE tree generate_pipeline.py $(sha256sum $T/generate_pipeline.py | cut -c1-16)"
[ -z "$(qstat -u "$(id -un)" | awk 'NR > 2 && $3 ~ /^s[0-9]/')" ] || { echo "STOP: stage jobs are queued"; exit 1; }
[ -s $X/mijamp/$S/data.bed ] || { echo "STOP: no MIJAMP output of $S to compare with"; exit 1; }
[ ! -e $B ] || { echo "STOP: $B exists already"; exit 1; }
$PY $T/generate_pipeline.py --pod5-dir $POD5 --samplesheet $E/samplesheet.tsv --output-dir $X --config $E/pipeline_config.yaml \
    > $E/generate_followup.log 2>&1 || { echo "STOP: generation failed, see $E/generate_followup.log"; exit 1; }
echo "regenerated the copy's scripts: $(ls $X/submit_scripts | wc -l) files"
grep -q 'bam_file=$(find -L ' $X/submit_scripts/s21_mijamp.sh || { echo "STOP: s21_mijamp.sh is not the tree's"; exit 1; }
echo "bams/ of the copy: $(find $X/bams -maxdepth 1 -type l -name '*.bam' | wc -l) links to BAM files, $(find $X/bams -maxdepth 1 -type f -name '*.bam' | wc -l) regular BAM files"
echo "MIJAMP output folders: $(ls $X/mijamp | wc -l); $S's moved to $B"
mkdir -p $B && mv $X/mijamp/$S $B/
cd $X/submit_scripts && J=$(qsub -terse s21_mijamp.sh) && echo "s21_mijamp: job $J"
C=$(qsub -terse -N fx_s21cmp -hold_jid $J -o $L/s21_link_compare.log -v E=$E,T=$T,SINCE=$SINCE $T/bin_followup_validation/cluster/s21_link_compare.sge) && echo "compare: job $C"
