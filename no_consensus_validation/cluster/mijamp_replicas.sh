#!/bin/bash
# MIJAMP tests of this release with real data (README "Samples without a consensus", Validation): three replicas of
# run 20250829_1136, whose s21_mijamp stage ended with exit 2 at G0385_i1 (a sample without any genome).
#  a  the run's own s21_mijamp.sh, submitted again: a copy in which the run folder is replaced by the replica, with
#     the 8 MIJAMP folders the run finished present (links to the run's files; the stage only lists them)
#  b  s21 of the tree under test, generated with copies of the run's config and samplesheet, nothing finished yet
#  c  s21 of the earlier tree (6ca41c3), same inputs as b: the control, expected to end with exit 2 at G0385_i1
# Every replica holds copies of the genomes the stage reads (bakta/<S>/<S>.fna, consensus/<S>.fasta); the demux
# BAMs are read in the run folder (the stage only reads them). In the copies of the scripts the SGE dependency and
# mail lines are removed, the job is renamed, and the memory request is 4G per slot instead of 20G (20 slots).
# Usage: mijamp_replicas.sh            (sets up the replicas and prints the qsub commands; submits nothing)
set -euo pipefail
NC=/ebio/abt3_scratch/jmarsh/software/science/recluster/ncrel
RUN=/ebio/abt3_scratch/<user>/output/20250829_1136
SS=/ebio/abt3_scratch/<user>/software/metadata_tables/Nanopore_20250829_Table.tsv
CFG=/ebio/abt3_scratch/jmarsh/software/science/recluster/release/jkgen/cfg/pipeline_config.yaml
POD5=/ebio/abt3_scratch/jmarsh/software/science/annot_fix/mini/pod5_stub
PY=/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python
T1=$NC/r1
rm -rf "$T1"; mkdir -p "$T1"
cp "$SS" "$T1/samplesheet.tsv"
# b and c: generation into the replica folder
$PY $NC/tree/generate_pipeline.py --pod5-dir $POD5 --samplesheet "$T1/samplesheet.tsv" --output-dir "$T1/b" --config $CFG > "$T1/gen_b.log" 2>&1
$PY $NC/old_tree/generate_pipeline.py --pod5-dir $POD5 --samplesheet "$T1/samplesheet.tsv" --output-dir "$T1/c" --config $CFG > "$T1/gen_c.log" 2>&1
mkdir -p "$T1/a/submit_scripts" "$T1/a/stdout"
for x in a b c; do
  X=$T1/$x; mkdir -p "$X/mijamp" "$X/consensus" "$X/stdout"
  for S in $(awk -F'\t' 'NR > 1 { gsub(/\r/, ""); print $2 }' "$SS"); do
    if [ -s "$RUN/bakta/$S/$S.fna" ]; then mkdir -p "$X/bakta/$S"; cp "$RUN/bakta/$S/$S.fna" "$X/bakta/$S/"; fi
    if [ -s "$RUN/consensus/$S.fasta" ]; then cp "$RUN/consensus/$S.fasta" "$X/consensus/"; fi
  done
done
# a: the MIJAMP folders the run finished, as links (the stage skips a sample whose folder is not empty)
for d in "$RUN"/mijamp/*/; do
  S=$(basename "$d"); [ -n "$(ls -A "$d")" ] || continue
  mkdir -p "$T1/a/mijamp/$S"; for f in "$d"*; do ln -s "$f" "$T1/a/mijamp/$S/"; done
done
# the scripts: a from the run, b and c as generated; the run folder (a) or replica folder (b, c) of the demux BAMs
# is pointed at the run's BAM folder
edit() {  # in out replica job_name folder_in_script
  sed -e "s#$5/bams#@BAMS@#g" -e "s#$5#$3#g" -e "s#@BAMS@#$RUN/bams#g" -e '/^#\$ -hold_jid/d' -e '/^#\$ -[mM] /d' \
      -e "s/^#\\\$ -N .*/#\$ -N $4/" -e 's/^#\$ -l h_vmem=20G$/#$ -l h_vmem=4G/' "$1" > "$2"
}
edit "$RUN/submit_scripts/s21_mijamp.sh" "$T1/a/s21_test.sh" "$T1/a" ncr1a "$RUN"
edit "$T1/b/submit_scripts/s21_mijamp.sh" "$T1/b/s21_test.sh" "$T1/b" ncr1b "$T1/b"
edit "$T1/c/submit_scripts/s21_mijamp.sh" "$T1/c/s21_test.sh" "$T1/c" ncr1c "$T1/c"
# fidelity: the earlier tree's s21 for these inputs equals the run's s21 except for the folder
sed "s#$RUN#$T1/c#g" "$RUN/submit_scripts/s21_mijamp.sh" > "$T1/run_s21_in_c.sh"
echo "run's s21 vs earlier tree's s21 (folder replaced): $(diff "$T1/run_s21_in_c.sh" "$T1/c/submit_scripts/s21_mijamp.sh" | grep -c '^[<>]') differing lines"
echo "tree under test's s21 vs earlier tree's s21: $(diff "$T1/b/submit_scripts/s21_mijamp.sh" <(sed "s#$T1/c#$T1/b#g" "$T1/c/submit_scripts/s21_mijamp.sh") | grep -c '^[<>]') differing lines"
for x in a b c; do
  X=$T1/$x
  echo "$x: $(ls "$X/bakta" | wc -l) annotation genomes, $(ls "$X/consensus" | wc -l) consensus genomes, $(ls "$X/mijamp" | wc -l) MIJAMP folders; lines naming the run folder: $(grep -c "$RUN" "$X/s21_test.sh"), of them not the BAM folder: $(grep "$RUN" "$X/s21_test.sh" | grep -vc "$RUN/bams"); $(grep -E '^#\$ -(N|o|l|pe|hold_jid|m|M) ' "$X/s21_test.sh" | tr '\n' ' ')"
  echo "   cd $X && qsub s21_test.sh"
done
