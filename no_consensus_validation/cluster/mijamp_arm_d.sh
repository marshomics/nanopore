#!/bin/bash
# A fourth MIJAMP replica (after mijamp_replicas.sh): d, s21 of the tree under test (arm b's generated script) on a
# copy holding the 8 MIJAMP folders the run finished (links, as in arm a), i.e. the run's scripts regenerated with
# this version and s21 submitted again. Genomes copied and BAMs read as in the other arms; the same edits of the
# script's SGE header lines. Usage: mijamp_arm_d.sh   (sets up arm d and submits it; on a submit host)
set -euo pipefail
NC=/ebio/abt3_scratch/jmarsh/software/science/recluster/ncrel
RUN=/ebio/abt3_scratch/<user>/output/20250829_1136
T1=$NC/r1
X=$T1/d
rm -rf "$X"; mkdir -p "$X/mijamp" "$X/consensus" "$X/stdout"
for S in $(awk -F'\t' 'NR > 1 { gsub(/\r/, ""); print $2 }' "$T1/samplesheet.tsv"); do
  if [ -s "$RUN/bakta/$S/$S.fna" ]; then mkdir -p "$X/bakta/$S"; cp "$RUN/bakta/$S/$S.fna" "$X/bakta/$S/"; fi
  if [ -s "$RUN/consensus/$S.fasta" ]; then cp "$RUN/consensus/$S.fasta" "$X/consensus/"; fi
done
for d in "$RUN"/mijamp/*/; do
  S=$(basename "$d"); [ -n "$(ls -A "$d")" ] || continue
  mkdir -p "$X/mijamp/$S"; for f in "$d"*; do ln -s "$f" "$X/mijamp/$S/"; done
done
sed -e "s#$T1/b/bams#$RUN/bams#g" -e "s#$T1/b#$X#g" -e '/^#\$ -hold_jid/d' -e '/^#\$ -[mM] /d' \
    -e 's/^#\$ -N .*/#$ -N ncr1d/' -e 's/^#\$ -l h_vmem=20G$/#$ -l h_vmem=4G/' "$T1/b/submit_scripts/s21_mijamp.sh" > "$X/s21_test.sh"
echo "d: $(ls "$X/mijamp" | wc -l) MIJAMP folders; script vs arm b's s21_test.sh (folder replaced): $(diff <(sed "s#$T1/b#$X#g; s/ncr1b/ncr1d/" "$T1/b/s21_test.sh") "$X/s21_test.sh" | grep -c '^[<>]') differing lines"
cd "$X" && qsub s21_test.sh
