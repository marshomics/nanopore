#!/bin/bash
# evidence after README step 1 on the copy
# Evidence after README step 1 on the copy: s11b's events, decisions, the fallback's choices, timings, changed files.
set -u
REL=/ebio/abt3_scratch/jmarsh/software/science/recluster/release
C=$REL/runC; E=$REL/evidence_runC; mkdir -p $E
grep 's11b_consensus_check' $C/pipeline.log | awk '$1 >= "2026-12-05T05:00"' > $E/step1_s11b_events.log
echo "events: $(wc -l < $E/step1_s11b_events.log); WARN: $(grep -c '\[WARN\]' $E/step1_s11b_events.log); FAIL: $(grep -c '\[FAIL\]' $E/step1_s11b_events.log)"
grep -E '\[(START|DONE|FAIL)\]' $E/step1_s11b_events.log
for S in G0075_i4 G0174_i2 V356_i4 G0416_i3 G0391_i2 G0393_i1; do
  echo "== $S"; cat $C/min_search/$S/decision.tsv | cut -c1-300
  awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) h[$i] = i; next} $h["chosen"] == "True" || $h["method"] == "flye" {print $h["method"], $h["cutoff"], $h["min_assemblies"], $h["bases"], $h["contigs"], $h["circular"], $h["fully_resolved"], $h["completeness"], $h["contamination"], $h["score"], $h["acceptable"], $h["chosen"], $h["reason"]}' $C/min_search/$S/fallback_candidates.tsv
  echo "acceptable at other cutoffs: $(awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) h[$i] = i; next} $h["method"] == "autocycler" && $h["acceptable"] == "True"' $C/min_search/$S/fallback_candidates.tsv | wc -l) of $(awk -F'\t' 'NR > 1 && $1 == "autocycler"' $C/min_search/$S/fallback_candidates.tsv | wc -l); assessed: $(awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) h[$i] = i; next} $h["method"] == "autocycler" && $h["completeness"] != ""' $C/min_search/$S/fallback_candidates.tsv | wc -l)"
  echo "disk MB: $(du -s --block-size=1M $C/min_search/$S | cut -f1)"
done
cp $C/min_search/summary.tsv $E/step1_summary.tsv
for S in G0075_i4 G0174_i2 V356_i4 G0416_i3 G0391_i2 G0393_i1; do cp $C/min_search/$S/fallback_candidates.tsv $E/step1_fallback_candidates_$S.tsv; cp $C/min_search/$S/decision.tsv $E/step1_decision_$S.tsv; done
find $C -path $C/submit_scripts -prune -o -type f -printf '%P\t%s\t%T@\n' | LC_ALL=C sort > $E/manifest_after_step1.tsv
# files new or changed since the manifest of before step 1, by top folder
echo "new or changed files by top folder:"
LC_ALL=C comm -13 <(LC_ALL=C sort $REL/logs/manifest_before_step1.tsv) <(LC_ALL=C sort $E/manifest_after_step1.tsv) | cut -f1 | awk -F/ '{print $1}' | sort | uniq -c
# files gone
echo "files gone by top folder:"
LC_ALL=C comm -23 <(cut -f1 $REL/logs/manifest_before_step1.tsv | LC_ALL=C sort) <(cut -f1 $E/manifest_after_step1.tsv | LC_ALL=C sort) | awk -F/ '{print $1}' | sort | uniq -c
for S in $(cut -f1 $REL/logs/consensus_sha_before.tsv); do printf '%s\t%s\n' $S $(sha256sum $C/autocycler/$S/consensus_assembly.fasta | cut -c1-16); done > $E/consensus_sha_after_step1.tsv
echo "autocycler consensus unchanged: $(diff -q $REL/logs/consensus_sha_before.tsv $E/consensus_sha_after_step1.tsv > /dev/null && echo yes || echo NO)"
