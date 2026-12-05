#!/bin/bash
# Evidence after GTDB-Tk was run again on the copy with the run's reference data (r232; gtdbtk_data_path), then
# s18_annotate, s19_aggregate and s20_report, all generated with the final generator.
set -u
REL=/ebio/abt3_scratch/jmarsh/software/science/recluster/release
W=/ebio/abt3_scratch/jmarsh/software/science/recluster
R=/ebio/abt3_scratch/<user>/output/20250430_1510
C=$REL/runC; E=$REL/evidence_r232; mkdir -p $E
START=${START:-2026-12-05T11:06:40}   # the s18 test on the unfinished output, then s16 to s20
awk -v s=$START '$1 >= s' $C/pipeline.log > $E/events.log
awk '$1 >= "2026-12-05T10:22"' $C/pipeline.log > $E/events_since_1022.log   # with the killed GTDB-Tk runs
echo "== stages (START, DONE, FAIL) and WARN counts"
for s in s16_classify s18_annotate s19_aggregate s20_report; do
  st=$(awk -v s=$s '$3 == s && $2 == "[START]" {print $1}' $E/events.log | tail -1)
  dn=$(awk -v s=$s '$3 == s && $2 == "[DONE]" {print $1}' $E/events.log | tail -1)
  printf '%s\t%s\t%s\tWARN %s\tFAIL %s\n' $s "${st:-none}" "${dn:-none}" "$(awk -v s=$s '$3 == s && $2 == "[WARN]"' $E/events.log | wc -l)" "$(awk -v s=$s '$3 == s && $2 == "[FAIL]"' $E/events.log | wc -l)"
done
echo "== GTDB-Tk of this rerun (last lines of the stage log)"
grep 'INFO: GTDB-Tk v' $C/stdout/s16_classify.log | tail -1 | cut -c1-120
grep 'reference data version' $C/stdout/s16_classify.log | tail -1 | cut -c1-160
grep -c 'not using the reference data intended' <(grep -A2 'reference data version r232' $C/stdout/s16_classify.log) | sed 's/^/warnings about the reference data after r232: /'
echo "== classification per genome: copy (this rerun) against the run's own (r232)"
cat $C/gtdbtk/output/gtdbtk.*.summary.tsv | awk -F'\t' '$1 != "user_genome" {print $1"\t"$2}' | LC_ALL=C sort > $E/class_copy.tsv
cat $R/gtdbtk/output/gtdbtk.*.summary.tsv | awk -F'\t' '$1 != "user_genome" {print $1"\t"$2}' | LC_ALL=C sort > $E/class_run.tsv
LC_ALL=C join -t$'\t' -a1 -a2 -e MISSING -o 0,1.2,2.2 $E/class_copy.tsv $E/class_run.tsv > $E/class_joined.tsv
echo "genomes in the copy: $(wc -l < $E/class_copy.tsv), in the run: $(wc -l < $E/class_run.tsv)"
awk -F'\t' '$2 == $3 {s++} $2 != $3 && $2 != "MISSING" && $3 != "MISSING" {d++} $2 == "MISSING" {r++} $3 == "MISSING" {n++} END {printf "same %d, different %d, only in the run %d, only in the copy %d\n", s, d, r, n}' $E/class_joined.tsv
SIX="G0075_i4 G0174_i2 V356_i4 G0416_i3 G0391_i2 G0393_i1"
for S in $SIX; do awk -F'\t' -v s=$S '$1 == s || index($1, s "_bin.") == 1 {sub(/.*;g__/, "g__", $2); sub(/.*;g__/, "g__", $3); print "  " $1 "\tcopy: " $2 "\trun: " $3}' $E/class_joined.tsv; done
echo "  other genomes that differ:"
pat=$(echo $SIX | sed 's/ /|/g')
awk -F'\t' -v p="^($pat)(_bin|$)" '$2 != $3 && $1 !~ p {print "  " $1 "\tcopy: " $2 "\trun: " $3}' $E/class_joined.tsv | cut -c1-300
echo "== annotation: nothing annotated again (bakta/ against the state after step 4)"
find $C/bakta -type f -printf 'bakta/%P\t%s\t%T@\n' | LC_ALL=C sort > $E/bakta_now.tsv
grep '^bakta/' $REL/evidence_runC/manifest_after_step4.tsv | LC_ALL=C sort > $E/bakta_step4.tsv
if cmp -s <(grep -v '^bakta/annotation_plan.tsv\|^bakta/missing_species.txt\|^bakta/annotation_log' $E/bakta_step4.tsv) <(grep -v '^bakta/annotation_plan.tsv\|^bakta/missing_species.txt\|^bakta/annotation_log' $E/bakta_now.tsv); then
  echo "annotation files unchanged: $(grep -vc '^bakta/annotation_plan.tsv\|^bakta/missing_species.txt\|^bakta/annotation_log' $E/bakta_now.tsv)"
else echo "annotation files CHANGED:"; LC_ALL=C comm -3 $E/bakta_step4.tsv $E/bakta_now.tsv | cut -f1 | head -10; fi
LC_ALL=C comm -3 $E/bakta_step4.tsv $E/bakta_now.tsv | cut -f1 | sort -u | sed 's/^[[:space:]]*/  changed: /'
grep 's18_annotate' $E/events.log | grep -v '\[START\]\|\[DONE\]' | cut -c1-200 | head -12
echo "== s19 and the report"
awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) h[$i] = i; next} $h["assembly_type"] == "isolate_consensus" && $h["assembly_method"] == "flye" {print $h["sample"], $h["assembly_method"], "plasmids=" $h["plasmid_count"]}' $C/reports/metrics.tsv
ls -la $C/reports/report.html | awk '{print "report.html bytes: " $5}'; echo "report TSV files: $(ls $C/reports/*.tsv | wc -l)"
R_PY=/tmp/global2/jmarsh/code/conda_envs/mmseqs/bin/python
$R_PY $REL/tree_final/report_validation/check_report.py --run $C --samplesheet $REL/ss_jk.tsv --out $E/check_report.tsv > $E/check_report.log 2>&1; echo "check_report rc=$?"; tail -1 $E/check_report.log
grep -v PASS $E/check_report.tsv | head -5 | cut -c1-200
echo "== fingerprint of the colleague's run"
bash $W/scripts/fingerprint2.sh rel_final
