#!/bin/bash
# Copy the evidence of the min_search tests into $W/msv_stage/results (colleague paths written as <user>) and tar it.
# usage: stage_results.sh
set -u
W=/ebio/abt3_scratch/jmarsh/software/science/recluster
O=$W/msv_stage/results; rm -rf $W/msv_stage; mkdir -p $O
cp_sub() {  # source destination: copy with <user> written as <user>
    mkdir -p "$(dirname "$2")"; sed 's/<user>/<user>/g' "$1" > "$2"
}
for f in snap_before.tsv s11b_events.log verify_after_s11b.txt events_rerun.log s19test.txt heldout_survey.txt; do
    [ -f $W/evidence_ms/$f ] && cp_sub $W/evidence_ms/$f $O/stage_ms1/$f
done
[ -f $W/ms/run/min_search/summary.tsv ] && cp_sub $W/ms/run/min_search/summary.tsv $O/stage_ms1/summary.tsv
for f in snap_before.tsv s11b_events.log verify.txt; do
    [ -f $W/evidence_ho/$f ] && cp_sub $W/evidence_ho/$f $O/heldout/$f
done
[ -f $W/ho/run/min_search/summary.tsv ] && cp_sub $W/ho/run/min_search/summary.tsv $O/heldout/summary.tsv
for f in snap_before.tsv s11b_events.log verify.txt events_rerun.log rerun_unchanged.txt; do
    [ -f $W/evidence_fin/$f ] && cp_sub $W/evidence_fin/$f $O/stage_final/$f
done
for f in summary.tsv; do [ -f $W/fin/run/min_search/$f ] && cp_sub $W/fin/run/min_search/$f $O/stage_final/$f; done
for S in $(ls $W/fin/run/min_search 2>/dev/null); do
    [ -f $W/fin/run/min_search/$S/candidates.tsv ] && cp_sub $W/fin/run/min_search/$S/candidates.tsv $O/stage_final/candidates/$S.tsv
done
grep -v linuxbrew $W/evidence_t3/t3.log | sed -n '/^t3_s04_run1/,$p' | sed 's/<user>/<user>/g' > $O/s04_read_lengths.txt
grep -v linuxbrew $W/evidence_t3/t3b.log | sed 's/<user>/<user>/g' > $O/s14_s15_small_unmapped.txt
mkdir -p $O/s04_read_lengths; for f in $W/t3/s04/run/fastq_filtered/*.read_lengths.tsv; do cp_sub $f $O/s04_read_lengths/$(basename $f); done
[ -f $W/evidence_ms/s19test.txt ] && cp_sub $W/s19test/run/reports/consensus_bin_notes.tsv $O/s19_consensus_bin_notes_december.tsv
cp_sub $W/evidence2/collect_rc2.txt $O/optional_samples/collect_rc2.txt
grep -E '\[(OK|WARN|INFO|DONE|START)\] ' $W/rc2/run/pipeline.log | sed 's/<user>/<user>/g' > $O/optional_samples/pipeline_events.log
{ printf 'label\tfiles\tsha256_of_C_sorted_list\n'
  for f in $(ls $W/evidence2/fp_*.tsv); do
    l=$(basename $f .tsv); l=${l#fp_}
    printf '%s\t%s\t%s\n' "$l" "$(wc -l < $f)" "$(LC_ALL=C sort $f | sha256sum | cut -c1-16)"
  done; } > $O/fingerprints.tsv
R=/ebio/abt3_scratch/<user>/output/20250430_1510
{ printf 'user_genome\tclassification\n'; for f in $R/gtdbtk/output/gtdbtk.*.summary.tsv; do tail -n +2 $f | cut -f1,2; done; } > $O/december_gtdbtk.tsv
find $W -maxdepth 2 -name '*.log' -size -2M | xargs grep -h 'jmarsh-owned' 2>/dev/null | grep -o 'FP .*' | sort -u > $O/fingerprints_owned.txt
cd $W/msv_stage && tar -czf ../msv_results.tgz results && echo "staged $(find results -type f | wc -l) files"
