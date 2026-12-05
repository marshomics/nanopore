#!/bin/bash
# Pack the evidence of the release tests into results/ for cutoff_tier_validation (the colleague's account written as
# <user>, the test folder as <test>), and the rendered report of the copy as a separate bundle.
set -u
W=/ebio/abt3_scratch/jmarsh/software/science/recluster
REL=$W/release
O=$REL/pack/results; rm -rf $REL/pack; mkdir -p $O
cp_sub() {  # source destination
    mkdir -p "$(dirname "$2")"; sed -e 's#/ebio/abt3_scratch/jmarsh/software/science/recluster/release#<test>#g' -e 's/<user>/<user>/g' "$1" > "$2"
}
E=$REL/evidence_runC
for f in step1_s11b_events.log step1_summary.tsv steps23.log step4_submit.log step4_evidence.txt check_report.tsv check_report.log; do
    [ -f $E/$f ] && cp_sub $E/$f $O/runC/$f
done
for S in G0075_i4 G0174_i2 V356_i4 G0416_i3 G0391_i2 G0393_i1; do
    cp_sub $E/step1_decision_$S.tsv $O/runC/step1_decisions/$S.tsv
    cp_sub $E/step1_fallback_candidates_$S.tsv $O/runC/fallback_candidates/$S.tsv
done
grep -E '\[(START|DONE|FAIL|WARN)\]|s11b_consensus_check|s12_collect' $E/step4_events.log > $E/step4_events_short.log
cp_sub $E/step4_events_short.log $O/runC/step4_events.log
cp_sub $REL/runC/min_search/summary.tsv $O/runC/summary_after_step4.tsv
awk -F'\t' 'NR == 1 || $2 == "isolate_consensus"' $REL/runC/reports/metrics.tsv > $E/metrics_isolates.tsv; cp_sub $E/metrics_isolates.tsv $O/runC/metrics_isolates.tsv
cp_sub $REL/aborted_chain1/touched_bakta.txt $O/runC/aborted_s18_touched_bakta.txt
grep -E 's16_classify|s18_annotate' $E/step4_events.log | grep -E '\[(START|DONE|FAIL|WARN)\]|annotated by' | head -40 > $E/aborted_s16_s18.log; cp_sub $E/aborted_s16_s18.log $O/runC/aborted_s16_s18_events.log
G=$REL/evidence_r232
for f in evidence.txt evidence_kill_800G.txt qacct_kill_320G.txt qacct_kill_800G.txt events.log events_since_1022.log s18_partial.out class_joined.tsv check_report.tsv check_report.log; do [ -f $G/$f ] && cp_sub $G/$f $O/runC_r232/$f; done
for f in gtdbtk_resume.log gtdbtk_r232.log; do grep -v linuxbrew $REL/logs/$f > $REL/pack/$f.tmp; cp_sub $REL/pack/$f.tmp $O/logs/$f; rm $REL/pack/$f.tmp; done
F=$REL/evidence_fresh
for f in events.log summary.tsv fallback_candidates_G0174_i2.tsv fallback_candidates_G0393_i1.tsv; do cp_sub $F/$f $O/fresh/$f; done
grep -v linuxbrew $REL/logs/fresh.log > $F/fresh_job.log; cp_sub $F/fresh_job.log $O/fresh/job.log
for f in s11b_events.log verify.txt; do cp_sub $REL/evidence_ho/$f $O/heldout/$f; done
for f in copy.log tests.log tests_final.log heldout.log resume_check.log; do grep -v linuxbrew $REL/logs/$f > $REL/pack/$f.tmp; cp_sub $REL/pack/$f.tmp $O/logs/$f; rm $REL/pack/$f.tmp; done
for f in t_tier_final.log t_flye_final.log t_ms_final.log t_report_final.log t_s07_final.log; do cp_sub $REL/logs/$f $O/logs/$f; done
cp_sub $REL/s07t_final/s07_checks.tsv $O/logs/s07_fixture_checks.tsv
grep 's18_annotate' $REL/s18guard/run/pipeline.log > $REL/pack/s18guard.tmp; cp_sub $REL/pack/s18guard.tmp $O/s18guard/events.log; rm $REL/pack/s18guard.tmp
for t in rel_before_copy rel_after_copy rel_after_chain rel_final; do
    f=$W/evidence2/fp_$t.tsv; [ -f $f ] && echo "fingerprint $t: files $(wc -l < $f), sha256 $(sha256sum < $f | cut -c1-16)"
done > $O/fingerprints.txt
cat $O/fingerprints.txt
mkdir -p $O/runC_r232; { echo "the run's report.html (34de4bb): $(stat -c %s /ebio/abt3_scratch/<user>/output/20250430_1510/reports/report.html) bytes, $(ls /ebio/abt3_scratch/<user>/output/20250430_1510/reports/*.tsv 2>/dev/null | wc -l) TSV files"
  echo "the copy's report.html (this version): $(stat -c %s $REL/runC/reports/report.html) bytes, $(ls $REL/runC/reports/*.tsv | wc -l) TSV files"; } > $O/runC_r232/report_sizes.txt
cat $O/runC_r232/report_sizes.txt
cp_sub $REL/runC/reports/metrics.tsv $O/runC_r232/metrics.tsv
cd $REL/pack && tar -czf $REL/release_evidence.tgz results && ls -la $REL/release_evidence.tgz | awk '{print $5}'
# the rendered report of the copy with the TSV files it links (taxonomy with the r232 rerun)
rm -rf $REL/report_bundle && mkdir -p $REL/report_bundle/reports
cp $REL/runC/reports/report.html $REL/runC/reports/*.tsv $REL/report_bundle/reports/ 2>/dev/null
sed -i 's#/ebio/abt3_scratch/jmarsh/software/science/recluster/release/runC#<run>#g; s/<user>/<user>/g' $REL/report_bundle/reports/*
cd $REL/report_bundle && tar -czf $REL/report_bundle.tgz reports && ls -la $REL/report_bundle.tgz | awk '{print $5}'
