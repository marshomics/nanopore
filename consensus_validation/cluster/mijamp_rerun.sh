#!/bin/bash
# The test run's bams/ was empty (setup.py copied reads, not the per-barcode BAMs), so s21_mijamp skipped the three
# re-clustered samples. Copy their BAMs from the December run (cp, no links) and run s21_mijamp again, alone.
set -eu
W=/ebio/abt3_scratch/jmarsh/software/science/recluster; E=$W/evidence; RUN=$W/rc/run
R=/ebio/abt3_scratch/<user>/output/20250430_1510
case "$RUN/bams" in $W/*) ;; *) echo "refusing"; exit 2 ;; esac
for b in barcode10 barcode11 barcode14; do
    for f in $R/bams/PAY77961_pass_${b}_c7fdc6c5_00000000_0.bam $R/bams/PAY77961_pass_${b}_c7fdc6c5_00000000_0.bam.bai; do
        cp $f $RUN/bams/
    done
done
ls -l $RUN/bams | tail -n +2 | awk '{print "STEP mijamp bam", $5, $9}' >> $E/steps.log
for s in G0032_i2 G0065_i2 G0361_i1 G0349_i1; do
    echo "STEP mijamp before $s: $(ls -A $RUN/mijamp/$s 2>/dev/null | tr '\n' ' ')" >> $E/steps.log
done
cp $RUN/pipeline.log $E/pipeline_before_mijamp.log
echo "STEP mijamp $(cd $RUN/submit_scripts && qsub s21_mijamp.sh)" >> $E/steps.log
tail -n 9 $E/steps.log
