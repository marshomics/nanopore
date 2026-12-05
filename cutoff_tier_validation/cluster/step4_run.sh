#!/bin/bash
# README step 4, verbatim, R set to the copy
R=/ebio/abt3_scratch/jmarsh/software/science/recluster/release/runC
# 4. submit s11b to s21: s11b installs the fallback's results (without building or assembling again), s12 collects them
cd $R/submit_scripts && for s in s11b_consensus_check s12_collect s12b_polish s13_map_reads s14_meta_assemble s15_bin s16_classify s17_checkm2 s18_annotate s18b_sv s18c_snv s18d_minor s18e_phava s19_aggregate s20_report s21_mijamp; do [ -f $s.sh ] && qsub $s.sh; done
date -u +%FT%TZ
qstat -u jmarsh | awk 'NR>2 {print $1, $3, $5}' | head -30
