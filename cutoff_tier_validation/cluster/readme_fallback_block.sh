#!/bin/bash
# the README block "A run made before the fallback" as tested (R=<output-dir>)
R=<output-dir>
# 1. regenerate the scripts with this version (same generate_pipeline.py arguments), wait until no stage of the
#    run is queued or running, then run the checks alone: the samples kept before get the fallback
cd $R/submit_scripts && qsub s11b_consensus_check.sh
# 2. when it has finished: the samples whose fallback result would replace the consensus
SAMPLES=$(awk -F'\t' '$1 == "decision" && $2 == "not installed" {print FILENAME}' $R/min_search/*/decision.tsv | sed 's#/decision.tsv$##; s#.*/##')
echo $SAMPLES
# 3. move aside what was made from their consensus (as in "Consensus smaller than the genome", but their
#    autocycler/ and min_search/ folders stay)
cd $R && A=before_fallback_$(date +%Y%m%d%H%M%S)
for S in $SAMPLES; do
  for d in consensus/$S.fasta polish/$S mapping/$S meta_flye/$S bins/$S bakta/$S bakta/${S}_bin.* minor/$S phava/$S mijamp/$S; do
    [ -e "$d" ] && mkdir -p "$A/${d%/*}" && mv "$d" "$A/${d%/*}/"
  done
done
for d in gtdbtk checkm2 sv snv; do [ -e "$d" ] && mv "$d" "$A/"; done
# 4. submit s11b to s21: s11b installs the fallback's results (without building or assembling again), s12 collects them
cd $R/submit_scripts && for s in s11b_consensus_check s12_collect s12b_polish s13_map_reads s14_meta_assemble s15_bin s16_classify s17_checkm2 s18_annotate s18b_sv s18c_snv s18d_minor s18e_phava s19_aggregate s20_report s21_mijamp; do [ -f $s.sh ] && qsub $s.sh; done
