#!/bin/bash
# README steps 2 and 3, verbatim, R set to the copy
R=/ebio/abt3_scratch/jmarsh/software/science/recluster/release/runC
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
echo "A=$A"
cd $R && find $A -maxdepth 2 | sort | sed "s#^$R/##" | head -60
echo "moved files: $(find $A -type f | wc -l)"
