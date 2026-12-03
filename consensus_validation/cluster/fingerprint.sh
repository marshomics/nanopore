#!/bin/bash
# usage: fingerprint.sh <tag>: size and modification time of every file in the December run's folders that the
# tests read (not those its running stages write: sv, snv, minor, phava, reports, stdout), and its software and pod5
W=/ebio/abt3_scratch/jmarsh/software/science/recluster; out=$W/evidence/fp_$1.tsv; mkdir -p $W/evidence
R=/ebio/abt3_scratch/<user>/output/20250430_1510
{ for d in $R/autocycler $R/consensus $R/fastq_filtered $R/mapping $R/bins $R/meta_flye $R/bakta $R/gtdbtk $R/checkm2 \
           $R/before_reannotation /ebio/abt3_scratch/<user>/software \
           /ebio/abt3_projects2/Gut_nanopore/data/raw_data/20250430_1510_P2S-02398-B_PAY77961_c7fdc6c5/pod5; do
    find "$d" -type f -printf '%p\t%s\t%T@\n' 2>/dev/null
  done; } | sort > $out
echo "files: $(wc -l < $out)"
echo "jmarsh-owned in the run and software: $(find $R /ebio/abt3_scratch/<user>/software -user jmarsh 2>/dev/null | wc -l)"
