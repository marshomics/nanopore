#!/bin/bash
# usage: fingerprint2.sh <tag>: path, size and modification time of every file in the December run (finished, so all
# of it), in <user>'s software folder and in the run's pod5 folder; and the number of jmarsh-owned files there.
W=/ebio/abt3_scratch/jmarsh/software/science/recluster; out=$W/evidence2/fp_$1.tsv; mkdir -p $W/evidence2
R=/ebio/abt3_scratch/<user>/output/20250430_1510
{ for d in $R /ebio/abt3_scratch/<user>/software \
           /ebio/abt3_projects2/Gut_nanopore/data/raw_data/20250430_1510_P2S-02398-B_PAY77961_c7fdc6c5/pod5; do
    find "$d" -type f -printf '%p\t%s\t%T@\n' 2>/dev/null
  done; } | LC_ALL=C sort > $out     # C locale: the same order on every node
echo "FP $1 files: $(wc -l < $out) sha256: $(sha256sum < $out | cut -c1-16)"
echo "FP $1 jmarsh-owned in the run and software: $(find $R /ebio/abt3_scratch/<user>/software -user jmarsh 2>/dev/null | wc -l)"
