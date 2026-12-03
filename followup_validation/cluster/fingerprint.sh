#!/bin/bash
# usage: fingerprint.sh <tag>: size and mtime of every file in the December run's output, software and pod5 folders
out=/ebio/abt3_scratch/jmarsh/software/science/followup_fix/evidence/fp_$1.tsv
{ for d in /ebio/abt3_scratch/<user>/output/20250430_1510 /ebio/abt3_scratch/<user>/software /ebio/abt3_projects2/Gut_nanopore/data/raw_data/20250430_1510_P2S-02398-B_PAY77961_c7fdc6c5/pod5; do
    find "$d" -type f -printf '%p\t%s\t%T@\n' 2>/dev/null
  done; } | sort > $out
echo "files: $(wc -l < $out)"
echo "jmarsh-owned under <user> run/software: $(find /ebio/abt3_scratch/<user>/output/20250430_1510 /ebio/abt3_scratch/<user>/software -user jmarsh 2>/dev/null | wc -l)"
