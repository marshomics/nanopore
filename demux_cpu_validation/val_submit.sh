#!/bin/bash
# Rule R6: record the rule, then submit test A, the two test-B jobs (GPU-less nodes only) and the
# comparison, which holds on all three by job id. Job names start with dfx_.
set -euo pipefail
V=/ebio/abt3_scratch/jmarsh/software/science/demux_fix/val
cd $V
J=$V/jobs.tsv
[ ! -s $J ] || { echo "jobs.tsv exists; refusing to resubmit"; exit 4; }
mkdir -p results
{ echo "file=RULES.md"; echo "sha256=$(sha256sum RULES.md | cut -d' ' -f1)"; echo "recorded_utc=$(date -u +%FT%TZ)"
  echo "mtime_utc=$(date -u -r RULES.md +%FT%TZ)"; echo "jobs_in_queue_named_dfx=$(qstat -u jmarsh | awk '$3 ~ /^dfx/' | wc -l)"; } > results/rules_record.txt
sub() { local name=$1; shift; local id; id=$(qsub -terse "$@"); id=${id%%.*}; printf '%s\t%s\t%s\n' "$name" "$id" "$(date -u +%FT%TZ)" >> $J; echo $id; }
A=$(sub dfx_act -q 'long.q@node514,long.q@node515,long.q@node516,long.q@node517,long.q@node518,long.q@node519' act_compare.sge)
NOGPU='long.q@node524,long.q@node525,long.q@node526,standard.q@node526,standard.q@node529,long.q@node610'
B1=$(sub dfx_s02_demux -q $NOGPU test_s02_demux.sh)
B2=$(sub dfx_s02b_demux_bam -q $NOGPU test_s02b_demux_bam.sh)
sub dfx_compare -hold_jid $A,$B1,$B2 compare_cpu.sge > /dev/null
cat results/rules_record.txt; cat $J
