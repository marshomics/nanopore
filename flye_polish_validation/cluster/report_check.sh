#!/bin/bash
# The report on the copy after s12b_polish (functional.sh, evidence.sh), in two steps:
#   report_check.sh submit   regenerate the copy's scripts with the tree under test (s12b_polish.sh must come out
#                            byte-identical to the one that ran), then submit s19_aggregate and s20_report
#   report_check.sh check    once s20_report has finished: check_report.py against the copy's files
set -u
REL=/ebio/abt3_scratch/jmarsh/software/science/recluster/release
C=$REL/runC; T=${T:-$REL/tree_polish}; E=$REL/evidence_polish
NPY=/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python
RPY=/tmp/global2/jmarsh/code/conda_envs/mmseqs/bin/python
case "${1:-}" in
  submit)
    cp $C/submit_scripts/s12b_polish.sh $E/s12b_polish.ran.sh
    $NPY $T/generate_pipeline.py --pod5-dir /ebio/abt3_scratch/jmarsh/software/science/annot_fix/mini/pod5_stub \
      --samplesheet $REL/ss_jk.tsv --output-dir $C --config $REL/cfg_runC_r232c.yaml > $E/gen_report.log 2>&1; echo "gen rc=$?"
    if cmp -s $E/s12b_polish.ran.sh $C/submit_scripts/s12b_polish.sh; then same=yes; else same=no; fi
    echo "s12b_polish.sh of the tree under test identical to the one that ran: $same"
    date -u +%FT%TZ > $E/report_submitted_at.txt
    cd $C/submit_scripts && qsub s19_aggregate.sh && qsub s20_report.sh ;;
  check)
    t=$(cat $E/report_submitted_at.txt)
    awk -v t=$t '$1 >= t && ($3 == "s19_aggregate" || $3 == "s20_report") && ($2 == "[DONE]" || $2 == "[FAIL]")' $C/pipeline.log | cut -d' ' -f2-
    $RPY $T/report_validation/check_report.py --run $C --samplesheet $REL/ss_jk.tsv --out $E/check_report_copy.tsv \
      > $E/check_report_copy.log 2>&1
    echo "check_report rc=$? $(tail -1 $E/check_report_copy.log)"
    awk -F'\t' '$5 == "FAIL"' $E/check_report_copy.tsv ;;
  *) echo "usage: report_check.sh submit|check" >&2; exit 2 ;;
esac
