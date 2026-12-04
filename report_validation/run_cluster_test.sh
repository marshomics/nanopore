#!/bin/bash
# The cluster test of the report (README "Report"), as run on 2026-12-04; results in results/.
# Copies of the files the report reads were made from a finished run (R) and from a run with fewer stages
# enabled (N) into a test folder (T); the sources were only read. Then, in T:
#   1. baseline: the scripts of 34de4bb generated for the copy of R, and its s20_report.sh run with bash;
#   2. the new tree generated for both copies (N with the variant stages off, as in that run), bash -n and
#      py_compile of every generated script;
#   3. s20_report.sh submitted with qsub in both copies;
#   4. validation: awk counts of bases in long reads, check_report.py on both copies, the unit tests, and the
#      size, table and row counts before and after (report_stats.py).
# Paths below are the test's; <user> stands for the owner of the source runs.
set -uo pipefail
R=/ebio/abt3_scratch/<user>/output/20250430_1510            # run R (24 isolates, every stage enabled)
N=/ebio/abt3_scratch/jmarsh/nanopore/no_sample_id/output     # run N (8 isolates, no s11b, s18b-s18e)
T=/ebio/abt3_scratch/jmarsh/software/science/recluster/report
PY=/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python   # python 3.10 + PyYAML (generation, checks)
PYR=/tmp/global2/jmarsh/code/conda_envs/mmseqs/bin/python    # the report env (pandas, matplotlib)
STUB=/ebio/abt3_scratch/jmarsh/software/science/annot_fix/mini/pod5_stub
CFG=/ebio/abt3_scratch/jmarsh/software/science/recluster/cfg/cfg_ms.yaml
SS=/ebio/abt3_scratch/jmarsh/software/science/recluster/ss/ss_dec.tsv      # run R's samplesheet
SSN=/ebio/abt3_scratch/jmarsh/nanopore/no_sample_id/sample_sheet_pz.txt   # run N's samplesheet

# 0. copies (cp -p, no links): what the report reads, not mapping/ BAMs or mijamp/
copy_set() {
    mkdir -p "$2" && cd "$1" || return 1
    shopt -s nullglob
    cp -p --parents reports/metrics.tsv reports/consensus_bin_notes.tsv reports/expected_taxonomy.tsv pipeline.log \
        min_search/*.tsv min_search/*/decision.tsv min_search/*/candidates.tsv min_search/*/chosen_min_assemblies.txt \
        autocycler/*/subsample.yaml autocycler/*/clustering/clustering.yaml autocycler/*/clustering/clustering.tsv \
        autocycler/*/clustering/pipeline_min_assemblies.txt autocycler/assemblies/*.done autocycler/assemblies/*.failed \
        consensus/*.fasta checkm2/output/quality_report.tsv gtdbtk/output/gtdbtk.*.summary.tsv \
        bakta/annotation_plan.tsv bakta/*/*.txt mapping/*/flagstat.txt sv/*.tsv snv/*.tsv minor/*.tsv minor/*/*.tsv \
        phava/*.tsv phava/*/*.tsv "$2"/
}
copy_set $R $T/runR
copy_set $N $T/nosid
mkdir -p $T/runR/fastq_filtered && cp -p $R/fastq_filtered/*.fastq $T/runR/fastq_filtered/   # 28 GB; N's 295 GB not copied
cp -p $T/runR/pipeline.log $T/runR_pipeline.log.orig
cd $T || exit 1
mkdir -p before results logs

# 1. baseline (34de4bb)
$PY tree_orig/generate_pipeline.py --pod5-dir $STUB --samplesheet $SS --output-dir $T/runR --config $CFG
bash runR/submit_scripts/s20_report.sh > logs/s20_before.log 2>&1
mv runR/reports/report.html before/report.html && mv runR/reports/plots before/plots
cp -p runR_pipeline.log.orig runR/pipeline.log

# 2. the new tree; run N with its variant stages off
sed -e 's/^sv_enabled: .*/sv_enabled: false/' -e 's/^snv_enabled: .*/snv_enabled: false/' \
    -e 's/^minor_enabled: .*/minor_enabled: false/' -e 's/^phava_enabled: .*/phava_enabled: false/' \
    -e 's/^polish_enabled: .*/polish_enabled: false/' $CFG > cfg_nosid.yaml
$PY tree_new/generate_pipeline.py --pod5-dir $STUB --samplesheet $SS --output-dir $T/runR --config $CFG
$PY tree_new/generate_pipeline.py --pod5-dir $STUB --samplesheet $SSN --output-dir $T/nosid --config cfg_nosid.yaml
for run in runR nosid; do
    for f in $run/submit_scripts/*.sh $run/submit_all.sh $run/pipeline_status.sh; do bash -n "$f" || echo "FAIL $f"; done
    for f in $run/submit_scripts/*.py; do $PY -m py_compile "$f" || echo "FAIL $f"; done
done

# 3. s20_report as the pipeline runs it (no s19_aggregate job of this user exists, so the hold is empty)
qsub runR/submit_scripts/s20_report.sh
qsub nosid/submit_scripts/s20_report.sh
# ... after both finished:

# 4. validation
printf 'sample\tbases_ge\n' > results/long_counts_awk.tsv
for fq in runR/fastq_filtered/*.fastq; do
    awk -v S="$(basename "$fq" .fastq)" 'NR % 4 == 2 {l = length($0); if (l >= 10000) b += l}
        END {printf "%s\t%.0f\n", S, b}' "$fq" >> results/long_counts_awk.tsv
done
V=tree_new/report_validation
$PY $V/check_report.py --run runR --samplesheet $SS --long-counts results/long_counts_awk.tsv --out results/check_runR.tsv
$PY $V/check_report.py --run nosid --samplesheet $SSN --out results/check_nosid.tsv
$PYR $V/test_report_unit.py tree_new/generate_pipeline.py
$PY $V/report_stats.py before/report.html runR/reports/report.html nosid/reports/report.html > results/report_stats.tsv
