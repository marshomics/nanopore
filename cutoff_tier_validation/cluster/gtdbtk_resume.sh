#!/bin/bash
# s16_classify's resume check and s18_annotate's guard with GTDB-Tk output that is complete, unfinished or missing:
# a scratch pipeline of three samples of run 20250430_1510 (one archaeon, two bacteria; 5 genomes with G0349_i1's
# two bins), the generated s16 script with a stub gtdbtk first on PATH, and the generated s18 script.
set -u
REL=/ebio/abt3_scratch/jmarsh/software/science/recluster/release
NPY=/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python
T=${T:-$REL/tree_final2}   # the tree to test (its generator)
sha256sum $T/generate_pipeline.py | cut -c1-16
G=$REL/gtdbtk_resume; rm -rf $G; mkdir -p $G/stub
awk -F'\t' 'NR == 1 || $2 == "G0349_i1" || $2 == "Helper_aerob" || $2 == "T002_E_coli"' $REL/ss_jk.tsv > $G/ss3.tsv
$NPY $T/generate_pipeline.py --pod5-dir /ebio/abt3_scratch/jmarsh/software/science/annot_fix/mini/pod5_stub --samplesheet $G/ss3.tsv --output-dir $G/run --config $REL/cfg_runC.yaml > $G/gen.log 2>&1; echo "gen rc=$?"
n=0; f=0; for x in $G/run/submit_scripts/*.sh; do n=$((n+1)); bash -n "$x" || f=$((f+1)); done; echo "bash -n: $n scripts, $f failed"
mkdir -p $G/run/consensus $G/run/bins/G0349_i1
for S in G0349_i1 Helper_aerob T002_E_coli; do cp $REL/runC/consensus/$S.fasta $G/run/consensus/; done
cp $REL/runC/bins/G0349_i1/G0349_i1_bin.[12].fa $G/run/bins/G0349_i1/
# stub of gtdbtk classify_wf: records the call; STUB_MODE complete (both summaries), archaea_only (ar53 only, exit 0),
# fail (exit 1)
cat > $G/stub/gtdbtk <<'EOF'
#!/bin/bash
echo "gtdbtk $*" >> "$STUB_CALLS"
while [ $# -gt 0 ]; do case "$1" in --batchfile) bf=$2; shift;; --out_dir) od=$2; shift;; esac; shift; done
mkdir -p "$od"
[ "$STUB_MODE" = fail ] && exit 1
{ printf 'user_genome\tclassification\n'; awk -F'\t' '$2 == "G0349_i1" {print $2 "\td__Archaea;g__Methanocatella"}' "$bf"; } > "$od/gtdbtk.ar53.summary.tsv"
[ "$STUB_MODE" = archaea_only ] && exit 0
{ printf 'user_genome\tclassification\n'; awk -F'\t' '$2 != "G0349_i1" {print $2 "\td__Bacteria;g__Escherichia"}' "$bf"; } > "$od/gtdbtk.bac120.summary.tsv"
exit 0
EOF
chmod +x $G/stub/gtdbtk
S16=$G/run/submit_scripts/s16_classify.sh
sed "/mamba activate/a export PATH=$G/stub:\$PATH" $S16 > $G/s16_stub.sh
grep -c "export PATH=$G/stub" $G/s16_stub.sh
L=$G/run/pipeline.log
run16() {  # case mode
  local before; before=$(wc -l < $L 2>/dev/null || echo 0)
  : > $G/calls_$1
  STUB_CALLS=$G/calls_$1 STUB_MODE=$2 bash $G/s16_stub.sh > $G/s16_$1.out 2>&1; local rc=$?
  echo "== s16 case $1 (stub $2): rc=$rc, gtdbtk calls $(wc -l < $G/calls_$1)"
  tail -n +$((before + 1)) $L | grep -v '\[START\]' | cut -d' ' -f2- | sed "s#$G#<g>#g" | cut -c1-230
  ls -d $G/run/gtdbtk/output* | sed "s#$G#<g>#g" | tr '\n' ' '; echo
}
run16 A_none complete
run16 B_complete complete
rm $G/run/gtdbtk/output/gtdbtk.bac120.summary.tsv
run16 C_killed_after_archaea complete
rm -rf $G/run/gtdbtk/output; run16 D_finished_without_bacteria archaea_only
rm -rf $G/run/gtdbtk/output; run16 E_gtdbtk_fails fail
# s18 with the archaeal summary only (as GTDB-Tk killed while placing the bacteria): the whole generated script
rm -rf $G/run/gtdbtk/output* && mkdir -p $G/run/gtdbtk/output
cp $G/run/gtdbtk/batchfile.tsv $G/batchfile.tsv
{ printf 'user_genome\tclassification\n'; printf 'G0349_i1\td__Archaea;g__Methanocatella\n'; } > $G/run/gtdbtk/output/gtdbtk.ar53.summary.tsv
before=$(wc -l < $L)
bash $G/run/submit_scripts/s18_annotate.sh > $G/s18_partial.out 2>&1; echo "== s18 with the archaeal summary only: rc=$?"
tail -n +$((before + 1)) $L | grep -v '\[START\]' | cut -d' ' -f2- | sed "s#$G#<g>#g" | cut -c1-260
echo "annotation_plan written: $(ls $G/run/bakta/annotation_plan.tsv 2>/dev/null | wc -l)"
# the guard's lines of the generated script (with the function), sourced in four states
awk '/^gtdbtk_missing\(\) \{/{f=1} f{print} f && /^\}$/{exit}' $G/run/submit_scripts/s18_annotate.sh > $G/guard.sh
awk '/^# Without GTDB-Tk/{f=1} f{print} f && /^fi$/{exit}' $G/run/submit_scripts/s18_annotate.sh >> $G/guard.sh
echo "guard lines: $(wc -l < $G/guard.sh)"
for case in complete archaea_only no_summary no_consensus; do
  P=$G/g_$case; rm -rf $P; mkdir -p $P/consensus $P/gtdbtk/output
  sed "s#$G/run#$P#g" $G/guard.sh > $P/guard.sh
  [ $case != no_consensus ] && cp $G/run/consensus/*.fasta $P/consensus/
  cp $G/batchfile.tsv $P/gtdbtk/batchfile.tsv
  { printf 'user_genome\tclassification\n'; printf 'G0349_i1\tx\n'; } > $P/gtdbtk/output/gtdbtk.ar53.summary.tsv
  [ $case = complete ] && { printf 'user_genome\tclassification\n'; for g in T002_E_coli Helper_aerob G0349_i1_bin.1; do printf '%s\tx\n' $g; done; } > $P/gtdbtk/output/gtdbtk.bac120.summary.tsv
  [ $case = complete ] && printf 'G0349_i1_bin.2\tno genes\n' > $P/gtdbtk/output/gtdbtk.failed.tmp && mkdir -p $P/gtdbtk/output/identify && mv $P/gtdbtk/output/gtdbtk.failed.tmp $P/gtdbtk/output/identify/gtdbtk.failed_genomes.tsv
  [ $case = no_summary ] && rm $P/gtdbtk/output/gtdbtk.ar53.summary.tsv
  ( log_event() { echo "EVENT $1"; }; STAGE_FAIL_COUNT=0; source $P/guard.sh; echo "passed the guard" ) > $P/out.txt 2>&1
  echo "guard, $case: $(grep -c '^EVENT WARN' $P/out.txt) WARN, $(grep -c 'passed the guard' $P/out.txt) passed"
done
