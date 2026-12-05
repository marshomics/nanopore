#!/bin/bash
# evidence after README step 4 on the copy
# Evidence after README step 4 on the copy (s11b-s21): stages, the six samples, s19, the other 18, the report.
set -u
REL=/ebio/abt3_scratch/jmarsh/software/science/recluster/release
W=/ebio/abt3_scratch/jmarsh/software/science/recluster
C=$REL/runC; E=$REL/evidence_runC; mkdir -p $E
SIX="G0075_i4 G0174_i2 V356_i4 G0416_i3 G0391_i2 G0393_i1"
awk '$1 >= "2026-12-05T06:38"' $C/pipeline.log > $E/step4_events.log
echo "== stages (START, DONE, FAIL) and WARN counts"
for s in s11b_consensus_check s12_collect s13_map_reads s14_meta_assemble s15_bin s16_classify s17_checkm2 s18_annotate s18b_sv s18c_snv s18d_minor s18e_phava s19_aggregate s20_report s21_mijamp; do
  st=$(awk -v s=$s '$3 == s && $2 == "[START]" {print $1}' $E/step4_events.log | tail -1)
  dn=$(awk -v s=$s '$3 == s && $2 == "[DONE]" {print $1}' $E/step4_events.log | tail -1)
  printf '%s\t%s\t%s\tWARN %s\tFAIL %s\n' $s "${st:-none}" "${dn:-none}" "$(awk -v s=$s '$3 == s && $2 == "[WARN]"' $E/step4_events.log | wc -l)" "$(awk -v s=$s '$3 == s && $2 == "[FAIL]"' $E/step4_events.log | wc -l)"
done
echo "== the six: collected = installed; size; CheckM2 (s17); GTDB-Tk; reads mapped; bins; annotation"
for S in $SIX; do
  a=$(sha256sum $C/autocycler/$S/consensus_assembly.fasta | cut -c1-16); b=$(sha256sum $C/consensus/$S.fasta 2>/dev/null | cut -c1-16)
  bp=$(grep -v '>' $C/consensus/$S.fasta | tr -d '\n' | wc -c); n=$(grep -c '>' $C/consensus/$S.fasta)
  ck=$(awk -F'\t' -v s=$S '$1 == s {print $2"/"$3}' $C/checkm2/output/quality_report.tsv)
  gt=$(awk -F'\t' -v s=$S '$1 == s {print $2}' $C/gtdbtk/output/gtdbtk.*.summary.tsv | sed 's/.*;g__/g__/')
  fl=$(grep -m1 'mapped (' $C/mapping/$S/flagstat.txt | cut -c1-60)
  nb=$(ls $C/bins/$S/${S}_bin.*.fa 2>/dev/null | wc -l)
  an=$(ls $C/bakta/$S/$S.gff3 $C/bakta/$S/$S.gff 2>/dev/null | head -1 | sed 's#.*/##')
  printf '%s\tinstalled=collected:%s\t%s bp\t%s contigs\tCheckM2 %s\t%s\tmapped: %s\tbins %s\tannotation %s\n' $S $([ "$a" = "$b" ] && echo yes || echo NO) $bp $n "$ck" "$gt" "$fl" $nb "${an:-none}"
  for B in $(ls $C/bins/$S/${S}_bin.*.fa 2>/dev/null); do bn=$(basename $B .fa); printf '   %s\t%s\t%s\n' $bn "$(awk -F'\t' -v s=$bn '$1 == s {print $2"/"$3}' $C/checkm2/output/quality_report.tsv)" "$(awk -F'\t' -v s=$bn '$1 == s {print $2}' $C/gtdbtk/output/gtdbtk.*.summary.tsv | sed 's/.*;g__/g__/')"; done
  for d in minor phava mijamp; do [ -e $C/$d/$S ] && printf '   %s/%s: %s files\n' $d $S $(find $C/$d/$S -type f | wc -l); done
done
echo "== s19: metrics.tsv assembly_method and plasmid split"
awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) h[$i] = i; next} $h["assembly_type"] == "isolate_consensus" {print $h["sample"], $h["assembly_method"], "plasmids=" $h["plasmid_count"], "plassembler_clusters=" $h["plassembler_clusters"], $h["completeness"]}' $C/reports/metrics.tsv
echo "consensus_bin_notes.tsv rows: $(wc -l < $C/reports/consensus_bin_notes.tsv)"; cut -c1-160 $C/reports/consensus_bin_notes.tsv
echo "== the other 18: per-sample outputs left as they were (path, size, mtime against before step 1)"
find $C -path $C/submit_scripts -prune -o -type f -printf '%P\t%s\t%T@\n' | LC_ALL=C sort > $E/manifest_after_step4.tsv
pat=$(echo $SIX | sed 's/ /\\|/g')
for d in consensus mapping meta_flye bins bakta minor phava mijamp autocycler; do
  sel="^$d/[^/]*/"; [ $d = consensus ] && sel="^$d/"      # per-sample folders (consensus: its files)
  before=$(grep "$sel" $REL/logs/manifest_before_step1.tsv | grep -v "^$d/\($pat\)\(/\|\.\|_bin\)" | LC_ALL=C sort | md5sum | cut -c1-12)
  after=$(grep "$sel" $E/manifest_after_step4.tsv | grep -v "^$d/\($pat\)\(/\|\.\|_bin\)" | LC_ALL=C sort | md5sum | cut -c1-12)
  n=$(grep "$sel" $E/manifest_after_step4.tsv | grep -v "^$d/\($pat\)\(/\|\.\|_bin\)" | wc -l)
  printf '%s\t%s files\t%s\n' $d $n $([ "$before" = "$after" ] && echo unchanged || echo CHANGED)
  [ "$before" = "$after" ] || LC_ALL=C comm -3 <(grep "$sel" $REL/logs/manifest_before_step1.tsv | grep -v "^$d/\($pat\)\(/\|\.\|_bin\)" | LC_ALL=C sort) <(grep "$sel" $E/manifest_after_step4.tsv | grep -v "^$d/\($pat\)\(/\|\.\|_bin\)" | LC_ALL=C sort) | cut -f1 | head -8
done
echo "== report"
ls -la $C/reports/report.html | awk '{print $5}'; ls $C/reports/*.tsv | wc -l
R_PY=/tmp/global2/jmarsh/code/conda_envs/mmseqs/bin/python
$R_PY $REL/tree/report_validation/check_report.py --run $C --samplesheet $REL/ss_jk.tsv --out $E/check_report.tsv > $E/check_report.log 2>&1; echo "check_report rc=$?"; tail -3 $E/check_report.log
grep -i "flye\|cutoff" $E/check_report.tsv | head -20
echo "== fingerprint of the colleague's run"
bash $W/scripts/fingerprint2.sh rel_after_chain
