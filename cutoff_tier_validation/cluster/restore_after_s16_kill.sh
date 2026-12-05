#!/bin/bash
# after GTDB-Tk was killed (memory): restore the annotations the aborted s18 wrote, raise GTDB-Tk's memory, submit again from s16
set -u
C=/ebio/abt3_scratch/jmarsh/software/science/recluster/release/runC; AB=/ebio/abt3_scratch/jmarsh/software/science/recluster/release/aborted_chain1; mkdir -p $AB
# what the aborted s18 wrote outside the six samples' folders
find $C/bakta -maxdepth 2 -newer /ebio/abt3_scratch/jmarsh/software/science/recluster/release/logs/manifest_before_step1.tsv -type f | sed "s#^$C/##" | grep -v '^bakta/\(G0075_i4\|G0174_i2\)/' > $AB/touched_bakta.txt
cat $AB/touched_bakta.txt | awk -F/ '{print $1"/"$2}' | sort | uniq -c
for S in G0032_i2 G0065_i2 G0317_i1; do rsync -a --delete /ebio/abt3_scratch/<user>/output/20250430_1510/bakta/$S/ $C/bakta/$S/; done
for f in $(grep -v '^bakta/\(G0032_i2\|G0065_i2\|G0317_i1\)/' $AB/touched_bakta.txt); do
  if [ -e /ebio/abt3_scratch/<user>/output/20250430_1510/$f ]; then rsync -a /ebio/abt3_scratch/<user>/output/20250430_1510/$f $C/$f; else mkdir -p $AB/$(dirname $f); mv $C/$f $AB/$f; fi
done
for S in G0075_i4 G0174_i2; do [ -e $C/bakta/$S ] && mkdir -p $AB/bakta && mv $C/bakta/$S $AB/bakta/; done
[ -e $C/gtdbtk ] && mv $C/gtdbtk $AB/gtdbtk_killed
find $C/bakta -type f -printf '%P\t%s\t%T@\n' | LC_ALL=C sort > $AB/bakta_now.tsv
grep '^bakta/' /ebio/abt3_scratch/jmarsh/software/science/recluster/release/logs/manifest_before_step1.tsv | sed 's#^bakta/##' | grep -v '^\(G0075_i4\|G0174_i2\|V356_i4\|G0416_i3\|G0391_i2\|G0393_i1\)\(/\|_bin\)' | LC_ALL=C sort > $AB/bakta_before_others.tsv
grep -v '^\(G0075_i4\|G0174_i2\|V356_i4\|G0416_i3\|G0391_i2\|G0393_i1\)\(/\|_bin\)' $AB/bakta_now.tsv > $AB/bakta_now_others.tsv
echo "bakta of the other samples as before step 1: $(cmp -s $AB/bakta_before_others.tsv $AB/bakta_now_others.tsv && echo yes || echo NO)"
LC_ALL=C comm -3 $AB/bakta_before_others.tsv $AB/bakta_now_others.tsv | head -5
echo "six samples' bakta folders now: $(ls -d $C/bakta/G0075_i4* $C/bakta/G0174_i2* $C/bakta/V356_i4* $C/bakta/G0416_i3* $C/bakta/G0391_i2* $C/bakta/G0393_i1* 2>/dev/null | wc -l)"
sed 's/^sge_h_vmem_gtdbtk: .*/sge_h_vmem_gtdbtk: 40G       # test: 8 slots x 40G (16G was killed at 175.7 GB)/' /ebio/abt3_scratch/jmarsh/software/science/recluster/cfg/cfg_ms.yaml > /ebio/abt3_scratch/jmarsh/software/science/recluster/release/cfg_runC.yaml
diff /ebio/abt3_scratch/jmarsh/software/science/recluster/cfg/cfg_ms.yaml /ebio/abt3_scratch/jmarsh/software/science/recluster/release/cfg_runC.yaml
/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python /ebio/abt3_scratch/jmarsh/software/science/recluster/release/tree/generate_pipeline.py --pod5-dir /ebio/abt3_scratch/jmarsh/software/science/annot_fix/mini/pod5_stub --samplesheet /ebio/abt3_scratch/jmarsh/software/science/recluster/release/ss_jk.tsv --output-dir $C --config /ebio/abt3_scratch/jmarsh/software/science/recluster/release/cfg_runC.yaml > /ebio/abt3_scratch/jmarsh/software/science/recluster/release/logs/gen_runC2.log 2>&1; echo "gen rc=$?"
grep -m1 'h_vmem' $C/submit_scripts/s16_classify.sh
cd $C/submit_scripts && for s in s16_classify s17_checkm2 s18_annotate s18b_sv s18c_snv s18d_minor s18e_phava s19_aggregate s20_report s21_mijamp; do [ -f $s.sh ] && qsub $s.sh; done
date -u +%FT%TZ
