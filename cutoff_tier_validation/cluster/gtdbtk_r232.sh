#!/bin/bash
# On the copy of run 20250430_1510, whose GTDB-Tk (r232, 8 slots of 40G) was killed while placing the bacteria: the
# final generator's s18_annotate on that output, then s16_classify (8 slots of 100G), s18, s19 and s20.
set -u
REL=/ebio/abt3_scratch/jmarsh/software/science/recluster/release
NPY=/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python
C=$REL/runC
ls $C/gtdbtk/output/ | tr '\n' ' '; echo
sed 's/^sge_h_vmem_gtdbtk:.*/sge_h_vmem_gtdbtk: 100G   # test: GTDB-Tk r232 was killed at 8 x 40G/' $REL/cfg_runC_r232.yaml > $REL/cfg_runC_r232b.yaml
diff $REL/cfg_runC_r232.yaml $REL/cfg_runC_r232b.yaml
$NPY $REL/tree_final2/generate_pipeline.py --pod5-dir /ebio/abt3_scratch/jmarsh/software/science/annot_fix/mini/pod5_stub --samplesheet $REL/ss_jk.tsv --output-dir $C --config $REL/cfg_runC_r232b.yaml > $REL/logs/gen_runC4.log 2>&1; echo "gen rc=$?"
grep -E '^#\$ -(pe|l h_vmem)' $C/submit_scripts/s16_classify.sh | tr '\n' ' '; echo
find $C/bakta -type f -printf '%P\t%s\t%T@\n' | LC_ALL=C sort > $REL/evidence_r232/bakta_before_s18.tsv
before=$(wc -l < $C/pipeline.log)
bash $C/submit_scripts/s18_annotate.sh > $REL/evidence_r232/s18_partial.out 2>&1; echo "s18 on the unfinished output: rc=$?"
tail -n +$((before + 1)) $C/pipeline.log | cut -c1-300
find $C/bakta -type f -printf '%P\t%s\t%T@\n' | LC_ALL=C sort | cmp -s - $REL/evidence_r232/bakta_before_s18.tsv && echo "bakta/ unchanged by s18 (path, size, mtime)"
cd $C/submit_scripts && for s in s16_classify s18_annotate s19_aggregate s20_report; do qsub $s.sh; done
