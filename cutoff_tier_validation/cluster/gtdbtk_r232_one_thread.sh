#!/bin/bash
# GTDB-Tk with the run's reference data was killed at 1.023 TB (8 slots of 100G, 12 pplacer threads): the same with
# one pplacer thread, then s18, s19, s20 and the evidence (evidence_r232.sh).
set -u
REL=/ebio/abt3_scratch/jmarsh/software/science/recluster/release
cd $REL
mv evidence_r232/evidence.txt evidence_r232/evidence_kill_800G.txt
qacct -j 6617728 | grep -E 'failed|exit_status|maxvmem|ru_wallclock' > evidence_r232/qacct_kill_800G.txt
qacct -j 6617711 | grep -E 'failed|exit_status|maxvmem|ru_wallclock' > evidence_r232/qacct_kill_320G.txt
{ cat cfg_runC_r232b.yaml; echo 'gtdbtk_pplacer_cpus: 1      # test: with 12 pplacer threads GTDB-Tk r232 was killed at 1.023 TB (8 x 100G)'; } > cfg_runC_r232c.yaml
diff cfg_runC_r232b.yaml cfg_runC_r232c.yaml
/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python tree_final2/generate_pipeline.py --pod5-dir /ebio/abt3_scratch/jmarsh/software/science/annot_fix/mini/pod5_stub --samplesheet ss_jk.tsv --output-dir runC --config cfg_runC_r232c.yaml > logs/gen_runC5.log 2>&1; echo "gen rc=$?"
grep -o -- '--pplacer_cpus [0-9]*' runC/submit_scripts/s16_classify.sh
cd runC/submit_scripts && for s in s16_classify s18_annotate s19_aggregate s20_report; do qsub $s.sh; done
cd $REL && qsub -N ev_r232 -hold_jid s20_report -cwd -j y -o $REL/evidence_r232/evidence.txt -l h_vmem=4G,h_rt=2:0:0 -b y bash $REL/evidence_r232.sh
