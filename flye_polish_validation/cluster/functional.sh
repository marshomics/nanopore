#!/bin/bash
# s12b_polish with the default settings on a copy of run 20250430_1510 (consensus genomes from the s07-to-s12
# rerun of 5 December; four of them Flye assemblies; nothing mapped or annotated): record every consensus,
# generate the scripts with the tree under test, check the polishing model, submit s12b_polish alone.
set -u
REL=/ebio/abt3_scratch/jmarsh/software/science/recluster/release
C=$REL/runC; T=${T:-$REL/tree_polish}; E=$REL/evidence_polish
NPY=/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python
rm -rf $E && mkdir -p $E
for S in $(ls $C/consensus | sed 's/\.fasta$//'); do
  m=autocycler; grep -Eq '^[[:space:]]*consensus_assembly_method: flye[[:space:]]*$' $C/autocycler/$S/consensus_assembly.yaml 2>/dev/null && m=flye
  printf '%s\t%s\t%s\n' $S $m "$(sha256sum < $C/consensus/$S.fasta | cut -c1-64)"
done > $E/consensus_before.tsv
echo "consensus genomes: $(wc -l < $E/consensus_before.tsv); from Flye: $(awk '$2 == "flye"' $E/consensus_before.tsv | cut -f1 | tr '\n' ' ')"
$NPY $T/generate_pipeline.py --pod5-dir /ebio/abt3_scratch/jmarsh/software/science/annot_fix/mini/pod5_stub \
  --samplesheet $REL/ss_jk.tsv --output-dir $C --config $REL/cfg_runC_r232c.yaml > $E/gen.log 2>&1; echo "gen rc=$?"
echo "scripts: $(ls $C/submit_scripts/*.sh | wc -l); s12b: $(ls $C/submit_scripts/s12b_polish.sh 2>/dev/null)"
bash $C/submit_scripts/check_polish_model.sh > $E/check_polish_model.txt 2>&1; echo "check_polish_model rc=$? $(tail -1 $E/check_polish_model.txt)"
date -u +%FT%TZ > $E/submitted_at.txt
cd $C/submit_scripts && qsub s12b_polish.sh
