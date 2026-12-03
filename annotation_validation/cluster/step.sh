#!/bin/bash
# usage: step.sh <A|A2|B|C|C2|C3|D|CTRL>  (login node, as jmarsh); appends to evidence/steps.log
AF=/ebio/abt3_scratch/jmarsh/software/science/annot_fix
M=$AF/mini; RUN=$M/run; S=$RUN/submit_scripts; NPY=/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python
LOG=$AF/evidence/steps.log
sha() { sha256sum < "$1" | cut -c1-64; }
gen() {  # <tree> <cfg> <step>
  $NPY $AF/trees/$1/generate_pipeline.py --pod5-dir $M/pod5_stub --samplesheet $M/ss.tsv --output-dir $RUN --config $M/$2 > $M/gen_$3.log 2>&1
  echo "STEP $3 gen tree=$1 cfg=$2 rc=$? blob=$(git hash-object $AF/trees/$1/generate_pipeline.py)" >> $LOG
}
submit() {  # <step> <stage>
  cp $S/$2.sh $AF/evidence/$2_$1.sh
  echo "STEP $1 qsub $2 sha=$(sha $S/$2.sh) $(cd $S && qsub $2.sh)" >> $LOG
}
case $1 in
  A)  echo "STEP A gen tree=950593b cfg=cfg_A.yaml (mini_setup) blob=$(git hash-object $AF/trees/950593b/generate_pipeline.py)" >> $LOG
      echo "STEP A qsub s18_annotate sha=$(sha $AF/evidence/s18_A.sh) (job 6605690)" >> $LOG ;;
  A2) for s in s18b_sv s18d_minor s18e_phava; do submit A2 $s; done ;;
  B)  gen 2af3af2 cfg_A.yaml B; submit B s18_annotate ;;
  C)  gen 2af3af2 cfg_C.yaml C; bash $S/check_annotation_env.sh > $AF/evidence/check_C.txt 2>&1; echo "STEP C check rc=$?" >> $LOG ;;
  C2) submit C2 s18d_minor ;;
  C3) mkdir -p $RUN/before_reannotation && mv $RUN/sv $RUN/minor $RUN/phava $RUN/before_reannotation/ && echo "STEP C3 moved sv minor phava to before_reannotation" >> $LOG
      for s in s18_annotate s18b_sv s18d_minor s18e_phava; do submit C3 $s; done ;;
  D)  submit D s18_annotate ;;
  CTRL)
      mkdir -p $AF/control && cd $AF/control && rm -rf out
      cat > ctrl.sge <<EOS
#!/bin/bash
#\$ -S /bin/bash
#\$ -cwd
#\$ -j y
#\$ -o ctrl.log
#\$ -pe parallel 8
#\$ -l h_vmem=3G,h_rt=3:00:00
. ~/.bashrc
mamba activate $AF/envs/prokka_archaea
echo "prokka \$(command -v prokka) \$(prokka --version 2>&1)"
prokka --outdir out --prefix G0349_i1 --locustag G0349_i1 --kingdom Archaea --genus Methanocatella --species intestini --strain G0349_i1 --proteins $M/refs/Mintestini.faa --cpus 8 --force $RUN/consensus/G0349_i1.fasta > prokka.stdout 2>&1
echo "rc=\$?"
EOS
      echo "STEP CTRL qsub control $(qsub -N af_ctrl ctrl.sge)" >> $LOG ;;
esac
tail -n 3 $LOG
