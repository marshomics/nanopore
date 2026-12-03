set -u
M=/ebio/abt3_projects/software/miniconda3/bin/mamba
AF=/ebio/abt3_scratch/jmarsh/software/science/annot_fix
export CONDA_PKGS_DIRS=$AF/pkgs
mkdir -p $AF/pkgs $AF/envs $AF/logs
S=$PWD/envbuild_summary.txt
{
echo "host $(hostname) start $(date -u +%FT%TZ) $($M --version | head -1)"
CHANNELS="-c bioconda -c conda-forge"
rm -rf $AF/envs/bakta $AF/envs/prokka_archaea
echo "CMD1: mamba create -p envs/bakta $CHANNELS --yes bakta"
$M create -p $AF/envs/bakta $CHANNELS --yes bakta > $AF/logs/create_bakta.txt 2>&1; echo "rc1=$?"
echo "CMD2: mamba create -p envs/prokka_archaea -c conda-forge -c bioconda --yes prokka"
$M create -p $AF/envs/prokka_archaea -c conda-forge -c bioconda --yes prokka > $AF/logs/create_prokka.txt 2>&1; echo "rc2=$?"
for e in bakta prokka_archaea; do
  P=$AF/envs/$e
  for t in bakta prokka; do
    if [ -x $P/bin/$t ]; then echo "ENV $e has $t: $(PATH=$P/bin:/usr/bin:/bin $t --version 2>&1 | head -n 1)"; else echo "ENV $e has no $t"; fi
  done
  $M list -p $P 2>/dev/null | awk '$1 ~ /^(bakta|prokka|blast|perl|perl-bioperl|python|zlib|libzlib)$/ {print "  PKG " $1, $2, $3}'
done
i=0
for spec in "-c bioconda -c conda-forge|bakta=1.12.2 prokka=1.15.6" "-c conda-forge -c bioconda|bakta=1.12.2 prokka=1.15.6" "-c bioconda -c conda-forge|bakta prokka"; do
  i=$((i+1)); ch=${spec%%|*}; pk=${spec#*|}
  CONDA_PKGS_DIRS=$AF/pkgs_solve $M create -n solve_check_$i --dry-run --yes $ch $pk > $AF/logs/solve_$i.txt 2>&1; rc=$?
  echo "SOLVE S$i channels=[$ch] specs=[$pk] rc=$rc bakta=$(awk '$1=="+" && $2=="bakta" {print $3}' $AF/logs/solve_$i.txt) prokka=$(awk '$1=="+" && $2=="prokka" {print $3}' $AF/logs/solve_$i.txt) nosolve=$(grep -c 'Could not solve' $AF/logs/solve_$i.txt)"
done
echo "REQ $(grep -m1 -oE 'bakta 1\.12\.2[^ ]* +is installable and it requires' $AF/logs/solve_1.txt) | $(grep -A2 -m1 -E 'bakta 1\.12\.2' $AF/logs/solve_1.txt | grep -m1 -oE 'blast >=[0-9.]+')"
echo "end $(date -u +%FT%TZ)"
} > $S 2>&1
cp $S $AF/evidence/envbuild_summary.txt
