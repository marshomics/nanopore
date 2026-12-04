"""Writes the per-sample job scripts of steps 1 and 2 (sweep_<sample>.sge: ac_sweep.py on 8 slots;
flye_<sample>_<all|cov50>.sge: flye --nano-hq on all filtered reads, cov50 with --genome-size <genome_length>
--asm-coverage 50) as they were submitted. usage: python3 make_jobs.py <output folder>"""
import sys
from pathlib import Path
B = '/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb'
GL = dict(G0075_i4=2000000, G0174_i2=2000000, V356_i4=1800000, G0416_i3=2000000, G0391_i2=2000000, G0393_i1=2000000,
          G0349_i1=2000000, T002_E_coli=5000000)
out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
for S in ['G0075_i4', 'G0174_i2', 'V356_i4', 'G0416_i3', 'G0391_i2', 'G0393_i1', 'G0349_i1']:
    (out / f'sweep_{S}.sge').write_text(f'''#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -j y
#$ -o {B}/logs/sweep_{S}.log
#$ -pe parallel 8
#$ -l h_vmem=6G,h_rt=24:00:00
echo "running on: $(hostname) slots=$NSLOTS jobid=$JOB_ID"
ENV=/ebio/abt3_scratch/jmarsh/software/science/autocycler_env_test/env
export PATH=$ENV/bin:$PATH OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
$ENV/bin/python -u {B}/scripts/ac_sweep.py --base {B} --sample {S} --genome-length {GL[S]} --autocycler $ENV/bin/autocycler --minimap2 $ENV/bin/minimap2 --threads $NSLOTS --jobs 4
echo SWEEP_DONE
''')
for S in GL:
    for V in ['all', 'cov50']:
        extra = '' if V == 'all' else f'--genome-size {GL[S]} --asm-coverage 50'
        (out / f'flye_{S}_{V}.sge').write_text(f'''#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -j y
#$ -o {B}/logs/flye_{S}_{V}.log
#$ -pe parallel 8
#$ -l h_vmem=8G,h_rt=24:00:00
echo "running on: $(hostname) slots=$NSLOTS jobid=$JOB_ID"
FL=/tmp/global2/jmarsh/code/conda_envs/nanopore
export PATH=$FL/bin:$PATH OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
O={B}/flye/{S}/{V}
rm -rf $O; mkdir -p {B}/flye/{S}
t0=$(date +%s)
set +e
flye --nano-hq {B}/fq/{S}.fastq --out-dir $O --threads $NSLOTS {extra} > {B}/flye/{S}/{V}.stdout 2>&1
rc=$?
set -e
nd=$(grep -c "No disjointigs were assembled" $O/flye.log 2>/dev/null || true)
printf "sample\\tvariant\\targs\\trc\\tseconds\\tno_disjointigs\\tnode\\n{S}\\t{V}\\t{extra}\\t%s\\t%s\\t%s\\t%s\\n" "$rc" "$(( $(date +%s) - t0 ))" "$nd" "$(hostname)" > {B}/flye/{S}/{V}.run.tsv
cat {B}/flye/{S}/{V}.run.tsv
echo FLYE_DONE
''')
