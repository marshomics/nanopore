"""usage: autokeep2.py <dir name under autoeval> <sample:minimum> ... Rebuild selected --min_assemblies candidates of the retrospective sweep with the same commands as autoeval.py and
keep their consensus FASTA files for CheckM2, next to copies of the December consensus genomes and bins of the same
isolates. The December run is only read; everything is written under <W>/autoeval/keep."""
import shutil, subprocess, sys
from pathlib import Path
W = Path('/ebio/abt3_scratch/jmarsh/software/science/recluster')
R = Path('/ebio/abt3_scratch/<user>/output/20250430_1510')
AC = '/ebio/abt3_scratch/jmarsh/software/science/autocycler_env_test/env/bin/autocycler'
K = W / 'autoeval' / sys.argv[1]; IN = K / 'in'
CANDS = [(a.split(':')[0], int(a.split(':')[1])) for a in sys.argv[2:]]
shutil.rmtree(K, ignore_errors=True); IN.mkdir(parents=True)


def run(cmd):
    return subprocess.run(cmd, capture_output=True, text=True)


for S, m in CANDS:
    d = K / f'{S}_m{m}'; d.mkdir()
    for f in ('input_assemblies.gfa', 'input_assemblies.yaml'):
        shutil.copy(R / 'autocycler' / S / f, d / f)
    run([AC, 'cluster', '-a', str(d), '--min_assemblies', str(m)])
    for cl in sorted(d.glob('clustering/qc_pass/cluster_*')):
        run([AC, 'trim', '-c', str(cl)]); run([AC, 'resolve', '-c', str(cl)])
    gfas = sorted(str(p) for p in d.glob('clustering/qc_pass/cluster_*/5_final.gfa'))
    run([AC, 'combine', '-a', str(d), '-i', *gfas])
    shutil.copy(d / 'consensus_assembly.fasta', IN / f'{S}_m{m}.fasta')
    print('CAND', S, m, (IN / f'{S}_m{m}.fasta').stat().st_size, flush=True)
for S in sorted({s for s, _ in CANDS}):
    shutil.copy(R / 'consensus' / f'{S}.fasta', IN / f'{S}_december.fasta')
    for b in sorted((R / 'bins' / S).glob(f'{S}_bin.*.fa')):
        shutil.copy(b, IN / f'{b.name[:-3]}.fasta')
print('INPUTS', len(list(IN.glob('*.fasta'))))
