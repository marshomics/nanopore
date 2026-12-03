"""K6: run the README's scratch-copy commands (section "Consensus smaller than the genome", the block that starts
with T=$(mktemp -d)) as written, with only <output-dir>, <sample> and the --min_assemblies value filled in, in
Autocycler 0.8.1, for each sample:minimum given. <output-dir> is the December run, which the commands only
read (cp into a temporary folder). Keeps each consensus_assembly.yaml and contig headers in <evidence>/k6/.
usage: readme_scratch.py <README.md> <output-dir> <evidence> <sample:min> ..."""
import hashlib, os, re, shutil, subprocess, sys
from pathlib import Path
readme, outdir, ev, combos = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]), sys.argv[4:]
ACBIN = '/ebio/abt3_scratch/jmarsh/software/science/autocycler_env_test/env/bin'
sec = readme.read_text().split('## Consensus smaller than the genome', 1)[1].split('\n## ', 1)[0]
fenced, cur = [], None          # (info string, content) of each fenced block, read line by line
for line in sec.split('\n'):
    if line.startswith('```'):
        if cur is None:
            cur, info = [], line[3:].strip()
        else:
            fenced.append((info, '\n'.join(cur) + '\n')); cur = None
    elif cur is not None:
        cur.append(line)
blocks = [b for info, b in fenced if info == '' and b.startswith('T=$(mktemp -d)')]
assert cur is None and len(blocks) == 1, f'{len(blocks)} scratch blocks'
block = blocks[0]
print(f'BLOCK sha256={hashlib.sha256(block.encode()).hexdigest()} lines={len(block.splitlines())}')
assert block.count('<output-dir>') == 1 and block.count('<sample>') == 1 and block.count('--min_assemblies 3') == 1
(ev / 'k6').mkdir(parents=True, exist_ok=True)
env = dict(os.environ, PATH=ACBIN + ':' + os.environ['PATH'])
for combo in combos:
    s, n = combo.split(':')
    script = block.replace('<output-dir>', outdir).replace('<sample>', s).replace('--min_assemblies 3', f'--min_assemblies {n}')
    keep = ev / 'k6' / f'{s}_m{n}'; keep.mkdir(exist_ok=True)
    tail = (f'\ncp $T/consensus_assembly.yaml {keep}/ && grep ">" $T/consensus_assembly.fasta > {keep}/contigs.txt'
            f' && cp $T/clustering/clustering.yaml {keep}/ && rm -rf $T\n')
    (keep / 'run.sh').write_text(script + tail)
    r = subprocess.run(['bash', str(keep / 'run.sh')], capture_output=True, text=True, env=env)
    (keep / 'stderr.txt').write_text(r.stderr)
    out = ' '.join(l.strip() for l in r.stdout.splitlines())
    print(f'K6 {s} {n} rc={r.returncode} :: {out}')
    if (keep / 'contigs.txt').exists():
        for h in (keep / 'contigs.txt').read_text().split('\n'):
            if h:
                print(f'K6CONTIG {s} {n} {h}')
