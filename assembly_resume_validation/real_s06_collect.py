#!/usr/bin/env python3
"""Evidence of the real-data s06 check: the state of every assembly, the events of each submission
(split at the submission times in jobs.tsv), the env check, and the earlier run's assemblies.
usage: real_s06_collect.py <generator> <work dir> <earlier run root> <out.json>"""
import hashlib, json, re, sys
from pathlib import Path

GEN, W, SRC, OUT = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4])


def blob(p):
    d = Path(p).read_bytes()
    return hashlib.sha1(b'blob %d\0' % len(d) + d).hexdigest()


jobs = [l.split('\t') for l in (W / 'jobs.tsv').read_text().splitlines() if l]
subs = sorted({j[2][:16] for j in jobs})                      # one submission per minute bucket
starts = sorted({min(j[2] for j in jobs if j[2][:16] == s) for s in subs})
log = (W / 'out' / 'pipeline.log').read_text().splitlines()
runs = []
for i, t0 in enumerate(starts):
    t1 = starts[i + 1] if i + 1 < len(starts) else '9999'
    runs.append([l for l in log if t0 <= l[:20] < t1 and '] s06_assemble' in l])
asm = W / 'out' / 'autocycler' / 'assemblies'
labels = {}
for f in sorted(asm.glob('*.helper.log')):
    lab = f.name[:-len('.helper.log')]
    labels[lab] = {}
for f in sorted(asm.iterdir()):
    m = re.match(r'^(.+?_(?:canu|flye|metamdbg|miniasm|necat|nextdenovo|plassembler|raven)_0[1-4])(\..+)$', f.name)
    if m:
        labels.setdefault(m.group(1), {})
for lab in labels:
    p = asm / lab
    fa = Path(f'{p}.fasta')
    labels[lab] = {'fasta_bytes': fa.stat().st_size if fa.exists() else None,
                   'done': Path(f'{p}.done').read_text() if Path(f'{p}.done').exists() else None,
                   'failed': Path(f'{p}.failed').exists(), 'partial': Path(f'{p}.fasta.partial').exists()}
src = SRC / 'autocycler' / 'assemblies'
earlier = {}
for f in sorted(src.iterdir()):
    m = re.match(r'^(.+?_(?:canu|flye|metamdbg|miniasm|necat|nextdenovo|plassembler|raven)_0[1-4])\.(fasta|done)$', f.name)
    if m:
        e = earlier.setdefault(m.group(1), {'fasta_bytes': None, 'done': False})
        if m.group(2) == 'fasta':
            e['fasta_bytes'] = f.stat().st_size
        else:
            e['done'] = True
json.dump({'code': {'generator': blob(GEN)}, 'jobs': jobs, 'runs': runs, 'labels': labels, 'earlier': earlier,
           'env_check': (W / 'env_check.txt').read_text()}, open(OUT, 'w'), indent=1)
print(len(labels), 'assemblies;', [len(r) for r in runs], 'events per submission')
