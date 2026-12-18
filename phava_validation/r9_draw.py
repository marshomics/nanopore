#!/usr/bin/env python3
"""Rule R9's draw: splits the eligible candidates by segment_copies and then uses spike_inv.py
select unchanged on each side, so the draw logic accepted under R4 and R8 is not rewritten.

20 test invertons whose segment is found once in the genome, and 5 guard controls whose segment
has a near-identical copy elsewhere, which the background route must refuse (R9 criterion 7). The
guard input drops anything within --min-gap of a test pick, so the two draws stay apart.

argv: --control --genome --engine --select --out-dir [--n 20] [--n-guard 5] [--seed 9] ...
"""
import argparse
import csv
import importlib.util
import json
import os
import subprocess
import sys

ap = argparse.ArgumentParser()
ap.add_argument('--control', required=True)       # the control's invertons.tsv
ap.add_argument('--genome', required=True)
ap.add_argument('--engine', required=True)        # phava_tools.py, for segment_copies
ap.add_argument('--select', required=True)        # spike_inv.py
ap.add_argument('--out-dir', required=True)
ap.add_argument('--n', type=int, default=20)
ap.add_argument('--n-guard', type=int, default=5)
ap.add_argument('--seed', type=int, default=9)
ap.add_argument('--min-forward', type=int, default=500)
ap.add_argument('--min-seg', type=int, default=30)
ap.add_argument('--max-seg', type=int, default=2000)
ap.add_argument('--min-gap', type=int, default=10000)
ap.add_argument('--tmp', default='')
a = ap.parse_args()

spec = importlib.util.spec_from_file_location('phava_tools', a.engine)
pt = importlib.util.module_from_spec(spec)
sys.modules['phava_tools'] = pt
spec.loader.exec_module(pt)

rows = list(csv.DictReader(open(a.control), delimiter='\t'))
cols = list(rows[0].keys())
genome = {n: s for n, s, _ in pt.read_fasta(a.genome)}

# the same eligibility filters select applies, so only the copy split is new here
elig = [r for r in rows
        if int(r['reverse_reads']) == 0 and int(r['forward_reads']) >= a.min_forward
        and a.min_seg <= int(r['segment_bp']) <= a.max_seg and not r['overlapping_candidates']]
segs = []
for r in elig:
    S, E = (int(x) for x in r['segment'].split('-'))
    segs.append((r['inverton'], genome[r['contig']][S - 1:E]))
copies = pt.segment_copies(a.genome, segs, tmp=a.tmp or None)
n_unknown = sum(1 for v in copies.values() if v is None)
one = [r for r in elig if copies.get(r['inverton']) == 1]
many = [r for r in elig if (copies.get(r['inverton']) or 0) > 1]
print(json.dumps({'candidates': len(rows), 'eligible': len(elig), 'segment_copies_1': len(one),
                  'segment_copies_above_1': len(many), 'segment_copies_unknown': n_unknown}))
if n_unknown:
    sys.exit('segment_copies could not be computed for every eligible candidate (minimap2 missing?)')

os.makedirs(a.out_dir, exist_ok=True)
withrev = [r for r in rows if int(r['reverse_reads']) > 0]   # select needs these for its gap rule


def write(path, keep):
    with open(path, 'w') as fh:
        fh.write('\t'.join(cols) + '\n')
        for r in keep:
            fh.write('\t'.join(r.get(c, '') for c in cols) + '\n')


def select(control, n, out):
    cmd = [sys.executable, a.select, 'select', '--control', control, '--genome', a.genome,
           '--n', str(n), '--seed', str(a.seed), '--min-forward', str(a.min_forward),
           '--min-seg', str(a.min_seg), '--max-seg', str(a.max_seg), '--min-gap', str(a.min_gap),
           '--out', out]
    p = subprocess.run(cmd, capture_output=True, text=True)
    print(p.stdout.strip() or p.stderr.strip())
    return p.returncode


D = a.out_dir
write(f'{D}/control_copies1.tsv', withrev + one)
if select(f'{D}/control_copies1.tsv', a.n, f'{D}/spiked_test.tsv'):
    sys.exit('the test draw failed')
test = list(csv.DictReader(open(f'{D}/spiked_test.tsv'), delimiter='\t'))


def far(r):
    for t in test:
        if t['contig'] == r['contig'] and not (int(r['start']) > int(t['end']) + a.min_gap
                                               or int(r['end']) + a.min_gap < int(t['start'])):
            return False
    return True


guard_pool = [r for r in many if far(r)]
write(f'{D}/control_copies2plus.tsv', withrev + guard_pool)
guard = []
if guard_pool:
    n_guard = min(a.n_guard, len(guard_pool))
    if select(f'{D}/control_copies2plus.tsv', n_guard, f'{D}/spiked_guard.tsv') == 0:
        guard = list(csv.DictReader(open(f'{D}/spiked_guard.tsv'), delimiter='\t'))
if not guard:
    write(f'{D}/spiked_guard.tsv', [])
    print('note: no guard control could be drawn; R9 criterion 7 is not evaluable for this sample')

write(f'{D}/spiked.tsv', test + guard)
json.dump({'test': [r['inverton'] for r in test], 'guard': [r['inverton'] for r in guard],
           'segment_copies': {r['inverton']: copies[r['inverton']] for r in test + guard},
           'seed': a.seed, 'min_forward': a.min_forward},
          open(f'{D}/draw.json', 'w'), indent=1)
print(json.dumps({'test_drawn': len(test), 'guard_drawn': len(guard),
                  'guard_pool': len(guard_pool)}))
