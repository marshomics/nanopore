#!/usr/bin/env python3
"""Comparison of the MIJAMP replicas (mijamp_replicas.sh): per arm the stage's events (samples skipped, processed,
warned) and how the stage ended; per sample the sha256 of data.bed and genome.fasta in each arm that processed it and
in the run's own MIJAMP folder (read only). Arms: a, b, c and, when set up (mijamp_arm_d.sh), d.
usage: mijamp_compare.py <r1 folder> <run folder>      (prints the table, then the summary lines; exit 0)"""
import hashlib
import os
import re
import sys


def sha(p):
    if not os.path.isfile(p) or os.path.islink(p):
        return '-'
    h = hashlib.sha256()
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()[:16]


def events(path):
    ev = {'skip': [], 'done': [], 'warn': [], 'end': ''}
    for line in open(path, errors='replace'):
        if ' s21_mijamp ' not in line:
            continue
        m = re.match(r'\S+ \[(\w+)\] s21_mijamp (.*)$', line.rstrip('\n'))
        if not m:
            continue
        lvl, msg = m.groups()
        s = msg.split(':')[0].split(' ')[0]
        if lvl == 'SKIP':
            ev['skip'].append(s)
        elif lvl == 'OK' and 'MIJAMP preprocessing done' in msg:
            ev['done'].append(s)
        elif lvl == 'WARN':
            ev['warn'].append(msg[:120])
        elif lvl in ('DONE', 'FAIL'):
            ev['end'] = f'[{lvl}] {msg}'
    return ev


def main():
    r1, run = sys.argv[1], sys.argv[2]
    samples = [l.rstrip('\r\n').split('\t')[1] for l in open(os.path.join(r1, 'samplesheet.tsv')).readlines()[1:] if l.strip()]
    arms = [x for x in 'abcd' if os.path.isfile(os.path.join(r1, x, 'pipeline.log'))]
    ev = {x: events(os.path.join(r1, x, 'pipeline.log')) for x in arms}
    print('sample\t' + '\t'.join(f'{x}_status\t{x}_data.bed\t{x}_genome' for x in arms) + '\trun_data.bed\trun_genome')
    same, diff_run, n_cmp = [], [], 0
    for s in samples:
        row = [s]
        hs = {}
        for x in arms:
            st = 'done' if s in ev[x]['done'] else 'skip' if s in ev[x]['skip'] else 'warn' if any(w.startswith(s + ':') for w in ev[x]['warn']) else '-'
            d = sha(os.path.join(r1, x, 'mijamp', s, 'data.bed')) if st == 'done' else '-'
            g = sha(os.path.join(r1, x, 'mijamp', s, 'genome.fasta')) if st == 'done' else '-'
            if d != '-':
                hs[x] = (d, g)
            row += [st, d, g]
        rd, rg = sha(os.path.join(run, 'mijamp', s, 'data.bed')), sha(os.path.join(run, 'mijamp', s, 'genome.fasta'))
        row += [rd, rg]
        print('\t'.join(row))
        if len(hs) > 1:
            n_cmp += 1
            if len(set(hs.values())) == 1:
                same.append(s)
        if rd != '-' and hs:
            diff_run.append((s, all(v[0] == rd for v in hs.values())))
    for x in arms:
        e = ev[x]
        print(f'# arm {x}: {len(e["skip"])} skipped, {len(e["done"])} processed, warnings: {e["warn"]}; end: {e["end"]}')
        print(f'#   skipped: {" ".join(e["skip"])}')
        print(f'#   processed: {" ".join(e["done"])}')
    print(f'# data.bed and genome.fasta the same in all arms that processed the sample: {len(same)} of {n_cmp} samples processed in more than one arm')
    print(f'# data.bed the same as the run\'s own: {sum(1 for _, ok in diff_run if ok)} of {len(diff_run)} ({" ".join(s for s, ok in diff_run if not ok) or "no difference"})')


if __name__ == '__main__':
    main()
