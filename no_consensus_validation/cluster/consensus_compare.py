#!/usr/bin/env python3
"""Comparison of the consensus-path arms (consensus_path.sh): per arm the exit codes of s13, s14 and s15, the stage
events, and the sha256 of what they wrote for G0354_i4 (flagstat, unmapped reads, the reads s14 assembled, Flye's
parameters and command line, assembly, bins), and the same for the run's own mapping (read only).
usage: consensus_compare.py <r2 folder> <run folder> [arm ...]     (prints a table; exit 0)"""
import hashlib
import os
import re
import sys

S = 'G0354_i4'


def sha(p):
    if not os.path.isfile(p):
        return '-'
    h = hashlib.sha256()
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()[:16]


def flye_cmd(p):
    if not os.path.isfile(p):
        return '-'
    for line in open(p, errors='replace'):
        m = re.search(r'[Cc]md: (.*)$', line)
        if m:
            return re.sub(r'/\S*/r2/[a-z_]+/', '<ARM>/', m.group(1).strip())
    return '-'


def contigs(p):
    if not os.path.isfile(p):
        return '-'
    n = bp = 0
    for line in open(p):
        if line.startswith('>'):
            n += 1
        else:
            bp += len(line.strip())
    return f'{n}/{bp}'


def main():
    r2, run = sys.argv[1], sys.argv[2]
    arms = sys.argv[3:] or ['new', 'old']
    rows = []
    for arm in arms:
        X = os.path.join(r2, arm)
        job = open(os.path.join(r2, f'{arm}.job.log')).read() if os.path.isfile(os.path.join(r2, f'{arm}.job.log')) else ''
        rcs = ' '.join(f'{s}={m}' for s, m in re.findall(r'^(s1[345]_\w+) rc=(\d+)', job, re.M))
        ev = [l.rstrip('\n') for l in open(os.path.join(X, 'pipeline.log'))] if os.path.isfile(os.path.join(X, 'pipeline.log')) else []
        ev = [re.sub(r'^\S+ ', '', l) for l in ev if S in l]
        reads_txt = open(os.path.join(X, 'meta_flye', S, 'reads.txt')).read().strip() if os.path.isfile(os.path.join(X, 'meta_flye', S, 'reads.txt')) else '-'
        bins = sorted(f for f in os.listdir(os.path.join(X, 'bins', S)) if f.endswith('.fa')) if os.path.isdir(os.path.join(X, 'bins', S)) else []
        rows.append((arm, {
            'exit codes': rcs,
            'flagstat': sha(os.path.join(X, 'mapping', S, 'flagstat.txt')),
            'unmapped.fastq': sha(os.path.join(X, 'mapping', S, 'unmapped.fastq')),
            'reads.txt': reads_txt.replace(X, '<ARM>'),
            'flye params.json': sha(os.path.join(X, 'meta_flye', S, 'params.json')),
            'flye command': flye_cmd(os.path.join(X, 'meta_flye', S, 'flye.log')),
            'assembly contigs/bp': contigs(os.path.join(X, 'meta_flye', S, 'assembly.fasta')),
            'assembly.fasta': sha(os.path.join(X, 'meta_flye', S, 'assembly.fasta')),
            'bins': ' '.join(f'{b}:{contigs(os.path.join(X, "bins", S, b))}:{sha(os.path.join(X, "bins", S, b))}' for b in bins),
            'events': ' | '.join(ev),
        }))
    rows.append(('run (read only)', {
        'flagstat': sha(os.path.join(run, 'mapping', S, 'flagstat.txt')),
        'unmapped.fastq': sha(os.path.join(run, 'mapping', S, 'unmapped.fastq')),
        'assembly contigs/bp': contigs(os.path.join(run, 'meta_flye', S, 'assembly.fasta')),
        'assembly.fasta': sha(os.path.join(run, 'meta_flye', S, 'assembly.fasta')),
    }))
    for arm, d in rows:
        for k, v in d.items():
            print(f'{arm}\t{k}\t{v}')


if __name__ == '__main__':
    main()
