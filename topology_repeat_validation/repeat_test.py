#!/usr/bin/env python3
"""Repeat masks of the candidate and HEAD code on synthetic circular sequences (no repeats; repeats
spanning the origin) and on real genomes; the candidate is run through snv_tools.repeat_map,
minor_variants.repeat_intervals and sv_genotype.RepeatMap.
usage: repeat_test.py <candidate tree> <HEAD tree> <out.json> <fasta>..."""
import hashlib, importlib.util, json, random, sys
from pathlib import Path

CAND, HEAD, OUT = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
FASTAS = [Path(p) for p in sys.argv[4:]]


def blob(p):
    d = Path(p).read_bytes()
    return hashlib.sha1(b'blob %d\0' % len(d) + d).hexdigest()


def module(tag, root, name):
    spec = importlib.util.spec_from_file_location(f'{tag}_{name}', root / f'{name}.py')
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


c_snv, c_min, c_sv = (module('cand', CAND, n) for n in ('snv_tools', 'minor_variants', 'sv_genotype'))
h_snv = module('head', HEAD, 'snv_tools')


def masks(name, seq, hdr):
    """hdr: full header (name and description). head_as_cand_topo: the HEAD repeat search run with the
    topology the candidate reads from hdr."""
    desc = hdr.partition(' ')[2]
    topo = c_snv.is_circular(hdr)
    forced = f"{name} circular={'true' if topo else 'false'}"
    return {
        'cand_snv': [list(x) for x in c_snv.repeat_map([(name, seq, hdr)])[name]],
        'cand_minor': [list(x) for x in c_min.repeat_intervals([(name, seq, hdr)])[name]],
        'cand_sv': [list(x) for x in c_sv.RepeatMap([c_sv.Contig(name, desc, seq)]).ivs[name]],
        'head_snv': [list(x) for x in h_snv.repeat_map([(name, seq, hdr)])[name]],
        'head_as_cand_topo': [list(x) for x in h_snv.repeat_map([(name, seq, forced)])[name]],
        'topo_cand': topo,
        'topo_head': h_snv.is_circular(hdr, len(seq)),
    }


rng = random.Random(20261202)
def rand(n):
    return ''.join(rng.choice('ACGT') for _ in range(n))


out = {'code': {f'{t}/{m}.py': blob(r / f'{m}.py') for t, r in (('cand', CAND), ('head', HEAD))
                for m in ('snv_tools', 'minor_variants', 'sv_genotype')},
       'no_repeat': [], 'origin_repeat': [], 'real': []}
# G2: circular sequences without repeats
for i in range(6):
    seq = rand(50_000)
    hdr = f's{i} length={len(seq)} circular=true topology=circular'
    out['no_repeat'].append({'name': f's{i}', 'length': len(seq), **masks(f's{i}', seq, hdr)})
# G3: circular sequences with two copies of a repeat, one spanning the origin:
# seq = R[k:] + X + R + Y + R[:k]; copy B = [n-k, n) + [0, len(R)-k), copy A in the middle.
# Control: the same sequence rotated by 10 kb (a multiple of the 500 bp window step), copy B internal.
ROT = 10_000
CASES = [(3000, 1500), (800, 250), (1200, 900), (600, 300),          # first run
         (6000, 1000), (6000, 3000), (6000, 5000), (8000, 2500)]     # added with the G3 amendment
out['origin_repeat_rotation'] = ROT
for j, (rl, k) in enumerate(CASES):
    r = rand(rl)
    x, y = rand(20_000), rand(25_000)
    seq = r[k:] + x + r + y + r[:k]
    n = len(seq)
    a0 = (rl - k) + len(x)
    hdr = f'o{j} length={n} circular=true topology=circular'
    rot = seq[ROT:] + seq[:ROT]
    rhdr = f'r{j} length={n} circular=true topology=circular'
    out['origin_repeat'].append({'name': f'o{j}', 'length': n, 'repeat': rl, 'end_part': k,
                                 'copy_a': [a0, a0 + rl], 'copy_b': [[n - k, n], [0, rl - k]],
                                 **masks(f'o{j}', seq, hdr),
                                 'rotated': {'name': f'r{j}', 'copy_a': [a0 - ROT, a0 + rl - ROT],
                                             'copy_b': [n - k - ROT, n - k - ROT + rl], **masks(f'r{j}', rot, rhdr)}})
# Resolution of the repeat search away from any contig end: two internal copies of a repeat of
# length L at a random offset of the window grid, linear sequence
out['size_curve'] = []
for rl in (400, 600, 800, 1000, 1200, 1500, 2000, 3000):
    for rep in range(4):
        r = rand(rl)
        off = rng.randrange(500)
        x, y, z = rand(15_000 + off), rand(15_000), rand(10_000)
        seq = x + r + y + r + z
        a0, b0 = len(x), len(x) + rl + len(y)
        hdr = f'c{rl}_{rep} length={len(seq)} circular=false'
        out['size_curve'].append({'name': f'c{rl}_{rep}', 'length': len(seq), 'repeat': rl, 'offset': off,
                                  'copy_a': [a0, a0 + rl], 'copy_b': [b0, b0 + rl], **masks(f'c{rl}_{rep}', seq, hdr)})
# G4/G5: real genomes, read with snv_tools' own reader
for fa in FASTAS:
    for name, seq, hdr in c_snv.read_fasta(str(fa)):
        seq = seq.upper()
        out['real'].append({'file': fa.name, 'file_blob': blob(fa), 'name': name, 'header': hdr,
                            'length': len(seq), **masks(name, seq, hdr)})
json.dump(out, open(OUT, 'w'))
print(f"no_repeat {len(out['no_repeat'])}, origin_repeat {len(out['origin_repeat'])}, size_curve {len(out['size_curve'])}, real contigs {len(out['real'])}")
