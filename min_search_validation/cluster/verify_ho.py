"""Checks of the held-out s11b_consensus_check test (ho/run): nothing searched or replaced, the autocycler folders
unchanged, CheckM2 of each consensus equal to the value in its own run's s17 report.
usage: verify_ho.py <run> <evidence dir>"""
import hashlib, sys
from pathlib import Path
run, E = Path(sys.argv[1]), Path(sys.argv[2])
res = []


def ok(name, cond, detail=''):
    res.append(bool(cond))
    print(('PASS ' if cond else 'FAIL ') + name + ('' if cond else '  ' + str(detail)[:600]))


def tree_sha(d):
    h = hashlib.sha256()
    for p in sorted(Path(d).rglob('*')):
        if p.is_file() and not p.is_symlink():
            h.update(str(p.relative_to(d)).encode() + b'\0' + p.read_bytes())
    return h.hexdigest()


def tsv(p):
    lines = Path(p).read_text().splitlines()
    hdr = lines[0].split('\t')
    return [dict(zip(hdr, l.split('\t'))) for l in lines[1:] if l.strip()]


snap = [l.split('\t') for l in (E / 'snap_before.tsv').read_text().splitlines() if l.strip()]
summ = {r['sample']: r for r in tsv(run / 'min_search' / 'summary.tsv')}
ok('summary.tsv has the 16 samples', set(summ) == {s for s, _, _ in snap} and len(summ) == 16)
ok('no sample searched or replaced', all(r['searched'] == 'no' and not r['installed'] for r in summ.values()),
   [(s, r['searched'], r['installed']) for s, r in summ.items() if r['searched'] != 'no' or r['installed']])
ok('the autocycler folders are unchanged', all(tree_sha(run / 'autocycler' / s) == h for s, h, _ in snap))
mism, n = [], 0
for s, _, src in snap:
    rep = Path(src).parents[1] / 'checkm2' / 'output' / 'quality_report.tsv'
    q = {r['Name']: (round(float(r['Completeness']), 2), round(float(r['Contamination']), 2)) for r in tsv(rep)}
    r = summ[s]
    got = (round(float(r['default_completeness']), 2), round(float(r['default_contamination']), 2))
    n += 1
    if q.get(s) != got:
        mism.append((s, got, q.get(s)))
ok('CheckM2 of the %d consensus genomes equals each run\'s own s17 value' % n, n == 16 and not mism, mism)
print('TOTAL %d/%d' % (sum(res), len(res)))
