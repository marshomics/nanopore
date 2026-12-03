"""Checks of the s11b_consensus_check test run (ms/run) against the files it started from.
usage: verify_ms.py <run> <evidence dir> <expected installs, sample:min,...>   (prints PASS/FAIL lines and a total)"""
import hashlib, json, sys
from pathlib import Path
run, E, exp = Path(sys.argv[1]), Path(sys.argv[2]), dict(x.split(':') for x in sys.argv[3].split(','))
R = Path('/ebio/abt3_scratch/<user>/output/20250430_1510')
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


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def tsv(p):
    lines = Path(p).read_text().splitlines()
    hdr = lines[0].split('\t')
    return [dict(zip(hdr, l.split('\t'))) for l in lines[1:] if l.strip()]


before = dict(l.split('\t')[:2] for l in (E / 'snap_before.tsv').read_text().splitlines() if l.strip())
D = run / 'min_search'
summ = {r['sample']: r for r in tsv(D / 'summary.tsv')}
ok('summary.tsv has every sample', set(summ) == set(before), sorted(set(before) ^ set(summ)))
inst = {s: r['chosen_min_assemblies'] for s, r in summ.items() if r['installed'] == 'yes'}
ok('installed exactly the expected minima %s' % exp, inst == exp, inst)
same = [s for s in before if s not in exp and tree_sha(run / 'autocycler' / s) == before[s]]
ok('the %d other samples are unchanged (sha256 of their autocycler folders)' % (len(before) - len(exp)),
   len(same) == len(before) - len(exp), sorted(set(before) - set(exp) - set(same)))
for s, m in exp.items():
    ac, sd = run / 'autocycler' / s, D / s
    mj = json.loads((sd / ('m%s' % m) / 'metrics.json').read_text())
    ok('%s: consensus is the m%s candidate (sha256) and the stamp and chosen files say %s' % (s, m, m),
       sha(ac / 'consensus_assembly.fasta') == mj['sha256'] and (ac / 'clustering' / 'pipeline_min_assemblies.txt').read_text().strip() == m
       and (sd / 'chosen_min_assemblies.txt').read_text().strip() == m)
    dflt_ok = all(sha(sd / 'default' / f) == sha(R / 'autocycler' / s / f) for f in
                  ('consensus_assembly.fasta', 'consensus_assembly.gfa', 'consensus_assembly.yaml'))
    cl = sd / 'default' / 'clustering'
    ok('%s: default/ holds Autocycler\'s own consensus and clustering (as in the December run)' % s,
       dflt_ok and tree_sha(cl) == tree_sha(R / 'autocycler' / s / 'clustering'))
    others = [p for p in sd.glob('m*/clustering')]
    ok('%s: no candidate clustering left besides the installed one' % s, not others, others[:3])
dec = {}
for r in tsv(R / 'checkm2' / 'output' / 'quality_report.tsv'):
    dec[r['Name']] = (round(float(r['Completeness']), 2), round(float(r['Contamination']), 2))
mism = [(s, r['default_completeness'], r['default_contamination'], dec.get(s)) for s, r in summ.items()
        if r['default_completeness'] and (round(float(r['default_completeness']), 2), round(float(r['default_contamination']), 2)) != dec.get(s)]
n_ck = sum(1 for r in summ.values() if r['default_completeness'])
ok('CheckM2 of the %d default consensus genomes equals the December values' % n_ck, n_ck == len(summ) and not mism, mism)
print('TOTAL %d/%d' % (sum(res), len(res)))
