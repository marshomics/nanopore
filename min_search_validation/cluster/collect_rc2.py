"""Results of rc2, the README procedure (pushed tree c2b8919) for G0317_i1, Helper_aerob and LL_i39 with
autocycler_min_assemblies 3, in a test copy of the December run. Prints one block per sample and PASS/FAIL lines.
usage: collect_rc2.py"""
import csv, glob, hashlib, re
from pathlib import Path
W = Path('/ebio/abt3_scratch/jmarsh/software/science/recluster')
run = W / 'rc2' / 'run'
EXP = {'LL_i39': (1917671, 99.77, 0.32), 'G0317_i1': (2018135, 99.82, 0.41), 'Helper_aerob': (5352609, 100.0, 0.74)}
res = []


def ok(name, cond, detail=''):
    res.append(bool(cond))
    print(('PASS ' if cond else 'FAIL ') + name + ('' if cond else '  ' + str(detail)[:500]))


def fasta(p):
    L, n = [], None
    for line in open(p):
        if line.startswith('>'):
            L.append(0)
        else:
            L[-1] += len(line.strip())
    return L


log = (run / 'pipeline.log').read_text().splitlines()
done = {m.group(1): m.group(2) for l in log for m in [re.search(r'\[DONE\] (\S+) stage (.*)$', l)] if m}
q = {r['Name']: r for r in csv.DictReader(open(run / 'checkm2' / 'output' / 'quality_report.tsv'), delimiter='\t')}
gt = {}
for f in glob.glob(str(run / 'gtdbtk' / 'output' / 'gtdbtk.*.summary.tsv')):
    for r in csv.DictReader(open(f), delimiter='\t'):
        gt[r['user_genome']] = r['classification']
plan = {r['genome_id'] if 'genome_id' in r else r.get('genome', ''): r for r in
        csv.DictReader(open(run / 'bakta' / 'annotation_plan.tsv'), delimiter='\t')} if (run / 'bakta' / 'annotation_plan.tsv').exists() else {}
for s, (bp, c, x) in EXP.items():
    L = fasta(run / 'consensus' / f'{s}.fasta')
    stamp = (run / 'autocycler' / s / 'clustering' / 'pipeline_min_assemblies.txt').read_text().strip()
    cds = 0
    for g in list((run / 'bakta' / s).glob(f'{s}.gff3')) + list((run / 'bakta' / s).glob(f'{s}.gff')):
        cds = sum(1 for l in open(g) if '\tCDS\t' in l)
    bins = sorted(p.name for p in (run / 'bins' / s).glob(f'{s}_bin.*.fa'))
    warns = [l for l in log if '[WARN]' in l and f' {s}' in l]
    print(f'== {s}: consensus {sum(L)} bp in {len(L)} contigs (longest {max(L)}), stamp {stamp}, CheckM2 '
          f'{q[s]["Completeness"]}/{q[s]["Contamination"]}, GTDB-Tk {gt.get(s, "")}, CDS {cds}, bins {bins}')
    for b in bins:
        print(f'   {b[:-3]}: CheckM2 {q.get(b[:-3], {}).get("Completeness")}/{q.get(b[:-3], {}).get("Contamination")} {gt.get(b[:-3], "")}')
    for w in warns:
        print('   WARN', w.split('[WARN] ', 1)[1][:240])
    mij = sorted(p.name for p in (run / 'mijamp' / s).iterdir()) if (run / 'mijamp' / s).exists() else []
    ok(f'{s}: consensus {bp} bp, stamp 3, CheckM2 {c}/{x}', sum(L) == bp and stamp == '3'
       and abs(float(q[s]['Completeness']) - c) < 0.006 and abs(float(q[s]['Contamination']) - x) < 0.006)
    ok(f'{s}: no s12 size WARN', not any('s12_collect' in w for w in warns), warns)
    ok(f'{s}: annotated ({cds} CDS) and MIJAMP output present', cds > 1000 and mij, (cds, mij))
ok('every stage s09-s21 finished', all(k in done for k in ('s09_cluster', 's10_trim_resolve', 's11_combine', 's12_collect',
   's13_map_reads', 's14_meta_assemble', 's15_bin', 's16_classify', 's17_checkm2', 's18_annotate', 's18b_sv', 's18c_snv',
   's18d_minor', 's18e_phava', 's19_aggregate', 's20_report', 's21_mijamp')), sorted(done))
print('stages not "finished successfully":', {k: v for k, v in done.items() if v != 'finished successfully'})
print('TOTAL %d/%d' % (sum(res), len(res)))
