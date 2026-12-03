'''K6: the README procedure in the test run (G0032_i2, G0065_i2, G0361_i1 and the control G0349_i1): s09 to s12.'''
import re, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import fail, load

res = load('consensus.json')
steps, proc, cons = res['steps'], res['procedure'], res['consensus']
if 'STEP proc move rc=0' not in steps or not any(re.fullmatch(r'STEP proc submit rc=0 jobs=17', l) for l in steps):
    fail(f'procedure steps: {[l for l in steps if l.startswith("STEP proc")]}')
moved = proc['moved_top']
for s in ('G0032_i2', 'G0065_i2', 'G0361_i1'):
    for p in (f'autocycler/{s}/clustering', f'autocycler/{s}/consensus_assembly', f'consensus/{s}.fasta', f'mapping/{s}/',
              f'meta_flye/{s}/', f'bins/{s}/', f'bakta/{s}/', f'minor/{s}/', f'phava/{s}/', f'mijamp/{s}/'):
        if not any(m.startswith(p) for m in moved):
            fail(f'{p} not moved aside')
RUN_WIDE = ('gtdbtk', 'checkm2', 'sv', 'snv')   # moved whole; they hold the control's results too
if not all(any(m.startswith(d + '/') for m in moved) for d in RUN_WIDE):
    fail(f'run-wide folders not moved aside: {sorted({m.split("/")[0] for m in moved})}')
if any('G0349_i1' in m and m.split('/')[0] not in RUN_WIDE for m in moved):
    fail(f'files of the control moved: {[m for m in moved if "G0349_i1" in m and m.split("/")[0] not in RUN_WIDE][:5]}')
s09 = proc['stages']['s09_cluster']['lines']
want09 = ['[SKIP] s09_cluster G0349_i1 (clustering/ exists)', '[OK] s09_cluster G0032_i2 clustered with --min_assemblies 3',
          '[OK] s09_cluster G0065_i2 clustered with --min_assemblies 3', '[OK] s09_cluster G0361_i1 clustered with --min_assemblies 5',
          '[DONE] s09_cluster stage finished successfully']
if [l for l in s09 if not l.startswith('[START]')] != want09:
    fail(f's09: {s09}')
for st in ('s10_trim_resolve', 's11_combine', 's12_collect'):
    x = proc['stages'][st]
    if len(x['done']) != 1 or x['fail'] or x['warn']:
        fail(f'{st}: {x["done"]} {x["fail"]} {x["warn"]}')
want = {'G0032_i2': [2050018], 'G0065_i2': [2119217, 4082], 'G0361_i1': None}
for s, n in (('G0032_i2', '3'), ('G0065_i2', '3'), ('G0361_i1', '5')):
    c = cons[s]
    lens = [l for _, l in c['contigs']]
    if c['stamp'] != n or not c['same_as_autocycler'] or not c['same_as_scratch_copy'] or c['self_overlaps_5kb']:
        fail(f'{s}: stamp {c["stamp"]}, copies {c["same_as_autocycler"]} {c["same_as_scratch_copy"]}, overlaps {c["self_overlaps_5kb"]}')
    if want[s] is not None and (lens != want[s] or not all('circular=true' in h for h, _ in c['contigs'])
                                or c['yaml'].get('consensus_assembly_fully_resolved') != 'true'):
        fail(f'{s}: {c["contigs"]} {c["yaml"]}')
g361 = cons['G0361_i1']
big = sorted((l for _, l in g361['contigs'] if l >= 1000), reverse=True)
small = [l for _, l in g361['contigs'] if l < 1000]
if (g361['bases'] != 1953623 or big != [1585265, 366419] or len(small) != 13 or max(small) >= 600
        or g361['yaml'] != {'consensus_assembly_bases': '1953623', 'consensus_assembly_unitigs': '15', 'consensus_assembly_fully_resolved': 'false'}):
    fail(f'G0361_i1: {g361["bases"]} bp, {big}, {len(small)} short, {g361["yaml"]}')
nd = cons['G0361_i1']['vs_nextdenovo_03']
if nd['covered'] / nd['reference'] < 0.94 or nd['aligned'] / nd['covered'] > 1.01:
    fail(f'G0361_i1 against nextdenovo_03: {nd}')
v = cons['G0032_i2']['vs_G0349_i1']
if v['covered'] / v['chromosome'] < 0.95:
    fail(f'G0032_i2 against G0349_i1: {v}')
for s in ('G0032_i2', 'G0065_i2'):   # the element once: every hit of its circle in one locus about one circle long
    e = cons[s]['element_hits']
    hits = e['hits']
    tgt = {h[3] for h in hits}
    span = max(int(h[5]) for h in hits) - min(int(h[4]) for h in hits)
    iv = sorted((int(h[0]), int(h[1])) for h in hits)   # circle bases covered by the hits
    cov, s0, e0 = 0, None, None
    for a, b in iv:
        if s0 is None or a > e0:
            cov += (e0 - s0) if s0 is not None else 0; s0, e0 = a, b
        else:
            e0 = max(e0, b)
    cov += e0 - s0
    if len(tgt) != 1 or span > e['circle'] + 2000 or cov < 0.99 * e['circle']:
        fail(f'{s} element: {len(tgt)} contigs, locus {span} bp for a {e["circle"]} bp circle, {cov} bp of it aligned')
s12 = proc['stages']['s12_collect']['lines']
if any('[WARN]' in l for l in s12) or [l for l in s12 if l.startswith('[SKIP]')] != ['[SKIP] s12_collect G0349_i1 (already collected)']:
    fail(f's12: {s12}')
ctl = cons['control_unchanged']
if ctl['changed'] or ctl['files'] < 50 or cons['G0349_i1']['stamp'] is not None:
    fail(f'control: {ctl}')
bind = res['bind']
if not all(bind[f'proc {st}'] for st in ('s09_cluster', 's10_trim_resolve', 's11_combine', 's12_collect')):
    fail(f'scripts that ran differ from the candidate\'s: {bind}')
print(f'README move block moved the three samples\' per-sample files and the run-wide gtdbtk, checkm2, sv and snv folders (with '
      f'every sample\'s results there, the control\'s too), and none of the control\'s per-sample folders; s09 clustered the three with '
      f'3, 3 and 5 and recorded it; consensus G0032_i2 2,050,018 bp (1 circular contig), G0065_i2 2,119,217 + 4,082 bp (circular), '
      f'G0361_i1 1,953,623 bp in 15 contigs, not fully resolved (1,585,265 + 366,419 bp and 13 under 600 bp), covering '
      f'{nd["covered"] / nd["reference"]:.1%} of nextdenovo_03 once; each the same bytes as on the '
      f'scratch copy, no contigs sharing 5 kb, the element once in G0032_i2 and G0065_i2; '
      f'{v["covered"] / v["chromosome"]:.1%} of G0032_i2\'s chromosome aligns to G0349_i1; no s12 WARN; {ctl["files"]} control files unchanged')
print('K6 re-clustering gives the K5 consensus genomes')
