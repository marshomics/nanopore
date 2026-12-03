'''K5: the evidence behind autocycler_min_assemblies G0032_i2 3, G0065_i2 3, G0361_i1 5 (Autocycler 0.8.1 on copies).'''
import re, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import fail, load

res = load('consensus.json')
v = res['values']
pre = v['precheck'] + v['precheck2'] + v['elementcheck']

def contigs(run):
    return [(int(m.group(1)), 'circular=true' in l) for l in pre if l.startswith(f'PRECONTIG {run} ')
            for m in [re.search(r'length=(\d+)', l)]]

def yaml(run):
    return dict(re.match(rf'PREYAML {run} consensus_assembly_(\w+): (\S+)', l).groups() for l in pre if l.startswith(f'PREYAML {run} '))

# min 3: one fully resolved circular chromosome each
if contigs('G0032_i2_m3') != [(2050018, True)] or yaml('G0032_i2_m3') != {'bases': '2050018', 'unitigs': '1', 'fully_resolved': 'true'}:
    fail(f'G0032_i2 at 3: {contigs("G0032_i2_m3")} {yaml("G0032_i2_m3")}')
if contigs('G0065_i2_m3') != [(2119217, True), (4082, True)] or yaml('G0065_i2_m3')['fully_resolved'] != 'true':
    fail(f'G0065_i2 at 3: {contigs("G0065_i2_m3")} {yaml("G0065_i2_m3")}')
# the element tests: integrated element, empty site and circle junctions, with the synthetic control reads
span = {}
for l in v['elementcheck']:
    m = re.match(r'SPAN (\S+) (\S+) \S+ reads=(\d+)$', l)
    if m:
        span.setdefault(m.group(1), {})[m.group(2)] = int(m.group(3))
element = {}
for l in v['elementcheck']:
    m = re.match(r'ELEMENT (\S+) INT (\d+) bp, circle (\d+) bp, locus (\d+)-(\d+) \((\d+) bp\), core (\d+) bp .*EMPTY (\d+) bp$', l)
    if m:
        element[m.group(1)] = [int(x) for x in m.groups()[1:]]
facts = []
for s, chrom in (('G0032_i2', 2050018), ('G0065_i2', 2119217)):
    r, c = span.get(s, {}), span.get(f'{s}_control', {})
    if element.get(s, [0])[0] != chrom:
        fail(f'{s}: element test on {element.get(s)}')
    if not (r.get('int_left', 0) >= 10 and r.get('int_right', 0) >= 10 and r.get('empty_site', 99) < min(r['int_left'], r['int_right'])):
        fail(f'{s} reads: {r}')
    if [c.get(k) for k in ('int_left', 'int_right', 'empty_site', 'circle', 'background_int_100k', 'background_empty_100k')] != [25, 25, 25, 25, 0, 0]:
        fail(f'{s} control reads: {c}')
    facts.append(f"{s}: {r['int_left']} and {r['int_right']} reads across the junctions, {r['empty_site']} across the empty site, "
                 f"{r['circle']} across the circle junction")
syn = load('test_elementcheck.log')
if not syn.rstrip().endswith('ALL PASS') or syn.count(': PASS') != 18 or 'FAIL' in syn:
    fail('synthetic test of the element script')
# more assemblies resolve worse
k6 = {tuple(m.groups()[:2]): m.group(3) for l in res['readme_scratch']['lines'] for m in [re.match(r'K6 (\S+) (\d+) rc=0 :: (.*)$', l)] if m}
for n in ('4', '5', '6', '7'):
    if 'consensus_assembly_unitigs: 19 ' not in k6.get(('G0032_i2', n), '') + ' ':
        fail(f'G0032_i2 at {n}: {k6.get(("G0032_i2", n))}')
m7 = contigs('G0032_i2_m7')
if len(m7) != 19 or m7.count((15070, True)) != 2 or not any(l.startswith('SELF G0032_i2_m7 19(15070)') and ' 2(15070) ' in l and 'id=1.0000' in l
                                                         and int(l.rsplit('len=', 1)[1]) >= 12000 for l in v['precheck2_self_5kb']):
    fail(f'G0032_i2 at 7: {m7}')
m4 = contigs('G0065_i2_m4')
if m4 != [(2062095, True), (57120, True), (4082, True)] or abs(element['G0065_i2'][-1] - 2062095) > 10:
    fail(f'G0065_i2 at 4: {m4}, empty chromosome {element["G0065_i2"][-1]}')
# G0361_i1 against its one complete assembly contig
ref = {}
for l in v['precheck2']:
    m = re.match(r'REF G0361_i1_m(\d) covered=(\d+) of 2066946 \(([\d.]+)%\) aligned=(\d+) \(([\d.]+)x of covered\)', l)
    if m:
        ref[m.group(1)] = (int(m.group(2)) / 2066946, int(m.group(4)) / int(m.group(2)))
if not (ref['5'][0] >= 0.94 and ref['5'][1] <= 1.01 and ref['4'][1] >= 1.2 and ref['6'][0] <= 0.80):
    fail(f'G0361_i1: {ref}')
print('; '.join(facts) + '; synthetic controls 25 of 25 at every junction and 0 elsewhere, synthetic genome test 18 of 18; '
      f'G0032_i2 at 4 to 7: 19 contigs, two copies of the 15 kb circle at 7; G0065_i2 at 4: chromosome {m4[0][0]} bp = without the '
      f'element; G0361_i1 covered {ref["5"][0]:.1%} once at 5, {ref["4"][1]:.2f}x at 4, {ref["6"][0]:.1%} at 6')
print('K5 values supported')
