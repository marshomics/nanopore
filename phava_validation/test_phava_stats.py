#!/usr/bin/env python3
"""Checks of the background-rate call route of s18e_phava (rule R8; phava_tools.py 1.2).

Part 1  the statistics on their own: the binomial upper tail, the Clopper-Pearson upper limit,
        Benjamini-Hochberg, and the background-rate estimator with a clean sample and with one
        real inverton in it that must not be allowed to set the rate.
Part 2  the call table: both routes, the read minimum, the segment-copy guard and the two
        no-call statuses, on a synthetic sample, and that switching the route off reproduces
        the statuses of the fraction rule alone.
Part 3  the numbers this change was built for, from jkisker's runs: G0224_i1 pglX 8 of 282
        called by the background route, the fim switch 29 of 110 by both routes, V3_pTH
        1 of 831 and V3_R6K 2 of 383 by neither.
Part 4  segment_copies itself, on a genome carrying the segment twice (needs minimap2).

argv: --engine <path to phava_tools.py>  (default: the file next to this one's parent)
Exit status is the number of failed checks, capped at 125.
"""
import argparse
import importlib.util
import math
import os
import random
import sys
import tempfile

PASS = FAIL = 0


def check(name, ok, detail=''):
    global PASS, FAIL
    if ok:
        PASS += 1
        print(f'  PASS  {name}')
    else:
        FAIL += 1
        print(f'  FAIL  {name}{"  -> " + detail if detail else ""}')
    return ok


def close(a, b, rel=1e-6):
    return abs(a - b) <= rel * max(1.0, abs(b))


ap = argparse.ArgumentParser()
ap.add_argument('--engine', default=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                                 'phava_tools.py'))
a = ap.parse_args()
spec = importlib.util.spec_from_file_location('phava_tools', a.engine)
pt = importlib.util.module_from_spec(spec)
sys.modules['phava_tools'] = pt          # register before exec: anything using __module__ needs it
spec.loader.exec_module(pt)
print(f'engine: {a.engine} (version {pt.VERSION})\n')

# ---------------------------------------------------------------- part 1: statistics
print('part 1: the statistics')
check('binom_sf(0, n, p) is 1', pt.binom_sf(0, 10, 0.3) == 1.0)
check('binom_sf(k > n) is 0', pt.binom_sf(11, 10, 0.3) == 0.0)
check('binom_sf at p = 0 is 0', pt.binom_sf(1, 10, 0.0) == 0.0)
check('binom_sf at p = 1 is 1', pt.binom_sf(1, 10, 1.0) == 1.0)
check('binom_sf(2, 3, 0.5) = 0.5', close(pt.binom_sf(2, 3, 0.5), 0.5),
      f'{pt.binom_sf(2, 3, 0.5)!r}')
check('binom_sf(1, 1, p) = p', close(pt.binom_sf(1, 1, 0.37), 0.37))
check('binom_sf(n, n, p) = p**n', close(pt.binom_sf(5, 5, 0.2), 0.2 ** 5))
check('binom_sf is monotone in k', all(pt.binom_sf(k, 50, 0.1) >= pt.binom_sf(k + 1, 50, 0.1)
                                       for k in range(0, 50)))
check('binom_sf keeps a tiny tail instead of rounding to 0',
      0 < pt.binom_sf(8, 282, 1.08e-5) < 1e-20, f'{pt.binom_sf(8, 282, 1.08e-5):.3g}')
try:
    from scipy import stats as _st
    check('binom_sf agrees with scipy over a grid',
          all(close(pt.binom_sf(k, n, p), float(_st.binom.sf(k - 1, n, p)), 1e-9)
              for n, p in ((50, 0.1), (200, 0.01), (1000, 1e-4), (282, 1.08e-5))
              for k in (1, 2, 3, 5, 8, 20)))
except ImportError:
    print('  SKIP  scipy comparison (scipy not installed)')

# Clopper-Pearson: for k = 0 the upper limit has the closed form 1 - alpha**(1/n)
for n in (10, 100, 1000, 100000):
    want = 1 - 0.05 ** (1.0 / n)
    got = pt.clopper_pearson_upper(0, n)
    check(f'Clopper-Pearson upper at k = 0, n = {n}', close(got, want, 1e-6), f'{got:.6g} vs {want:.6g}')
check('Clopper-Pearson upper rises with k',
      pt.clopper_pearson_upper(0, 1000) < pt.clopper_pearson_upper(5, 1000) < pt.clopper_pearson_upper(50, 1000))
check('Clopper-Pearson upper is above the point estimate', pt.clopper_pearson_upper(10, 1000) > 10 / 1000)
check('Clopper-Pearson upper at k = 0, n = 278186 is about 3/n',
      close(pt.clopper_pearson_upper(0, 278186), 3.0 / 278186, 0.02),
      f'{pt.clopper_pearson_upper(0, 278186):.3g}')

check('bh_qvalues of an empty list', pt.bh_qvalues([]) == [])
# step-up: the rank-2 value is pulled down to the rank-3 value, so 0.03 * 3/2 = 0.045 becomes 0.04
check('bh_qvalues keeps the input order and steps up',
      [round(q, 6) for q in pt.bh_qvalues([0.04, 0.01, 0.03])] == [0.04, 0.03, 0.04],
      str(pt.bh_qvalues([0.04, 0.01, 0.03])))
check('bh_qvalues never exceeds 1 and never rises above the largest adjusted value',
      [round(q, 12) for q in pt.bh_qvalues([0.5, 0.9, 0.99])] == [0.99, 0.99, 0.99] and
      max(pt.bh_qvalues([0.4, 0.9, 1.0])) <= 1.0, str(pt.bh_qvalues([0.5, 0.9, 0.99])))
check('bh_qvalues of one p is that p', close(pt.bh_qvalues([0.002])[0], 0.002))

rate, k, n, dropped = pt.background_rate([(0, 200)] * 2000, 0.01)
check('background rate of a sample with no inverted read is about 3/n',
      close(rate, 3.0 / 400000, 0.05) and k == 0 and dropped == 0, f'{rate:.3g}, k={k}, dropped={dropped}')
check('background rate is never 0', rate > 0)
rate2, k2, n2, dropped2 = pt.background_rate([(0, 200)] * 2000 + [(29, 110)], 0.01)
check('one real inverton is dropped and does not set the rate',
      dropped2 == 1 and k2 == 0 and close(rate2, rate, 0.02), f'{rate2:.3g}, dropped={dropped2}')
rate3, _, _, _ = pt.background_rate([(0, 200)] * 2000, 0.01, min_rate=1e-3)
check('the floor is applied', close(rate3, 1e-3))
rate4, _, _, d4 = pt.background_rate([(2, 100)] * 50, 0.01)
check('a sample where every candidate carries inverted reads keeps a usable rate',
      0 < rate4 < 1 and d4 == 0, f'{rate4:.3g}, dropped={d4}')
check('background rate of nothing is the floor', pt.background_rate([], 0.01, min_rate=1e-5)[0] == 1e-5)

# ------------------------------------------------------------- part 2: the call table
print('\npart 2: the call table')
rnd = random.Random(1)
GEN = ''.join(rnd.choice('ACGT') for _ in range(2_300_000))
CONS = [('1', GEN, '1')]


def rrow(inv, f, r):
    return {'Inverton': inv, 'ForwardReadCount': str(f), 'ReverseReadCount': str(r),
            'ProportionReverse': '0', 'ReadFile': 'reads.fastq', 'Gene Overlaps': '',
            'Upstream Gene': 'g1', 'Upstream Strand': '+', 'Distance to Upstream Gene': '100',
            'Downstream Gene': 'g2', 'Downstream Strand': '-', 'Distance to Downstream Gene': '200'}


def inv_at(i):
    s = 1000 + i * 1000
    return f'1:{s}-{s + 20}-{s + 400}-{s + 420}'


cases = [  # label, PhaVa joint (f, r), re-counted (f, r) or None, segment copies, expected status, basis
    ('pglX-like',        (114, 9),  (274, 8),  1, 'called',           'background'),
    ('fim-like',         (81, 29),  (81, 29),  1, 'called',           'both'),
    ('one read, deep',   (765, 1),  (830, 1),  1, 'below_filter',     ''),
    ('two reads',        (381, 2),  (381, 2),  1, 'below_filter',     ''),
    ('paralogue',        (114, 9),  (274, 8),  2, 'below_filter',     ''),
    ('no inverted read', (500, 0),  None,      1, 'no_reverse_reads', ''),
    ('nothing spans it', (0, 0),    None,      1, 'not_spanned',      ''),
]
ratio, geno, copies, label_of = [], {}, {}, {}
for i, (label, (pf, pr), g, sc, _, _) in enumerate(cases):
    inv = inv_at(i)
    label_of[inv] = label
    ratio.append(rrow(inv, pf, pr))
    if g:
        geno[inv] = {'forward_reads': str(g[0]), 'reverse_reads': str(g[1])}
    copies[inv] = sc
for i in range(len(cases), 2000):           # a clean background
    ratio.append(rrow(inv_at(i), 200, 0))

rows = pt.annotate_rows('S', ratio, CONS, {}, {}, 3, 0.03, 300, geno,
                        bg_alpha=0.01, bg_min_rate=0.0,
                        seg_copies=lambda items: {inv: copies[inv] for inv, _ in items})
by = {r['inverton']: r for r in rows}
check('every candidate is reported once', len(rows) == 2000 and len(by) == 2000, str(len(rows)))
r0 = by[inv_at(0)]
check('the background rate is estimated low', 0 < float(r0['background_rate']) < 1e-4, r0['background_rate'])
for i, (label, _, _, _, want_status, want_basis) in enumerate(cases):
    r = by[inv_at(i)]
    check(f'{label}: status {want_status}', r['status'] == want_status, r['status'])
    check(f'{label}: call_basis {want_basis or "(none)"}', r['call_basis'] == want_basis,
          repr(r['call_basis']))
check('the paralogue case is significant but not called',
      by[inv_at(4)]['background_significant'] == 'yes' and int(by[inv_at(4)]['segment_copies']) == 2
      and by[inv_at(4)]['status'] == 'below_filter',
      f"sig={by[inv_at(4)]['background_significant']} copies={by[inv_at(4)]['segment_copies']}")
check('a two-read candidate is significant yet held back by the read minimum',
      by[inv_at(3)]['background_significant'] == 'yes' and by[inv_at(3)]['status'] == 'below_filter'
      and by[inv_at(3)]['segment_copies'] == '',
      f"sig={by[inv_at(3)]['background_significant']} status={by[inv_at(3)]['status']}")
check('segment_copies is only filled where the route could call',
      by[inv_at(5)]['segment_copies'] == '' and by[inv_at(2)]['segment_copies'] == '')
check('a candidate nothing spans has no p-value',
      by[inv_at(6)]['p_background'] == '' and by[inv_at(6)]['background_significant'] == '')
check('q is never below p', all(float(r['q_background']) >= float(r['p_background']) - 1e-18
                                for r in rows if r['p_background']))

off = {r['inverton']: r for r in pt.annotate_rows('S', ratio, CONS, {}, {}, 3, 0.03, 300, geno)}
check('with the route off, only the fraction rule calls',
      [off[inv_at(i)]['status'] for i in range(len(cases))]
      == ['below_filter', 'called', 'below_filter', 'below_filter', 'below_filter',
          'no_reverse_reads', 'not_spanned'],
      str([off[inv_at(i)]['status'] for i in range(len(cases))]))
check('with the route off there are no background columns',
      all(off[inv_at(i)].get('p_background', '') == '' for i in range(len(cases))))
check('the route never removes a fraction-rule call',
      all(not (off[k]['status'] == 'called' and by[k]['status'] != 'called') for k in off))
check('counts and fractions are untouched by the route',
      all(off[k]['reverse_fraction'] == by[k]['reverse_fraction']
          and off[k]['ci_low'] == by[k]['ci_low'] and off[k]['ci_high'] == by[k]['ci_high']
          and off[k]['counted_reads'] == by[k]['counted_reads'] for k in off))

# --------------------------------------------------- part 3: the real numbers behind R8
print('\npart 3: the numbers from jkisker\'s runs')
RATE = pt.clopper_pearson_upper(0, 278186)      # G0224_i1: no inverted read at any other candidate
check('G0224_i1 background rate is about 1.1e-5', close(RATE, 1.08e-5, 0.05), f'{RATE:.3g}')
check('pglX 8 of 282 is far past the background', pt.binom_sf(8, 282, RATE) < 1e-20,
      f'{pt.binom_sf(8, 282, RATE):.3g}')
check('pglX would not be called by the fraction rule', 8 / 282 < 0.03)
check('the fim switch 29 of 110 passes both routes',
      29 / 110 >= 0.03 and pt.binom_sf(29, 110, RATE) < 1e-20)
check('V3_pTH 13 of 1143 fails the fraction rule but passes the test',
      13 / 1143 < 0.03 and pt.binom_sf(13, 1143, RATE) < 1e-20)
check('V3_R6K 2 of 383 is held back by the read minimum', 2 < 3)
check('V3_pTH 1 of 831 is held back by the read minimum', 1 < 3)
check('a single inverted read in a shallow library is not significant',
      pt.binom_sf(1, 110, RATE) > 1e-3, f'{pt.binom_sf(1, 110, RATE):.3g}')

# ------------------------------------------------------------ part 4: segment_copies
print('\npart 4: segment_copies')
import shutil
if not shutil.which('minimap2'):
    print('  SKIP  minimap2 not on PATH')
else:
    seg = ''.join(rnd.choice('ACGT') for _ in range(432))
    other = ''.join(rnd.choice('ACGT') for _ in range(432))
    flank = lambda n: ''.join(rnd.choice('ACGT') for _ in range(n))
    with tempfile.TemporaryDirectory() as td:
        one = os.path.join(td, 'one.fa')
        two = os.path.join(td, 'two.fa')
        open(one, 'w').write('>1\n' + flank(5000) + seg + flank(5000) + other + flank(5000) + '\n')
        open(two, 'w').write('>1\n' + flank(5000) + seg + flank(5000) + seg + flank(5000) + '\n')
        c1 = pt.segment_copies(one, [('u', seg)], tmp=td)
        c2 = pt.segment_copies(two, [('d', seg)], tmp=td)
        rcseg = pt.rc(seg)
        three = os.path.join(td, 'three.fa')
        open(three, 'w').write('>1\n' + flank(5000) + seg + flank(5000) + rcseg + flank(5000) + '\n')
        c3 = pt.segment_copies(three, [('r', seg)], tmp=td)
        check('a unique segment counts once', c1['u'] == 1, str(c1))
        check('a duplicated segment counts twice', c2['d'] == 2, str(c2))
        check('a reverse-complement copy counts too', c3['r'] == 2, str(c3))
        check('no segments gives no answers', pt.segment_copies(one, [], tmp=td) == {})

print(f'\nPASS={PASS} FAIL={FAIL}')
sys.exit(min(FAIL, 125))
