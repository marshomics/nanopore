#!/usr/bin/env python3
"""Rule R9 metrics and verdict.

Writes metrics_r9.tsv (one row per spiked sample and fraction), val_invertons_r9.tsv (one row per
drawn inverton and fraction, test and guard), blind_r9.tsv (the blind arm's calls beside the
independent count) and prints each acceptance criterion of RULES_R9.md with PASS or FAIL.

argv: val_r9-dir [--fractions 0.01,0.02] [--spiked ...] [--blind ...]"""
import argparse
import json
import os
import statistics
import sys

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument('dir')
ap.add_argument('--fractions', default='0.01,0.02')
ap.add_argument('--spiked', default='Cminuta01,Tube14_T002_conj')
ap.add_argument('--blind', default='Cminuta02,Tube15_T002_conj')
ap.add_argument('--min-reverse-reads', type=int, default=3)
ap.add_argument('--confirm-within', type=float, default=0.01)
a = ap.parse_args()
V, FR = a.dir, [f for f in a.fractions.split(',') if f]
SP = [s for s in a.spiked.split(',') if s]
BL = [s for s in a.blind.split(',') if s]


def rd(p):
    return pd.read_csv(p, sep='\t', dtype=str, keep_default_na=False)


fails = []


def verdict(name, ok, detail=''):
    print(f'  {"PASS" if ok else "FAIL"}  {name}{"  -> " + detail if detail else ""}')
    if not ok:
        fails.append(name)


# ------------------------------------------------------------------ spiked arm
met, per, c7 = [], [], []
for s in SP:
    d = os.path.join(V, s)
    draw = json.load(open(os.path.join(d, 'draw.json')))
    test, guard = set(draw['test']), set(draw['guard'])
    drawn = test | guard
    ctrl = rd(os.path.join(d, 'control', 'invertons.tsv')).set_index('inverton')
    ctrl_nobg = rd(os.path.join(d, 'control', 'invertons_nobg.tsv')).set_index('inverton')
    ctrl_called = set(ctrl.index[ctrl['status'] == 'called']) - drawn
    truth = rd(os.path.join(d, 'truth.tsv'))
    truth['fraction'] = truth['fraction'].astype(float).map(lambda x: f'{x:g}')
    for f in FR:
        fk = f'{float(f):g}'
        cond = rd(os.path.join(d, f'f{f}', 'invertons.tsv')).set_index('inverton')
        nobg = rd(os.path.join(d, f'f{f}', 'invertons_nobg.tsv')).set_index('inverton')
        t = truth[truth['fraction'] == fk].set_index('inverton')
        diffs, ncalled, judged, below = [], 0, 0, 0
        for inv in sorted(drawn):
            c = cond.loc[inv]
            F, R = int(c['forward_reads']), int(c['reverse_reads'])
            P = R / (F + R) if F + R else float('nan')
            fr, k_real = float(t.loc[inv, 'f_real']), int(t.loc[inv, 'edited_reads'])
            called = c['status'] == 'called'
            kind = 'test' if inv in test else 'guard'
            if kind == 'test':
                if k_real >= a.min_reverse_reads:
                    judged += 1
                    ncalled += called
                else:
                    below += 1
                if called:
                    diffs.append(abs(P - fr))
            else:
                c7.append({'sample': s, 'fraction': f, 'inverton': inv,
                           'segment_copies': c['segment_copies'] or str(draw['segment_copies'].get(inv, '')),
                           'draw_segment_copies': draw['segment_copies'].get(inv, ''),
                           'status': c['status'], 'call_basis': c['call_basis'],
                           'background_significant': c['background_significant'],
                           'reverse_reads': R, 'counted_reads': F + R, 'q_background': c['q_background']})
            per.append({'sample': s, 'fraction': f, 'kind': kind, 'inverton': inv,
                        'segment_bp': c['segment_bp'], 'spanning_reads': t.loc[inv, 'spanning_reads'],
                        'edited_reads': k_real, 'f_real': f'{fr:.4f}', 'forward_reads': F,
                        'reverse_reads': R, 'reverse_fraction': f'{P:.4f}', 'status': c['status'],
                        'call_basis': c['call_basis'], 'q_background': c['q_background'],
                        'segment_copies': c['segment_copies'],
                        'abs_diff': f'{abs(P - fr):.4f}',
                        'judged_for_detection': 'yes' if (kind == 'test' and k_real >= a.min_reverse_reads) else 'no'})
        unsp = set(cond.index[cond['status'] == 'called']) - drawn
        lost = [i for i in nobg.index[nobg['status'] == 'called']
                if cond.loc[i, 'status'] != 'called' or cond.loc[i, 'call_basis'] not in ('fraction', 'both')]
        moved = [i for i in nobg.index
                 if (nobg.loc[i, 'reverse_fraction'], nobg.loc[i, 'ci_low'], nobg.loc[i, 'ci_high'])
                 != (cond.loc[i, 'reverse_fraction'], cond.loc[i, 'ci_low'], cond.loc[i, 'ci_high'])]
        met.append({'sample': s, 'fraction': f, 'test_drawn': len(test), 'guard_drawn': len(guard),
                    'judged_for_detection': judged, 'below_read_minimum': below, 'called_test': ncalled,
                    'detection_rate': f'{ncalled / judged:.4f}' if judged else 'NA',
                    'within_0.02': sum(x <= 0.02 for x in diffs),
                    'median_abs_diff': f'{statistics.median(diffs):.4f}' if diffs else 'NA',
                    'max_abs_diff': f'{max(diffs):.4f}' if diffs else 'NA',
                    'called_undrawn': len(unsp), 'control_called': len(ctrl_called),
                    'spill_over_equal': 'yes' if unsp == ctrl_called else 'no',
                    'control_clean': 'yes' if all(int(ctrl.loc[i, 'reverse_reads']) == 0 for i in drawn) else 'no',
                    'fraction_calls_lost': len(lost), 'fractions_changed': len(moved)})

# ------------------------------------------------------------------- blind arm
blind, b_lost, b_moved = [], 0, 0
for s in BL:
    d = os.path.join(V, 'blind', s)
    inv = rd(os.path.join(d, 'invertons.tsv')).set_index('inverton')
    nobg = rd(os.path.join(d, 'invertons_nobg.tsv')).set_index('inverton')
    picked = json.load(open(os.path.join(d, 'picked.json')))
    rg = pd.read_csv(os.path.join(d, 'regeno.tsv'), sep='\t').set_index('inverton')
    for inv_id in picked['background_only'] + picked['empty_deepest']:
        r = inv.loc[inv_id]
        kind = 'background-only call' if inv_id in picked['background_only'] else 'deepest with no inverted read'
        g = rg.loc[inv_id] if inv_id in rg.index else None
        blind.append({'sample': s, 'kind': kind, 'inverton': inv_id,
                      'reverse_reads': r['reverse_reads'], 'counted_reads': r['counted_reads'],
                      'reverse_fraction': r['reverse_fraction'], 'q_background': r['q_background'],
                      'segment_copies': r['segment_copies'],
                      'indep_forward': '' if g is None else int(g['forward']),
                      'indep_reverse': '' if g is None else int(g['reverse']),
                      'indep_fraction': '' if g is None else f"{g['fraction']:.4f}",
                      'abs_diff': '' if g is None else f"{abs(g['fraction'] - float(r['reverse_fraction'])):.4f}"})
    b_lost += sum(1 for i in nobg.index[nobg['status'] == 'called']
                  if inv.loc[i, 'status'] != 'called' or inv.loc[i, 'call_basis'] not in ('fraction', 'both'))
    b_moved += sum(1 for i in nobg.index
                   if (nobg.loc[i, 'reverse_fraction'], nobg.loc[i, 'ci_low'], nobg.loc[i, 'ci_high'])
                   != (inv.loc[i, 'reverse_fraction'], inv.loc[i, 'ci_low'], inv.loc[i, 'ci_high']))

m, b = pd.DataFrame(met), pd.DataFrame(blind)
m.to_csv(os.path.join(V, 'metrics_r9.tsv'), sep='\t', index=False)
pd.DataFrame(per).to_csv(os.path.join(V, 'val_invertons_r9.tsv'), sep='\t', index=False)
b.to_csv(os.path.join(V, 'blind_r9.tsv'), sep='\t', index=False)
pd.DataFrame(c7).to_csv(os.path.join(V, 'guard_r9.tsv'), sep='\t', index=False)
print(m.to_string(index=False))
print()
print(b.to_string(index=False))

print('\nrule R9, acceptance:')
verdict('1 detection: at least 95 % of test invertons with 3 or more inverted reads are called',
        all(float(r) >= 0.95 for r in m['detection_rate'] if r != 'NA'),
        ', '.join(f"{r['sample']} f{r['fraction']} {r['called_test']}/{r['judged_for_detection']}"
                  for _, r in m.iterrows()))
verdict('2 accuracy: 90 % within 0.02 and a median difference at most 0.01',
        all(int(r['within_0.02']) >= 0.9 * int(r['called_test'])
            and (r['median_abs_diff'] == 'NA' or float(r['median_abs_diff']) <= 0.01) for _, r in m.iterrows()),
        ', '.join(f"{r['sample']} f{r['fraction']} median {r['median_abs_diff']} max {r['max_abs_diff']}"
                  for _, r in m.iterrows()))
verdict('3 no spill-over: the called undrawn invertons equal the control set',
        all(r == 'yes' for r in m['spill_over_equal']))
verdict('4 clean control: no drawn inverton has an inverted read in its control',
        all(r == 'yes' for r in m['control_clean']))
bgc = b[b['kind'] == 'background-only call']
emp = b[b['kind'] != 'background-only call']
unconf = bgc[(bgc.abs_diff == '') | (pd.to_numeric(bgc.abs_diff, errors='coerce') > a.confirm_within)
             | (pd.to_numeric(bgc.indep_reverse, errors='coerce') < a.min_reverse_reads)]
badcopy = bgc[pd.to_numeric(bgc.segment_copies, errors='coerce') != 1]
dirty = emp[pd.to_numeric(emp.indep_reverse, errors='coerce') > 0]
verdict('5 independent confirmation on the blind arm', len(unconf) == 0 and len(badcopy) == 0 and len(dirty) == 0,
        f'{len(bgc)} background-only calls, {len(unconf)} unconfirmed, {len(badcopy)} with a duplicated segment; '
        f'{len(emp)} empty controls, {len(dirty)} with an inverted read in the independent count')
verdict('6 the fraction route is unchanged, spiked and blind',
        all(int(r['fraction_calls_lost']) == 0 and int(r['fractions_changed']) == 0 for _, r in m.iterrows())
        and b_lost == 0 and b_moved == 0,
        f'spiked lost {int(m.fraction_calls_lost.sum())}, moved {int(m.fractions_changed.sum())}; '
        f'blind lost {b_lost}, moved {b_moved}')
g = pd.DataFrame(c7)
if g.empty:
    print('  NOT EVALUABLE  7 the guard fires: no guard control could be drawn')
else:
    bad = g[(pd.to_numeric(g.draw_segment_copies, errors='coerce') <= 1)
            | (g.call_basis.isin(['background', 'both']))]
    verdict('7 the guard fires: every guard control has a duplicated segment and is not called by the route',
            len(bad) == 0, f'{len(g)} guard rows, {len(bad)} wrong')
print(f'\nR9 {"HOLDS" if not fails else "FAILS"}' + ('' if not fails else ': ' + '; '.join(fails)))
sys.exit(len(fails))
