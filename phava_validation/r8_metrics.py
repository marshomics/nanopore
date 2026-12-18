#!/usr/bin/env python3
"""Rule R8 metrics and verdict from the val_r8 tables.

Writes metrics_r8.tsv (one row per sample and fraction), val_invertons_r8.tsv (one row per
spiked inverton and fraction) and control_r8.tsv (what the background route called in each
control), then prints each acceptance criterion of RULES_R8.md with PASS or FAIL.

argv: val_r8-dir [--fractions 0.01,0.02]"""
import argparse
import os
import statistics
import sys

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument('dir')
ap.add_argument('--fractions', default='0.01,0.02')
ap.add_argument('--samples', default='Cminuta01,Tube14_T002_conj')
ap.add_argument('--min-reverse-reads', type=int, default=3)
ap.add_argument('--max-background-only-in-control', type=int, default=2)
a = ap.parse_args()
V = a.dir
SAMPLES = [s for s in a.samples.split(',') if s]
FR = [f for f in a.fractions.split(',') if f]


def rd(p):
    return pd.read_csv(p, sep='\t', dtype=str, keep_default_na=False)


met, per, ctrl_rows, fails = [], [], [], []


def verdict(name, ok, detail=''):
    print(f'  {"PASS" if ok else "FAIL"}  {name}{"  -> " + detail if detail else ""}')
    if not ok:
        fails.append(name)


for s in SAMPLES:
    d = os.path.join(V, s)
    spiked = rd(os.path.join(d, 'spiked.tsv'))
    sp = set(spiked['inverton'])
    ctrl = rd(os.path.join(d, 'control', 'invertons.tsv')).set_index('inverton')
    ctrl_nobg = rd(os.path.join(d, 'control', 'invertons_nobg.tsv')).set_index('inverton')
    ctrl_called = set(ctrl.index[ctrl['status'] == 'called']) - sp
    bg_only = ctrl.index[(ctrl['status'] == 'called') & (ctrl['call_basis'] == 'background')]
    for inv in bg_only:
        r = ctrl.loc[inv]
        ctrl_rows.append({'sample': s, 'inverton': inv, 'reverse_reads': r['reverse_reads'],
                          'counted_reads': r['counted_reads'], 'reverse_fraction': r['reverse_fraction'],
                          'q_background': r['q_background'], 'segment_copies': r['segment_copies'],
                          'genes_in_segment': r['genes_in_segment']})
    truth = rd(os.path.join(d, 'truth.tsv'))
    truth['fraction'] = truth['fraction'].astype(float).map(lambda x: f'{x:g}')
    for f in FR:
        fk = f'{float(f):g}'
        cond = rd(os.path.join(d, f'f{f}', 'invertons.tsv')).set_index('inverton')
        nobg = rd(os.path.join(d, f'f{f}', 'invertons_nobg.tsv')).set_index('inverton')
        t = truth[truth['fraction'] == fk].set_index('inverton')
        diffs, ncalled, judged, below_min = [], 0, 0, 0
        for inv in spiked['inverton']:
            c = cond.loc[inv]
            F, R = int(c['forward_reads']), int(c['reverse_reads'])
            P = R / (F + R) if F + R else float('nan')
            fr = float(t.loc[inv, 'f_real'])
            k_real = int(t.loc[inv, 'edited_reads'])
            called = c['status'] == 'called'
            if k_real >= a.min_reverse_reads:
                judged += 1
                if called:
                    ncalled += 1
            else:
                below_min += 1
            if called:
                diffs.append(abs(P - fr))
            per.append({'sample': s, 'fraction': f, 'inverton': inv, 'segment_bp': c['segment_bp'],
                        'class': c['class'], 'spanning_reads': t.loc[inv, 'spanning_reads'],
                        'edited_reads': k_real, 'f_real': f'{fr:.4f}', 'forward_reads': F,
                        'reverse_reads': R, 'reverse_fraction': f'{P:.4f}', 'ci_low': c['ci_low'],
                        'ci_high': c['ci_high'], 'status': c['status'], 'call_basis': c['call_basis'],
                        'q_background': c['q_background'], 'segment_copies': c['segment_copies'],
                        'abs_diff': f'{abs(P - fr):.4f}',
                        'judged_for_detection': 'yes' if k_real >= a.min_reverse_reads else 'no',
                        'control_forward_reads': ctrl.loc[inv, 'forward_reads']})
        unsp = set(cond.index[cond['status'] == 'called']) - sp
        # criterion 6: nothing the fraction rule called is lost, and the numbers are the same
        lost = [i for i in nobg.index[nobg['status'] == 'called']
                if cond.loc[i, 'status'] != 'called' or cond.loc[i, 'call_basis'] not in ('fraction', 'both')]
        moved = [i for i in nobg.index
                 if (nobg.loc[i, 'reverse_fraction'], nobg.loc[i, 'ci_low'], nobg.loc[i, 'ci_high'])
                 != (cond.loc[i, 'reverse_fraction'], cond.loc[i, 'ci_low'], cond.loc[i, 'ci_high'])]
        met.append({'sample': s, 'fraction': f, 'spiked': str(len(sp)),
                    'judged_for_detection': str(judged), 'below_read_minimum': str(below_min),
                    'called_spiked': str(ncalled),
                    'detection_rate': f'{ncalled / judged:.4f}' if judged else 'NA',
                    'within_0.02': str(sum(x <= 0.02 for x in diffs)),
                    'median_abs_diff': f'{statistics.median(diffs):.4f}' if diffs else 'NA',
                    'max_abs_diff': f'{max(diffs):.4f}' if diffs else 'NA',
                    'called_unspiked': str(len(unsp)), 'control_called': str(len(ctrl_called)),
                    'spill_over_equal': 'yes' if unsp == ctrl_called else 'no',
                    'control_clean': 'yes' if all(int(ctrl.loc[i, 'reverse_reads']) == 0 for i in sp) else 'no',
                    'control_background_only': str(len(bg_only)),
                    'fraction_calls_lost': str(len(lost)), 'fractions_changed': str(len(moved))})

m = pd.DataFrame(met)
os.makedirs(V, exist_ok=True)
m.to_csv(os.path.join(V, 'metrics_r8.tsv'), sep='\t', index=False)
pd.DataFrame(per).to_csv(os.path.join(V, 'val_invertons_r8.tsv'), sep='\t', index=False)
pd.DataFrame(ctrl_rows).to_csv(os.path.join(V, 'control_r8.tsv'), sep='\t', index=False)
print(m.to_string(index=False))
print('\nrule R8, acceptance:')
verdict('1 detection: at least 95 % of spiked invertons with 3 or more inverted reads are called',
        all(float(r) >= 0.95 for r in m['detection_rate'] if r != 'NA'),
        ', '.join(f"{r['sample']} f{r['fraction']} {r['called_spiked']}/{r['judged_for_detection']}"
                  for _, r in m.iterrows()))
ok2 = all(int(r['within_0.02']) >= 0.9 * int(r['called_spiked']) and
          (r['median_abs_diff'] == 'NA' or float(r['median_abs_diff']) <= 0.01) for _, r in m.iterrows())
verdict('2 accuracy: 90 % within 0.02 of the truth and a median difference at most 0.01', ok2,
        ', '.join(f"{r['sample']} f{r['fraction']} median {r['median_abs_diff']} max {r['max_abs_diff']}"
                  for _, r in m.iterrows()))
verdict('3 no spill-over: the called unspiked invertons equal the control set',
        all(r == 'yes' for r in m['spill_over_equal']))
verdict('4 clean control: no spiked inverton has an inverted read in the control',
        all(r == 'yes' for r in m['control_clean']))
verdict(f'5 specificity: at most {a.max_background_only_in_control} control candidates called by the '
        'background route alone',
        all(int(r) <= a.max_background_only_in_control for r in m['control_background_only']),
        ', '.join(f"{s} {n}" for s, n in m.groupby('sample')['control_background_only'].first().items()))
verdict('6 the fraction route is unchanged: no call lost and no fraction moved',
        all(int(r['fraction_calls_lost']) == 0 and int(r['fractions_changed']) == 0 for _, r in m.iterrows()))
print(f'\nR8 {"HOLDS" if not fails else "FAILS"}'
      + ('' if not fails else ': ' + '; '.join(fails)))
sys.exit(len(fails))
