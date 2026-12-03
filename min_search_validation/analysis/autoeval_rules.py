"""Decision table for an automatic choice of autocycler cluster --min_assemblies (retrospective, run 20250430_1510).
usage: autoeval_rules.py <dir of per-isolate sweep JSONs> <December CheckM2 tsv> <candidate CheckM2 tsv> <out tsv>
Rules (see rule_Q.md): A = size rule (trigger: default < 0.5 x genome_length; accept 0.8-1.25 x genome_length and no
pair of contigs sharing >= 5 kb; prefer fully resolved, fewer contigs, closest size, higher minimum). Q = quality
rule (same trigger; accept CheckM2 contamination <= 1 %, completeness >= 90 % and >= default + 10; best
completeness - 5 x contamination, within 0.5 fewest contigs, then higher minimum). Q_tol1 = Q with candidates
within 1.0 of the best score ranked by fully resolved, fewer contigs, higher minimum (changed after seeing G0065_i2)."""
import json, sys
from pathlib import Path
import pandas as pd

D, DEC, CAN, OUT = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
recs = {p.stem: json.load(open(p)) for p in sorted(D.glob('*.json'))}
dq = pd.read_csv(DEC, sep='\t'); dq.columns = ['name', 'completeness', 'contamination', 'contig_n50', 'size']
k3 = pd.read_csv(CAN, sep='\t'); k3.columns = ['name', 'C', 'X', 'n50', 'size']
qmap = {n: (c, x) for n, c, x in zip(k3.name, k3.C, k3.X)}
assessed = {n.rsplit('_m', 1)[0] for n in qmap}
MANUAL = {'G0032_i2': 3, 'G0065_i2': 3, 'G0361_i1': 5, 'LL_i39': 3}


def triggered(r):
    return r['candidates'][str(r['auto_min'])]['bases'] < 0.5 * r['genome_length']


def rule_a(r, trig=True, lo=0.8, hi=1.25):
    G, auto = r['genome_length'], r['auto_min']
    if trig and not triggered(r):
        return 'not triggered'
    ok = [(int(m), c) for m, c in r['candidates'].items() if int(m) < auto and c['bases'] and c['pairs_sharing_5kb'] == 0
          and lo * G <= c['bases'] <= hi * G]
    if not ok:
        return 'keep'
    return min(ok, key=lambda mc: (not mc[1]['fully_resolved'], mc[1]['contigs'], abs(mc[1]['bases'] - G), -mc[0]))[0]


def rule_q(s, r, tol=0.5, contiguity_first=False):
    if not triggered(r):
        return 'not triggered'
    if s not in assessed:
        return 'not assessed'
    Cd = dq[dq.name == s].iloc[0].completeness
    acc = []
    for m in range(2, r['auto_min']):
        if f'{s}_m{m}' in qmap:
            C, X = qmap[f'{s}_m{m}']
            if X <= 1.0 and C >= 90 and C >= Cd + 10:
                acc.append((m, C - 5 * X, r['candidates'][str(m)]))
    if not acc:
        return 'keep'
    best = max(a[1] for a in acc)
    near = [a for a in acc if a[1] >= best - tol]
    if contiguity_first:
        return min(near, key=lambda a: (not a[2]['fully_resolved'], a[2]['contigs'], -a[0]))[0]
    return min(near, key=lambda a: (a[2]['contigs'], -a[0]))[0]


def cq(s, m):
    return f"{qmap[f'{s}_m{m}'][0]}/{qmap[f'{s}_m{m}'][1]}" if isinstance(m, int) and f'{s}_m{m}' in qmap else ''


rows = []
for s, r in recs.items():
    G, auto = r['genome_length'], r['auto_min']; b = r['candidates'][str(auto)]
    q = dq[dq.name == s].iloc[0]
    bins = dq[dq.name.str.startswith(s + '_bin.')].sort_values('completeness', ascending=False)
    bb = bins.iloc[0] if len(bins) else None
    a, qq, qt = rule_a(r), rule_q(s, r), rule_q(s, r, tol=1.0, contiguity_first=True)
    rows.append({
        'sample': s, 'genome_length': G, 'assemblies': r['assemblies'], 'auto_min': auto,
        'default_bp': b['bases'], 'default_fraction': round(b['bases'] / G, 3), 'default_contigs': b['contigs'],
        'default_circular': b['circular'], 'default_fully_resolved': b['fully_resolved'], 'default_shared_bp': b['shared_5kb_bases'],
        'december_matches_default': b['bases'] == r['december']['bases'] and b['contigs'] == r['december']['contigs'],
        'december_checkm2': f'{q.completeness}/{q.contamination}',
        'best_december_bin': f"{bb['name']} {bb.completeness}/{bb.contamination} {int(bb['size'])} bp" if bb is not None else '',
        'reads_n50': r['reads']['n50'], 'read_depth': r['reads']['depth'], 'depth_reads_ge10kb': r['reads']['depth_ge10kb'],
        'triggered': triggered(r), 'rule_size_A': a, 'checkm2_A_choice': cq(s, a), 'rule_quality_Q': qq,
        'rule_quality_Q_tol1': qt, 'checkm2_Q_tol1_choice': cq(s, qt), 'manual_choice': MANUAL.get(s, ''),
        'variant_no_trigger': rule_a(r, trig=False), 'variant_lower_bound_0.6': rule_a(r, lo=0.6),
        'search_seconds': sum(c['seconds'] for m, c in r['candidates'].items() if int(m) < auto)})
t = pd.DataFrame(rows).sort_values(['default_fraction', 'sample'])
t.to_csv(OUT, sep='\t', index=False)
print(t[['sample', 'triggered', 'rule_size_A', 'rule_quality_Q', 'rule_quality_Q_tol1', 'checkm2_Q_tol1_choice']].to_string(index=False))
