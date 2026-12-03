"""Apply rule A for an automatic --min_assemblies to the retrospective sweep (one JSON per isolate); see rules.md.
Rule A (written after the sweep was submitted, before its results were read; earlier sweeps of G0032_i2, G0065_i2,
G0361_i1, LL_i39, G0174_i2 and V356_i4 had been seen): trigger when the default consensus is < 0.5 x genome_length; accept a lower minimum
only if its consensus has no pair of contigs sharing >= 5 kb and is 0.8-1.25 x genome_length; prefer fully resolved,
then fewest contigs, then closest to genome_length, then the higher minimum; otherwise keep the default.
Variants for comparison: B = rule A without the trigger (every isolate); C = rule A accepting from 0.6 x genome_length."""
import json, sys
from pathlib import Path
D = Path(sys.argv[1])
recs = {p.stem: json.load(open(p)) for p in sorted(D.glob('*.json'))}


def choose(r, trigger=True, lo=0.8, hi=1.25):
    G, auto = r['genome_length'], r['auto_min']
    base = r['candidates'][str(auto)]
    if trigger and base['bases'] >= 0.5 * G:
        return None, 'not triggered'
    ok = [(int(m), c) for m, c in r['candidates'].items() if int(m) < auto and c['bases'] and c['pairs_sharing_5kb'] == 0
          and lo * G <= c['bases'] <= hi * G]
    if not ok:
        return None, 'no acceptable minimum'
    m, c = min(ok, key=lambda mc: (not mc[1]['fully_resolved'], mc[1]['contigs'], abs(mc[1]['bases'] - G), -mc[0]))
    return m, 'accepted'


print('sample\tG\tauto\tdefault_bp\tdefault_ratio\tdefault_contigs\tdefault_shared5kb\tsame_as_december\trule_A\tA_bp\tA_ratio\tA_contigs\tA_resolved'
      '\trule_B\trule_C\tN50\tdepth\tdepth_ge10kb')
for s, r in sorted(recs.items(), key=lambda kv: kv[1]['candidates'][str(kv[1]['auto_min'])]['bases'] / kv[1]['genome_length']):
    G, auto = r['genome_length'], r['auto_min']
    b = r['candidates'][str(auto)]
    same = b['bases'] == r['december']['bases'] and b['contigs'] == r['december']['contigs']
    a, why = choose(r)
    bb, _ = choose(r, trigger=False)
    cc, _ = choose(r, lo=0.6)
    ca = r['candidates'][str(a)] if a else None
    rd = r['reads']
    print('\t'.join(str(x) for x in (
        s, G, auto, b['bases'], f"{b['bases'] / G:.2f}", b['contigs'], b['pairs_sharing_5kb'], same,
        a or f'keep ({why})', ca['bases'] if ca else '', f"{ca['bases'] / G:.2f}" if ca else '', ca['contigs'] if ca else '',
        ca['fully_resolved'] if ca else '', bb or 'keep', cc or 'keep', rd['n50'], rd['depth'], rd['depth_ge10kb'])))
print()
for s in ('G0032_i2', 'G0065_i2', 'G0361_i1', 'LL_i39', 'G0174_i2', 'V356_i4'):
    if s in recs:
        r = recs[s]
        print(s, 'auto', r['auto_min'], '|', '; '.join(
            f"m{m}: {c['bases']} bp {c['contigs']} ctg {'R' if c['fully_resolved'] else 'u'} sh{c['pairs_sharing_5kb']}"
            for m, c in sorted(r['candidates'].items(), key=lambda kv: int(kv[0]))))
