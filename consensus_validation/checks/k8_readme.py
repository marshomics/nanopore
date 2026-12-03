'''K8: the README section "Consensus smaller than the genome" against the candidate's code and the test runs.'''
import hashlib, re, subprocess, sys
from datetime import datetime
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CAND, GIT, REPO, TESTED, fail, load, show

res = load('consensus.json')
readme = show(CAND, 'README.md').decode()
gen = show(CAND, 'generate_pipeline.py').decode()
sec = readme.split('## Consensus smaller than the genome', 1)[1].split('\n## ', 1)[0]
flat = re.sub(r'\s+', ' ', sec)
fenced, cur = [], None
for line in sec.split('\n'):
    if line.startswith('```'):
        if cur is None:
            cur, info = [], line[3:].strip()
        else:
            fenced.append((info, '\n'.join(cur) + '\n')); cur = None
    elif cur is not None:
        cur.append(line)
infos = [i for i, _ in fenced]
if infos != ['', 'yaml', '', 'bash', 'bash']:
    fail(f'blocks of the section: {infos}')
(_, warn_ex), (_, yaml_ex), (_, scratch), (_, move), (_, submit) = fenced
sha = lambda t: hashlib.sha256(t.encode()).hexdigest()
# the tested tree's generator is the candidate's (the README commands are compared below, block by block)
if res['trees'][TESTED]['generate_pipeline.py'] != subprocess.run([GIT, '-C', str(REPO), 'rev-parse', f'{CAND}:generate_pipeline.py'],
                                                                 capture_output=True, text=True).stdout.strip():
    fail('the tested generator is not the candidate\'s')
# setting, default and WARN
if yaml_ex != 'autocycler_min_assemblies:\n  G0032_i2: 3\n':
    fail(f'yaml example {yaml_ex!r}')
if '(default 0.5; 0 turns the check off)' not in flat or 'cfg.get("consensus_min_fraction", 0.5)' not in gen:
    fail('consensus_min_fraction default')
if 'A single number sets it for every sample; unset keeps Autocycler\'s own value.' not in flat:
    fail('setting forms')
k3 = [l for l in res['sw']['logs'][TESTED] if l.startswith('[WARN] s12_collect G0032_i2:')]
if len(k3) != 1 or warn_ex.strip() != k3[0][len('[WARN] s12_collect '):]:
    fail(f'WARN example differs from the WARN of K3: {k3}')
if 'keeps an existing `clustering/` and logs a `WARN` when it was made with another minimum' not in flat:
    fail('s09 behaviour')
# the procedure's commands are the ones that ran (readme_blocks.py: BLOCK lines in steps.log)
blocks = {m.group(1): m.group(2) for l in res['steps'] for m in [re.match(r'BLOCK (move|submit) sha256=(\w+) ', l)] if m}
if blocks != {'move': sha(move), 'submit': sha(submit)}:
    fail(f'procedure blocks that ran {blocks}')
# the scratch-copy commands, run as written (K6 lines)
rs = res['readme_scratch']
lines = rs['lines']
if not any(l == f'BLOCK sha256={sha(scratch)} lines={len(scratch.splitlines())}' for l in lines):
    fail('scratch block that ran differs')
k6 = {(m.group(1), m.group(2)): m.group(3) for l in lines for m in [re.match(r'K6 (\S+) (\d+) rc=0 :: (.*)$', l)] if m}
vals = lambda s, n: dict(re.findall(r'consensus_assembly_(\w+): (\S+)', k6.get((s, n), '')))
if vals('G0032_i2', '3') != {'bases': '2050018', 'unitigs': '1', 'fully_resolved': 'true'}:
    fail(f'G0032_i2 at 3: {vals("G0032_i2", "3")}')
for n in '4567':
    if vals('G0032_i2', n).get('unitigs') != '19':
        fail(f'G0032_i2 at {n}: {vals("G0032_i2", n)}')
c7 = [l for l in lines if l.startswith('K6CONTIG G0032_i2 7 ')]
if len(c7) != 19 or sum('length=15070 circular=true' in l for l in c7) != 2:
    fail(f'G0032_i2 at 7: {len(c7)} contigs')
if vals('G0065_i2', '3') != {'bases': '2123299', 'unitigs': '2', 'fully_resolved': 'true'} or vals('G0361_i1', '5').get('bases') != '1953623':
    fail(f'G0065_i2 at 3 {vals("G0065_i2", "3")}, G0361_i1 at 5 {vals("G0361_i1", "5")}')
for name, r in rs['runs'].items():   # fully_resolved: every passing cluster in one sequence
    s, n = name.rsplit('_m', 1)
    v = vals(s, n)
    if (v['fully_resolved'] == 'true') != (int(v['unitigs']) == r['pass_cluster_count']):
        fail(f'{name}: {v}, {r["pass_cluster_count"]} passing clusters')
t = [datetime.fromisoformat(l.split()[1].replace('Z', '+00:00')) for l in lines if l.startswith(('START', 'END'))]
if len(k6) != 10 or (t[1] - t[0]).total_seconds() / len(k6) > 120:
    fail(f'{len(k6)} runs in {t[1] - t[0]}')
sweep = {(m.group(1), m.group(2)): m.group(3) for l in res['values']['sweep'] for m in [re.match(r'SWEEP (\S+) (\d+) rc=0 pass=\d+ :: (.*)$', l)] if m}
if not all(sweep[('G0032_i2', n)].strip() == '2041579 x7; 15070 x12;' for n in '4567') or sweep[('G0032_i2', '3')].strip() != '2054380 x3;':
    fail(f'G0032_i2 clusters: {[sweep.get(("G0032_i2", n)) for n in "34567"]}')
for claim in ('For G0032_i2 above, 4 to 7 passed the cluster of 7 assemblies, whose consensus came out in 19',
              'holding the sample\'s 15 kb element twice; 3 passed a cluster of 3 assemblies alone, whose consensus',
              'is one circular 2,050,018 bp chromosome carrying the element once',
              'Each stage is held (`-hold_jid`) until the stages it needs have finished, and the per-sample stages skip the other samples.'):
    if claim not in flat:
        fail(f'README claim not found: {claim}')
# holds: every stage of the submit block waits for earlier stages of it (or for none of this run)
order = re.search(r'for s in ([\w ]+); do', submit).group(1).split()
holds = res['procedure']['holds']
for i, s in enumerate(order):
    if s not in holds:
        continue
    h = [x for l in holds[s] if 'hold_jid' in l for x in l.split()[-1].split(',')]
    if not h or any(x in order and order.index(x) >= i for x in h) or not any(x in order[:i] for x in h) and i > 0:
        fail(f'{s} holds {h}')
print(f'yaml example, setting forms, consensus_min_fraction default, the WARN example (= K3) and s09 behaviour as coded; the '
      f'move and submit blocks are the ones that ran; the scratch block run as written gives what the README states '
      f'(G0032_i2: 3 -> 1 circular contig of 2,050,018 bp; 4 to 7 -> 19 contigs, the 15 kb circle twice at 7), '
      f'{(t[1] - t[0]).total_seconds() / len(k6):.0f} s per value; every stage of the submit block waits for earlier ones')
print('K8 README matches code and runs')
