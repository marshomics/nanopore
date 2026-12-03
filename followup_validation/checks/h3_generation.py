'''H3: generating the December run with 9c08bb4 and the commits.'''
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from fu import *
g = ev['gen']
for k, x in g.items():
    tree_ok(x['tree'])
    if x['rc'] or x['bashn_fail'] or x['scripts'] < 200 or x['blob'] != ev['trees'][x['tree']]['generate_pipeline.py']:
        fail(f'{k}: rc={x["rc"]} bash -n failures={x["bashn_fail"]} scripts={x["scripts"]}')
for c in COMMITS:
    if f'{c[:7]}_asis' not in g:
        fail(f'{c[:7]} not generated')
BASE = {'submit_all.sh', 'submit_scripts/s18c_snv.sh', 'submit_scripts/s18_annotate.sh', 'submit_scripts/_resolve_annotation_plan.py',
        'submit_scripts/s18d_minor.sh', 'submit_scripts/_polish_tools.py', 'submit_scripts/_minor_variants.py',
        'submit_scripts/_snv_tools.py', 'submit_scripts/check_polish_model.sh'}
want = {'asis': BASE, 'polish': BASE | {'submit_scripts/s12b_polish.sh'}, 'c3p': BASE - {'submit_scripts/check_polish_model.sh'}}
tip = CAND[:7]
for v, w in want.items():
    h, c = g[f'9c08bb4_{v}'], g[f'{tip}_{v}']
    changed = {f for f in set(h['files']) | set(c['files']) if h['files'].get(f) != c['files'].get(f)}
    if changed != w:
        fail(f'{v}: changed {sorted(changed)} != intended {sorted(w)}')
    if 'submit_scripts/check_polish_model.sh' in h['files']:
        fail(f'{v}: 9c08bb4 already writes check_polish_model.sh')
if not (g[f'{tip}_asis']['s18c_ensure'] >= 2 and g[f'{tip}_polish']['s12b_ensure'] >= 2 and g['9c08bb4_polish']['s12b_ensure'] == 0
        and g['9c08bb4_asis']['s18c_ensure'] == 0):
    fail('ensure_polish_model missing where dorado runs, or present at 9c08bb4')
if g[f'{tip}_c3p']['s18c_ensure'] != 0 or 'submit_scripts/check_polish_model.sh' in g[f'{tip}_c3p']['files']:
    fail('C3P: probe or check written although no dorado runs')
print(f"{len(g)} generations clean; changed files asis {len(want['asis'])}, polish {len(want['polish'])}, C3P {len(want['c3p'])} "
      f"(no check, no probe); scripts {g['9c08bb4_asis']['scripts']} -> {g[tip + '_asis']['scripts']}")
print('H3 generation scoped')
