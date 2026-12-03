"""G8: submit_all.sh of the candidate with a recording qsub."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import cand_blob, fail, load

g = load('gates.json'); cb = cand_blob('generate_pipeline.py')
for case in ('ok', 'prokka_none', 'auto_fail'):
    if case not in g or g[case]['blob'] != cb or set(g[case]['submit']) != {'checked', 'skip'}:
        fail(f'{case}: missing or not made with the candidate')
# (a) annotation check fails
s = g['prokka_none']['submit']['checked']
if not (s['rc'] == 1 and s['calls'] == 0 and s['annot_txt']):
    fail(f'(a) {s}')
fails = [l for l in s['log'] if '[FAIL]' in l]
if len(fails) != 1 or 'annotation_env_check.txt' not in fails[0] or 'nothing submitted' not in fails[0]:
    fail(f'(a) FAIL events {fails}')
if not any('[ERR] conda_env_prokka' in l and 'has no prokka' in l for l in s['stderr']) or not any(l.startswith('Nothing submitted') for l in s['stderr']):
    fail(f'(a) stderr {s["stderr"]}')
# (b) both checks pass
s = g['ok']['submit']['checked']
if not (s['rc'] == 0 and s['calls'] == s['expected'] > 30 and s['in_order'] and s['annot_txt'] and s['auto_txt']):
    fail(f'(b) {s}')
if any('[FAIL]' in l for l in s['log']):
    fail('(b) FAIL event on a passing submission')
# (c) SKIP_ENV_CHECK=1, also with a failing annotation env
for case in ('prokka_none', 'ok', 'auto_fail'):
    s = g[case]['submit']['skip']
    if not (s['rc'] == 0 and s['calls'] == s['expected'] and s['in_order'] and not s['annot_txt'] and not s['auto_txt']):
        fail(f'(c) {case} {s}')
# (d) only the autocycler check fails
s = g['auto_fail']['submit']['checked']
fails = [l for l in s['log'] if '[FAIL]' in l]
if not (s['rc'] == 1 and s['calls'] == 0) or len(fails) != 1 or 'autocycler_env_check.txt' not in fails[0]:
    fail(f'(d) {s["rc"]} {s["calls"]} {fails}')
if g['auto_fail']['check_rc'] != 0:
    fail('(d) the annotation check should pass in this case')
print(f'stages submitted when the checks pass: {g["ok"]["submit"]["checked"]["calls"]}')
print('G8 submit gate correct')
