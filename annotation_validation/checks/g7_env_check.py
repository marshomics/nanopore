"""G7: check_annotation_env.sh of the candidate in five env cases."""
import re, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import cand_blob, fail, load

g = load('gates.json'); cb = cand_blob('generate_pipeline.py')
AF = '/ebio/abt3_scratch/jmarsh/software/science/annot_fix'
B, P = f'{AF}/envs/bakta', f'{AF}/envs/prokka_archaea'
want = {  # case: (rc, [regex per expected line])
    'ok': (0, [rf'^\[OK\]  conda_env_bakta env {B}: bakta \d', rf'^\[OK\]  conda_env_prokka env {P}: prokka \d']),
    'prokka_none': (1, [rf'^\[OK\]  conda_env_bakta env {B}: bakta \d', rf'^\[ERR\] conda_env_prokka env {B}: has no prokka$']),
    'prokka_absent': (1, [rf'^\[OK\]  conda_env_bakta env {B}: bakta \d', rf'^\[ERR\] conda_env_prokka env {AF}/envs/does_not_exist: could not be activated$']),
    'bakta_none': (1, [rf'^\[ERR\] conda_env_bakta env {P}: has no bakta$', rf'^\[OK\]  conda_env_prokka env {P}: prokka \d']),
    'unset': (1, [rf'^\[OK\]  conda_env_bakta env {B}: bakta \d', re.escape('[ERR] conda_env_prokka (unset, so conda_env_bakta) env ') + rf'{B}: has no prokka$']),
}
for case, (rc, pats) in want.items():
    r = g.get(case)
    if not r or not r['complete']:
        fail(f'{case}: no complete result')
    if r['blob'] != cb or r['gen_rc'] != 0:
        fail(f'{case}: generated with {r["blob"][:10]} rc={r["gen_rc"]}, candidate is {cb[:10]}')
    if r['check_rc'] != rc:
        fail(f'{case}: check rc={r["check_rc"]}, want {rc}')
    if len(r['check_lines']) != len(pats) or not all(re.search(p, l) for p, l in zip(pats, r['check_lines'])):
        fail(f'{case}: lines {r["check_lines"]}')
print('cases: ' + ', '.join(f'{k} rc={g[k]["check_rc"]}' for k in want))
print('G7 env check correct')
