"""G2: candidate vs HEAD generation of the December run differs only in the four intended files."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import cand_blob, fail, head_text, load
import hashlib

gen = load('gen.json')
hb = head_text('generate_pipeline.py'); hblob = hashlib.sha1(b'blob %d\0' % len(hb) + hb).hexdigest()
cblob = cand_blob('generate_pipeline.py')
INTENDED = {'submit_all.sh', 'submit_scripts/s18_annotate.sh', 'submit_scripts/_resolve_annotation_plan.py',
            'submit_scripts/check_annotation_env.sh'}
for v in ('asis', 'prokka'):
    h, c = gen.get(f'950593b_{v}'), gen.get(f'2af3af2_{v}')
    if not h or not c:
        fail(f'variant {v} missing')
    if h['blob'] != hblob or c['blob'] != cblob:
        fail(f'{v}: evidence generators {h["blob"][:10]}/{c["blob"][:10]} are not HEAD {hblob[:10]} / candidate {cblob[:10]}')
    for g in (h, c):
        if g['rc'] or g['bashn_fail'] or g['scripts'] < 200:
            fail(f'{g["tree"]} {v}: rc={g["rc"]} bash -n failures={g["bashn_fail"]} scripts={g["scripts"]}')
    changed = {f for f in set(h['files']) | set(c['files']) if h['files'].get(f) != c['files'].get(f)}
    if changed != INTENDED:
        fail(f'{v}: changed files {sorted(changed)} != intended {sorted(INTENDED)}')
    if 'submit_scripts/check_annotation_env.sh' in h['files']:
        fail(f'{v}: HEAD already writes check_annotation_env.sh')
    if h['run_prokka'] or h['bare_prokka_calls'] != 2:
        fail(f'{v}: positive control: HEAD s18 should call prokka directly twice ({h["bare_prokka_calls"]})')
    if c['bare_prokka_calls'] != 0 or c['run_prokka_calls'] != 2:
        fail(f'{v}: candidate calls prokka directly {c["bare_prokka_calls"]}x, via run_prokka {c["run_prokka_calls"]}x')
asis_rp, sep_rp = gen['2af3af2_asis']['run_prokka'], gen['2af3af2_prokka']['run_prokka']
if asis_rp.strip() != 'run_prokka() { prokka "$@"; }':
    fail(f'without conda_env_prokka run_prokka is {asis_rp!r}')
if not ('(' in sep_rp and 'mamba activate prokka_archaea' in sep_rp and 'exit 127' in sep_rp and 'prokka "$@"' in sep_rp):
    fail(f'with conda_env_prokka run_prokka is {sep_rp!r}')
print(f'changed files in both variants: {len(INTENDED)}; generated scripts per run: {gen["2af3af2_asis"]["scripts"]}')
print('G2 generation scoped')
