"""G9: the documented rerun procedure brings the new annotation into s18b/s18d/s18e; the run owner's files untouched."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from scen import *
for st in ('s18b_sv', 's18d_minor', 's18e_phava'):
    bound(f'{st}_A2.sh', 'head'); bound(f'{st}_C3.sh', 'cand')
bound('s18d_minor_C2.sh', 'cand')
if not has(attempt('s18b_sv', 0), r'G0349_i1: no annotation GFF; genes in variable segments will not be listed'):
    fail('s18b attempt 1 lacks the no-annotation WARN')
if not has(attempt('s18e_phava', 0), r'G0349_i1: no annotation; invertons without gene context'):
    fail('s18e attempt 1 lacks the no-annotation WARN')
b, a = ev['downstream']['before'], ev['downstream']['after']
if not (b.get('phava_rows', 0) > 0 and b.get('phava_left_gene') == 0 and b.get('minor_rows', 0) > 0
        and b.get('minor_locus_tag') == 0 and b.get('sv_gff', None) == ''):
    fail(f'before: {b}')
c2 = attempt('s18d_minor', 1)
if not (has(c2, r'\[SKIP\] s18d_minor G0349_i1 \(already done') and has(c2, r'\[SKIP\] s18d_minor Helper_aerob \(already done')):
    fail(f'control: s18d attempt 2 did not skip both samples: {c2}')
chk = ev.get('check_C', [])
if not (has(chk, rf'^\[OK\]\s+conda_env_bakta env {re.escape(AF)}/envs/bakta: bakta 1\.12\.2$')
        and has(chk, rf'^\[OK\]\s+conda_env_prokka env {re.escape(AF)}/envs/prokka_archaea: prokka 1\.15\.6$')
        and 'STEP C check rc=0' in ev['steps']):
    fail(f'check_annotation_env.sh after regeneration: {chk}')
if 'STEP C3 moved sv minor phava to before_reannotation' not in ev['steps']:
    fail('C3 move not recorded')
for st, i in (('s18b_sv', 1), ('s18d_minor', 2), ('s18e_phava', 1)):
    at = attempt(st, i)
    if has(at, r'G0349_i1: no annotation'):
        fail(f'{st} attempt {i + 1} still reports no annotation')
    if not has(at, rf'\[DONE\] {st} stage finished'):
        fail(f'{st} attempt {i + 1} did not finish')
done = [l for l in attempt('s18_annotate', 2) if '[DONE]' in l]
if not done:
    fail('s18_annotate attempt 3 has no DONE')
for st, i in (('s18b_sv', 1), ('s18d_minor', 2), ('s18e_phava', 1)):
    t0 = attempt(st, i)[0].split(' ', 1)[0]
    if t0 < done[-1].split(' ', 1)[0]:
        fail(f'{st} attempt {i + 1} started {t0}, before s18_annotate finished {done[-1][:20]}')
if not (a.get('phava_left_gene', 0) > 0 and a.get('minor_locus_tag', 0) > 0
        and a.get('sv_gff') == f'{RUN}/bakta/G0349_i1/G0349_i1.gff'):
    fail(f'after: {a}')
fp = ev.get('fingerprint', {})
if not fp.get('identical') or fp.get('files_before', 0) < 1000:
    fail(f'fingerprint: {fp}')
if 'jmarsh-owned under <user> run/software: 0' not in ev.get('fp_owner_line', ''):
    fail(f'owner check: {ev.get("fp_owner_line")}')
print(f'PhaVa candidates with a left gene {b["phava_left_gene"]} -> {a["phava_left_gene"]} of {a["phava_rows"]}; '
      f'minority sites with a locus tag {b["minor_locus_tag"]} -> {a["minor_locus_tag"]} of {a["minor_rows"]}; '
      f'SV GFF {b["sv_gff"]!r} -> {a["sv_gff"].rsplit("/", 1)[-1]}; {fp["files_before"]} source files unchanged')
print('G9 rerun procedure works')
