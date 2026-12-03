'''H2: the candidate probe (polish_tools.py of the tip) with real dorado, offline compute node and online login node.'''
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from fu import *
tip = CAND[:7]
tree_ok(tip, ('polish_tools.py',))
pc = ev['probe_compute_t3']
if 'DNS none' not in pc:
    fail('the compute node resolved the download host; not an offline test')
rows = {l.split('\t')[1]: l.split('\t') for l in pc if l.startswith('PROBE\t')}
want = {'d22_shared': ('1', f'MISSING {MODEL22} {SHARED}'), 'd21_shared': ('0', f'OK {MODEL21} {SHARED}/{MODEL21}'),
        'd22_v2': ('0', f'OK {MODEL22} {AF2}/models_v2/{MODEL22}'), 'd22_empty': ('1', f'MISSING {MODEL22} {AF2}/probe3/empty_models')}
for k, (rc, out) in want.items():
    r = rows.get(k)
    if not r or r[2] != rc or r[5] != out or float(r[3]) >= 30:
        fail(f'compute probe {k}: {r}')
if not rows.get('missing_dorado') or rows['missing_dorado'][2] != '2' or not rows['missing_dorado'][5].startswith('ERROR dorado not found'):
    fail(f"missing dorado: {rows.get('missing_dorado')}")
for k in ('TMPLEFT_BEFORE 0', 'TMPLEFT_AFTER 0', 'EMPTY_AFTER 0', 'QUICKCHECK ok', 'RECORDS 0'):
    if k not in pc:
        fail(f'compute probe lacks {k}')
if not any(l == 'HDR\t@RG\tID:probe\tPL:ONT\tDS:basecall_model=dna_r10.4.1_e8.2_400bps_sup@v5.2.0\tSM:probe' for l in pc):
    fail('samtools does not read the probe BAM header')
pl = ev['probe_login_t3'][-1]
m = re.match(r'LOGIN host=(\S+) rc=(\d+) secs=([\d.]+) entries_after=(\d+) dns=(\S+) :: (.*)$', pl)
if not m or m.group(5) != 'resolves' or m.group(2) != '1' or m.group(4) != '0' or m.group(6) != f'MISSING {MODEL22} {AF2}/login_empty_{tip}':
    fail(f'login probe: {pl}')
ms = ev['models_shared']
if not ms['identical_except_root'] or ms['entries_before'] != ms['entries_after']:
    fail(f'shared models folder changed: {ms}')
secs = {k: rows[k][3] for k in want}
print(f"dorado 2.2.0 needs {MODEL22} (missing from the shared folder), 2.1.2 finds {MODEL21}; probe times {secs} s; "
      f"login node with internet: MISSING in {m.group(3)} s, folder still empty; shared folder: {ms['entries_after']} entries unchanged")
print('H2 real dorado probe correct')
