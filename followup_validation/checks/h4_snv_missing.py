'''H4: s18c_snv with dorado 2.2.0 and the shared models folder: 9c08bb4, 7eb6945 and the candidate; the WARN's reason.'''
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from fu import *
tip = CAND[:7]
bound('SA', '9c08bb4'); bound('SB2', '7eb6945'); bound('SB3', tip)
h = ev['snv']['snv_head']['comparisons']
if len(h) != 2 or not all(c['download_failed'] and c['status'] == 'failed' and not c['done'] for c in h.values()):
    fail(f'positive control: 9c08bb4 comparisons {h}')
REASON = 'curl: (6) Could not resolve host: cdn.oxfordnanoportal.com'
a = attempts('snv_t3', 's18c_snv')[0]
warns = [l for l in a if '[WARN]' in l]
pat = (rf'dorado 2\.2\.0\S* needs the polishing model {re.escape(MODEL22)}, which is not in {re.escape(SHARED)} \(polish_models_dir\), '
       rf'and downloading it on this node failed \({re.escape(REASON)}\); comparisons not run\. On a machine with internet run: \S+/dorado download '
       rf'--model {re.escape(MODEL22)} --models-directory {re.escape(SHARED)}, then submit s18c_snv again$')
if len(warns) != 1 or not re.search(pat, warns[0]) or ev['cr']['snv_t3']:
    fail(f"candidate WARNs {warns}, carriage returns in its log: {ev['cr']['snv_t3']}")
if has(a, r'self__\w+(: | failed)') or not has(a, r'\[DONE\] s18c_snv stage finished with 1 per-sample failures'):
    fail(f'candidate attempt {a}')
if has(a, r'\[OK\] s18c_snv results:'):  # collect, after which .complete is written, did not run
    fail('candidate ran the collect step')
if secs(a) > 120:
    fail(f'candidate took {secs(a)} s')
old = [l for l in attempts('snv_tip', 's18c_snv')[0] if '[WARN]' in l]
if len(old) != 1 or '\r' not in old[0] or '--:--:--' not in old[0] or not ev['cr']['snv_tip']:
    fail(f'positive control: 7eb6945 WARN {old}')
# the reason with stub download logs, through the ensure_polish_model of the bound scripts
def cases(t, step):
    fn = [l for l in ev['reason_test'][t] if l.startswith('FUNCTION ')]
    if len(fn) != 1 or f"script_sha={ev['bind'][step]['saved_sha']}" not in fn[0]:
        fail(f'reason test {t}: not the function of {step}: {fn}')
    return {l.split('\t')[1]: l.split('\t', 7) for l in ev['reason_test'][t] if l.startswith('REASON\t')}   # the reason may hold tabs
new, prev = cases(tip, 'SB3'), cases('7eb6945', 'SB2')
NOMSG = 'no message, see <run>/polish_model_download.log'
expect = {'real_offline': REASON, 'progress_timeout': 'curl: (28) Failed to connect to cdn.oxfordnanoportal.com port 443 after 2001 ms: Timeout was reached',
          'dorado_error': '[2026-12-03 10:13:08.200] [error] Failed to download model: dna_x', 'empty': NOMSG, 'long': 'E' * 200, 'meter_only': NOMSG}
for k, want in expect.items():
    r = new.get(k)
    if not r or r[2:6] != ['warn=1', 'cr=0', 'fails=1', 'download_log=same'] or r[7] != want:
        fail(f'reason {k}: {r}')
with_cr = sorted(k for k, r in prev.items() if r[3] != 'cr=0')
if (with_cr != ['meter_only', 'progress_timeout', 'real_offline'] or '--:--:--' not in prev['progress_timeout'][7]
        or 'Timeout was reached' in prev['progress_timeout'][7] or prev['empty'][7] != ''):
    fail(f'positive control: 7eb6945 reasons {prev}')
print(f"9c08bb4: {len(h)} comparisons failed on the download; candidate: one WARN with the reason '{REASON}', no comparison, "
      f"{secs(a):.0f} s, no carriage return (7eb6945: curl's meter and a carriage return in the WARN); stub logs: {len(expect)} kinds "
      f"give the message without the meter (7eb6945: meter in {len(with_cr)}, curl's timeout error cut to '{prev['progress_timeout'][7][-42:]}', "
      f"empty reason for an empty log)")
print('H4 missing model reported once')
