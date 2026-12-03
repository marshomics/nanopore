'''H6: s12b_polish (review mode): 9c08bb4, ff04049 and the candidate.'''
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from fu import *
tip = CAND[:7]
bound('PA', '9c08bb4'); bound('PC', 'ff04049'); bound('PB3', tip); bound('PC3', tip); bound('PD3', tip)
h = ev['polish']['pol_head']
if not all(h[s].get('tmp', {}).get('download_failed') for s in ('G0349_i1', 'Helper_aerob')):
    fail(f'positive control: 9c08bb4 {h}')
if sum('polishing failed' in l for l in attempts('pol_head', 's12b_polish')[0]) != 2:
    fail('9c08bb4 should fail both samples')
# ff04049 with the model: dorado wrote variants.vcf.gz only; no change table from the VCF; both samples fail
p = ev['polish']['pol_cand']
if sum('polishing failed' in l for l in attempts('pol_cand', 's12b_polish')[-1]) != 2:
    fail('ff04049 with the model should fail both samples')
for s in ('G0349_i1', 'Helper_aerob'):
    t = p[s].get('tmp', {})
    if 'variants.vcf.gz' not in t.get('dorado_files', []) or 'variants.vcf' in t['dorado_files'] or t['source'] == 'dorado_vcf':
        fail(f'positive control: ff04049 {s} {t}')
g, e = p['G0349_i1']['tmp'], p['Helper_aerob']['tmp']
if not (g['source'] == 'alignment' and g['info'] and any("G0349_i1.tmp/dorado/variants.vcf': No such file" in l for l in p['cannot_stat'])):
    fail(f"positive control: ff04049 G0349_i1 {g} {p['cannot_stat']}")
if not (e['source'] is None and not e['info'] and 'cannot derive an exact change list' in (e['log_last'] or '')):
    fail(f'positive control: ff04049 Helper_aerob {e}')
# the candidate without the model: one WARN with a clean reason, no sample polished
b = attempts('pol_t3', 's12b_polish')[0]
warns = [l for l in b if '[WARN]' in l]
if (len(warns) != 1 or MODEL22 not in warns[0] or '(curl: (6) Could not resolve host: cdn.oxfordnanoportal.com); consensus genomes left unpolished.' not in warns[0]
        or has(b, r's12b_polish \S+ polished at|s12b_polish \S+: polishing failed') or ev['cr']['pol_t3']):
    fail(f'candidate without the model: {b}')
for run, model in (('pol_t3', MODEL22), ('pol_d21_t3', MODEL21)):
    a = attempts(run, 's12b_polish')[-1]
    if not has(a, rf'\[OK\] s12b_polish dorado polishing model {re.escape(model)} ') or has(a, r'\[WARN\]'):
        fail(f'{run}: {a}')
    for s in ('G0349_i1', 'Helper_aerob'):
        x = ev['polish'][run][s].get('final', {})
        if not (has(a, rf'\[OK\] s12b_polish {s} polished at 100x for review') and x.get('source') == 'dorado_vcf' and x.get('vcf_plain') and x.get('info')):
            fail(f'{run} {s}: {x}')
print("9c08bb4: both samples failed on the download; ff04049 with the model: G0349_i1's change table from the alignment, then "
      "'cp: cannot stat .../variants.vcf', Helper_aerob without a change table (its polished contig aligns in 2 pieces); "
      "candidate: one WARN without the model (reason curl: (6) ...), both samples polished with dorado 2.2.0 (@v2.0) and 2.1.2 (_v5.0.0), "
      "change tables from the VCF")
print('H6 s12b checks the model')
