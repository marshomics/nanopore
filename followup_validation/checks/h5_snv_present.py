'''H5: s18c_snv with the model: the candidate completes (dorado 2.2.0 and 2.1.2); ff04049 fails on variants.vcf.'''
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from fu import *
tip = CAND[:7]
bound('SC', 'ff04049'); bound('SC3', tip); bound('SD3', tip)
c = ev['snv']['snv_cand']['comparisons']
if len(c) != 2 or not all(x['status'] == 'failed' and 'variants.vcf' in x['log_tail'] and 'variants.vcf.gz' in x['dorado_files']
                          and 'variants.vcf' not in x['dorado_files'] for x in c.values()):
    fail(f'positive control: ff04049 with the model {c}')
for run, model, vcf in (('snv_t3', MODEL22, 'variants.vcf.gz'), ('snv_d21_t3', MODEL21, 'variants.vcf')):
    s = ev['snv'][run]; a = attempts(run, 's18c_snv')[-1]
    if not has(a, rf'\[OK\] s18c_snv dorado polishing model {re.escape(model)} '):
        fail(f'{run}: model not logged OK')
    if has(a, r'\[WARN\]') or not has(a, r'\[DONE\] s18c_snv stage finished successfully') or not s['complete']:
        fail(f'{run}: attempt {a}')
    if len(s['comparisons']) != 2 or not all(x['status'] == 'ok' and x['done'] and x['calls_tsv'] and vcf in x['dorado_files']
                                             for x in s['comparisons'].values()):
        fail(f"{run}: comparisons {s['comparisons']}")
print('ff04049: 2 comparisons failed opening variants.vcf (dorado 2.2.0 writes variants.vcf.gz); candidate: '
      + '; '.join(f"{r} {', '.join(k + ' ' + str(v['n_calls']) + ' calls' for k, v in ev['snv'][r]['comparisons'].items())}" for r in ('snv_t3', 'snv_d21_t3')))
print('H5 SNV runs with the model')
