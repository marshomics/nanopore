'''H9: minority variants without annotation: engines, stage, report table.'''
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from fu import *
from common import cand_text
tree_ok('9c08bb4', ('minor_variants.py',)); tree_ok('ff04049', ('minor_variants.py',))
if ev['trees']['ff04049']['minor_variants.py'] != cand_blob('minor_variants.py'):
    fail('the engine run is not the candidate engine')
if [l for l in ev['minor_engine_log'] if l.startswith('RUN') and not l.endswith('rc=0')]:
    fail(f"engine runs failed: {ev['minor_engine_log']}")
me = ev['minor_engine']; h0, c0, h1, c1 = (me[k] for k in ('9c08bb4_nogff', 'ff04049_nogff', '9c08bb4_gff', 'ff04049_gff'))
if not (h0['n'] > 0 and h0['effects'] == {'intergenic': h0['n']} and h0['locus_tags'] == 0):
    fail(f'positive control: 9c08bb4 without GFF {h0}')
if not (c0['n'] == h0['n'] and c0['effects'] == {'no_annotation': c0['n']} and c0['locus_tags'] == 0):
    fail(f'candidate without GFF {c0}')
if not all(g.startswith('unannotated [no_annotation x') for g in c0['groups_genes']) or not c0['groups_genes']:
    fail(f"groups {c0['groups_genes']}")
if not (c1['sites_sha'] == h1['sites_sha'] and c1['groups_sha'] == h1['groups_sha'] and 'no_annotation' not in c1['effects'] and c1['locus_tags'] > 0):
    fail('with the GFF the candidate differs from 9c08bb4')
if (h0['engine_version'], c0['engine_version']) != (['1.1'], ['1.2']):
    fail(f"engine versions {h0['engine_version']} {c0['engine_version']}")
bound('MB3', CAND[:7])
a = attempts('minor_t3', 's18d_minor')[0]
w = [l for l in a if 'no annotation GFF' in l]
if len(w) != 1 or not w[0].endswith('[WARN] s18d_minor G0349_i1: no annotation GFF; effects will read no_annotation') or not has(a, r'\[DONE\] s18d_minor stage finished successfully'):
    fail(f'stage: {a}')
ms = ev['minor_stage']
if ms['G0349_i1']['effects'] != {'no_annotation': ms['G0349_i1']['n']} or 'no_annotation' in ms['Helper_aerob']['effects']:
    fail(f'stage outputs {ms}')
ns = {'__name__': 'report'}
exec(compile(__import__('re').search(r"REPORT_SMALLVAR_PY = r'''(.*?)'''", cand_text('generate_pipeline.py').decode(), re.S).group(1), 'report', 'exec'), ns)
import pandas as pd
x = pd.DataFrame([dict(sample='G0349_i1', locus_tag='', gene='', product='', status='called', effect='no_annotation', fraction='0.05', aa_change='')] * 3)
t = ns['minor_gene_table'](x)
if len(t) != 1 or 'no_annotation' not in t.iloc[0]['effects']:
    fail(f'report table {t.to_dict("records")}')
print(f"G0349_i1 without annotation: {h0['n']} sites intergenic at 9c08bb4, no_annotation in the candidate (groups 'unannotated [no_annotation xN]'); "
      f"with the Prokka GFF sites.tsv and groups.tsv identical; stage WARN for G0349_i1 only; report effects '{t.iloc[0]['effects']}'")
print('H9 minor labels correct')
