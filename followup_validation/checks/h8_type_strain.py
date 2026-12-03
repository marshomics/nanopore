'''H8: s18_annotate's type-strain DB lines, 9c08bb4 vs the candidate.'''
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from fu import *
bound('TA', '9c08bb4'); bound('TB3', CAND[:7]); bound('TC3', CAND[:7])
h = attempts('ts_head', 's18_annotate')[0]
if not (has(h, r'\[OK\] s18_annotate type_strain_db: none found — annotating without --proteins$')
        and has(h, r'\[WARN\] s18_annotate no type-strain DB found — annotating WITHOUT --proteins\.')):
    fail(f'positive control: 9c08bb4 {h}')
a, b = attempts('ts_t3', 's18_annotate')[:2]
if not has(a, r'\[OK\] s18_annotate type_strain_db: none found$') or not has(a, r'\[OK\] s18_annotate no type-strain DB found; all 2 genomes have reference_proteins from the samplesheet$'):
    fail(f'candidate, all with references: {a}')
if has(a, r'(?i)without --proteins') or has(a, r'\[WARN\].*type-strain DB'):
    fail('candidate still says genomes go without --proteins')
if not has(b, r'\[WARN\] s18_annotate no type-strain DB found, so the 1 of 2 genomes without reference_proteins in the samplesheet are annotated without --proteins\.'):
    fail(f'candidate, Helper_aerob without reference: {b}')
plan = ev['plans']['ts_t3']
if plan.get('Helper_aerob') != 'none' or plan.get('G0349_i1') == 'none':
    fail(f'plan sources {plan}')
print("9c08bb4: 'annotating WITHOUT --proteins' with both references set; candidate: OK line (all 2 have references), "
      "and a WARN for the 1 of 2 genomes once Helper_aerob's reference is removed")
print('H8 type-strain message accurate')
