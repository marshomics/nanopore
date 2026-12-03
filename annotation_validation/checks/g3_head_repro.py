"""G3: HEAD-generated s18 reproduces the December run's failure in the test run (positive control)."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from scen import *
bound('s18_A.sh', 'head')
a = attempt('s18_annotate', 0)
for pat in (r'\[WARN\] s18_annotate G0349_i1: prokka failed \(rc=127\) with --proteins; retrying without it$',
            r'\[WARN\] s18_annotate G0349_i1: prokka failed \(rc=127\)$',
            r'\[OK\] s18_annotate Helper_aerob annotated by bakta$'):
    if not has(a, pat):
        fail(f'attempt 1 lacks {pat}')
up = ev['outputs'].get('helper_userprotein', 0)
if up <= 0:
    fail('Helper_aerob has no UserProtein hits')
print(f'Helper_aerob: {up} UserProtein hits of {ev["outputs"].get("helper_cds")} CDS; G0349_i1 failed with rc 127 twice')
print('G3 failure reproduced')
