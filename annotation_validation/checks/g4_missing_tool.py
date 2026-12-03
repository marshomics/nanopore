"""G4: candidate s18 without conda_env_prokka reports the missing Prokka and does not retry."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from scen import *
bound('s18_annotate_B.sh', 'cand')
a = attempt('s18_annotate', 1)
B = re.escape(f'{AF}/envs/bakta')
for pat in (rf"\[WARN\] s18_annotate prokka is not installed in conda env '{B}' \(conda_env_prokka unset, so conda_env_bakta\): the 1 genomes routed to Prokka",
            rf"\[WARN\] s18_annotate G0349_i1: not annotated, prokka is not installed in conda env '{B}' \(conda_env_prokka unset, so conda_env_bakta\)$",
            r'\[SKIP\] s18_annotate Helper_aerob \(bakta output exists\)$',
            r'\[OK\] s18_annotate bakta: bakta \d',
            r'\[DONE\] s18_annotate stage finished with 1 per-sample failures$'):
    if not has(a, pat):
        fail(f'attempt 2 lacks {pat}')
for pat in (r'retrying without', r'G0349_i1: prokka \(', r'annotated by', r'could not be started'):
    if has(a, pat):
        fail(f'attempt 2 has {pat}')
print(f'attempt 2: {len(a)} events, Prokka missing reported once per stage and per genome')
print('G4 missing annotator reported')
