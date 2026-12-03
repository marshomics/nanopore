"""G6: rerunning the candidate s18 skips both genomes."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from scen import *
bound('s18_annotate_D.sh', 'cand')
a = attempt('s18_annotate', 3)
for pat in (r'\[SKIP\] s18_annotate G0349_i1 \(prokka output exists\)$', r'\[SKIP\] s18_annotate Helper_aerob \(bakta output exists\)$',
            r'\[DONE\] s18_annotate stage finished successfully$'):
    if not has(a, pat):
        fail(f'attempt 4 lacks {pat}')
for pat in (r': prokka \(', r': bakta \(', r'annotated by'):
    if has(a, pat):
        fail(f'attempt 4 has {pat}')
# the one WARN allowed is the type-strain-DB line, which HEAD prints identically (attempt 1)
ts = 'no type-strain DB found'
warns = [l.split(' ', 1)[1] for l in a if '[WARN]' in l]
head_ts = [l.split(' ', 1)[1] for l in attempt('s18_annotate', 0) if '[WARN]' in l and ts in l]
if [w for w in warns if ts not in w] or len(head_ts) != 1 or [w for w in warns if ts in w] != head_ts:
    fail(f'attempt 4 WARNs {warns} (HEAD type-strain line {head_ts})')
print(f'attempt 4: {len(a)} events, both genomes skipped')
print('G6 rerun skips')
