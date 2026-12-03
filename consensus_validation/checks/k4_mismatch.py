'''K4: s09_cluster with autocycler_min_assemblies set while the old clustering/ is in place.'''
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import fail, load

res = load('consensus.json')
k4 = res['k4']
lines = [l for l in k4['s09'] if not l.startswith('[START]')]
want = ['[SKIP] s09_cluster G0349_i1 (clustering/ exists)']
for s, n in (('G0032_i2', 3), ('G0065_i2', 3), ('G0361_i1', 5)):
    want.append(f'[WARN] s09_cluster {s}: clustering/ was made with min_assemblies automatic, but autocycler_min_assemblies '
                f'sets {n}; it is kept as it is. To cluster it again, see README, Consensus smaller than the genome')
want.append('[DONE] s09_cluster stage finished successfully')
if lines != want:
    fail('s09 lines:\n' + '\n'.join(lines))
if not k4['snap_unchanged'] or k4['snap_files'] < 2000:
    fail(f'clustering, consensus or the control\'s files changed ({k4["snap_files"]} files)')
if not res['bind']['k4 s09_cluster']:
    fail('the s09_cluster.sh that ran is not the one the candidate writes')
print(f'one WARN per configured sample naming automatic and the configured minimum, G0349_i1 skipped without WARN; '
      f'{k4["snap_files"]} files of the clustering, consensus and control unchanged (no re-clustering, no stamp)')
print('K4 stale clustering reported')
