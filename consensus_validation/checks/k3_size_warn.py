'''K3: s12_collect's size check on copies of the December run's 24 consensus genomes and clustering summaries.
The expected WARN of every isolate is rebuilt here from the samplesheet, the consensus and the clustering files.'''
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import HEAD, TESTED, fail, load

res = load('consensus.json')
sw = res['sw']
LISTED = {'G0361_i1', 'G0032_i2', 'G0317_i1', 'G0416_i3', 'G0174_i2', 'V356_i4', 'G0075_i4', 'G0391_i2', 'LL_i39', 'G0065_i2',
          'Helper_aerob'}
expected = {}
for s, e in sw['expected'].items():
    if not e['bp'] < 0.5 * e['genome_length']:
        continue
    n = e['assemblies']
    m = 1 if n == 1 else max(2, (n + 2) // 4)
    top = sorted(e['failed'], key=lambda f: (-f['median'], f['cluster']))[:3]
    tops = ', '.join(f"{f['median']} bp in {f['assemblies']}" for f in top) or 'none'
    expected[s] = (f"[WARN] s12_collect {s}: consensus is {e['bp']} bp in {e['contigs']} contigs, "
                   f"{100 * e['bp'] / e['genome_length']:.1f} % of genome_length {e['genome_length']}; Autocycler passed "
                   f"{e['pass']} of {e['pass'] + e['fail']} clusters with min_assemblies {m} (automatic, {n} assemblies); "
                   f"longest failed clusters (median length, assemblies): {tops}. See README, Consensus smaller than the genome")
if len(sw['expected']) != 24 or set(expected) != LISTED:
    fail(f'{len(sw["expected"])} isolates; under half their genome_length: {sorted(expected)}')
tip = sw['logs'][TESTED]
warns = sorted(l for l in tip if l.startswith('[WARN]'))
if warns != sorted(expected.values()):
    fail('WARN lines differ:\n' + '\n'.join(sorted(set(warns) ^ set(expected.values()))))
if [l for l in tip if not l.startswith('[WARN]')] != ['[DONE] s12_collect stage finished successfully']:
    fail(f'candidate s12_collect: {[l for l in tip if not l.startswith("[WARN]")]}')
head = sw['logs'][HEAD[:7]]
if head != ['[DONE] s12_collect stage finished successfully']:
    fail(f'd4c3ed2 s12_collect (positive control): {head}')
if not (res['bind'][f'sw {HEAD[:7]} s12_collect'] and res['bind'][f'sw {TESTED} s12_collect']):
    fail('the s12_collect scripts that ran are not the ones the commits write')
print(f'candidate: {len(warns)} WARN lines, each exactly as rebuilt from the copies, for the 11 isolates under half their '
      f'genome_length and none for the other 13; d4c3ed2 on the same copies: no WARN; both scripts are the commits\' own')
print('K3 size warning exact')
