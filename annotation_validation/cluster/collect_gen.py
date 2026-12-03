"""Collect the generation regression (regen.log, files_*.txt, generated s18 scripts) into evidence/gen.json."""
import json, re, sys
from pathlib import Path
AF = Path(sys.argv[1]); R = AF / 'regen'
log = (AF / 'regen.log').read_text()
gens = {}
for m in re.finditer(r'^GEN (\S+) (\S+) rc=(\d+) scripts=(\d+) bashn_fail=(\d+) blob=(\S+)$', log, re.M):
    tree, v, rc, n, bad, blob = m.groups()
    files = dict(l.rsplit(' ', 1) for l in (R / f'files_{tree}_{v}.txt').read_text().splitlines() if l.strip())
    s18 = (R / f'{tree}_{v}' / 'submit_scripts' / 's18_annotate.sh').read_text()
    i = s18.find('run_prokka() {')
    if i < 0:
        rp = ''
    elif s18[i:i + 40].split('\n')[0].rstrip().endswith('}'):
        rp = s18[i:s18.find('\n', i)]
    else:
        rp = s18[i:s18.find('\n}\n', i) + 2]
    gens[f'{tree}_{v}'] = {
        'tree': tree, 'variant': v, 'rc': int(rc), 'scripts': int(n), 'bashn_fail': int(bad), 'blob': blob,
        'files': files, 'run_prokka': rp,
        'run_prokka_calls': len(re.findall(r'^\s*run_prokka \\$', s18, re.M)),
        'bare_prokka_calls': len(re.findall(r'^\s*prokka \\$', s18, re.M)),
    }
json.dump(gens, open(AF / 'evidence' / 'gen.json', 'w'), indent=1)
print('collected', sorted(gens))
