"""Collect annot_fix/gates/<case>/result.txt into evidence/gates.json."""
import json, re, sys
from pathlib import Path
AF = Path(sys.argv[1]); out = {}
for d in sorted((AF / 'gates').iterdir()):
    f = d / 'result.txt'
    if not f.exists():
        continue
    t = f.read_text().splitlines()
    rec = {'lines': t}
    m = re.match(r'GEN rc=(\d+) blob=(\S+)', t[0]); rec['gen_rc'], rec['blob'] = int(m.group(1)), m.group(2)
    rec['check_rc'] = int(next(l for l in t if l.startswith('CHECK rc=')).split('=')[1])
    rec['check_lines'] = [l[len('CHECKLINE '):] for l in t if l.startswith('CHECKLINE ')]
    rec['submit'] = {}
    for l in t:
        m = re.match(r'SUBMIT (\S+) rc=(\d+) qsub_calls=(\d+) expected=(\d+) in_order=(\S+) annot_txt=(\S+) auto_txt=(\S+)', l)
        if m:
            mode = m.group(1)
            rec['submit'][mode] = {'rc': int(m.group(2)), 'calls': int(m.group(3)), 'expected': int(m.group(4)),
                                   'in_order': m.group(5) == 'yes', 'annot_txt': m.group(6) == 'yes', 'auto_txt': m.group(7) == 'yes',
                                   'log': [x[len(f'LOG {mode} '):] for x in t if x.startswith(f'LOG {mode} ')],
                                   'stderr': [x[len(f'ERR {mode} '):] for x in t if x.startswith(f'ERR {mode} ')]}
    rec['complete'] = t[-1] == 'DONE'
    out[d.name] = rec
json.dump(out, open(AF / 'evidence' / 'gates.json', 'w'), indent=1)
print('collected', sorted(out))
