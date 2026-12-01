#!/usr/bin/env python3
"""Rule R7 criterion 2: the new generator's output against the merged HEAD's, config by config.

Every file must be byte-identical except submit_scripts/s01_basecall.sh, whose diff may only add
the two header lines of the exclusion, the gpu_memory_hint function and its one call (no line
removed or changed). With basecall_exclude_hosts: [] the header lines must be absent.

Usage: check_regression.py <gen dir> <out.tsv>
"""
import difflib, os, re, sys

gen, out = sys.argv[1:3]
HEADER = [re.compile(r'^# GPU hosts excluded from basecalling \(basecall_exclude_hosts; README "GPU hosts for basecalling"\)$'),
          re.compile(r'^#\$ -l h=(!node\d+)(&!node\d+)*$')]

def files(d):
    res = {}
    for root, _, fs in os.walk(d):
        for f in fs:
            p = os.path.join(root, f)
            res[os.path.relpath(p, d)] = p
    return res

def hint_block(lines):
    """Line indices of the gpu_memory_hint function (through its closing brace and one blank line)."""
    try:
        s = lines.index('gpu_memory_hint() {')
    except ValueError:
        return set()
    e = s
    while lines[e] != '}':
        e += 1
    if e + 1 < len(lines) and lines[e + 1] == '':
        e += 1
    return set(range(s, e + 1))

rows, fails = [], []
for cfg in ('run', 'disabled', 'run_split', 'shipped'):
    h, n = files(os.path.join(gen, 'head_' + cfg)), files(os.path.join(gen, 'new_' + cfg))
    if set(h) != set(n):
        fails.append(f'{cfg}: file sets differ: only head {sorted(set(h) - set(n))}, only new {sorted(set(n) - set(h))}')
    same = [k for k in sorted(set(h) & set(n)) if open(h[k], 'rb').read() == open(n[k], 'rb').read()]
    differ = [k for k in sorted(set(h) & set(n)) if k not in same]
    if differ != ['submit_scripts/s01_basecall.sh']:
        fails.append(f'{cfg}: files that differ: {differ}')
    a = open(h['submit_scripts/s01_basecall.sh']).read().splitlines()
    b = open(n['submit_scripts/s01_basecall.sh']).read().splitlines()
    hb = hint_block(b)
    added, removed, header, calls, hint = [], [], 0, 0, 0
    for tag, i1, i2, j1, j2 in difflib.SequenceMatcher(None, a, b, autojunk=False).get_opcodes():
        if tag in ('replace', 'delete'):
            removed += a[i1:i2]
        if tag in ('replace', 'insert'):
            for j in range(j1, j2):
                line = b[j]
                if any(p.match(line) for p in HEADER):
                    header += 1
                elif j in hb:
                    hint += 1
                elif line.strip() == 'gpu_memory_hint':
                    calls += 1
                else:
                    added.append(line)
    ok = not removed and not added and header == 2 and calls == 1 and hint == len(hb) and hint > 0
    if not ok:
        fails.append(f'{cfg}: s01 diff: removed={removed[:3]} other_added={added[:3]} header={header} calls={calls} hint={hint}/{len(hb)}')
    rows.append([cfg, str(len(h)), str(len(same)), ','.join(differ), str(header), str(hint), str(calls), str(len(removed)), str(len(added)), 'ok' if ok else 'FAIL'])

# With basecall_exclude_hosts: [] there is no header line, but the hint function is there.
for lab in ('new_empty', 'new_single12_empty'):
    s = open(os.path.join(gen, lab, 'submit_scripts', 's01_basecall.sh')).read().splitlines()
    nh = sum(1 for line in s if any(p.match(line) for p in HEADER))
    nf = s.count('gpu_memory_hint() {')
    ok = nh == 0 and nf == 1
    if not ok:
        fails.append(f'{lab}: header lines {nh}, hint functions {nf}')
    rows.append([lab, '-', '-', '-', str(nh), 'present' if nf == 1 else 'absent', '-', '-', '-', 'ok' if ok else 'FAIL'])

with open(out, 'w') as fh:
    fh.write('config\tfiles\tidentical\tdiffering\theader_lines_added\thint_lines_added\thint_calls_added\tlines_removed\tother_lines_added\tresult\n')
    for r in rows:
        fh.write('\t'.join(r) + '\n')
for r in rows:
    print('\t'.join(r))
print(f'failures={len(fails)}')
for f in fails:
    print('FAIL', f)
sys.exit(1 if fails else 0)
