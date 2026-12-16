#!/usr/bin/env python3
"""Generation comparison of this release (README "Samples without a consensus", Validation).

With the same config, samplesheet and pod5 folder, the earlier tree and the tree under test write their pipelines
into the same output folder, one after the other, so that the paths in the scripts are the same. The comparison
passes when the files that differ are exactly the scripts of the stages this release changes (s13, s14, s15, s19 and
s21) and the report code s20 runs (submit_scripts/_report.py), when both trees write the same files, and when every
shell script of the tree under test passes bash -n.

Usage: gen_diff.py --new GENERATOR --old GENERATOR --config YAML --samplesheet TSV --pod5 DIR --out DIR [--python PY]
Exit 0 when the comparison passes.
"""
import argparse
import difflib
import os
import shutil
import subprocess
import sys

CHANGED = ['s13_map_reads.sh', 's14_meta_assemble.sh', 's15_bin.sh', 's19_aggregate.sh', 's21_mijamp.sh', '_report.py']


def generate(py, gen, a, run):
    cmd = [py, gen, '--pod5-dir', a.pod5, '--samplesheet', a.samplesheet, '--output-dir', run, '--config', a.config]
    p = subprocess.run(cmd, capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def tree_files(root, tree_dir):
    """Relative path -> content, with the generator's own folder written as <TREE> (scripts may name it)."""
    out = {}
    for d, _, files in os.walk(root):
        for f in files:
            p = os.path.join(d, f)
            with open(p, 'rb') as fh:
                b = fh.read()
            out[os.path.relpath(p, root)] = b.replace(tree_dir.encode(), b'<TREE>')
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--new', required=True)
    ap.add_argument('--old', required=True)
    ap.add_argument('--config', required=True)
    ap.add_argument('--samplesheet', required=True)
    ap.add_argument('--pod5', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--python', default=sys.executable)
    a = ap.parse_args()
    a.new, a.old = os.path.abspath(a.new), os.path.abspath(a.old)
    os.makedirs(a.out, exist_ok=True)
    run = os.path.join(os.path.abspath(a.out), 'run')
    res, fails = {}, 0
    for label, gen in (('old', a.old), ('new', a.new)):
        if os.path.exists(run):
            shutil.rmtree(run)
        rc, log = generate(a.python, gen, a, run)
        with open(os.path.join(a.out, f'gen_{label}.log'), 'w') as fh:
            fh.write(log)
        if rc != 0:
            print(f'FAIL  generation with the {label} tree: exit {rc} (see gen_{label}.log)')
            return 1
        res[label] = tree_files(run, os.path.dirname(gen))
        if label == 'new':
            bad = []
            for rel in sorted(res['new']):
                if rel.endswith('.sh'):
                    p = subprocess.run(['bash', '-n', os.path.join(run, rel)], capture_output=True, text=True)
                    if p.returncode != 0:
                        bad.append(rel)
            n_sh = sum(1 for r in res['new'] if r.endswith('.sh'))
            ok = not bad
            fails += not ok
            print(f'{"PASS" if ok else "FAIL"}  bash -n on the {n_sh} shell scripts of the new tree'
                  + ('' if ok else f'; failing: {", ".join(bad)}'))
        else:
            old_run = os.path.join(a.out, 'run_old')
            if os.path.exists(old_run):
                shutil.rmtree(old_run)
            shutil.move(run, old_run)
    old, new = res['old'], res['new']
    only_old = sorted(set(old) - set(new))
    only_new = sorted(set(new) - set(old))
    differ = sorted(r for r in set(old) & set(new) if old[r] != new[r])
    print(f'files: old {len(old)}, new {len(new)}; only old {len(only_old)}, only new {len(only_new)}, '
          f'differing {len(differ)}')
    with open(os.path.join(a.out, 'gen_diff.txt'), 'w') as fh:
        for r in differ:
            d = list(difflib.unified_diff(old[r].decode(errors='replace').splitlines(),
                                          new[r].decode(errors='replace').splitlines(),
                                          f'old/{r}', f'new/{r}', lineterm='', n=1))
            plus = sum(1 for x in d if x.startswith('+') and not x.startswith('+++'))
            minus = sum(1 for x in d if x.startswith('-') and not x.startswith('---'))
            print(f'  differs: {r} (+{plus} -{minus} lines)')
            fh.write('\n'.join(d) + '\n')
    ok = not only_old and not only_new
    fails += not ok
    print(f'{"PASS" if ok else "FAIL"}  the same files are written'
          + ('' if ok else f'; only old: {only_old}; only new: {only_new}'))
    names = [os.path.basename(r) for r in differ]
    extra = [r for r in differ if os.path.basename(r) not in CHANGED or not r.startswith('submit_scripts')]
    ok = not extra
    fails += not ok
    print(f'{"PASS" if ok else "FAIL"}  only the scripts of s13, s14, s15, s19 and s21 and the report code can differ'
          + ('' if ok else f'; also differing: {extra}'))
    written = [os.path.basename(r) for r in new]
    missing = [m for m in CHANGED if m in written and m not in names]
    ok = not missing
    fails += not ok
    print(f'{"PASS" if ok else "FAIL"}  each of them (where written) carries this release\'s changes'
          + ('' if ok else f'; unchanged: {missing}'))
    return 1 if fails else 0


if __name__ == '__main__':
    sys.exit(main())
