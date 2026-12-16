#!/usr/bin/env python3
"""Generation comparison of this release (README "A bin as the consensus (s17b_bin_consensus)", Validation).

With the same config, samplesheet and pod5 folder, the earlier tree and the tree under test write their pipelines into
the same output folder, one after the other, so that the paths in the scripts are the same. Then again with
bin_consensus: false. The comparison passes when
  - with bin_consensus at its default, the tree under test writes exactly two files more (the s17b script and its
    helper) and the files that differ are exactly those this release changes on purpose, each with this release's
    change in it;
  - with bin_consensus: false it writes no s17b script, submit_all.sh is the earlier tree's, and the files that differ
    are the same ones except submit_all.sh;
  - every shell script of the tree under test passes bash -n.

Usage: gen_diff.py --new GENERATOR --old GENERATOR --config YAML --samplesheet TSV --pod5 DIR --out DIR [--python PY]
Exit 0 when the comparison passes.
"""
import argparse
import difflib
import os
import shutil
import subprocess
import sys

NEW_FILES = ["submit_scripts/s17b_bin_consensus.sh", "submit_scripts/_bin_consensus.py"]
# file -> a text that this release puts in it
CHANGED = {
    "submit_all.sh": "qsub s17b_bin_consensus.sh",
    "submit_scripts/s12b_polish.sh": "s17b_record",
    "submit_scripts/s18_annotate.sh": "--bin-consensus",
    "submit_scripts/s19_aggregate.sh": "source_bin",
    "submit_scripts/_report.py": "def bin_consensus_installed",
    "submit_scripts/_report_smallvar.py": "s17b_bin_consensus",
    "submit_scripts/_resolve_annotation_plan.py": "--out-excluded",
}


def generate(py, gen, a, cfg, run):
    cmd = [py, gen, "--pod5-dir", a.pod5, "--samplesheet", a.samplesheet, "--output-dir", run, "--config", cfg]
    p = subprocess.run(cmd, capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def tree_files(root, tree_dir):
    """Relative path -> content, with the generator's own folder written as <TREE> (scripts may name it)."""
    out = {}
    for d, _, files in os.walk(root):
        for f in files:
            p = os.path.join(d, f)
            with open(p, "rb") as fh:
                b = fh.read()
            out[os.path.relpath(p, root)] = b.replace(tree_dir.encode(), b"<TREE>")
    return out


def compare(a, cfg, tag):
    run = os.path.join(os.path.abspath(a.out), "run")
    res = {}
    for label, gen in (("old", a.old), ("new", a.new)):
        if os.path.exists(run):
            shutil.rmtree(run)
        rc, log = generate(a.python, gen, a, cfg, run)
        with open(os.path.join(a.out, f"gen_{tag}_{label}.log"), "w") as fh:
            fh.write(log)
        if rc != 0:
            print(f"FAIL  {tag}: generation with the {label} tree: exit {rc} (see gen_{tag}_{label}.log)")
            return None
        res[label] = tree_files(run, os.path.dirname(gen))
        if label == "new":
            bad = [rel for rel in sorted(res["new"]) if rel.endswith(".sh") and
                   subprocess.run(["bash", "-n", os.path.join(run, rel)], capture_output=True).returncode != 0]
            res["bash_bad"], res["n_sh"] = bad, sum(1 for r in res["new"] if r.endswith(".sh"))
        keep = os.path.join(a.out, f"run_{tag}_{label}")
        if os.path.exists(keep):
            shutil.rmtree(keep)
        shutil.move(run, keep)
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    for k in ("--new", "--old", "--config", "--samplesheet", "--pod5", "--out"):
        ap.add_argument(k, required=True)
    ap.add_argument("--python", default=sys.executable)
    a = ap.parse_args()
    a.new, a.old = os.path.abspath(a.new), os.path.abspath(a.old)
    os.makedirs(a.out, exist_ok=True)
    import yaml
    cfg_off = os.path.join(os.path.abspath(a.out), "config_bin_consensus_false.yaml")
    c = yaml.safe_load(open(a.config))
    c["bin_consensus"] = False
    with open(cfg_off, "w") as fh:
        yaml.safe_dump(c, fh, sort_keys=False)
    fails = 0
    for tag, cfg in (("default", a.config), ("off", cfg_off)):
        r = compare(a, cfg, tag)
        if r is None:
            return 1
        old, new = r["old"], r["new"]
        only_old, only_new = sorted(set(old) - set(new)), sorted(set(new) - set(old))
        differs = sorted(x for x in set(old) & set(new) if old[x] != new[x])
        print(f"{tag}: files: old {len(old)}, new {len(new)}; only old {len(only_old)}, only new {len(only_new)}, "
              f"differ {len(differs)}, same {len(set(old) & set(new)) - len(differs)}")
        for x in differs:
            d = list(difflib.unified_diff(old[x].decode(errors="replace").splitlines(),
                                          new[x].decode(errors="replace").splitlines(), lineterm="", n=0))
            plus = sum(1 for l in d if l.startswith("+") and not l.startswith("+++"))
            minus = sum(1 for l in d if l.startswith("-") and not l.startswith("---"))
            print(f"  differs: {x} (+{plus} -{minus} lines)")
        for x in only_new:
            print(f"  only new: {x}")
        for x in only_old:
            print(f"  only old: {x}")
        want_new = sorted(NEW_FILES) if tag == "default" else []
        want_diff = sorted(CHANGED) if tag == "default" else sorted(k for k in CHANGED if k != "submit_all.sh")
        checks = [
            (f"{tag}: the files only the new tree writes are {want_new or 'none'}", only_new == want_new and not only_old),
            (f"{tag}: the files that differ are exactly the declared ones", differs == want_diff),
            (f"{tag}: each differing file carries this release's change",
             all(CHANGED[x].encode() in new[x] and CHANGED[x].encode() not in old[x] for x in differs if x in CHANGED)),
            (f"{tag}: bash -n on the {r['n_sh']} shell scripts of the new tree", not r["bash_bad"]),
        ]
        for name, ok in checks:
            fails += not ok
            print(f"{'PASS' if ok else 'FAIL'}  {name}" + ("" if ok else f"; differs={differs}; only_new={only_new}; "
                                                              f"only_old={only_old}; bash_bad={r['bash_bad']}"))
    return 0 if fails == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
