#!/usr/bin/env python3
"""Tests of the follow-up fixes after d5a8edd (bin_followup_validation/README.md).

Part 1, generation: the earlier tree and the tree under test write their pipelines into the same folder, one after
the other (so that the paths in the scripts are the same), for each --config. Passes when only s15_bin.sh and
s21_mijamp.sh differ; s15's diff adds one '--seed 1' line to each metabat2 call and nothing else; s21's diff turns
each BAM lookup into find -L and adds two comment lines before it, and nothing else; metabat_seed 0 and 7 give
--seed 0 and --seed 7; -1, 1.5, "x" and true stop the generator with a message naming metabat_seed; every shell
script of the tree under test passes bash -n.
Part 2, s21's BAM lookup: the lookup line of each tree's s21_mijamp.sh (its first sample), run by bash on fixture
folders: a BAM that is a regular file, a link to one in bams/, a link to one in a folder below bams/, a broken link.
Part 3, block 1 of the README's "A run made before this version" (Samples without a consensus), taken from each
tree's README.md and run verbatim by bash (only <output-dir> replaced) on three fixture runs; and the README's code
blocks of both trees compared.

Usage: test_followup.py --tree NEW --old OLD --config YAML [--config YAML ...] --samplesheet TSV --pod5 DIR
                        --work DIR [--python PY]
Exit 0 when every check passes.
"""
import argparse
import difflib
import filecmp
import fnmatch
import hashlib
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import yaml

RESULTS = []


def check(ok, what):
    RESULTS.append(bool(ok))
    print(("PASS  " if ok else "FAIL  ") + what, flush=True)


def generate(py, tree, cfg, ss, pod5, out):
    if out.exists():
        shutil.rmtree(out)
    p = subprocess.run([py, str(tree / "generate_pipeline.py"), "--pod5-dir", str(pod5), "--samplesheet", str(ss),
                        "--output-dir", str(out), "--config", str(cfg)], capture_output=True, text=True,
                       env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
    return p.returncode, p.stdout + p.stderr


def files(d):
    return {str(p.relative_to(d)) for p in d.rglob("*") if p.is_file()}


def changed_lines(a, b):
    """lines removed from a and lines added in b"""
    rem, add = [], []
    for line in difflib.unified_diff(a.splitlines(), b.splitlines(), lineterm="", n=0):
        if line.startswith(("---", "+++", "@@")):
            continue
        (rem if line.startswith("-") else add).append(line[1:])
    return rem, add


def part1(a, work):
    runs = {}
    for i, cfgp in enumerate(a.config, 1):
        tag = f"config {i}"
        w = work / f"gen{i}"
        w.mkdir(parents=True, exist_ok=True)
        res = {}
        for name, tree in (("old", a.old), ("new", a.tree)):
            rc, log = generate(a.python, tree, cfgp, a.samplesheet, a.pod5, w / "run")
            check(rc == 0, f"{tag} ({cfgp}): the {'earlier tree' if name == 'old' else 'tree under test'} generates"
                  f" (rc {rc})" + ("" if rc == 0 else f": {log[-400:]}"))
            if rc != 0:
                return runs
            dst = w / f"run_{name}"
            if dst.exists():
                shutil.rmtree(dst)
            shutil.move(str(w / "run"), str(dst))
            res[name] = dst
        fo, fn = files(res["old"]), files(res["new"])
        check(fo == fn, f"{tag}: both trees write the same {len(fn)} files"
              + ("" if fo == fn else f"; only earlier {sorted(fo - fn)[:5]}, only new {sorted(fn - fo)[:5]}"))
        differ = sorted(f for f in fo & fn if not filecmp.cmp(res["old"] / f, res["new"] / f, shallow=False))
        want = ["submit_scripts/s15_bin.sh", "submit_scripts/s21_mijamp.sh"]
        check(differ == want, f"{tag}: the files that differ are {differ}")
        s15o, s15n = (res["old"] / want[0]).read_text(), (res["new"] / want[0]).read_text()
        calls = len(re.findall(r"^\s*metabat2 \\$", s15n, re.M))
        rem, add = changed_lines(s15o, s15n)
        check(calls >= 1 and not rem and [x.strip() for x in add] == ["--seed 1 \\"] * calls,
              f"{tag}: s15_bin.sh: {calls} metabat2 calls, each with one added line '--seed 1 \\'; "
              f"{len(rem)} lines removed, {len(add)} added")
        rem, add = changed_lines((res["old"] / want[1]).read_text(), (res["new"] / want[1]).read_text())
        n = len([x for x in rem if "bam_file=$(find " in x])
        ok = (n >= 1 and len(rem) == n and all(x.replace("$(find ", "$(find -L ", 1) in add for x in rem)
              and len(add) == 3 * n and sum(x.strip().startswith("#") for x in add) == 2 * n)
        check(ok, f"{tag}: s21_mijamp.sh: {n} BAM lookups now find -L, each with two comment lines; "
                  f"{len(rem)} lines removed, {len(add)} added")
        sh = sorted(res["new"].rglob("*.sh"))
        bad = [str(p.relative_to(res["new"])) for p in sh
               if subprocess.run(["bash", "-n", str(p)], capture_output=True).returncode != 0]
        check(sh and not bad, f"{tag}: bash -n passes on all {len(sh)} shell scripts of the tree under test"
              + ("" if not bad else f"; fails {bad[:5]}"))
        runs[i] = res
    base = yaml.safe_load(Path(a.config[0]).read_text())
    for val in (0, 7):
        cp = work / f"cfg_seed_{val}.yaml"
        cp.write_text(yaml.safe_dump(dict(base, metabat_seed=val), sort_keys=False))
        out = work / f"seed_{val}"
        rc, log = generate(a.python, a.tree, cp, a.samplesheet, a.pod5, out)
        seeds = re.findall(r"--seed (\S+) \\", (out / "submit_scripts" / "s15_bin.sh").read_text()) if rc == 0 else []
        check(rc == 0 and seeds and set(seeds) == {str(val)},
              f"metabat_seed: {val} gives --seed {val} in every metabat2 call ({len(seeds)} calls: {sorted(set(seeds))})")
    for val in (-1, 1.5, "x", True):
        cp = work / "cfg_seed_bad.yaml"
        cp.write_text(yaml.safe_dump(dict(base, metabat_seed=val), sort_keys=False))
        rc, log = generate(a.python, a.tree, cp, a.samplesheet, a.pod5, work / "seed_bad")
        last = log.strip().splitlines()[-1][:120] if log.strip() else ""
        check(rc != 0 and "metabat_seed" in log, f"metabat_seed: {val!r} stops the generator (rc {rc}): {last}")
    return runs


def part2(runs, work):
    if not runs:
        check(False, "s21 lookup: no generated run to take the lookup line from")
        return
    res = runs[min(runs)]
    fx = work / "lookup"
    if fx.exists():
        shutil.rmtree(fx)
    store = fx / "store"
    store.mkdir(parents=True)
    (store / "real.bam").write_bytes(b"BAM\x01")
    lines = {}
    for name in ("old", "new"):
        m = re.search(r"^\s*(bam_file=\$\(find .*)$", (res[name] / "submit_scripts" / "s21_mijamp.sh").read_text(), re.M)
        lines[name] = m.group(1)
    m = re.search(r'bam_file=\$\(find (?:-L )?(\S+) -type f \\\( -name "([^"]+)"', lines["new"])
    bams, pat = m.group(1), m.group(2)
    fname = "run_" + pat.strip("*").replace("*", "")
    check(fnmatch.fnmatch(fname, pat), f"s21 lookup: fixture file name {fname} matches the first sample's pattern {pat}")
    cases = {}
    for case, rel, kind in (("regular file", fname, "file"), ("link in bams/", fname, "link"),
                            ("link in a folder below bams/", f"sub/{fname}", "link"), ("broken link", fname, "broken")):
        d = fx / case.replace(" ", "_").replace("/", "") / "bams"
        p = d / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        if kind == "file":
            p.write_bytes(b"BAM\x01")
        else:
            p.symlink_to(store / ("real.bam" if kind == "link" else "missing.bam"))
        cases[case] = (d, p)
    expect = {"new": {"regular file": True, "link in bams/": True, "link in a folder below bams/": True,
                      "broken link": False},
              "old": {"regular file": True, "link in bams/": False, "link in a folder below bams/": False,
                      "broken link": False}}
    for name in ("new", "old"):
        for case, (d, p) in cases.items():
            r = subprocess.run(["bash", "-c", lines[name].replace(bams, str(d), 1) + '\nprintf "%s" "$bam_file"'],
                               capture_output=True, text=True)
            found = r.stdout.strip()
            want = expect[name][case]
            check(found == str(p) if want else found == "",
                  f"s21 lookup, {'tree under test' if name == 'new' else 'earlier tree (control)'}, {case}: "
                  f"{'finds it' if want else 'finds nothing'} (found {found or 'nothing'})")


def readme_blocks(path):
    return re.findall(r"^```[^\n]*\n(.*?)^```", path.read_text(), re.M | re.S)


def write(p, text=""):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text)


def fixture(kind, R):
    if R.exists():
        shutil.rmtree(R)
    R.mkdir(parents=True)
    fq, fa = "@r\nACGT\n+\nIIII\n", ">c\nACGT\n"
    if kind == "mock":   # as run 20250829_1136: G0385_i1 without a consensus, binned by the version before
        write(R / "meta_flye/G0385_i1/.skipped_low_reads", "no unmapped reads\n")
        write(R / "fastq_filtered/G0385_i1.fastq", fq)
        (R / "consensus").mkdir()
        write(R / "bins/G0385_i1/.binning_done")
        write(R / "meta_flye/S2/assembly.fasta", fa)
        write(R / "fastq_filtered/S2.fastq", fq)
        write(R / "consensus/S2.fasta", fa)
        write(R / "checkm2/output/quality_report.tsv", "Name\n")
    elif kind == "no_fastq":   # a run without filtered reads
        (R / "fastq_filtered").mkdir()
        (R / "consensus").mkdir()
        (R / "meta_flye").mkdir()
        write(R / "pipeline.log", "x\n")
    elif kind == "all_consensus":
        for s in ("S1", "S2"):
            write(R / f"fastq_filtered/{s}.fastq", fq)
            write(R / f"consensus/{s}.fasta", fa)
            write(R / f"meta_flye/{s}/assembly.fasta", fa)
        write(R / "checkm2/output/quality_report.tsv", "Name\n")
    write(R / "sv/events.tsv", "sample\n")
    write(R / "sv/.complete")


def part3(a, work):
    new_blocks, old_blocks = readme_blocks(a.tree / "README.md"), readme_blocks(a.old / "README.md")
    check(len(new_blocks) == len(old_blocks), f"README: {len(new_blocks)} code blocks, as in the earlier tree")
    changed = [(x, y) for x, y in zip(old_blocks, new_blocks) if x != y]
    rem, add = changed_lines(*changed[0]) if len(changed) == 1 else ([], [])
    guard_ok = (len(rem) == 1 and rem[0].startswith("NOCONS=")
                and add == [rem[0].replace("if [ ! -s consensus/", "if [ -e $f ] && [ ! -s consensus/", 1)])
    check(len(changed) == 1 and guard_ok, f"README: {len(changed)} code block changed, only its NOCONS line, which "
                                          f"gains '[ -e $f ] &&' (removed {rem}, added {add})")
    blocks = {}
    for name, bl in (("new", new_blocks), ("old", old_blocks)):
        hits = [b for b in bl if "NOCONS=" in b and "SAMPLES=" in b]
        check(len(hits) == 1, f"README of the {'tree under test' if name == 'new' else 'earlier tree'}: one block 1")
        blocks[name] = hits[0] if hits else ""
    for name in ("new", "old"):
        label = "tree under test" if name == "new" else "earlier tree (control)"
        for kind in ("mock", "no_fastq", "all_consensus"):
            R = work / "readme" / name / kind / "run"
            fixture(kind, R)
            before = sorted(p.name for p in R.iterdir())
            script = blocks[name].replace("R=<output-dir>", f"R={R}", 1)
            r = subprocess.run(["bash", "-c", script], capture_output=True, text=True, cwd=str(R.parent))
            out = r.stdout.splitlines()
            aside = sorted(R.glob("before_no_consensus_*"))
            moved = sorted(str(p.relative_to(aside[0])) for p in aside[0].rglob("*")) if aside else []
            if kind == "mock":
                ok = (out == ["G0385_i1", "G0385_i1"] and not (R / "meta_flye/G0385_i1").exists()
                      and not (R / "bins/G0385_i1").exists() and not (R / "checkm2").exists()
                      and not (R / "sv").exists() and (R / "meta_flye/S2").exists() and len(aside) == 1
                      and {"meta_flye/G0385_i1", "bins/G0385_i1", "checkm2", "sv"} <= set(moved))
                check(ok, f"README block 1, {label}, mock of 20250829_1136: printed {out}; moved aside "
                          f"{[m for m in moved if m.count('/') <= 1]}")
            else:
                named = [n for n in before if any(n in line.split() for line in out)]
                ok = all(line == "" for line in out) and not named and (R / "sv/events.tsv").exists() and not aside
                desc = "without fastq_filtered/*.fastq" if kind == "no_fastq" else "every sample with a consensus"
                expect_ok = name == "new" or kind == "all_consensus"
                check(ok == expect_ok,
                      f"README block 1, {label}, run {desc}: "
                      + ("prints no name and leaves sv in place" if expect_ok else "prints the folder's names and moves sv aside")
                      + f" (printed {out}; names printed {named}; sv in place {(R / 'sv/events.tsv').exists()}; "
                        f"moved aside {[m for m in moved if '/' not in m]})")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--tree", required=True)
    ap.add_argument("--old", required=True)
    ap.add_argument("--config", action="append", required=True)
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--pod5", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--python", default=sys.executable)
    a = ap.parse_args()
    # absolute paths (os.path.abspath: no symlink resolution, which can return relative paths in a sandbox); the
    # fixture runs change into their own folders
    a.tree, a.old, work = (Path(os.path.abspath(x)) for x in (a.tree, a.old, a.work))
    a.config = [os.path.abspath(x) for x in a.config]
    a.samplesheet, a.pod5 = os.path.abspath(a.samplesheet), os.path.abspath(a.pod5)
    work.mkdir(parents=True, exist_ok=True)
    for label, t in (("tree under test", a.tree), ("earlier tree", a.old)):
        print(f"{label}: {t}; generate_pipeline.py "
              f"{hashlib.sha256((t / 'generate_pipeline.py').read_bytes()).hexdigest()[:16]}; README.md "
              f"{hashlib.sha256((t / 'README.md').read_bytes()).hexdigest()[:16]}")
    runs = part1(a, work)
    part2(runs, work)
    part3(a, work)
    print(f"\n{sum(RESULTS)} of {len(RESULTS)} checks passed")
    sys.exit(0 if all(RESULTS) else 1)


if __name__ == "__main__":
    main()
