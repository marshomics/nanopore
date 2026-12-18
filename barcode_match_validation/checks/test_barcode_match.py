#!/usr/bin/env python3
"""Tests of the barcode-token fix after fbb0309 (barcode_match_validation/README.md).

Part 1, generation: the earlier tree and the tree under test write their pipelines into the same folder, one after
the other (so the paths in the scripts match), for each --config and each samplesheet (barcode01..barcode24 and
NB1..NB24, both written here). Passes when only s03_rename.sh and s21_mijamp.sh differ, plus any
script named with --also-differ, which is how a later change to another stage is declared instead of
the test being switched off: every script not named there still has to match; s03's diff only rewrites
each lookup line into the extension group plus the token group and adds `| sort`; s21's diff only rewrites each
lookup into bam_matches/n_bam/bam_file plus its comment and adds the n_bam > 1 branch; every shell script of the
tree under test passes bash -n.

Part 2, the s03 lookup: the lookup line of each tree's s03_rename.sh, taken verbatim and run by bash with the
fastq_raw directory pointed at fixture folders in three naming layouts (dorado `_barcodeNN_`, `NBn` directly before
the extension, and `NBn_0`). For every barcode the tree under test must return exactly that barcode's own file.
The earlier tree's line is run too, to record what it returned (NB1 also took NB10-NB19).

Part 3, the s21 lookup: the lookup block of each tree's s21_mijamp.sh run by bash on fixture folders: one regular
BAM, two BAMs for one barcode, a link to a BAM, a link to a BAM in a folder below bams/, and a broken link. The
tree under test must report n_bam and leave bam_file empty unless exactly one matched; the earlier tree's line is
run to record that it took one of two silently.

Usage: test_barcode_match.py --tree NEW --old OLD --config YAML [--config YAML ...] --pod5 DIR --work DIR
                             [--python PY]
Exit 0 when every check passes.
"""
import argparse
import difflib
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

RESULTS = []
N_BC = 24


def check(ok, what):
    RESULTS.append(bool(ok))
    print(("PASS  " if ok else "FAIL  ") + what, flush=True)


def sh(script, cwd=None):
    p = subprocess.run(["bash", "-c", script], capture_output=True, text=True, cwd=cwd)
    return p.returncode, p.stdout, p.stderr


def generate(py, tree, cfg, ss, pod5, out):
    if out.exists():
        shutil.rmtree(out)
    p = subprocess.run([py, str(Path(tree) / "generate_pipeline.py"), "--pod5-dir", str(pod5),
                        "--samplesheet", str(ss), "--output-dir", str(out), "--config", str(cfg)],
                       capture_output=True, text=True, env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
    return p.returncode, p.stdout + p.stderr


def write_samplesheets(work):
    """barcode01..barcode24 and NB1..NB24, the two spellings the samplesheet may use."""
    out = []
    for name, fmt in (("ss_barcode.tsv", "barcode{:02d}"), ("ss_nb.tsv", "NB{}")):
        p = work / name
        rows = ["barcode\tsample\tgenome_length\tgenus\tspecies\tstrain\treference_proteins"]
        for n in range(1, N_BC + 1):
            rows.append(f"{fmt.format(n)}\tS{n:02d}\t1800000\tMethanocatella\tsmithii\tS{n:02d}\t")
        p.write_text("\n".join(rows) + "\n")
        out.append(p)
    return out


def make_fastq_fixtures(root):
    """Three naming layouts, one file per barcode in each."""
    layouts = {}
    for name in ("dorado", "nb_bare", "nb_suffixed"):
        d = root / name
        if d.exists():
            shutil.rmtree(d)
        d.mkdir(parents=True)
        for n in range(1, N_BC + 1):
            if name == "dorado":
                (d / f"PAY88360_pass_barcode{n:02d}_a545_00000000_0.fastq").touch()
            elif name == "nb_bare":
                (d / f"run_NB{n}.fastq").touch()
            else:
                (d / f"run_NB{n}_0.fastq").touch()
        if name == "dorado":
            (d / "PAY88360_pass_unclassified_a545_00000000_0.fastq").touch()
        layouts[name] = d
    return layouts


ALSO_DIFFER = []


def expected_fastq(layout, n):
    return {"dorado": f"PAY88360_pass_barcode{n:02d}_a545_00000000_0.fastq",
            "nb_bare": f"run_NB{n}.fastq",
            "nb_suffixed": f"run_NB{n}_0.fastq"}[layout]


def s03_lookup_lines(script):
    """{sample: (barcode, the `files=$(find ...)` line)} from a generated s03_rename.sh."""
    text = Path(script).read_text()
    out, sample, barcode = {}, None, None
    for line in text.splitlines():
        m = re.match(r"\s*# (\S+) <- (\S+) \(matches: ", line)
        if m:
            sample, barcode = m.group(1), m.group(2)
        elif sample and re.match(r"\s*files=\$\(find ", line):
            out[sample] = (barcode, line.strip())
            sample = None
    return out


def s21_lookup_blocks(script):
    """{sample: (barcode, the shell that sets bam_file)} from a generated s21_mijamp.sh."""
    text = Path(script).read_text()
    out, sample, barcode, buf = {}, None, None, None
    for line in text.splitlines():
        m = re.match(r"\s*# ---- (\S+) \(barcode (\S+), matches: ", line)
        if m:
            sample, barcode, buf = m.group(1), m.group(2), []
            continue
        if sample is None:
            continue
        s = line.strip()
        if s.startswith(("bam_file=$(find", "bam_matches=$(find")):
            buf = [s]
        elif buf is not None and buf:
            if s.startswith(("n_bam=", "bam_file=", "if [ \"$n_bam\" -eq 1 ]", "fi")) and len(buf) < 6:
                buf.append(s)
                if s == "fi" or buf[0].startswith("bam_file=$(find"):
                    out[sample] = (barcode, "\n".join(buf))
                    sample, buf = None, None
            else:
                out[sample] = (barcode, "\n".join(buf))
                sample, buf = None, None
    return out


def part1(a, work, sheets):
    gen_ok = True
    for ci, cfgp in enumerate(a.config, 1):
        for ss in sheets:
            tag = f"config {ci} ({Path(cfgp).name}), samplesheet {ss.name}"
            w = work / f"gen{ci}_{ss.stem}"
            w.mkdir(parents=True, exist_ok=True)
            texts = {}
            for name, tree in (("old", a.old), ("new", a.tree)):
                rc, log = generate(a.python, tree, cfgp, ss, a.pod5, w / "run")
                check(rc == 0, f"{tag}: the {'earlier tree' if name == 'old' else 'tree under test'} generates (rc {rc})"
                      + ("" if rc == 0 else f": {log[-300:]}"))
                if rc != 0:
                    gen_ok = False
                    continue
                dst = w / f"run_{name}"
                if dst.exists():
                    shutil.rmtree(dst)
                shutil.copytree(w / "run", dst)
                texts[name] = dst
            if len(texts) != 2:
                continue
            old_f = {str(p.relative_to(texts["old"])) for p in texts["old"].rglob("*") if p.is_file()}
            new_f = {str(p.relative_to(texts["new"])) for p in texts["new"].rglob("*") if p.is_file()}
            check(old_f == new_f, f"{tag}: the same files are written ({len(new_f)}); "
                  f"only in new: {sorted(new_f - old_f)}, only in old: {sorted(old_f - new_f)}")
            allow = sorted(set(ALSO_DIFFER))
            differ = sorted(f for f in sorted(old_f & new_f)
                            if (texts["old"] / f).read_bytes() != (texts["new"] / f).read_bytes())
            want = sorted(["submit_scripts/s03_rename.sh", "submit_scripts/s21_mijamp.sh"] + allow)
            check(differ == want,
                  f"{tag}: exactly s03_rename.sh, s21_mijamp.sh"
                  + (" and " + ", ".join(allow) if allow else "") + f" differ (differ: {differ})")
            # s03: every changed line is a lookup line, rewritten as expected
            if "submit_scripts/s03_rename.sh" in differ:
                rem, add = changed(texts["old"] / "submit_scripts/s03_rename.sh",
                                   texts["new"] / "submit_scripts/s03_rename.sh")
                check(all(re.match(r"\s*files=\$\(find \S+ -type f \\\( -name \"\*\S+\*\.fastq\" ", r) for r in rem)
                      and len(rem) == N_BC,
                      f"{tag}: s03 removes only its {N_BC} lookup lines ({len(rem)} removed)")
                ok_add = all(
                    ' -type f \\( -name "*.fastq" -o -name "*.fastq.gz" \\) \\( -name "*' in l
                    and '[!0-9]*"' in l and l.rstrip().endswith("| sort)")
                    for l in add)
                check(ok_add and len(add) == N_BC,
                      f"{tag}: s03 adds only the extension group + token group + sort ({len(add)} added)")
            # s21: the lookup becomes bam_matches/n_bam/bam_file, plus the ambiguity branch
            if "submit_scripts/s21_mijamp.sh" in differ:
                rem, add = changed(texts["old"] / "submit_scripts/s21_mijamp.sh",
                                   texts["new"] / "submit_scripts/s21_mijamp.sh")
                lookups = [r for r in rem if "find -L" in r and "head -1" in r]
                guards = [r for r in rem if r.strip() == 'if [ -z "$bam_file" ]; then']
                check(len(lookups) == N_BC and len(guards) == N_BC and len(rem) == 2 * N_BC,
                      f"{tag}: s21 removes only its {N_BC} lookup lines and {N_BC} `if [ -z \"$bam_file\" ]` lines "
                      f"({len(lookups)} lookups, {len(guards)} guards, {len(rem)} removed)")
                check(sum(1 for l in add if l.strip().startswith("bam_matches=$(find -L")) == N_BC
                      and sum(1 for l in add if 'demux BAMs match' in l) == N_BC,
                      f"{tag}: s21 adds one bam_matches lookup and one ambiguity WARN per sample")
                check(not any("head -1" in l for l in add), f"{tag}: no `head -1` is left in s21")
            # bash -n over the tree under test's scripts
            bad = [str(p) for p in sorted((texts["new"]).rglob("*.sh"))
                   if subprocess.run(["bash", "-n", str(p)], capture_output=True).returncode != 0]
            check(not bad, f"{tag}: every generated script passes bash -n ({len(list((texts['new']).rglob('*.sh')))} "
                  f"scripts); failures: {bad[:3]}")
    return gen_ok


def changed(a, b):
    rem, add = [], []
    for line in difflib.unified_diff(Path(a).read_text().splitlines(), Path(b).read_text().splitlines(),
                                     lineterm="", n=0):
        if line.startswith(("---", "+++", "@@")):
            continue
        (rem if line.startswith("-") else add).append(line[1:])
    return rem, add


def part2(a, work, sheets):
    fx = make_fastq_fixtures(work / "fastq_fixtures")
    gen = work / f"gen1_{sheets[0].stem}"
    for tree_name in ("new", "old"):
        script = gen / f"run_{tree_name}" / "submit_scripts" / "s03_rename.sh"
        if not script.exists():
            check(False, f"part 2: {script} is missing")
            continue
        lines = s03_lookup_lines(script)
        check(len(lines) == N_BC, f"part 2 ({tree_name}): {len(lines)} lookup lines read from s03_rename.sh")
        for layout, d in fx.items():
            wrong = []
            for n in range(1, N_BC + 1):
                sample = f"S{n:02d}"
                if sample not in lines:
                    wrong.append((sample, "no lookup line"))
                    continue
                barcode, line = lines[sample]
                raw = re.search(r"find (\S+) -type f", line).group(1)
                rc, out, err = sh(line.replace(raw, str(d)) + '\nprintf "%s\\n" "$files"')
                got = sorted(Path(x).name for x in out.split() if x)
                want = [expected_fastq(layout, n)]
                if got != want:
                    wrong.append((sample, f"got {len(got)}: {got[:3]}"))
            if tree_name == "new":
                check(not wrong, f"part 2 (tree under test, {layout}): every barcode matches exactly its own file; "
                      f"wrong: {wrong[:3]}")
            else:
                print(f"      (earlier tree, {layout}: {len(wrong)} of {N_BC} barcodes matched the wrong set, "
                      f"e.g. {wrong[:2]})", flush=True)
    return fx


def part3(a, work, sheets):
    root = work / "bam_fixtures"
    if root.exists():
        shutil.rmtree(root)
    cases = {}
    # one regular BAM for barcode01; two for barcode02; a link for barcode03; a nested link for barcode04;
    # a broken link for barcode05; nothing for barcode06
    d = root / "bams"
    (d / "sub").mkdir(parents=True)
    real = root / "real"
    real.mkdir()
    (d / "PAY_pass_barcode01_a_0.bam").touch()
    (d / "PAY_pass_barcode02_a_0.bam").touch()
    (d / "PAY_pass_barcode02_a_1.bam").touch()
    (real / "bc03.bam").touch()
    os.symlink(real / "bc03.bam", d / "PAY_pass_barcode03_a_0.bam")
    (real / "bc04.bam").touch()
    os.symlink(real / "bc04.bam", d / "sub" / "PAY_pass_barcode04_a_0.bam")
    os.symlink(real / "missing.bam", d / "PAY_pass_barcode05_a_0.bam")
    cases = {"S01": (1, "PAY_pass_barcode01_a_0.bam"), "S02": (2, ""), "S03": (1, "PAY_pass_barcode03_a_0.bam"),
             "S04": (1, "PAY_pass_barcode04_a_0.bam"), "S05": (0, ""), "S06": (0, "")}
    gen = work / f"gen1_{sheets[0].stem}"
    for tree_name in ("new", "old"):
        script = gen / f"run_{tree_name}" / "submit_scripts" / "s21_mijamp.sh"
        if not script.exists():
            check(False, f"part 3: {script} is missing")
            continue
        blocks = s21_lookup_blocks(script)
        check(len(blocks) == N_BC, f"part 3 ({tree_name}): {len(blocks)} lookup blocks read from s21_mijamp.sh")
        wrong = []
        for sample, (n_want, f_want) in cases.items():
            if sample not in blocks:
                wrong.append((sample, "no lookup block"))
                continue
            barcode, blk = blocks[sample]
            raw = re.search(r"find -L (\S+) ", blk).group(1)
            rc, out, err = sh(blk.replace(raw, str(d)) + '\necho "N=${n_bam:-NA} F=$(basename "${bam_file:-}" 2>/dev/null)"')
            m = re.search(r"N=(\S+) F=(\S*)", out)
            got_n, got_f = (m.group(1), m.group(2)) if m else ("?", "?")
            if tree_name == "new":
                if got_n != str(n_want) or got_f != f_want:
                    wrong.append((sample, f"n_bam={got_n} bam_file={got_f}, wanted {n_want}/{f_want or 'empty'}"))
            else:
                print(f"      (earlier tree, {sample}: bam_file={got_f or 'empty'})", flush=True)
        if tree_name == "new":
            check(not wrong, f"part 3 (tree under test): n_bam and bam_file are right in every case; wrong: {wrong}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tree", required=True)
    ap.add_argument("--old", required=True)
    ap.add_argument("--config", action="append", required=True)
    ap.add_argument("--pod5", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--python", default=sys.executable)
    ap.add_argument("--also-differ", default="",
                    help="comma-separated scripts a later, unrelated change is expected to alter "
                         "(e.g. submit_scripts/s18e_phava.sh); every other script must still match")
    a = ap.parse_args()
    global ALSO_DIFFER
    ALSO_DIFFER = [x for x in a.also_differ.split(",") if x]
    work = Path(a.work)
    work.mkdir(parents=True, exist_ok=True)
    print(f"tree {a.tree}\nold  {a.old}\nwork {work}\n", flush=True)
    sheets = write_samplesheets(work)
    part1(a, work, sheets)
    part2(a, work, sheets)
    part3(a, work, sheets)
    print(f"\n{sum(RESULTS)} of {len(RESULTS)} checks passed")
    return 0 if all(RESULTS) and RESULTS else 1


if __name__ == "__main__":
    sys.exit(main())
