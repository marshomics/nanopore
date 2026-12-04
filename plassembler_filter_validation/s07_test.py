#!/usr/bin/env python3
"""Tests of s07_organize's Plassembler filter on synthetic assemblies: the generated s07 of a candidate
generate_pipeline.py against the s07 of the base version (34de4bb) on the same files.

usage: s07_test.py --new GEN.py --old GEN.py --python PY --config CFG --samplesheet SS --pod5 DIR --workdir DIR
                   [--autocycler BIN] --out RESULTS.tsv

Each check prints and writes a row "check<TAB>PASS|FAIL<TAB>detail". With --autocycler, autocycler compress runs on
the organized folder of the candidate and of the base version (the base version writes an empty file for a
Plassembler assembly without contigs of min_contig_length). Python 3.6+, standard library (PyYAML for the configs
comes from the generator's python).
"""
import argparse
import hashlib
import os
import random
import shutil
import subprocess
import sys
import time
from pathlib import Path

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append((name, "PASS" if ok else "FAIL", str(detail)))
    print("%s\t%s\t%s" % RESULTS[-1], flush=True)


def seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def write_fasta(path, records):
    with open(str(path), "w") as fh:
        for name, s in records:
            fh.write(">%s\n" % name)
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + "\n")


def lengths(path):
    out, n, started = [], 0, False
    with open(str(path)) as fh:
        for line in fh:
            if line.startswith(">"):
                if started:
                    out.append(n)
                started, n = True, 0
            else:
                n += len(line.strip())
    if started:
        out.append(n)
    return out


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def fixtures(d):
    """Synthetic flat assemblies (s06 output). Sample A: the filter cases; B, C, D: older copies; E: other
    assemblers (cap and an assembly without contigs of min_contig_length)."""
    rng = random.Random(7)
    d.mkdir(parents=True, exist_ok=True)
    chrom = seq(rng, 60000)
    p30, p2001, p2000, p1999, p1500, p1200, p999, p900, p500 = (seq(rng, n) for n in
                                                                (30000, 2001, 2000, 1999, 1500, 1200, 999, 900, 500))
    write_fasta(d / "A_flye_01.fasta", [("contig_1 len=60000", chrom), ("contig_2", p1500), ("contig_3", p500)])
    write_fasta(d / "A_raven_01.fasta", [("utg1", chrom), ("utg2", p30)])
    write_fasta(d / "A_plassembler_01.fasta", [("1 len=30000 plasmid_copy_number_long=2x", p30),
                                               ("2 len=2001", p2001), ("3 len=2000", p2000), ("4 len=1999", p1999),
                                               ("5 len=1500", p1500), ("6 len=999", p999)])
    write_fasta(d / "A_plassembler_02.fasta", [("1 len=1500", p1500), ("2 len=1200", p1200)])
    write_fasta(d / "A_plassembler_03.fasta", [("1 len=900", p900), ("2 len=500", p500)])
    write_fasta(d / "B_flye_01.fasta", [("c1", chrom)])
    write_fasta(d / "B_plassembler_01.fasta", [("1", p30), ("2", p1500)])
    write_fasta(d / "C_flye_01.fasta", [("c1", chrom)])
    write_fasta(d / "C_plassembler_01.fasta", [("1", p30), ("2", p1500)])
    write_fasta(d / "D_flye_01.fasta", [("c1", chrom)])
    write_fasta(d / "D_plassembler_01.fasta", [("1", p1500)])
    write_fasta(d / "E_flye_01.fasta", [("c%d" % i, seq(rng, 1000 + 37 * i)) for i in range(26)])
    write_fasta(d / "E_raven_01.fasta", [("u1", p500)])
    write_fasta(d / "E_plassembler_01.fasta", [("1", p2001)])


def generate(gen, py, cfg, ss, pod5, run):
    r = subprocess.run([py, str(gen), "--pod5-dir", pod5, "--samplesheet", ss, "--output-dir", str(run),
                        "--config", str(cfg)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       universal_newlines=True)
    return r.returncode, r.stdout


def prepare(run, fx):
    flat = run / "autocycler" / "assemblies"
    if flat.exists():
        shutil.rmtree(str(flat))
    shutil.copytree(str(fx), str(flat))
    org = run / "autocycler" / "assemblies_fasta"
    if org.exists():
        shutil.rmtree(str(org))
    for s in "BCD":
        (org / s).mkdir(parents=True)
    # B and C: copies made by an older version (all contigs of min_contig_length or more); C was compressed
    shutil.copy2(str(fx / "B_plassembler_01.fasta"), str(org / "B" / "B_plassembler_01.fasta"))
    shutil.copy2(str(fx / "C_plassembler_01.fasta"), str(org / "C" / "C_plassembler_01.fasta"))
    (run / "autocycler" / "C").mkdir(parents=True, exist_ok=True)
    (run / "autocycler" / "C" / "input_assemblies.gfa").write_text("H\tVN:Z:1.0\n")
    # D: an empty copy (written by an older version for an assembly left without contigs)
    (org / "D" / "D_plassembler_01.fasta").write_text("")
    log = run / "pipeline.log"
    if log.exists():
        log.unlink()


def run_s07(run):
    r = subprocess.run(["bash", str(run / "submit_scripts" / "s07_organize.sh")], stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, universal_newlines=True)
    log = (run / "pipeline.log").read_text() if (run / "pipeline.log").exists() else ""
    return r.returncode, r.stdout, log


def snapshot(org):
    return {str(p.relative_to(org)): (sha(p), p.stat().st_mtime_ns) for p in sorted(org.rglob("*.fasta"))}


def main(argv=None):
    p = argparse.ArgumentParser()
    for k in ("--new", "--old", "--python", "--config", "--samplesheet", "--pod5", "--workdir", "--out"):
        p.add_argument(k, required=True)
    p.add_argument("--autocycler", default="")
    a = p.parse_args(argv)
    W = Path(a.workdir)
    if W.exists():
        shutil.rmtree(str(W))
    W.mkdir(parents=True)
    fx = W / "fixtures"
    fixtures(fx)

    runs = {}
    for tag, gen in (("new", a.new), ("old", a.old)):
        run = W / tag / "run"
        rc, out = generate(gen, a.python, a.config, a.samplesheet, a.pod5, run)
        check("generate_%s" % tag, rc == 0, "rc=%d %s" % (rc, out.strip().splitlines()[-1] if out.strip() else ""))
        prepare(run, fx)
        rc, out, log = run_s07(run)
        check("s07_runs_%s" % tag, rc == 0, "rc=%d" % rc)
        runs[tag] = (run, log, out)
    new, newlog, newout = runs["new"]
    old, oldlog, _ = runs["old"]
    No, Oo = new / "autocycler" / "assemblies_fasta", old / "autocycler" / "assemblies_fasta"
    (W / "new_pipeline.log").write_text(newlog)
    (W / "old_pipeline.log").write_text(oldlog)

    # other assemblers: identical copies
    same = [f for f in ("A/A_flye_01.fasta", "A/A_raven_01.fasta", "E/E_flye_01.fasta", "E/E_raven_01.fasta",
                        "B/B_flye_01.fasta", "C/C_flye_01.fasta", "D/D_flye_01.fasta")
            if (No / f).exists() and (Oo / f).exists() and sha(No / f) == sha(Oo / f)]
    check("other_assemblers_identical_to_base", len(same) == 7, "%d/7 identical: %s" % (len(same), ",".join(same)))
    check("other_assemblers_cap_unchanged", lengths(No / "E/E_flye_01.fasta") == lengths(Oo / "E/E_flye_01.fasta")
          and len(lengths(No / "E/E_flye_01.fasta")) == 25, lengths(No / "E/E_flye_01.fasta")[-3:])
    check("other_assemblers_empty_still_written", (No / "E/E_raven_01.fasta").exists()
          and (No / "E/E_raven_01.fasta").stat().st_size == 0 and "E/E_raven_01.fasta kept 0 contigs" in newlog,
          "E_raven_01 (only a 500 bp contig): empty copy and WARN as before")
    # Plassembler filter
    L = lengths(No / "A/A_plassembler_01.fasta")
    check("plassembler_keeps_only_longer_than_2000", L == [30000, 2001], "kept %s (base kept %s)" % (
        L, lengths(Oo / "A/A_plassembler_01.fasta")))
    check("plassembler_log_counts", "A/A_plassembler_01.fasta: Plassembler contigs of 2000 bp or less dropped: 4 of 6 "
          "(6498 bp), 3 of them (5499 bp) of 1000 bp or more; 2 kept (32001 bp)" in newlog,
          "2000+1999+1500+999 = 6498 bp; without the 999 bp contig 5499 bp")
    check("plassembler_without_contigs_not_copied", not (No / "A/A_plassembler_02.fasta").exists()
          and "A/A_plassembler_02.fasta: Plassembler contigs of 2000 bp or less dropped: 2 of 2 (2700 bp), 2 of them "
          "(2700 bp) of 1000 bp or more; no contig left, so it is not copied" in newlog, "base copied %s" % lengths(Oo / "A/A_plassembler_02.fasta"))
    check("plassembler_below_min_len_not_copied", not (No / "A/A_plassembler_03.fasta").exists()
          and (Oo / "A/A_plassembler_03.fasta").exists() and (Oo / "A/A_plassembler_03.fasta").stat().st_size == 0,
          "contigs 900 and 500 bp: base wrote an empty file, candidate none")
    check("plassembler_2001_kept_alone", lengths(No / "E/E_plassembler_01.fasta") == [2001], "E_plassembler_01")
    # older copies
    check("older_copy_refiltered_before_compress", lengths(No / "B/B_plassembler_01.fasta") == [30000]
          and "B/B_plassembler_01.fasta holds 1 Plassembler contigs of 2000 bp or less (copied before" in newlog,
          lengths(No / "B/B_plassembler_01.fasta"))
    check("older_copy_kept_after_compress_with_warn", lengths(No / "C/C_plassembler_01.fasta") == [30000, 1500]
          and "[WARN] s07_organize C/C_plassembler_01.fasta holds 1 Plassembler contigs of 2000 bp or less (1500 bp)"
          in newlog, lengths(No / "C/C_plassembler_01.fasta"))
    check("older_empty_copy_removed", not (No / "D/D_plassembler_01.fasta").exists(), "D_plassembler_01")
    # dropped: A_01 4 (6498 bp; 3 of 1000 bp or more, 5499 bp), A_02 2 (2700; 2, 2700), A_03 2 (1400; none),
    # B_01 1 (1500; 1, 1500), D_01 1 (1500; 1, 1500); E_01 none; C_01 kept
    check("summary_line", "Plassembler filter (plassembler_keep_longer_than=2000): 10 contigs (13598 bp) dropped "
          "from 6 assemblies filtered in this run, 7 of them (11199 bp) of 1000 bp or more; 3 left without contigs "
          "and not copied; 1 older copies with short contigs kept" in newlog, [l for l in newlog.splitlines() if "Plassembler filter (" in l][-1:])
    check("no_scan_lines", "[SCAN]" not in newlog, "log_warn_errors_from found nothing")

    # second run: nothing changes
    before = snapshot(No)
    time.sleep(1.5)
    rc, _, log2 = run_s07(new)
    after = snapshot(No)
    same_sha = set(before) == set(after) and all(before[k][0] == after[k][0] for k in before)
    touched = [k for k in before if k in after and before[k][1] != after[k][1]]
    # E_raven_01 is another assembler's empty copy: s07 writes it again on every run (base version too); whether
    # that changes the mtime of an empty file depends on the file system
    check("rerun_changes_nothing", rc == 0 and same_sha and set(touched) <= {"E/E_raven_01.fasta"},
          "%d copies with the same sha256; rewritten: %s (another assembler's empty copy, as in the base version)"
          % (len(after), ",".join(touched) or "none"))
    check("rerun_logs", log2.count("not copied") >= 2 * newlog.count("not copied") and
          "C/C_plassembler_01.fasta holds 1 Plassembler contigs" in log2.split(newlog, 1)[-1],
          "the not-copied lines and the WARN repeat")

    # 0 turns the filter off: Plassembler copies as in the base version, except no empty file
    cfg_off = W / "cfg_off.yaml"
    cfg_off.write_text(Path(a.config).read_text() + "\nplassembler_keep_longer_than: 0\n")
    off = W / "off" / "run"
    rc, out = generate(a.new, a.python, cfg_off, a.samplesheet, a.pod5, off)
    check("generate_off", rc == 0, "rc=%d" % rc)
    prepare(off, fx)
    rc, _, offlog = run_s07(off)
    Fo = off / "autocycler" / "assemblies_fasta"
    check("off_plassembler_as_base", sha(Fo / "A/A_plassembler_01.fasta") == sha(Oo / "A/A_plassembler_01.fasta")
          and sha(Fo / "A/A_plassembler_02.fasta") == sha(Oo / "A/A_plassembler_02.fasta"),
          lengths(Fo / "A/A_plassembler_01.fasta"))
    check("off_still_no_empty_file", not (Fo / "A/A_plassembler_03.fasta").exists(), "A_plassembler_03")
    check("off_header", "plassembler_keep_longer_than=0)" in offlog, "")

    # invalid values stop the generator before it writes s07
    for bad in ("-1", "abc", "true", "2000.5"):
        cfg_bad = W / "cfg_bad.yaml"
        cfg_bad.write_text(Path(a.config).read_text() + "\nplassembler_keep_longer_than: %s\n" % bad)
        rc, out = generate(a.new, a.python, cfg_bad, a.samplesheet, a.pod5, W / "bad" / "run")
        check("invalid_value_%s" % bad, rc != 0 and "plassembler_keep_longer_than must be" in out,
              out.strip().splitlines()[-1] if out.strip() else "")

    # a crash of s07's python (here: a folder named like an assembly) is reported
    for tag in ("new", "old"):
        run = runs[tag][0]
        prepare(run, fx)
        (run / "autocycler" / "assemblies" / "Z_flye_01.fasta").mkdir()
        rc, _, clog = run_s07(run)
        if tag == "new":
            check("python_crash_reported", "organizing stopped: python exited with code 1" in clog
                  and "stage finished with 1 per-sample failures" in clog,
                  [l.split("] ", 1)[-1] for l in clog.splitlines() if "[DONE]" in l or "organizing stopped" in l])
        else:
            check("python_crash_base_reported_success", "stage finished successfully" in clog,
                  "base version: DONE without a WARN (the gap fixed here)")
        shutil.rmtree(str(run / "autocycler" / "assemblies" / "Z_flye_01.fasta"))

    # autocycler compress on the organized folders of sample A
    if a.autocycler:
        for tag, org in (("new", No / "A"), ("old", Oo / "A")):
            acdir = W / ("compress_" + tag)
            r = subprocess.run([a.autocycler, "compress", "-i", str(org), "-a", str(acdir), "-t", "2"],
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
            tail = [l for l in r.stdout.splitlines() if l.strip()][-1:] if r.stdout else []
            if tag == "new":
                check("compress_candidate", r.returncode == 0 and (acdir / "input_assemblies.gfa").is_file(),
                      "rc=%d %s" % (r.returncode, tail))
            else:
                check("compress_base_fails_on_empty_file", r.returncode != 0 and "is an empty file" in r.stdout,
                      "rc=%d %s" % (r.returncode, tail))

    with open(a.out, "w") as fh:
        fh.write("check\tresult\tdetail\n")
        for row in RESULTS:
            fh.write("%s\t%s\t%s\n" % row)
    n_fail = sum(1 for r in RESULTS if r[1] == "FAIL")
    print("%d checks, %d failed" % (len(RESULTS), n_fail))
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
