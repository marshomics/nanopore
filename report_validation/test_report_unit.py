#!/usr/bin/env python3
"""Unit and degradation tests of the s20 report code (README "Report"), on synthetic inputs.

The three report scripts are taken from generate_pipeline.py (REPORT_PY, REPORT_SMALLVAR_PY,
REPORT_PHAVA_PY), written to a temporary submit_scripts/ folder and both imported and run as
s20_report runs them. Checks:

  1. count_fastq: reads, bases, N50, longest and bases in long reads against a direct computation.
  2. read_stats: which source is used (cache, s04 read_lengths.tsv with s05 subsample.yaml, the
     FASTQ, partial files) and that a changed FASTQ is counted again.
  3. latest_warnings: only the latest attempt of each stage; copied log lines; unfinished stages.
  4. message_template: grouping with sample names that are prefixes of others.
  5. assembly_markers: sample names with underscores; .done next to .failed.
  6. A run folder with nothing but metrics.tsv: the report is written; every step has a note.
  7. s12b_polish: info.json written by polish_tools.py (finalize, as s12b_polish runs it; install for one
     sample, review mode for the others, one of which has a consensus changed after polishing): the
     polishing table (installed yes / no / outdated), report_polish_changes.tsv and the overview, which
     names the optional stages that have no folder (here s18b-s18e) as not enabled.
  8. A broken _report_phava.py: the report is still written and names the problem; the stages without a
     folder (s12b, s18b-s18d) are named as not enabled.
  9. Every TSV linked from report.html exists; no external resource is loaded.
  10. The method of the main assembly (s11b's Flye fallback): the cluster minimum column, the checks, the
      method column of report_assembly.tsv, the lead and the overview, from min_search/summary.tsv.
  11. s12b_polish in two passes (a Flye assembly, as polish_flye polishes it): finalize for each pass on the
      previous pass's genome, combine, install; the passes column, the round column of
      report_polish_changes.tsv, the lead with polish/summary.tsv (a skipped Autocycler consensus), and
      combine refusing passes that do not chain. 12. s12b_polish that polished nothing (polish/summary.tsv
      only): the report says why instead of naming a missing info.json.

Usage: python3 test_report_unit.py [path/to/generate_pipeline.py]   (exit 0 when all pass)
"""
import ast
import csv
import importlib.util
import json
import os
import random
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
GP = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parent / "generate_pipeline.py"
RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok), detail))
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  ({detail})" if detail and not ok else ""))


def embedded_scripts(gp_path):
    """The string constants REPORT_PY, REPORT_SMALLVAR_PY and REPORT_PHAVA_PY of generate_pipeline.py,
    read without running it."""
    out = {}
    for node in ast.parse(Path(gp_path).read_text()).body:
        if isinstance(node, ast.Assign) and isinstance(node.value, ast.Constant):
            for t in node.targets:
                if isinstance(t, ast.Name) and t.id in ("REPORT_PY", "REPORT_SMALLVAR_PY", "REPORT_PHAVA_PY"):
                    out[t.id] = node.value.value
    return out


def load_scripts(dst):
    """Write the three report scripts as stage_report does and import _report."""
    gp = embedded_scripts(GP)
    dst.mkdir(parents=True, exist_ok=True)
    for name, key in (("_report.py", "REPORT_PY"), ("_report_smallvar.py", "REPORT_SMALLVAR_PY"),
                      ("_report_phava.py", "REPORT_PHAVA_PY")):
        (dst / name).write_text(gp[key])
    sys.path.insert(0, str(dst))
    import _report  # noqa: E402
    return _report


def write_fastq(path, lengths):
    with open(path, "w") as fh:
        for i, n in enumerate(lengths):
            fh.write(f"@r{i}\n{'A' * n}\n+\n{'I' * n}\n")


def n50_direct(lengths):
    s, half, acc = sorted(lengths, reverse=True), sum(lengths) / 2, 0
    for x in s:
        acc += x
        if acc >= half:
            return x
    return 0


def not_enabled(html):
    """The stage names in the overview's 'Not enabled in this run' note."""
    m = re.search(r"Not enabled in this run: (.*?)\.</", html, re.S)
    return sorted(re.findall(r"\((s1\d\w*)\)", m.group(1))) if m else []


def page_tables(html):
    sys.path.insert(0, str(HERE))
    from check_report import Tables  # noqa: E402
    P = Tables()
    P.feed(html)
    return P.tables


def write_seq(path, header, seq):
    with open(path, "w") as fh:
        fh.write(f">{header}\n" + "".join(seq[i:i + 70] + "\n" for i in range(0, len(seq), 70)))


class Args:
    long_read_length = 10000
    min_long_depth = 10.0
    no_read_count = False


def make_R(rep, run, out_dir, samples):
    info = {s: {"genome_length": 1000000, "genus": "", "species": "", "strain": ""} for s in samples}
    return rep.Report(Args(), run, out_dir, samples, info)


def main():
    tmp = Path(tempfile.mkdtemp(prefix="report_unit_"))
    rep = load_scripts(tmp / "submit_scripts")

    # 1. count_fastq
    lengths = [500, 12000, 10000, 9999, 30000, 800, 15000, 2500, 10001]
    fq = tmp / "one.fastq"
    write_fastq(fq, lengths)
    d = rep.count_fastq(fq, 10000)
    want = {"reads": len(lengths), "bases": sum(lengths), "n50": n50_direct(lengths), "longest": max(lengths),
            "bases_in_long_reads": sum(x for x in lengths if x >= 10000)}
    check("count_fastq equals a direct computation", d == want, f"{d}")
    empty = tmp / "empty.fastq"
    empty.write_text("")
    check("count_fastq on an empty file", rep.count_fastq(empty, 10000)["reads"] == 0)

    # 2. read_stats sources
    run = tmp / "run"
    (run / "fastq_filtered").mkdir(parents=True)
    out = run / "reports"
    out.mkdir()
    for s in ("A", "B", "C", "D"):
        (run / "autocycler" / s).mkdir(parents=True)
    write_fastq(run / "fastq_filtered" / "A.fastq", lengths)          # A: FASTQ only -> counted
    write_fastq(run / "fastq_filtered" / "B.fastq", lengths)          # B: s04 + s05 files newer than the FASTQ
    old = time.time() - 100
    os.utime(run / "fastq_filtered" / "B.fastq", (old, old))
    (run / "fastq_filtered" / "B.read_lengths.tsv").write_text(
        "reads\t9\nbases\t90800\nbases_in_reads_ge_10000\t77001\n")
    (run / "autocycler" / "B" / "subsample.yaml").write_text(
        "input_read_count: 9\ninput_read_bases: 90800\ninput_read_n50: 15000\n")
    (run / "autocycler" / "C" / "subsample.yaml").write_text(   # C: no FASTQ, s05 only
        "input_read_count: 5\ninput_read_bases: 500\ninput_read_n50: 100\n")
    R = make_R(rep, run, out, ["A", "B", "C", "D"])                  # D: nothing
    rs = rep.read_stats(R)
    check("read_stats: FASTQ counted when no other source", rs["A"]["source"] == "fastq_filtered"
          and rs["A"]["n50"] == want["n50"] and rs["A"]["bases_in_long_reads"] == want["bases_in_long_reads"])
    check("read_stats: s04 + s05 files used without reading the FASTQ",
          rs["B"]["source"].startswith("s04") and rs["B"]["bases_in_long_reads"] == 77001 and rs["B"]["n50"] == 15000)
    check("read_stats: s05 only gives reads, bases, N50 and no long-read bases",
          rs["C"]["reads"] == 5 and rs["C"]["bases_in_long_reads"] is None and "subsample" in rs["C"]["source"])
    check("read_stats: nothing at all", rs["D"]["reads"] is None and rs["D"]["source"] == "none")
    # the cache: written as the report writes it, then a cached value changed: it is used while the FASTQ is the same
    rep.reads_section(R, {}, rs)
    cache = (out / "read_stats.tsv").read_text()
    (out / "read_stats.tsv").write_text(cache.replace(f"\t{want['bases']}\t", "\t123\t", 1))
    rs2 = rep.read_stats(make_R(rep, run, out, ["A"]))
    check("read_stats: cache used while the FASTQ is unchanged", rs2["A"]["bases"] == 123)
    write_fastq(run / "fastq_filtered" / "A.fastq", lengths + [20000])
    rs3 = rep.read_stats(make_R(rep, run, out, ["A"]))
    check("read_stats: a changed FASTQ is counted again", rs3["A"]["reads"] == len(lengths) + 1
          and rs3["A"]["bases"] == sum(lengths) + 20000)
    rep.reads_section(make_R(rep, run, out, ["A"]), {}, rs3)
    a2 = Args()
    a2.long_read_length = 5000
    rs4 = rep.read_stats(rep.Report(a2, run, out, ["A"], {"A": {"genome_length": 1e6}}))
    check("read_stats: another read_long_length is counted again",
          rs4["A"]["bases_in_long_reads"] == sum(x for x in lengths + [20000] if x >= 5000))

    # 3. latest_warnings
    log = tmp / "pipeline.log"
    log.write_text("\n".join([
        "2026-01-01T00:00:00Z [START] s04_filter ",
        "2026-01-01T00:00:01Z [WARN] s04_filter S1: old warning",
        "2026-01-01T00:00:02Z [DONE] s04_filter stage finished successfully",
        "2026-01-02T00:00:00Z [START] s04_filter ",
        "2026-01-02T00:00:01Z [WARN] s04_filter S1_b: new warning",
        "2026-01-02T00:00:02Z [DONE] s04_filter stage finished successfully",
        "2026-01-02T00:01:00Z [START] s06_assemble_batch_001 ",
        "2026-01-02T00:01:01Z [WARN] s06_assemble_batch_001 S1_flye_01 failed: x",
        "2026-01-02T00:01:02Z [SCAN] s06_assemble_batch_001 12:Error: something",
        "2026-01-02T00:01:03Z [FAIL] s06_assemble_batch_001 stage exited with code 1",
        "2026-01-02T00:02:00Z [START] s09_cluster ",
        "2026-01-02T00:03:00Z [START] s20_report ",
        "2026-01-02T00:03:01Z [WARN] s20_report not counted",
        # a copy of earlier START/DONE lines (older s20_report versions appended them)
        "2026-01-01T00:00:00Z [START] s04_filter ",
        "2026-01-01T00:00:02Z [DONE] s04_filter stage finished successfully",
        "not a log line",
    ]) + "\n")
    ev, unf = rep.latest_warnings(log, ["S1", "S1_b"])
    msgs = [(e["stage"], e["level"], e["sample"]) for e in ev]
    check("latest_warnings: only the latest attempt; copies ignored; s20 left out",
          msgs == [("s04_filter", "WARN", "S1_b"), ("s06_assemble_batch_001", "WARN", "S1"),
                   ("s06_assemble_batch_001", "SCAN", ""), ("s06_assemble_batch_001", "FAIL", "")], f"{msgs}")
    check("latest_warnings: a stage without DONE or FAIL is reported", unf == ["s09_cluster"], f"{unf}")
    check("latest_warnings: no pipeline.log", rep.latest_warnings(tmp / "missing.log", []) == (None, []))

    # 4. message templates
    t1 = rep.message_template("S1_b_necat_01 failed: /a/b/necat failed with status 1 (/x/y.log)", ["S1", "S1_b"])
    t2 = rep.message_template("S1_necat_04 failed: /c/necat failed with status 1 (/z/q.log)", ["S1", "S1_b"])
    check("message_template: same template across samples, numbers and paths", t1 == t2, f"{t1!r} vs {t2!r}")
    t3 = rep.message_template("S1: no lower --min_assemblies (5 4 3 2) gave", ["S1"])
    t4 = rep.message_template("S1_b: no lower --min_assemblies (6 5 4 3 2) gave", ["S1", "S1_b"])
    check("message_template: number lists of different length group", t3 == t4, f"{t3!r} vs {t4!r}")

    # 5. assembly markers
    asm = run / "autocycler" / "assemblies"
    asm.mkdir(parents=True)
    for f in ("S1_flye_01.done", "S1_flye_02.done", "S1_necat_01.failed", "S1_b_flye_01.done",
              "S1_b_raven_01.failed", "S1_b_raven_01.done", "S1_b_raven_02.failed", "S1_flye_01.log"):
        (asm / f).write_text("")
    mk = rep.assembly_markers(run)
    check("assembly_markers: samples with underscores, .done wins over .failed",
          mk.get("S1") == {"done": 2, "total": 3, "failed": {"necat": 1}}
          and mk.get("S1_b") == {"done": 2, "total": 3, "failed": {"raven": 1}}, f"{mk}")

    # 6. a run folder with nothing but metrics.tsv
    bare = tmp / "bare"
    (bare / "reports").mkdir(parents=True)
    (bare / "reports" / "metrics.tsv").write_text(
        "sample\tassembly_type\tgenome_id\tcompleteness\tcontamination\n"
        "X1\tisolate_consensus\tX1\t\t\nX2\tisolate_consensus\tX2\t95\t1\n")
    sub = tmp / "submit_scripts"
    r = subprocess.run([sys.executable, str(sub / "_report.py"), "--metrics", str(bare / "reports" / "metrics.tsv"),
                        "--out", str(bare / "reports" / "report.html"), "--sv-dir", str(bare / "sv"),
                        "--snv-dir", str(bare / "snv"), "--minor-dir", str(bare / "minor"),
                        "--phava-dir", str(bare / "phava"), "--polish-dir", str(bare / "polish")],
                       capture_output=True, text=True)
    html = (bare / "reports" / "report.html").read_text() if (bare / "reports" / "report.html").is_file() else ""
    check("bare run folder: report written", r.returncode == 0 and "<h2>Run overview</h2>" in html,
          r.stderr.strip()[-300:])
    check("bare run folder: each missing step has a note",
          all(k in html for k in ("s18b_sv wrote no events.tsv", "s18c_snv wrote no comparisons.tsv",
                                  "s18d_minor wrote no summary.tsv", "s18e_phava wrote no summary.tsv",
                                  "s12b_polish wrote no info.json", "No pipeline.log found",
                                  "No MetaBAT2 bin")))

    check("all optional stages given: none named as not enabled", not_enabled(html) == [], f"{not_enabled(html)}")

    # 7. s12b_polish with info.json written by polish_tools.py
    pt = GP.resolve().parent / "polish_tools.py"
    spec = importlib.util.spec_from_file_location("polish_tools_unit", pt)
    ptm = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ptm)
    prun = tmp / "polrun"
    (prun / "reports").mkdir(parents=True)
    (prun / "consensus").mkdir()
    (prun / "reports" / "metrics.tsv").write_text(
        "sample\tassembly_type\tgenome_id\tcompleteness\tcontamination\n"
        "P1\tisolate_consensus\tP1\t99\t0.5\nP2\tisolate_consensus\tP2\t98\t0.4\nP3\tisolate_consensus\tP3\t97\t0.3\n")
    rnd = random.Random(5)
    draft = "".join(rnd.choice("ACGT") for _ in range(3000))
    other = {b: next(x for x in "ACGT" if x != b) for b in "ACGT"}
    plan = {"P1": [(100, draft[100], other[draft[100]], "PASS"), (1000, draft[1000], draft[1000] + "GG", "PASS"),
                   (2000, draft[2000:2002], draft[2000], "PASS"),
                   (2500, draft[2500:2502], other[draft[2500]] + other[draft[2501]], "LowVQ")],
            "P2": [(50, draft[50], other[draft[50]], "LowVQ")],
            "P3": []}
    ok_run, want_rows, polished_len = True, {}, {}
    for smp, chs in plan.items():
        d = prun / "polish" / smp
        (d / "dorado").mkdir(parents=True)
        write_seq(d / "draft.fasta", "ctg1 length=3000 circular=true", draft)
        write_seq(prun / "consensus" / f"{smp}.fasta", "ctg1 length=3000 circular=true", draft)
        pol = ptm.apply_changes(draft, [(q, r_, a_) for q, r_, a_, _ in chs])
        polished_len[smp] = len(pol)
        write_seq(d / "dorado" / "polished.fasta", "ctg1", pol)
        hdr = ["contig", "pos", "ref", "alt", "kind", "hp_len", "depth", "ref_reads", "alt_reads", "qual", "filter"]
        rows_ = [["ctg1", str(q + 1), r_, a_, ptm.kind_of(r_, a_), "1", "100", "10", "88", "12.5", f]
                 for q, r_, a_, f in chs]
        (d / "changes.tsv").write_text("\t".join(hdr) + "\n" + "".join("\t".join(x) + "\n" for x in rows_))
        want_rows[smp] = [dict(zip(hdr, x)) for x in rows_]
        (d / "stats.json").write_text(json.dumps({"reads": 400, "bases": 360000, "read_groups": {"": 400}}))
        (d / "sub.subsample.json").write_text(json.dumps(
            {"genome_size": 3000, "total_depth": 120.0, "seed": "polish1",
             "subsamples": {"100": {"fraction": 0.8325, "reads": 333, "bases": 299700, "depth": 99.9, "fastq": "x"}}}))
        r = subprocess.run([sys.executable, str(pt), "finalize", "--sample", smp, "--draft", str(d / "draft.fasta"),
                            "--polished", str(d / "dorado" / "polished.fasta"), "--changes", str(d / "changes.tsv"),
                            "--stats", str(d / "stats.json"), "--subsample", str(d / "sub.subsample.json"),
                            "--depth", "100", "--out-polished", str(d / "polished.fasta"),
                            "--out-info", str(d / "info.json"), "--dorado-version", "2.2.0"],
                           capture_output=True, text=True)
        ok_run &= r.returncode == 0
        if smp == "P1":
            r = subprocess.run([sys.executable, str(pt), "install", "--info", str(d / "info.json"),
                                "--polished", str(d / "polished.fasta"),
                                "--consensus", str(prun / "consensus" / "P1.fasta")], capture_output=True, text=True)
            ok_run &= r.returncode == 0
        if smp == "P3":   # the consensus changed after polishing (e.g. s12 ran again): the row is outdated
            write_seq(prun / "consensus" / "P3.fasta", "ctg1 length=2999 circular=true", draft[1:])
    check("s12b_polish: polish_tools.py finalize (and install for P1) ran", ok_run, r.stderr.strip()[-300:])
    r = subprocess.run([sys.executable, str(sub / "_report.py"), "--metrics", str(prun / "reports" / "metrics.tsv"),
                        "--out", str(prun / "reports" / "report.html"), "--polish-dir", str(prun / "polish")],
                       capture_output=True, text=True)
    phtml = (prun / "reports" / "report.html").read_text() if (prun / "reports" / "report.html").is_file() else ""
    pt_rows = {}
    for t in page_tables(phtml):
        if t["section"] == "assembly" and t["head"] and "depth (target / used)" in t["head"][-1]:
            pt_rows = {x[0]: dict(zip(t["head"][-1], x)) for x in t["body"]}
    for smp, kinds, filt, inst in (("P1", "DEL 1, INS 1, MNP 1, SNP 1", "LowVQ 1, PASS 3", "yes"),
                                   ("P2", "SNP 1", "LowVQ 1", "no"), ("P3", "none", "—", "outdated")):
        x = pt_rows.get(smp, {})
        want = {"changes": str(len(plan[smp])), "by kind": kinds, "dorado filter": filt, "installed": inst,
                "reads used": "333", "depth (target / used)": "100× / 99.9×",
                "length draft → polished (bp)": f"3,000 → {polished_len[smp]:,}"}
        got = {k: x.get(k) for k in want}
        check(f"s12b_polish: polishing table row of {smp}", got == want, f"{got} vs {want}")
    tsv_p = prun / "reports" / "report_polish_changes.tsv"
    got_rows = []
    if tsv_p.is_file():
        with open(tsv_p, newline="") as fh:
            got_rows = list(csv.DictReader(fh, delimiter="\t"))
    want_all = [dict(sample=smp, **x) for smp in ("P1", "P2") for x in want_rows[smp]]
    check("s12b_polish: report_polish_changes.tsv holds every change with its sample", got_rows == want_all,
          f"{len(got_rows)} rows vs {len(want_all)}")
    check("s12b_polish: lead counts samples and changes and names the outdated sample",
          "3 samples polished" in phtml and "5 changes in total" in phtml
          and "earlier consensus than the current one (outdated): P3." in phtml)
    check("s12b_polish enabled: the overview names s18b-s18e as not enabled, not s12b",
          not_enabled(phtml) == ["s18b_sv", "s18c_snv", "s18d_minor", "s18e_phava"], f"{not_enabled(phtml)}")

    # 11. s12b_polish in two passes, as polish_flye polishes a Flye assembly: finalize per pass, then combine
    qrun = tmp / "polpassrun"
    (qrun / "reports").mkdir(parents=True)
    (qrun / "consensus").mkdir()
    (qrun / "reports" / "metrics.tsv").write_text(
        "sample\tassembly_type\tgenome_id\tcompleteness\tcontamination\n"
        "F1\tisolate_consensus\tF1\t99\t0.5\nA1\tisolate_consensus\tA1\t99\t0.2\n")
    rnd = random.Random(11)
    fdraft = "".join(rnd.choice("ACGT") for _ in range(4000))
    p1 = [(300, fdraft[300], other[fdraft[300]], "PASS"), (1500, fdraft[1500], fdraft[1500] + "T", "PASS"),
          (3000, fdraft[3000:3002], fdraft[3000], "LowVQ")]
    g1 = ptm.apply_changes(fdraft, [(q, r_, a_) for q, r_, a_, _ in p1])
    p2 = [(700, g1[700], other[g1[700]], "PASS")]
    g2 = ptm.apply_changes(g1, [(q, r_, a_) for q, r_, a_, _ in p2])
    fd = qrun / "polish" / "F1"
    hdr = ["contig", "pos", "ref", "alt", "kind", "hp_len", "depth", "ref_reads", "alt_reads", "qual", "filter"]
    fd.mkdir(parents=True)
    write_seq(fd / "draft.fasta", "1 length=4000", fdraft)
    write_seq(qrun / "consensus" / "F1.fasta", "1 length=4000", fdraft)
    (fd / "stats.json").write_text(json.dumps({"reads": 500, "bases": 480000, "read_groups": {"": 500}}))
    (fd / "sub.subsample.json").write_text(json.dumps(
        {"genome_size": 4000, "total_depth": 120.0, "seed": "polish1",
         "subsamples": {"100": {"fraction": 0.83, "reads": 415, "bases": 398400, "depth": 99.6, "fastq": "x"}}}))
    ok_run, want_frows, prev = True, [], fd / "draft.fasta"
    for rn, (chs, gen) in enumerate(((p1, g1), (p2, g2)), 1):
        rd = fd / f"round{rn}"
        (rd / "dorado").mkdir(parents=True)
        (rd / "draft.fasta").write_text(prev.read_text())
        write_seq(rd / "dorado" / "consensus.fasta", "1", gen)
        rows_ = [["1", str(q + 1), r_, a_, ptm.kind_of(r_, a_), "1", "100", "9", "90", "20.0", f]
                 for q, r_, a_, f in chs]
        (rd / "changes.tsv").write_text("\t".join(hdr) + "\n" + "".join("\t".join(x) + "\n" for x in rows_))
        want_frows += [dict(zip(["round"] + hdr, [str(rn)] + x)) for x in rows_]
        r = subprocess.run([sys.executable, str(pt), "finalize", "--sample", "F1", "--draft", str(rd / "draft.fasta"),
                            "--polished", str(rd / "dorado" / "consensus.fasta"), "--changes", str(rd / "changes.tsv"),
                            "--stats", str(fd / "stats.json"), "--subsample", str(fd / "sub.subsample.json"),
                            "--depth", "100", "--out-polished", str(rd / "polished.fasta"),
                            "--out-info", str(rd / "info.json"), "--dorado-version", "2.2.0"], capture_output=True, text=True)
        ok_run &= r.returncode == 0
        prev = rd / "polished.fasta"
    r = subprocess.run([sys.executable, str(pt), "combine", "--sample", "F1", "--draft", str(fd / "draft.fasta"),
                        "--rounds", str(fd / "round1"), str(fd / "round2"), "--method", "flye",
                        "--out-polished", str(fd / "polished.fasta"), "--out-changes", str(fd / "changes.tsv"),
                        "--out-info", str(fd / "info.json")], capture_output=True, text=True)
    ok_run &= r.returncode == 0
    r2 = subprocess.run([sys.executable, str(pt), "install", "--info", str(fd / "info.json"), "--polished",
                         str(fd / "polished.fasta"), "--consensus", str(qrun / "consensus" / "F1.fasta")],
                        capture_output=True, text=True)
    ok_run &= r2.returncode == 0
    check("s12b_polish in 2 passes: finalize per pass, combine and install ran", ok_run,
          (r.stderr + r2.stderr).strip()[-300:])
    finfo = json.loads((fd / "info.json").read_text()) if (fd / "info.json").is_file() else {}
    check("s12b_polish in 2 passes: info.json spans draft to final genome",
          (finfo.get("rounds"), finfo.get("round_changes"), finfo.get("changes"), finfo.get("draft_length"),
           finfo.get("polished_length"), finfo.get("assembly_method"))
          == (2, [3, 1], 4, 4000, len(g2), "flye"), f"{finfo}")
    desc = subprocess.run([sys.executable, str(pt), "describe", "--info", str(fd / "info.json")],
                          capture_output=True, text=True).stdout
    check("s12b_polish in 2 passes: describe names the passes", "4 changes" in desc and "in 2 passes (3 + 1)" in desc,
          desc.strip())
    (qrun / "polish" / "summary.tsv").write_text(
        "sample\tassembly_method\tpasses\tresult\tdetail\n"
        "F1\tflye\t2\tpolished\t4 changes\n"
        "A1\tautocycler\t0\tskipped\tAutocycler consensus; polish_enabled is false\n")
    r = subprocess.run([sys.executable, str(sub / "_report.py"), "--metrics", str(qrun / "reports" / "metrics.tsv"),
                        "--out", str(qrun / "reports" / "report.html"), "--polish-dir", str(qrun / "polish")],
                       capture_output=True, text=True)
    fhtml = (qrun / "reports" / "report.html").read_text() if (qrun / "reports" / "report.html").is_file() else ""
    frow = {}
    for tb in page_tables(fhtml):
        if tb["section"] == "assembly" and tb["head"] and "passes" in tb["head"][-1]:
            frow = {x[0]: dict(zip(tb["head"][-1], x)) for x in tb["body"]}.get("F1", {})
    want = {"changes": "4", "passes": "2 (3 + 1)", "installed": "yes", "length draft → polished (bp)":
            f"4,000 → {len(g2):,}", "by kind": "DEL 1, INS 1, SNP 2", "dorado filter": "LowVQ 1, PASS 3"}
    got = {k: frow.get(k) for k in want}
    check("s12b_polish in 2 passes: polishing table row (passes, changes, kinds, length, installed)", got == want,
          f"{got} vs {want}")
    fch = []
    if (qrun / "reports" / "report_polish_changes.tsv").is_file():
        with open(qrun / "reports" / "report_polish_changes.tsv", newline="") as fh:
            fch = list(csv.DictReader(fh, delimiter="\t"))
    check("s12b_polish in 2 passes: report_polish_changes.tsv has every change with its pass",
          fch == [dict(sample="F1", **x) for x in want_frows], f"{len(fch)} rows")
    check("s12b_polish in 2 passes: lead counts passes and the skipped Autocycler consensus",
          "1 sample polished with dorado polish --bacteria, 1 of them in more than one pass; 4 changes in total." in fhtml
          and "1 sample with an Autocycler consensus not polished (polish_enabled is false)." in fhtml)
    # combine refuses passes that do not chain: pass 2 given first
    bad = subprocess.run([sys.executable, str(pt), "combine", "--sample", "F1", "--draft", str(fd / "draft.fasta"),
                          "--rounds", str(fd / "round2"), str(fd / "round1"), "--out-polished", str(tmp / "x.fasta"),
                          "--out-changes", str(tmp / "x.tsv"), "--out-info", str(tmp / "x.json")],
                         capture_output=True, text=True)
    check("s12b_polish: combine refuses passes that do not chain", bad.returncode != 0
          and "pass 1: its input is not the draft" in bad.stderr and not (tmp / "x.fasta").exists(), bad.stderr[-200:])

    # 12. s12b_polish ran and polished nothing (no consensus genome from Flye, polish_enabled false)
    nrun = tmp / "nopolrun"
    (nrun / "reports").mkdir(parents=True)
    (nrun / "polish").mkdir()
    (nrun / "reports" / "metrics.tsv").write_text(
        "sample\tassembly_type\tgenome_id\tcompleteness\tcontamination\nA1\tisolate_consensus\tA1\t99\t0.2\n"
        "A2\tisolate_consensus\tA2\t98\t0.3\n")
    (nrun / "polish" / "summary.tsv").write_text(
        "sample\tassembly_method\tpasses\tresult\tdetail\n"
        "A1\tautocycler\t0\tskipped\tAutocycler consensus; polish_enabled is false\n"
        "A2\tautocycler\t0\tskipped\tAutocycler consensus; polish_enabled is false\n")
    r = subprocess.run([sys.executable, str(sub / "_report.py"), "--metrics", str(nrun / "reports" / "metrics.tsv"),
                        "--out", str(nrun / "reports" / "report.html"), "--polish-dir", str(nrun / "polish")],
                       capture_output=True, text=True)
    nhtml = (nrun / "reports" / "report.html").read_text() if (nrun / "reports" / "report.html").is_file() else ""
    check("s12b_polish polished nothing: the report says why, not that info.json is missing",
          "No consensus genome was polished: none came from Flye, and polish_enabled is false." in nhtml
          and "wrote no info.json" not in nhtml and "polishing table" not in nhtml.lower()[:0], r.stderr[-200:])

    # 8. a broken section module
    (sub / "_report_phava.py").write_text("raise RuntimeError('broken on purpose')\n")
    r = subprocess.run([sys.executable, str(sub / "_report.py"), "--metrics", str(bare / "reports" / "metrics.tsv"),
                        "--out", str(bare / "reports" / "report2.html"), "--phava-dir", str(bare / "phava")],
                       capture_output=True, text=True)
    html2 = (bare / "reports" / "report2.html").read_text() if (bare / "reports" / "report2.html").is_file() else ""
    check("broken _report_phava.py: report written and the problem named",
          r.returncode == 0 and "_report_phava.py could not be loaded" in html2, r.stderr.strip()[-300:])
    check("stages without a folder named as not enabled (s12b, s18b-s18d)",
          not_enabled(html2) == ["s12b_polish", "s18b_sv", "s18c_snv", "s18d_minor"], f"{not_enabled(html2)}")

    # 13. the circular count of a polished Flye genome. Its headers carry no topology, so the report takes s11b's
    # count from min_search/summary.tsv; that count still holds after polishing changed the length (F2), while a
    # consensus that changed in another way keeps an unknown count (F3)
    crun = tmp / "polcircrun"
    for d_ in ("reports", "consensus", "min_search", "polish/F2"):
        (crun / d_).mkdir(parents=True)
    (crun / "reports" / "metrics.tsv").write_text(
        "sample\tassembly_type\tgenome_id\tcompleteness\tcontamination\n"
        "F2\tisolate_consensus\tF2\t99.9\t0.2\nF3\tisolate_consensus\tF3\t99.8\t0.3\n")
    rnd = random.Random(13)
    c2d = "".join(rnd.choice("ACGT") for _ in range(3000))
    c2p = c2d[:1000] + "T" + c2d[1000:]   # pass 1 inserts one base, pass 2 changes nothing
    fd2 = crun / "polish" / "F2"
    write_seq(fd2 / "draft.fasta", "1 length=3000", c2d)
    write_seq(crun / "consensus" / "F2.fasta", "1 length=3000", c2d)
    write_seq(crun / "consensus" / "F3.fasta", "1 length=2995", "".join(rnd.choice("ACGT") for _ in range(2995)))
    (fd2 / "stats.json").write_text(json.dumps({"reads": 400, "bases": 360000, "read_groups": {"": 400}}))
    (fd2 / "sub.subsample.json").write_text(json.dumps(
        {"genome_size": 3000, "total_depth": 120.0, "seed": "polish1",
         "subsamples": {"100": {"fraction": 0.83, "reads": 330, "bases": 300000, "depth": 100.0, "fastq": "x"}}}))
    ok13, prev, errs = True, fd2 / "draft.fasta", ""
    for rn, (chs, gen) in enumerate((([(999, c2d[999], c2d[999] + "T")], c2p), ([], c2p)), 1):
        rd = fd2 / f"round{rn}"
        (rd / "dorado").mkdir(parents=True)
        (rd / "draft.fasta").write_text(prev.read_text())
        write_seq(rd / "dorado" / "consensus.fasta", "1", gen)
        (rd / "changes.tsv").write_text("\t".join(hdr) + "\n" + "".join(
            "\t".join(["1", str(q + 1), r_, a_, ptm.kind_of(r_, a_), "1", "100", "9", "90", "20.0", "PASS"]) + "\n"
            for q, r_, a_ in chs))
        r = subprocess.run([sys.executable, str(pt), "finalize", "--sample", "F2", "--draft", str(rd / "draft.fasta"),
                            "--polished", str(rd / "dorado" / "consensus.fasta"), "--changes", str(rd / "changes.tsv"),
                            "--stats", str(fd2 / "stats.json"), "--subsample", str(fd2 / "sub.subsample.json"),
                            "--depth", "100", "--out-polished", str(rd / "polished.fasta"),
                            "--out-info", str(rd / "info.json"), "--dorado-version", "2.2.0"], capture_output=True, text=True)
        ok13 &= r.returncode == 0; errs += r.stderr
        prev = rd / "polished.fasta"
    r = subprocess.run([sys.executable, str(pt), "combine", "--sample", "F2", "--draft", str(fd2 / "draft.fasta"),
                        "--rounds", str(fd2 / "round1"), str(fd2 / "round2"), "--method", "flye",
                        "--out-polished", str(fd2 / "polished.fasta"), "--out-changes", str(fd2 / "changes.tsv"),
                        "--out-info", str(fd2 / "info.json")], capture_output=True, text=True)
    ok13 &= r.returncode == 0; errs += r.stderr
    r = subprocess.run([sys.executable, str(pt), "install", "--info", str(fd2 / "info.json"), "--polished",
                        str(fd2 / "polished.fasta"), "--consensus", str(crun / "consensus" / "F2.fasta")],
                       capture_output=True, text=True)
    ok13 &= r.returncode == 0; errs += r.stderr
    (crun / "polish" / "summary.tsv").write_text(
        "sample\tassembly_method\tpasses\tresult\tdetail\n"
        "F2\tflye\t2\tpolished\t1 changes\nF3\tflye\t2\tfailed\tsee pipeline.log\n")
    cols = ["sample", "genome_length", "explicit_min", "auto_min", "searched", "default_bases", "default_completeness",
            "decision", "chosen_min_assemblies", "installed", "bases", "contigs", "circular", "method", "flye_result",
            "chosen_cutoff"]
    (crun / "min_search" / "summary.tsv").write_text("\t".join(cols) + "\n" + "".join(
        "\t".join([smp, "3000", "", "4", "yes", "400", "12.1", "installed", "", "yes", "3000", "1", "0", "flye",
                   "installed", ""]) + "\n" for smp in ("F2", "F3")))
    r = subprocess.run([sys.executable, str(sub / "_report.py"), "--metrics", str(crun / "reports" / "metrics.tsv"),
                        "--out", str(crun / "reports" / "report.html"), "--polish-dir", str(crun / "polish")],
                       capture_output=True, text=True)
    chtml = (crun / "reports" / "report.html").read_text() if (crun / "reports" / "report.html").is_file() else ""
    ct = {}
    for tb in page_tables(chtml):
        if tb["section"] == "assembly" and tb["head"] and "contigs (circular)" in tb["head"][-1]:
            ct = {x[0]: dict(zip(tb["head"][-1], x)) for x in tb["body"]}
    check("polished Flye genome: polished in 2 passes, length changed, installed", ok13 and r.returncode == 0
          and (crun / "consensus" / "F2.fasta").read_text().startswith(">1 length=3001\n"), (errs + r.stderr).strip()[-300:])
    check("polished Flye genome: circular count from s11b although polishing changed the length (F2: 1 (0))",
          ct.get("F2", {}).get("contigs (circular)") == "1 (0)", f"{ct.get('F2', {}).get('contigs (circular)')}")
    check("a consensus that changed without polishing keeps an unknown circular count (F3: 1 (?))",
          ct.get("F3", {}).get("contigs (circular)") == "1 (?)", f"{ct.get('F3', {}).get('contigs (circular)')}")

    # 10. the method of the main assembly (s11b's Flye fallback): min_search/summary.tsv as min_search.py writes it
    frun = tmp / "flyerun"
    (frun / "reports").mkdir(parents=True)
    (frun / "consensus").mkdir()
    (frun / "min_search").mkdir()
    (frun / "reports" / "metrics.tsv").write_text(
        "sample\tassembly_type\tgenome_id\tcompleteness\tcontamination\n"
        "F1\tisolate_consensus\tF1\t99.9\t0.2\nL1\tisolate_consensus\tL1\t99.5\t0.3\n"
        "K1\tisolate_consensus\tK1\t14.0\t0.0\nN1\tisolate_consensus\tN1\t12.5\t0.0\n"
        "T1\tisolate_consensus\tT1\t99.96\t0.71\n")
    rnd = random.Random(11)
    for smp, n in (("F1", 3000), ("L1", 3000), ("K1", 400), ("N1", 400), ("T1", 3000)):
        write_seq(frun / "consensus" / f"{smp}.fasta", f"1 length={n}", "".join(rnd.choice("ACGT") for _ in range(n)))
    cols = ["sample", "genome_length", "explicit_min", "auto_min", "searched", "default_bases", "default_completeness",
            "decision", "chosen_min_assemblies", "installed", "method", "flye_result", "chosen_cutoff"]
    srows = [["F1", "3000", "", "4", "yes", "400", "12.1", "installed", "", "yes", "flye", "installed", ""],
             ["L1", "3000", "", "4", "yes", "500", "13.0", "installed", "3", "yes", "autocycler", "", ""],
             ["K1", "3000", "", "4", "yes", "400", "14.0", "keep", "", "", "autocycler",
              "not acceptable: contamination 1.22 > 1", ""],
             ["N1", "3000", "", "4", "yes", "400", "12.5", "not installed", "", "", "flye",
              "not installed: consensus/N1.fasta was already collected", ""],
             ["T1", "3000", "", "4", "yes", "1700", "86.2", "installed", "3", "yes", "autocycler",
              "not acceptable: contamination 30.58 > 2", "0.1"]]
    (frun / "min_search" / "summary.tsv").write_text(
        "\t".join(cols) + "\n" + "".join("\t".join(x) + "\n" for x in srows))
    r = subprocess.run([sys.executable, str(sub / "_report.py"), "--metrics", str(frun / "reports" / "metrics.tsv"),
                        "--out", str(frun / "reports" / "report.html")], capture_output=True, text=True)
    fhtml = (frun / "reports" / "report.html").read_text() if (frun / "reports" / "report.html").is_file() else ""
    at = {}
    for t in page_tables(fhtml):
        if t["section"] == "assembly" and t["head"] and "cluster minimum" in t["head"][-1]:
            at = {x[0]: dict(zip(t["head"][-1], x)) for x in t["body"]}
    check("Flye fallback: report written", r.returncode == 0 and bool(at), r.stderr.strip()[-300:])
    check("Flye fallback: cluster minimum column (Flye, lower minimum, default, minimum at another cutoff)",
          [at.get(s_, {}).get("cluster minimum") for s_ in ("F1", "L1", "K1", "N1", "T1")]
          == ["Flye (s11b)", "3 (s11b)", "4 (auto)", "4 (auto)", "3 at cutoff 0.1 (s11b)"],
          f"{[at.get(s_, {}).get('cluster minimum') for s_ in ('F1', 'L1', 'K1', 'N1', 'T1')]}")
    check("Flye fallback: checks name Flye's result where no minimum was acceptable",
          "Flye: not acceptable: contamination 1.22 > 1" in at.get("K1", {}).get("checks", "")
          and "acceptable Flye assembly not installed: consensus/N1.fasta was already collected"
          in at.get("N1", {}).get("checks", ""), f"{at.get('K1', {}).get('checks')} | {at.get('N1', {}).get('checks')}")
    ra = {}
    if (frun / "reports" / "report_assembly.tsv").is_file():
        with open(frun / "reports" / "report_assembly.tsv", newline="") as fh:
            ra = {x["sample"]: x for x in csv.DictReader(fh, delimiter="\t")}
    check("Flye fallback: method column of report_assembly.tsv",
          [ra.get(s_, {}).get("method") for s_ in ("F1", "L1", "K1", "N1")] == ["flye", "autocycler", "autocycler",
                                                                            "autocycler"],
          f"{[ra.get(s_, {}).get('method') for s_ in ('F1', 'L1', 'K1', 'N1')]}")
    check("Flye fallback: lead and overview name the Flye sample apart from the lower minimum",
          "chose a lower cluster minimum for L1 and T1." in fhtml
          and "No cluster minimum was acceptable for F1, so s11b_consensus_check installed a Flye assembly" in fhtml
          and "by a Flye assembly of all reads in 1 sample: F1 (99.9 % CheckM2)." in fhtml
          and "lower cluster minimum in 2 samples: L1 (3), T1 (3 at cutoff 0.1)." in fhtml)

    # 9. links and external resources
    links = re.findall(r'href="([^"#]+)"', html)
    missing = [x for x in links if not (bare / "reports" / x).is_file()]
    check("every linked file exists", not missing, f"missing: {missing}")
    check("no external resource", not re.search(r'(src|href)="(https?:)?//', html))

    n_fail = sum(1 for _, ok, _ in RESULTS if not ok)
    print(f"\n{len(RESULTS) - n_fail} of {len(RESULTS)} checks passed")
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
