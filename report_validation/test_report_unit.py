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
  7. A broken _report_phava.py: the report is still written and names the problem.
  8. Every TSV linked from report.html exists; no external resource is loaded.

Usage: python3 test_report_unit.py [path/to/generate_pipeline.py]   (exit 0 when all pass)
"""
import ast
import os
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

    # 7. a broken section module
    (sub / "_report_phava.py").write_text("raise RuntimeError('broken on purpose')\n")
    r = subprocess.run([sys.executable, str(sub / "_report.py"), "--metrics", str(bare / "reports" / "metrics.tsv"),
                        "--out", str(bare / "reports" / "report2.html"), "--phava-dir", str(bare / "phava")],
                       capture_output=True, text=True)
    html2 = (bare / "reports" / "report2.html").read_text() if (bare / "reports" / "report2.html").is_file() else ""
    check("broken _report_phava.py: report written and the problem named",
          r.returncode == 0 and "_report_phava.py could not be loaded" in html2, r.stderr.strip()[-300:])

    # 8. links and external resources
    links = re.findall(r'href="([^"#]+)"', html)
    missing = [x for x in links if not (bare / "reports" / x).is_file()]
    check("every linked file exists", not missing, f"missing: {missing}")
    check("no external resource", not re.search(r'(src|href)="(https?:)?//', html))

    n_fail = sum(1 for _, ok, _ in RESULTS if not ok)
    print(f"\n{len(RESULTS) - n_fail} of {len(RESULTS)} checks passed")
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
