#!/usr/bin/env python3
"""Checks a report.html written by s20_report against the run's own files (README "Report").

Every value is recomputed here from the stage outputs with code of its own (standard library only)
and compared with the report's tables and TSV files:

  structure    size, tables, rows, no embedded PNG, no external resource, every linked file present
  reads        read_stats.tsv against Autocycler's subsample.yaml (reads, bases, N50: counted by s05 from
               the same FASTQ) and, with --long-counts, against an awk count of bases in reads >= L
  assembly     size and contigs against consensus/<sample>.fasta; CheckM2 against quality_report.tsv;
               complete and closed counts; the samples s11b changed (min_search/summary.tsv), with a lower
               cluster minimum or a Flye assembly; the method of every main assembly in report_assembly.tsv
               and metrics.tsv against autocycler/<sample>/consensus_assembly.yaml, and no plasmid split of a
               Flye assembly; assemblies finished and attempted (autocycler/assemblies markers)
  taxonomy     samples whose GTDB-Tk genus differs from the samplesheet
  bins         bins per sample (metrics.tsv)
  variation    SV mixtures, SNV self calls (and their median), minority sites outside groups that change a
               protein, called invertons, each per sample from the stage's files; the assembly differences
               without a call of near-identical pairs (at most 25 calls)
  warnings     WARN/FAIL/SCAN events of the latest attempt of each stage, counted from the log backwards
  stages       the optional stages named as not enabled in the overview against the --<stage>-dir arguments
               of submit_scripts/s20_report.sh (s12b, s18b-s18e)
  polish       with --polish-dir: per sample, the polishing table (passes included) against polish/<sample>/info.json and
               changes.tsv (changes, kinds and dorado filters counted from changes.tsv; installed from the
               sha256 of consensus/<sample>.fasta); report_polish_changes.tsv row by row against changes.tsv

Usage: check_report.py --run <run folder> --samplesheet <tsv> [--long-counts <tsv sample, bases_ge_L>]
       [--long-read-length 10000] [--out results.tsv]          exit 0 when every check passes
"""
import argparse
import csv
import hashlib
import json
import re
import sys
from html.parser import HTMLParser
from pathlib import Path

PROTEIN = {"missense", "stop_gained", "stop_lost", "start_lost", "frameshift", "inframe_insertion",
           "inframe_deletion", "start_codon_changed"}
RESULTS = []


def check(area, name, expected, observed, ok=None):
    ok = (expected == observed) if ok is None else ok
    RESULTS.append((area, name, str(expected), str(observed), "PASS" if ok else "FAIL"))
    print(f"{'PASS' if ok else 'FAIL'}  {area}: {name}" + ("" if ok else f"  expected {expected!r}, got {observed!r}"))


def rows(p):
    p = Path(p)
    if not p.is_file():
        return []
    with p.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


class Tables(HTMLParser):
    """Every <table> of the page as (section id, header cells, body rows of cell texts)."""

    def __init__(self):
        super().__init__()
        self.tables, self.section, self.cur, self.cell, self.row, self.part = [], "", None, None, None, ""
        self.imgs, self.hrefs, self.srcs = 0, [], []

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        if tag == "section":
            self.section = a.get("id", "")
        elif tag == "table":
            self.cur = {"section": self.section, "head": [], "body": []}
        elif tag in ("thead", "tbody"):
            self.part = tag
        elif tag == "tr" and self.cur is not None:
            self.row = []
        elif tag in ("td", "th") and self.row is not None:
            self.cell = ""
        elif tag == "img":
            self.imgs += 1
        if "href" in a:
            self.hrefs.append(a["href"])
        if "src" in a:
            self.srcs.append(a["src"])

    def handle_endtag(self, tag):
        if tag in ("td", "th") and self.cell is not None:
            self.row.append(self.cell.strip())
            self.cell = None
        elif tag == "tr" and self.row is not None:
            (self.cur["head"] if self.part == "thead" else self.cur["body"]).append(self.row)
            self.row = None
        elif tag == "table" and self.cur is not None:
            self.tables.append(self.cur)
            self.cur = None

    def handle_data(self, d):
        if self.cell is not None:
            self.cell += d


def find(tables, section, first_col):
    for t in tables:
        if t["section"] == section and t["head"] and t["head"][-1][0] == first_col:
            cols = t["head"][-1]
            return [dict(zip(cols, r)) for r in t["body"]]
    return None


def find_col(tables, section, col):
    """The first table of a section whose header has the column col."""
    for t in tables:
        if t["section"] == section and t["head"] and col in t["head"][-1]:
            cols = t["head"][-1]
            return [dict(zip(cols, r)) for r in t["body"]]
    return None


def count_text(values):
    c = {}
    for v in values:
        c[v] = c.get(v, 0) + 1
    return ", ".join(f"{k} {n}" for k, n in sorted(c.items()))


OPTIONAL = {"polish": "s12b_polish", "sv": "s18b_sv", "snv": "s18c_snv", "minor": "s18d_minor", "phava": "s18e_phava"}


def fasta(p):
    out, n, h = [], None, ""
    with open(p) as fh:
        for line in fh:
            if line.startswith(">"):
                if n is not None:
                    out.append((n, h))
                n, h = 0, line
            else:
                n += len(line.strip())
    if n is not None:
        out.append((n, h))
    return out


def as_int(v):
    return int(v.replace(",", "")) if v not in ("", "—", None) else None


def as_num(v):
    """A number from a TSV cell; None for '', NA and other text."""
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True, type=Path)
    ap.add_argument("--samplesheet", required=True, type=Path)
    ap.add_argument("--long-counts", type=Path, default=None)
    ap.add_argument("--long-read-length", type=int, default=10000)
    ap.add_argument("--report-dir", type=Path, default=None, help="folder of report.html (default <run>/reports)")
    ap.add_argument("--out", type=Path, default=None)
    a = ap.parse_args()
    run = a.run
    rep = a.report_dir or run / "reports"
    html = (rep / "report.html").read_text()
    P = Tables()
    P.feed(html)
    ss = rows(a.samplesheet)
    samples = [r["sample"].strip() for r in ss]
    gl = {r["sample"].strip(): int(r["genome_length"]) for r in ss}

    # structure
    n_tr = sum(len(t["head"]) + len(t["body"]) for t in P.tables)
    print(f"report.html: {len(html.encode()):,} bytes, {len(P.tables)} tables, {n_tr} rows "
          f"({sum(len(t['body']) for t in P.tables)} body rows)")
    check("structure", "no <img> (no embedded PNG)", 0, P.imgs)
    check("structure", "no external resource", [], [x for x in P.hrefs + P.srcs if re.match(r"(https?:)?//", x)])
    links = [h for h in P.hrefs if not h.startswith("#")]
    check("structure", "every linked file exists", [], [h for h in links if not (rep / h).is_file()])
    check("structure", "report.html under 300 KB", True, len(html.encode()) < 300 * 1024)

    # reads
    rs = {r["sample"]: r for r in rows(rep / "read_stats.tsv")}
    for s in samples:
        y = {}
        yp = run / "autocycler" / s / "subsample.yaml"
        if yp.is_file():
            for line in yp.read_text().splitlines():
                m = re.match(r"^(input_read_\w+):\s*(\d+)\s*$", line)
                if m:
                    y[m.group(1)] = m.group(2)
        r = rs.get(s, {})
        if y:
            check("reads", f"{s}: reads, bases, N50 = s05 subsample.yaml",
                  (y.get("input_read_count"), y.get("input_read_bases"), y.get("input_read_n50")),
                  (r.get("reads"), r.get("bases"), r.get("n50")))
    if a.long_counts:
        lc = {r["sample"]: r["bases_ge"] for r in rows(a.long_counts)}
        for s in samples:
            if s in lc:
                check("reads", f"{s}: bases in reads >= {a.long_read_length} = awk count", lc[s],
                      rs.get(s, {}).get("bases_in_long_reads"))
    tab = find(P.tables, "reads", "sample")
    if tab is not None:
        for r in tab:
            s = r["sample"]
            b = rs.get(s, {}).get("bases")
            if b and gl.get(s):
                check("reads", f"{s}: depth shown = bases / genome_length", f"{int(b) / gl[s]:,.0f}", r["depth (×)"])
            lb = rs.get(s, {}).get("bases_in_long_reads")
            col = [k for k in r if k.startswith("depth in reads")][0]
            if lb and gl.get(s):
                check("reads", f"{s}: long-read depth shown", f"{int(lb) / gl[s]:,.1f}", r[col])

    # main assembly
    ck = {r["Name"]: r for r in rows(run / "checkm2" / "output" / "quality_report.tsv")}
    asm = find(P.tables, "assembly", "sample") or []
    by = {r["sample"]: r for r in asm}
    n_complete = n_closed = 0
    for s in samples:
        fp = run / "consensus" / f"{s}.fasta"
        r = by.get(s, {})
        if fp.is_file():
            cs = fasta(fp)
            circ = sum(1 for _, h in cs if "circular=true" in h)
            check("assembly", f"{s}: contigs (circular)", f"{len(cs)} ({circ})", r.get("contigs (circular)"))
            bp = sum(n for n, _ in cs)
            shown = r.get("size", "")
            unit = 1e6 if shown.endswith("Mb") else (1e3 if shown.endswith("kb") else 1)
            val = float(shown.split()[0]) * unit if shown and shown != "—" else None
            # the page rounds to 0.01 Mb or 0.1 kb
            check("assembly", f"{s}: size {shown} = {bp:,} bp", True,
                  val is not None and abs(val - bp) <= (0.005e6 if unit == 1e6 else 50))
            c = ck.get(s)
            if c:
                comp, cont = float(c["Completeness"]), float(c["Contamination"])
                check("assembly", f"{s}: CheckM2 completeness", f"{comp:.1f}", r.get("CheckM2 %"))
                if comp >= 90 and cont <= 5:
                    n_complete += 1
                    n_closed += circ == len(cs)
    lead = re.search(r'<section id="assembly">.*?<p class="lead">(\d+) of (\d+) main assemblies are complete.*?(\d+) of '
                     r"them are closed", html, re.S)
    check("assembly", "complete main assemblies (CheckM2 >= 90 %, <= 5 % contamination)", n_complete,
          int(lead.group(1)) if lead else None)
    check("assembly", "closed (complete, every contig circular)", n_closed, int(lead.group(3)) if lead else None)
    ms = rows(run / "min_search" / "summary.tsv")
    if ms:
        inst = sorted(r["sample"] for r in ms if r.get("decision") == "installed" and r.get("method") != "flye")
        check("assembly", "samples whose cluster minimum s11b chose", inst,
              sorted(s for s, r in by.items() if r.get("cluster minimum", "").endswith("(s11b)")
                     and not r.get("cluster minimum", "").startswith("Flye")))
        flye = sorted(r["sample"] for r in ms if r.get("decision") == "installed" and r.get("method") == "flye")
        check("assembly", "samples with a Flye assembly installed by s11b", flye,
              sorted(s for s, r in by.items() if r.get("cluster minimum", "") == "Flye (s11b)"))
    # the method of every main assembly: a bin that s17b installed (bin_consensus/<sample>/info.json, while the
    # consensus is still that genome), else the yaml s11b wrote next to the consensus it installed
    ra = {r["sample"]: r for r in rows(rep / "report_assembly.tsv")}
    meta = {r["sample"]: r for r in rows(run / "reports" / "metrics.tsv")
            if r.get("assembly_type") == "isolate_consensus"}
    bcm = {}
    for p in (sorted((run / "bin_consensus").glob("*/info.json")) if (run / "bin_consensus").is_dir() else []):
        try:
            i = json.loads(p.read_text())
            cons = run / "consensus" / f"{i['sample']}.fasta"
            if cons.is_file() and i.get("consensus_sha256") == hashlib.sha256(cons.read_bytes()).hexdigest():
                bcm[i["sample"]] = i
        except (OSError, ValueError, KeyError):
            pass
    for s in samples:
        y = run / "autocycler" / s / "consensus_assembly.yaml"
        m = ("bin" if s in bcm else
             "flye" if y.is_file() and "consensus_assembly_method: flye" in y.read_text(errors="replace").split("\n")
             else "autocycler")
        check("assembly", f"{s}: method in report_assembly.tsv = bin_consensus or consensus_assembly.yaml", m,
              ra.get(s, {}).get("method"))
        if "assembly_method" in meta.get(s, {}):
            check("assembly", f"{s}: assembly_method in metrics.tsv (s19) = bin_consensus or consensus_assembly.yaml", m,
                  meta[s]["assembly_method"])
            if m in ("flye", "bin"):
                check("assembly", f"{s}: {m} assembly not split into chromosome and plasmids (s19)", "0",
                      meta[s].get("plasmid_count"))
        if s in bcm:
            b = bcm[s].get("bin")
            check("assembly", f"{s}: source_bin in metrics.tsv (s19) and report_assembly.tsv = bin_consensus info.json",
                  (b, b), (meta.get(s, {}).get("source_bin"), ra.get(s, {}).get("source_bin")))
            check("assembly", f"{s}: cluster minimum column names s17b", "bin (s17b)", by.get(s, {}).get("cluster minimum"))
    ad = run / "autocycler" / "assemblies"
    if ad.is_dir():
        names = [p.name for p in ad.iterdir()]
        for s in samples:
            done = {re.sub(r"\.done$", "", n) for n in names if re.match(re.escape(s) + r"_[^_]+_\d+\.done$", n)}
            failed = {re.sub(r"\.failed$", "", n) for n in names if re.match(re.escape(s) + r"_[^_]+_\d+\.failed$", n)}
            check("assembly", f"{s}: assemblies finished/attempted", f"{len(done)}/{len(done | failed)}",
                  by.get(s, {}).get("assemblies"))

    # taxonomy
    gt = {}
    for f in sorted((run / "gtdbtk" / "output").glob("gtdbtk.*.summary.tsv")):
        for r in rows(f):
            gt[r["user_genome"]] = r["classification"]
    diff = []
    for r in ss:
        s = r["sample"].strip()
        g = re.search(r"g__([^;]*)", gt.get(s, ""))
        g = re.sub(r"_[A-Z]+$", "", g.group(1)).lower() if g else ""
        # as the report: a classification without the samplesheet's genus differs, an unclassified one ("Unclassified",
        # no g__) included; a genome without a classification is "not classified", and a sample without an expected
        # genus has no expectation
        exp_g = re.sub(r"_[A-Z]+$", "", r["genus"].strip()).lower()
        if gt.get(s, "").strip() and exp_g and g != exp_g:
            diff.append(s)
    tax = find(P.tables, "taxonomy", "sample") or []
    check("taxonomy", "samples whose GTDB-Tk genus differs from the samplesheet", diff,
          [r["sample"] for r in tax if r.get("match") == "genus differs"])
    T = {r["sample"]: r for r in tax}
    for s, i in bcm.items():
        check("taxonomy", f"{s}: the method cell says the classification is that of {i.get('bin')} (s17b)", True,
              f"of {i.get('bin')} before polishing, s17b" in T.get(s, {}).get("method", ""))

    # bins
    met = rows(run / "reports" / "metrics.tsv")
    nb = {}
    for r in met:
        if r["assembly_type"] == "metagenomic_bin":
            nb[r["sample"]] = nb.get(r["sample"], 0) + 1
    bt = find(P.tables, "bins", "sample") or []
    check("bins", "bins per sample", {s: n for s, n in nb.items()}, {r["sample"]: int(r["bins"]) for r in bt})
    BT = {r["sample"]: r for r in bt}
    for s, i in bcm.items():
        short = str(i.get("bin", ""))[len(s) + 1:]
        check("bins", f"{s}: {i.get('bin')} marked as installed as the consensus (s17b)", True,
              f"{short}:" in BT.get(s, {}).get("isolate's genus", "")
              and "installed as the consensus (s17b)" in BT.get(s, {}).get("isolate's genus", ""))

    # variation
    var = find(P.tables, "variation", "sample")
    if var is not None:
        V = {r["sample"]: r for r in var}
        ev = rows(run / "sv" / "events.tsv")
        if ev:
            for s in samples:
                n = sum(1 for r in ev if r["sample"] == s and r["status"] == "mixture")
                check("variation", f"{s}: SV mixtures", n, as_int(V.get(s, {}).get("mixtures")))
        comps = rows(run / "snv" / "comparisons.tsv")
        if comps:
            for r in comps:
                if r["kind"] == "self":
                    check("variation", f"{r['sample']}: SNV self calls", int(r["n_calls"]),
                          as_int(V.get(r["sample"], {}).get("self calls")))
            selfv = sorted(int(as_num(r.get("n_calls"))) for r in comps
                           if r["kind"] == "self" and as_num(r.get("n_calls")) is not None)
            if selfv:
                mid = len(selfv) // 2
                med = selfv[mid] if len(selfv) % 2 else (selfv[mid - 1] + selfv[mid]) / 2
                m = re.search(r"median ([\d.]+) per sample", html)
                check("variation", "SNV self calls: median per sample in the lead", f"{med:g}", m.group(1) if m else None)
            text = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", html))
            for r in comps:
                k = int(as_num(r.get("assembly_diffs_without_call")) or 0)
                if r["kind"] != "self" and (as_num(r.get("n_calls")) or 0) <= 25 and k:
                    pat = (rf"{re.escape(r['sample'])} vs {re.escape(r['reference'])}: [^;]*?, and {k} differences "
                           r"between the two assemblies without a call")
                    check("variation", f"{r['sample']} vs {r['reference']}: assembly differences without a call "
                          "named as such", True, bool(re.search(pat, text)))
        for s in samples:
            sp = run / "minor" / s / "sites.tsv"
            if sp.is_file():
                n = sum(1 for r in rows(sp) if r["group"] in ("-", "") and r["status"] == "called"
                        and r["effect"] in PROTEIN)
                check("variation", f"{s}: minority sites outside groups that change a protein", n,
                      as_int(V.get(s, {}).get("isolated protein-changing")))
        called = rows(run / "phava" / "invertons_called.tsv")
        if (run / "phava" / "summary.tsv").is_file():
            for s in samples:
                # a sample that PhaVa did not assess (no phava/<sample>/.done) has no value in the report, not 0
                n = (sum(1 for r in called if r["sample"] == s) if (run / "phava" / s / ".done").is_file() else None)
                check("variation", f"{s}: called invertons", n, as_int(V.get(s, {}).get("called invertons")))

    # warnings: walk the log backwards; a stage's events count until its START is met
    log = run / "pipeline.log"
    if log.is_file():
        lines, seen = [], set()
        for line in log.read_text(errors="replace").splitlines():
            if line not in seen:
                seen.add(line)
                lines.append(line)
        started, n = set(), 0
        for line in reversed(lines):
            m = re.match(r"^\S+\s+\[(\w+)\]\s+(\S+)", line)
            if not m:
                continue
            lvl, st = m.groups()
            if lvl == "START":
                started.add(st)
            elif lvl in ("WARN", "FAIL", "SCAN") and st not in started and st != "s20_report":
                n += 1
        w = re.search(r'<section id="warnings">.*?<p class="lead">([\d,]+) warnings?', html, re.S)
        check("warnings", "WARN/FAIL/SCAN events of the latest attempts", n,
              int(w.group(1).replace(",", "")) if w else 0)

    # stages: the overview names the optional stages s20_report.sh gives no folder for
    s20 = run / "submit_scripts" / "s20_report.sh"
    polish_dir = None
    if s20.is_file():
        sh = s20.read_text()
        given = {k: re.search(rf"--{k}-dir\s+(\S+)", sh) for k in OPTIONAL}
        polish_dir = Path(given["polish"].group(1)) if given["polish"] else None
        m = re.search(r"Not enabled in this run: (.*?)\.</", html, re.S)
        check("stages", "optional stages named as not enabled in the overview",
              sorted(v for k, v in OPTIONAL.items() if not given[k]),
              sorted(re.findall(r"\((s1\d\w*)\)", m.group(1))) if m else [])
    else:
        check("stages", "submit_scripts/s20_report.sh present", True, False)

    # polish: the table under the main assembly and report_polish_changes.tsv against polish/<sample>/
    infos = sorted(polish_dir.glob("*/info.json")) if polish_dir else []
    pt = find_col(P.tables, "assembly", "depth (target / used)")
    check("polish", "polishing table present when s12b_polish is enabled and has results", bool(infos), pt is not None)
    summ = rows(polish_dir / "summary.tsv") if polish_dir and (polish_dir / "summary.tsv").is_file() else []
    if summ and not infos:
        check("polish", "s12b_polish polished no genome: the report says so (polish/summary.tsv)", True,
              "No consensus genome was polished" in html)
    if infos and pt is not None:
        T = {r["sample"]: r for r in pt}
        allch = rows(rep / "report_polish_changes.tsv")
        total = 0
        check("polish", "one row per polished sample", sorted(json.loads(i.read_text())["sample"] for i in infos),
              sorted(T))
        for s, bi in bcm.items():
            pi = polish_dir / s / "info.json"
            d = json.loads(pi.read_text()) if pi.is_file() else {}
            check("polish", f"{s}: polished by s17b in the passes its record names (method bin)",
                  ("bin", bi.get("polish_rounds")), (d.get("assembly_method"), d.get("rounds")))
        for i in infos:
            d = json.loads(i.read_text())
            s = d["sample"]
            ch = rows(i.parent / "changes.tsv")
            total += len(ch)
            r = T.get(s, {})
            check("polish", f"{s}: changes (changes.tsv rows; info.json)", (len(ch), len(ch)),
                  (as_int(r.get("changes")), int(d["changes"])))
            check("polish", f"{s}: by kind (counted from changes.tsv)", count_text(x["kind"] for x in ch) or "none",
                  r.get("by kind"))
            check("polish", f"{s}: dorado filter (counted from changes.tsv)",
                  count_text(x["filter"] for x in ch) if ch and "filter" in ch[0] else "—", r.get("dorado filter"))
            check("polish", f"{s}: reads used", int(d["reads_used"]), as_int(r.get("reads used")))
            nr = int(d.get("rounds") or 1)
            check("polish", f"{s}: passes (info.json rounds and round_changes)",
                  f"{nr} ({' + '.join(str(x) for x in d.get('round_changes', []))})" if nr > 1 else "1", r.get("passes"))
            check("polish", f"{s}: depth target / used", f"{d['depth_target']}× / {d['depth_realised']}×",
                  r.get("depth (target / used)"))
            lens = re.findall(r"[\d,]+", r.get("length draft → polished (bp)", ""))
            check("polish", f"{s}: length draft -> polished", (int(d["draft_length"]), int(d["polished_length"])),
                  tuple(as_int(x) for x in lens))
            cons = run / "consensus" / f"{s}.fasta"
            cur = hashlib.sha256(cons.read_bytes()).hexdigest() if cons.is_file() else None
            want = ("—" if cur is None else "yes" if d.get("installed_sha256") == cur
                    else "no" if d.get("draft_sha256") == cur else "outdated")
            check("polish", f"{s}: installed (sha256 of the consensus against info.json)", want, r.get("installed"))
            mine = [{k: v for k, v in x.items() if k != "sample"} for x in allch if x.get("sample") == s]
            check("polish", f"{s}: report_polish_changes.tsv rows equal changes.tsv (rows compared)", len(ch), len(mine),
                  ok=(ch == mine))
        check("polish", "report_polish_changes.tsv: every row from a polished sample", total, len(allch))
        m = re.search(r"([\d,]+) changes? in total", html)
        check("polish", "changes in total (lead)", total, as_int(m.group(1)) if m else None)

    if a.out:
        with a.out.open("w") as fh:
            fh.write("area\tcheck\texpected\tobserved\tresult\n")
            for r in RESULTS:
                fh.write("\t".join(x.replace("\t", " ") for x in r) + "\n")
    n_fail = sum(1 for r in RESULTS if r[4] == "FAIL")
    print(f"\n{len(RESULTS) - n_fail} of {len(RESULTS)} checks passed")
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
