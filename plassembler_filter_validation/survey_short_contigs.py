#!/usr/bin/env python3
"""Plassembler contigs of at most --threshold bp in finished runs: did they enter compress, which Autocycler
cluster took them and did it pass QC, and is their sequence in the final consensus?

usage: survey_short_contigs.py --run LABEL=DIR [--run LABEL=DIR ...] [--threshold 2000] [--min-length 1000]
           [--max-contigs 25] --minimap2 PATH --out-prefix PREFIX

DIR is a copy of a run made with copy_survey_inputs.sh (or a run folder; it is only read). Writes
PREFIX.contigs.tsv (one row per Plassembler contig of at most --threshold bp), PREFIX.assemblies.tsv (one row per
Plassembler assembly), PREFIX.samples.tsv (one row per sample with Plassembler output) and PREFIX.length_bins.tsv
(all Plassembler contigs per run and length bin: how many entered compress and how many are in a passing cluster).

In the consensus: each short contig is aligned (minimap2 -x map-ont -c) to consensus/<sample>.fasta; the consensus
contig that covers most of it is reported with the share of the short contig it covers and the identity. 'separate
contig': at least 90 % covered by a consensus contig of at most 2.5 x its length (or its length + 500 bp); 'within
a larger contig': at least 90 % covered by a longer consensus contig; 'partly': 30-90 %; 'absent': less.
Python 3.6+, standard library only.
"""
import argparse
import collections
import csv
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

PLASS_RE = re.compile(r"^(?P<sample>.+)_plassembler_(?P<sub>\d+)\.fasta$")
ASM_RE = re.compile(r"^(?P<sample>.+)_(?P<asm>canu|flye|metamdbg|miniasm|necat|nextdenovo|plassembler|raven)_\d+\.fasta$")


def read_fasta(path):
    """[(name, header, length)] of a FASTA file (name: first word of the header)."""
    out, header, n = [], None, 0
    with open(str(path), errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    out.append((header[1:].split()[0] if header[1:].split() else "", header, n))
                header, n = line, 0
            else:
                n += len(line.strip())
    if header is not None:
        out.append((header[1:].split()[0] if header[1:].split() else "", header, n))
    return out


def read_tsv(path):
    path = Path(path)
    if not path.is_file():
        return []
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_decision(path):
    """min_search/<sample>/decision.tsv: lines key<TAB>value (min_search.py write_decision)."""
    path = Path(path)
    if not path.is_file():
        return {}
    return dict(x.split("\t", 1) for x in path.read_text().splitlines() if "\t" in x)


def automatic_minimum(n):
    """autocycler cluster without --min_assemblies (0.8.1): a quarter of the assemblies, rounded, at least 2."""
    if not n:
        return ""
    return 1 if n == 1 else max(2, (n + 2) // 4)


def header_tag(header, key):
    m = re.search(r"\b%s=(\S+)" % re.escape(key), header)
    return m.group(1) if m else ""


def best_hits(minimap2, target, queries, threads=2):
    """{query: (target, target_len, covered_fraction, identity)} from minimap2 -x map-ont -c."""
    if not queries or not Path(target).is_file() or not minimap2:
        return {}
    with tempfile.TemporaryDirectory() as tmp:
        q = Path(tmp) / "q.fa"
        with q.open("w") as fh:
            for name, seq in queries:
                fh.write(">%s\n%s\n" % (name, seq))
        res = subprocess.run([minimap2, "-c", "-x", "map-ont", "-N", "20", "-t", str(threads), str(target), str(q)],
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        if res.returncode != 0:
            sys.stderr.write("minimap2 failed on %s: %s\n" % (target, res.stderr[-500:]))
            return {}
    per = collections.defaultdict(lambda: collections.defaultdict(list))
    qlen, tlen = {}, {}
    for line in res.stdout.splitlines():
        f = line.split("\t")
        if len(f) < 12:
            continue
        qn, ql, qs, qe, tn, tl = f[0], int(f[1]), int(f[2]), int(f[3]), f[5], int(f[6])
        per[qn][tn].append((qs, qe, int(f[9]), int(f[10])))
        qlen[qn], tlen[tn] = ql, tl
    out = {}
    for qn, targets in per.items():
        best = None
        for tn, hits in targets.items():
            ivs = sorted((h[0], h[1]) for h in hits)
            covered, cs, ce = 0, None, None
            for s, e in ivs:
                if cs is None or s > ce:
                    if cs is not None:
                        covered += ce - cs
                    cs, ce = s, e
                else:
                    ce = max(ce, e)
            if cs is not None:
                covered += ce - cs
            ident = sum(h[2] for h in hits) / float(max(1, sum(h[3] for h in hits)))
            key = (covered, ident)
            if best is None or key > best[0]:
                best = (key, tn, tlen[tn], covered / float(qlen[qn]), ident)
        out[qn] = best[1:]
    return out


def classify(qlen, hit):
    if not hit:
        return "absent"
    _, tl, cov, _ = hit
    if cov >= 0.9:
        return "separate contig" if tl <= max(2.5 * qlen, qlen + 500) else "within a larger contig"
    return "partly" if cov >= 0.3 else "absent"


def sequences_of(path, names):
    """{name: sequence} for the named records of a FASTA file."""
    want, out, cur, buf = set(names), {}, None, []
    with open(str(path), errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if cur in want:
                    out[cur] = "".join(buf)
                cur = line[1:].split()[0] if line[1:].split() else ""
                buf = []
            else:
                buf.append(line.strip())
    if cur in want:
        out[cur] = "".join(buf)
    return out


BINS = [(1000, "<=1000"), (2000, "1001-2000"), (5000, "2001-5000"), (20000, "5001-20000"), (10 ** 12, ">20000")]
bins = collections.defaultdict(lambda: collections.Counter())


def survey_run(label, run, a, rows_c, rows_a, rows_s):
    run = Path(run)
    flat = run / "autocycler" / "assemblies"
    plass = collections.defaultdict(list)
    for f in sorted(flat.glob("*_plassembler_*.fasta")):
        m = PLASS_RE.match(f.name)
        if m:
            plass[m.group("sample")].append(f)
    no_plasmids = collections.Counter()
    for f in sorted(flat.glob("*_plassembler_*.done")):
        fasta = f.with_suffix(".fasta")
        if not fasta.exists():
            m = re.match(r"^(.+)_plassembler_\d+\.done$", f.name)
            if m:
                no_plasmids[m.group(1)] += 1
    samples = sorted(set(plass) | set(no_plasmids))
    for S in samples:
        ac = run / "autocycler" / S
        clus = read_tsv(ac / "clustering" / "clustering.tsv")
        by_contig = {(r.get("file_name"), r.get("contig_name")): r for r in clus}
        cluster_members = collections.defaultdict(list)
        for r in clus:
            cluster_members[r.get("all_clusters")].append(r)
        files_now = {r.get("file_name") for r in clus if r.get("file_name")}
        dflt = read_tsv(run / "min_search" / S / "default" / "clustering" / "clustering.tsv")
        dflt_by = {(r.get("file_name"), r.get("contig_name")): r for r in dflt}
        min_setting = ""
        p = ac / "clustering" / "pipeline_min_assemblies.txt"
        if p.is_file():
            min_setting = p.read_text().strip()
        dec = read_decision(run / "min_search" / S / "decision.tsv")
        decision = dec.get("decision", "")
        if dec.get("min_assemblies"):
            decision += " (min_assemblies %s)" % dec["min_assemblies"]
        if dec.get("reason"):
            decision += " (%s)" % dec["reason"]
        cons = run / "consensus" / ("%s.fasta" % S)
        cons_contigs = read_fasta(cons) if cons.is_file() else []
        dcons = run / "min_search" / S / "default" / "consensus_assembly.fasta"
        short_rows, emptied, queries = [], 0, []
        n_short_all = n_short_in = bp_short_in = 0
        for f in plass[S]:
            recs = read_fasta(f)
            org = run / "autocycler" / "assemblies_fasta" / S / f.name
            org_names = {n for n, _, _ in read_fasta(org)} if org.is_file() else None
            for name, _, ln in recs:
                b = next(lab for lim, lab in BINS if ln <= lim)
                r0 = by_contig.get((f.name, name))
                bins[(label, b)]["contigs"] += 1
                bins[(label, b)]["bp"] += ln
                bins[(label, b)]["entered_compress"] += 1 if (org_names and name in org_names) else 0
                bins[(label, b)]["in_passing_cluster"] += 1 if (r0 and r0.get("passing_clusters") not in (None, "", "none")) else 0
            kept_now = [r for r in recs if r[2] >= a.min_length]
            kept_now = sorted(kept_now, key=lambda r: -r[2])[:a.max_contigs] if a.max_contigs > 0 else kept_now
            kept_new = [r for r in kept_now if r[2] > a.threshold]
            short = [r for r in recs if r[2] <= a.threshold]
            organized_now = len(org_names) if org_names is not None else 0
            is_emptied = organized_now > 0 and not kept_new
            emptied += 1 if is_emptied else 0
            rows_a.append({
                "run": label, "sample": S, "assembly": f.name, "contigs": len(recs), "bp": sum(r[2] for r in recs),
                "contigs_le_threshold": len(short), "bp_le_threshold": sum(r[2] for r in short),
                "contigs_organized_now": organized_now if org_names is not None else "not organized",
                "contigs_organized_new": len(kept_new),
                "le_threshold_entering_compress_now": sum(1 for r in short if org_names and r[0] in org_names),
                "bp_le_threshold_entering_compress_now": sum(r[2] for r in short if org_names and r[0] in org_names),
                "left_without_contigs_by_filter": "yes" if is_emptied else "no",
            })
            for name, header, ln in short:
                n_short_all += 1
                entered = bool(org_names) and name in org_names
                if entered:
                    n_short_in += 1
                    bp_short_in += ln
                if org_names is None:
                    s07 = "assembly not organized"
                elif entered:
                    s07 = "kept (entered compress)"
                elif ln < a.min_length:
                    s07 = "dropped by min_contig_length"
                else:
                    s07 = "dropped by max_contigs"
                r = by_contig.get((f.name, name))
                row = {
                    "run": label, "sample": S, "assembly": f.name, "contig": name, "length_bp": ln,
                    "copy_number_long": header_tag(header, "plasmid_copy_number_long"),
                    "copy_number_short": header_tag(header, "plasmid_copy_number_short"),
                    "s07_now": s07,
                    "new_filter": ("dropped by the new filter" if entered else "no change (not in compress already)"),
                    "cluster": r.get("all_clusters", "") if r else "",
                    "cluster_qc": ("pass" if r and r.get("passing_clusters") not in (None, "", "none") else
                                   ("fail" if r else "")),
                    "cluster_sequences": "", "cluster_assemblies": "", "cluster_assemblers": "",
                    "default_cluster_qc": "",
                }
                if r:
                    mem = cluster_members.get(r.get("all_clusters"), [])
                    row["cluster_sequences"] = len(mem)
                    row["cluster_assemblies"] = len({m.get("file_name") for m in mem})
                    cnt = collections.Counter()
                    for m in mem:
                        mm = ASM_RE.match(m.get("file_name", ""))
                        cnt[mm.group("asm") if mm else "?"] += 1
                    row["cluster_assemblers"] = ",".join("%s:%d" % kv for kv in sorted(cnt.items()))
                d = dflt_by.get((f.name, name))
                if d:
                    row["default_cluster_qc"] = "pass" if d.get("passing_clusters") not in (None, "", "none") else "fail"
                short_rows.append(row)
                queries.append(("%s|%s" % (f.name, name), f, name, ln))
        # sequences of the short contigs, aligned to the final consensus (and to Autocycler's own if s11b replaced it)
        seqs = []
        by_file = collections.defaultdict(list)
        for q, f, name, ln in queries:
            by_file[f].append(name)
        got = {}
        for f, names in by_file.items():
            for name, seq in sequences_of(f, names).items():
                got["%s|%s" % (f.name, name)] = seq
        for q, f, name, ln in queries:
            if got.get(q):
                seqs.append((q, got[q]))
        hits = best_hits(a.minimap2, cons, seqs)
        dhits = best_hits(a.minimap2, dcons, seqs) if dcons.is_file() else {}
        cls_counter = collections.Counter()
        cls_in_counter = collections.Counter()
        for row in short_rows:
            q = "%s|%s" % (row["assembly"], row["contig"])
            h = hits.get(q)
            row["consensus_contig"] = h[0] if h else ""
            row["consensus_contig_bp"] = h[1] if h else ""
            row["covered_fraction"] = "%.3f" % h[2] if h else ""
            row["identity"] = "%.4f" % h[3] if h else ""
            row["in_final_consensus"] = classify(row["length_bp"], h) if cons.is_file() else "no consensus"
            row["in_autocycler_default_consensus"] = (classify(row["length_bp"], dhits.get(q)) if dcons.is_file()
                                                      else "")
            cls_counter[row["in_final_consensus"]] += 1
            if row["s07_now"].startswith("kept"):
                cls_in_counter[row["in_final_consensus"]] += 1
            rows_c.append(row)
        n_now = len(files_now)
        n_new = n_now - emptied if n_now else 0
        rows_s.append({
            "run": label, "sample": S, "plassembler_fasta": len(plass[S]), "plassembler_no_plasmids": no_plasmids[S],
            "short_contigs": n_short_all, "short_contigs_entering_compress": n_short_in,
            "short_bp_entering_compress": bp_short_in,
            "plassembler_assemblies_left_without_contigs": emptied,
            "assemblies_clustered_now": n_now or "", "assemblies_clustered_with_filter": n_new or "",
            "automatic_min_now": automatic_minimum(n_now), "automatic_min_with_filter": automatic_minimum(n_new),
            "clustering_min_setting": min_setting, "s11b_decision": decision,
            "short_entering_compress_in_passing_cluster": sum(1 for r in short_rows if r["cluster_qc"] == "pass"),
            "short_in_final_consensus": ";".join("%s:%d" % kv for kv in sorted(cls_counter.items())),
            "short_entering_compress_in_final_consensus": ";".join("%s:%d" % kv for kv in sorted(cls_in_counter.items())),
            "consensus_contigs": len(cons_contigs), "consensus_bp": sum(r[2] for r in cons_contigs),
            "affected": "yes" if n_short_in else "no",
        })


def write(path, rows):
    if not rows:
        Path(path).write_text("")
        return
    cols = list(rows[0].keys())
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--run", action="append", required=True, help="LABEL=DIR")
    p.add_argument("--threshold", type=int, default=2000)
    p.add_argument("--min-length", type=int, default=1000)
    p.add_argument("--max-contigs", type=int, default=25)
    p.add_argument("--minimap2", default="")
    p.add_argument("--out-prefix", required=True)
    a = p.parse_args(argv)
    rows_c, rows_a, rows_s = [], [], []
    for spec in a.run:
        label, _, d = spec.partition("=")
        survey_run(label, d, a, rows_c, rows_a, rows_s)
    write(a.out_prefix + ".contigs.tsv", rows_c)
    write(a.out_prefix + ".assemblies.tsv", rows_a)
    write(a.out_prefix + ".samples.tsv", rows_s)
    write(a.out_prefix + ".length_bins.tsv", [
        {"run": run, "length_bin": b, "contigs": bins[(run, b)]["contigs"], "bp": bins[(run, b)]["bp"],
         "entered_compress": bins[(run, b)]["entered_compress"], "in_passing_cluster": bins[(run, b)]["in_passing_cluster"]}
        for run in [spec.partition("=")[0] for spec in a.run] for _, b in BINS])
    print("contigs <= %d bp: %d; entering compress: %d; samples: %d (affected %d)" % (
        a.threshold, len(rows_c), sum(1 for r in rows_c if r["s07_now"].startswith("kept")), len(rows_s),
        sum(1 for r in rows_s if r["affected"] == "yes")))


if __name__ == "__main__":
    main()
