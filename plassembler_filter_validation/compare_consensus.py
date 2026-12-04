#!/usr/bin/env python3
"""Compare the Autocycler results of reruns (arms) with each other and with the finished run, per sample.

usage: compare_consensus.py --samples S1,S2 --arm LABEL=RUN [--arm LABEL=RUN ...] [--threshold 2000]
                            --minimap2 PATH --out PREFIX

RUN: a run folder or a copy with autocycler/assemblies_fasta/<sample>/, autocycler/<sample>/clustering/clustering.tsv,
autocycler/<sample>/consensus_assembly.fasta, min_search/<sample>/ (decision.tsv, candidates.tsv, default/) and
optionally consensus/<sample>.fasta. The first arm is the reference of the comparisons named in --pairs
(default: every arm against the first).

Writes PREFIX.tsv (one row per sample and arm: organized copies, clustering, Autocycler's own consensus, the s11b
decision, the final consensus), PREFIX.pairs.tsv (one row per sample and pair of arms: what is identical, which
clusters and consensus contigs differ) and PREFIX.elements.tsv (consensus contigs of one arm not found in the other:
less than 95 % of the contig covered at 99 % identity by minimap2 -x asm5).
Python 3.6+, standard library only.
"""
import argparse
import collections
import csv
import hashlib
import re
import subprocess
import sys
import tempfile
from pathlib import Path

PLASS_RE = re.compile(r"_plassembler_\d+\.fasta$")


def read_fasta_seqs(path):
    out, name, buf = [], None, []
    with open(str(path)) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    out.append((name, "".join(buf)))
                name, buf = line[1:], []
            else:
                buf.append(line.strip())
    if name is not None:
        out.append((name, "".join(buf)))
    return out


def sha_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_tsv(path):
    path = Path(path)
    if not path.is_file():
        return []
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_kv(path):
    path = Path(path)
    if not path.is_file():
        return {}
    return dict(x.split("\t", 1) for x in path.read_text().splitlines() if "\t" in x)


def fasta_summary(path):
    if not path or not Path(path).is_file():
        return {"contigs": "", "bp": "", "lengths": "", "sha256": "", "seqset": ""}
    recs = read_fasta_seqs(path)
    lens = sorted((len(s) for _, s in recs), reverse=True)
    seqset = hashlib.sha256("\n".join(sorted(s for _, s in recs)).encode()).hexdigest()
    return {"contigs": len(recs), "bp": sum(lens), "lengths": ",".join(map(str, lens[:12])) + (",..." if len(lens) > 12 else ""),
            "sha256": sha_file(path)[:16], "seqset": seqset[:16]}


def clustering(run, S):
    rows = read_tsv(Path(run) / "autocycler" / S / "clustering" / "clustering.tsv")
    members = collections.defaultdict(set)
    passing = {}
    for r in rows:
        key = (r["file_name"], r["contig_name"])
        members[r["all_clusters"]].add(key)
        passing[r["all_clusters"]] = r["passing_clusters"] not in ("", "none", None)
    return rows, members, passing


def partition(members, passing, drop):
    """{frozenset(members without the dropped contigs): passed QC}"""
    out = {}
    for c, m in members.items():
        k = frozenset(m - drop)
        if k:
            out[k] = passing[c]
    return out


def short_plassembler(rows, threshold):
    return {(r["file_name"], r["contig_name"]) for r in rows
            if PLASS_RE.search(r["file_name"]) and int(r["length"]) <= threshold}


def coverage(minimap2, query, target):
    """{query contig: (covered fraction at >= 99 % identity, best target)} from minimap2 -x asm5."""
    if not Path(query).is_file() or not Path(target).is_file():
        return {}
    res = subprocess.run([minimap2, "-c", "-x", "asm5", "-t", "4", str(target), str(query)],
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    ivs = collections.defaultdict(list)
    best = {}
    qlen = {}
    for line in res.stdout.splitlines():
        f = line.split("\t")
        if len(f) < 12:
            continue
        q, ql, qs, qe, t = f[0], int(f[1]), int(f[2]), int(f[3]), f[5]
        qlen[q] = ql
        if int(f[9]) / float(max(1, int(f[10]))) >= 0.99:
            ivs[q].append((qs, qe))
            best.setdefault(q, t)
    out = {}
    for q in qlen:
        cov, cs, ce = 0, None, None
        for s, e in sorted(ivs.get(q, [])):
            if cs is None or s > ce:
                if cs is not None:
                    cov += ce - cs
                cs, ce = s, e
            else:
                ce = max(ce, e)
        if cs is not None:
            cov += ce - cs
        out[q] = (cov / float(qlen[q]), best.get(q, ""))
    return out


def arm_paths(run, S):
    run = Path(run)
    ac = run / "autocycler" / S
    ms = run / "min_search" / S
    dflt = ms / "default" / "consensus_assembly.fasta"
    final = ac / "consensus_assembly.fasta"
    collected = run / "consensus" / ("%s.fasta" % S)
    return {"default": dflt if dflt.is_file() else final, "final": final,
            "collected": collected if collected.is_file() else None, "ms": ms, "org": run / "autocycler" / "assemblies_fasta" / S}


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--samples", required=True)
    p.add_argument("--arm", action="append", required=True)
    p.add_argument("--pairs", default="", help="comma-separated A:B pairs of arm labels (default: each arm vs the first)")
    p.add_argument("--threshold", type=int, default=2000)
    p.add_argument("--minimap2", required=True)
    p.add_argument("--out", required=True)
    a = p.parse_args(argv)
    arms = collections.OrderedDict()
    for spec in a.arm:
        k, _, v = spec.partition("=")
        arms[k] = v
    labels = list(arms)
    pairs = [tuple(x.split(":")) for x in a.pairs.split(",") if x] or [(labels[0], l) for l in labels[1:]]
    rows, prow, erow = [], [], []
    for S in a.samples.split(","):
        info = {}
        for lab, run in arms.items():
            ap = arm_paths(run, S)
            crow, members, passing = clustering(run, S)
            org_files = sorted(ap["org"].glob("*.fasta")) if ap["org"].is_dir() else []
            plass_org = [f for f in org_files if PLASS_RE.search(f.name)]
            dec = read_kv(ap["ms"] / "decision.tsv")
            cands = read_tsv(ap["ms"] / "candidates.tsv")
            info[lab] = dict(ap=ap, rows=crow, members=members, passing=passing,
                             org={f.name: sha_file(f) for f in org_files})
            d, fsum = fasta_summary(ap["default"]), fasta_summary(ap["final"])
            csum = fasta_summary(ap["collected"]) if ap["collected"] else {"contigs": "", "bp": "", "sha256": "", "seqset": ""}
            rows.append({
                "sample": S, "arm": lab, "organized_files": len(org_files),
                "plassembler_files": len(plass_org),
                "plassembler_contigs": sum(1 for f in plass_org for _ in read_fasta_seqs(f)),
                "plassembler_contigs_le_threshold": sum(1 for f in plass_org for _, s in read_fasta_seqs(f) if len(s) <= a.threshold),
                "clustered_sequences": len(crow), "clustered_assemblies": len({r["file_name"] for r in crow}),
                "clusters": len(members), "passing_clusters": sum(1 for v in passing.values() if v),
                "min_assemblies_file": (Path(run) / "autocycler" / S / "clustering" / "pipeline_min_assemblies.txt").read_text().strip()
                if (Path(run) / "autocycler" / S / "clustering" / "pipeline_min_assemblies.txt").is_file() else "",
                "default_contigs": d["contigs"], "default_bp": d["bp"], "default_seqset": d["seqset"],
                "s11b_decision": dec.get("decision", ""), "s11b_min_assemblies": dec.get("min_assemblies", ""),
                "s11b_candidates": ";".join("m%s:%s bp/%s contigs/%s %%" % (c.get("min_assemblies"), c.get("bases", ""), c.get("contigs", ""),
                                                                          c.get("completeness", "")) for c in cands),
                "final_contigs": fsum["contigs"], "final_bp": fsum["bp"], "final_lengths": fsum["lengths"],
                "final_sha256": fsum["sha256"], "final_seqset": fsum["seqset"],
                "collected_contigs": csum["contigs"], "collected_bp": csum["bp"], "collected_seqset": csum["seqset"],
            })
        for x, y in pairs:
            if x not in info or y not in info:
                continue
            X, Y = info[x], info[y]
            drop = short_plassembler(X["rows"], a.threshold) | short_plassembler(Y["rows"], a.threshold)
            px, py = partition(X["members"], X["passing"], drop), partition(Y["members"], Y["passing"], drop)
            same_part = set(px) == set(py)
            same_pass = same_part and all(px[k] == py[k] for k in px)
            onlyx = [k for k in px if k not in py]
            onlyy = [k for k in py if k not in px]
            org_same = sorted(n for n in X["org"] if Y["org"].get(n) == X["org"][n])
            org_diff = sorted(n for n in set(X["org"]) | set(Y["org"]) if X["org"].get(n) != Y["org"].get(n))
            r = {"sample": S, "pair": "%s vs %s" % (x, y),
                 "organized_identical": len(org_same), "organized_differing": ";".join(org_diff),
                 "short_plassembler_contigs_left_out": len(drop),
                 "clusters_identical_without_short_plassembler": "yes" if same_part else "no",
                 "cluster_qc_identical": "yes" if same_pass else "no",
                 "clusters_only_in_%s" % "first": len(onlyx), "clusters_only_in_second": len(onlyy)}
            for level in ("default", "final"):
                fx, fy = X["ap"][level], Y["ap"][level]
                sx, sy = fasta_summary(fx), fasta_summary(fy)
                r["%s_identical" % level] = "yes" if sx["seqset"] and sx["seqset"] == sy["seqset"] else "no"
                lost = gained = 0
                if r["%s_identical" % level] == "no" and Path(fx).is_file() and Path(fy).is_file():
                    for q, t, tag in ((fx, fy, "lost"), (fy, fx, "gained")):
                        cov = coverage(a.minimap2, q, t)
                        lens = {n.split()[0]: len(s) for n, s in read_fasta_seqs(q)}
                        for name, ln in lens.items():
                            cf, best = cov.get(name, (0.0, ""))
                            if cf < 0.95:
                                erow.append({"sample": S, "pair": r["pair"], "level": level, "change": tag,
                                             "contig": name, "length_bp": ln, "covered_fraction": "%.3f" % cf,
                                             "best_target": best})
                                if tag == "lost":
                                    lost += 1
                                else:
                                    gained += 1
                r["%s_contigs_lost" % level] = lost
                r["%s_contigs_gained" % level] = gained
            prow.append(r)

    def write(path, data):
        if not data:
            Path(path).write_text("")
            return
        cols = []
        for d in data:
            for k in d:
                if k not in cols:
                    cols.append(k)
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for d in data:
                w.writerow(d)
    write(a.out + ".tsv", rows)
    write(a.out + ".pairs.tsv", prow)
    write(a.out + ".elements.tsv", erow)
    for r in prow:
        print("%s %s: organized identical %s (differ: %s); clusters identical w/o short plassembler: %s; QC identical: %s; "
              "default identical: %s; final identical: %s (lost %s, gained %s)" % (
                  r["sample"], r["pair"], r["organized_identical"], r["organized_differing"] or "none",
                  r["clusters_identical_without_short_plassembler"], r["cluster_qc_identical"], r["default_identical"],
                  r["final_identical"], r["final_contigs_lost"], r["final_contigs_gained"]))


if __name__ == "__main__":
    main()
