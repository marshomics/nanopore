#!/usr/bin/env python3
"""Autocycler options on copies of one sample's assemblies (flye_fallback_validation, step 1).

Input sets, made from the s06 assemblies (data/<S>/raw) with the filter of s07_organize:
  orig          the run's own autocycler/<S>/input_assemblies.gfa (s07: contigs >= 1000 bp, 25 longest per assembly)
  nocap         contigs >= 1000 bp, no 25-contig cap
  nomini        as orig, without the miniasm assemblies (partial: 0.5-0.6 of the genome)
  nocap_nomini  both
For each set: autocycler compress (nocap sets with --max_contigs 1000, which autocycler cluster also needs), then for
each --cutoff and --min_assemblies (automatic = flag omitted, then every lower value down to 2): cluster, trim and
resolve of every qc_pass cluster, combine, with the commands of s09-s11 (min_search.py build_candidate plus --cutoff).
Metrics with min_search.consensus_metrics; the clustering is removed afterwards (its yaml/tsv are kept).
"""
import argparse, concurrent.futures, json, os, shutil, subprocess, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import min_search as ms

ASM = ("canu", "flye", "metamdbg", "miniasm", "necat", "nextdenovo", "plassembler", "raven")


def read_fasta(p):
    h, seq = None, []
    with open(p) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if h is not None:
                    yield h, "".join(seq)
                h, seq = line, []
            else:
                seq.append(line)
    if h is not None:
        yield h, "".join(seq)


def s07_filter(src, out, min_len, max_contigs):
    """s07_organize filter_and_cap: contigs >= min_len, then the max_contigs longest (0 = all)."""
    kept = [(h, s) for h, s in read_fasta(src) if len(s) >= min_len]
    kept.sort(key=lambda x: len(x[1]), reverse=True)
    final = kept[:max_contigs] if max_contigs > 0 else kept
    with open(out, "w") as fo:
        for h, s in final:
            fo.write(h + "\n")
            for i in range(0, len(s), 80):
                fo.write(s[i:i + 80] + "\n")
    return len(final)


def assembler_of(name):
    parts = Path(name).stem.split("_")
    return next((p for p in parts if p in ASM), "")


def run(cmd, log):
    log.write("$ %s\n" % " ".join(map(str, cmd)))
    log.flush()
    return subprocess.run([str(c) for c in cmd], stdout=log, stderr=subprocess.STDOUT).returncode


def build(acbin, src, cand, cutoff, m, trim_threads, max_contigs, minimap2):
    t0 = time.time()
    cand = ms.reset_dir(cand)
    for f in ("input_assemblies.gfa", "input_assemblies.yaml"):
        shutil.copy2(str(Path(src) / f), str(cand / f))
    rc = {"cluster": None, "trim": 0, "resolve": 0, "combine": None}
    with (cand / "build.log").open("w") as log:
        cmd = [acbin, "cluster", "--autocycler_dir", cand, "--cutoff", cutoff]
        if m != "auto":
            cmd += ["--min_assemblies", m]
        if max_contigs != 25:
            cmd += ["--max_contigs", max_contigs]
        rc["cluster"] = run(cmd, log)
        for c in sorted((cand / "clustering" / "qc_pass").glob("cluster_*")):
            rc["trim"] |= run([acbin, "trim", "-c", c, "--threads", trim_threads], log)
            rc["resolve"] |= run([acbin, "resolve", "-c", c], log)
        gfas = sorted(str(p) for p in (cand / "clustering" / "qc_pass").glob("cluster_*/5_final.gfa"))
        if gfas:
            rc["combine"] = run([acbin, "combine", "-a", cand, "-i"] + gfas, log)
    info = {"rc": rc, "seconds": round(time.time() - t0)}
    y = ms.yaml_values(cand / "clustering" / "clustering.yaml")
    info["pass_clusters"] = y.get("pass_cluster_count", "")
    info["fail_clusters"] = y.get("fail_cluster_count", "")
    # cluster lengths of the passing clusters (median contig length in 1_untrimmed.yaml)
    meds = []
    for u in sorted((cand / "clustering" / "qc_pass").glob("cluster_*/1_untrimmed.yaml")):
        meds.append(int(ms.num(ms.yaml_values(u).get("untrimmed_cluster_median"), 0)))
    info["pass_cluster_medians"] = ",".join(map(str, sorted(meds, reverse=True)))
    fmeds = []
    for u in sorted((cand / "clustering" / "qc_fail").glob("cluster_*/1_untrimmed.yaml")):
        fmeds.append(int(ms.num(ms.yaml_values(u).get("untrimmed_cluster_median"), 0)))
    info["fail_cluster_top3"] = ",".join(map(str, sorted(fmeds, reverse=True)[:3]))
    info.update(ms.consensus_metrics(cand, minimap2, 1))
    for f in ("clustering.yaml", "clustering.tsv"):
        if (cand / "clustering" / f).exists():
            shutil.copy2(str(cand / "clustering" / f), str(cand / f))
    shutil.rmtree(str(cand / "clustering"), ignore_errors=True)
    for f in ("input_assemblies.gfa",):
        try:
            (cand / f).unlink()
        except OSError:
            pass
    return info


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--base", required=True)
    p.add_argument("--sample", required=True)
    p.add_argument("--genome-length", type=int, required=True)
    p.add_argument("--autocycler", required=True)
    p.add_argument("--minimap2", default="")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--sets", default="orig,nocap,nomini,nocap_nomini")
    p.add_argument("--cutoffs", default="0.1,0.15,0.2,0.25,0.3,0.4")
    a = p.parse_args()
    B, S = Path(a.base), a.sample
    D = B / "sweep" / S
    D.mkdir(parents=True, exist_ok=True)
    raw = sorted((B / "data" / S / "raw").glob("*.fasta"))
    raw = [f for f in raw if f.stat().st_size > 0]
    trim_threads = max(1, a.threads // a.jobs)
    sets = {}
    for name in a.sets.split(","):
        acd = D / name / "ac"
        if name == "orig":
            acd.mkdir(parents=True, exist_ok=True)
            for f in ("input_assemblies.gfa", "input_assemblies.yaml"):
                if not (acd / f).exists():
                    shutil.copy2(str(B / "data" / S / "orig" / f), str(acd / f))
            sets[name] = (acd, 25)
            continue
        cap = 0 if name.startswith("nocap") else 25
        excl = ("miniasm",) if "nomini" in name else ()
        ind = D / name / "assemblies"
        mc = 25 if cap else 1000
        if not (acd / "input_assemblies.gfa").exists():
            ms.reset_dir(ind)
            n = 0
            for f in raw:
                if assembler_of(f.name) in excl:
                    continue
                if s07_filter(f, ind / f.name, 1000, cap) > 0:
                    n += 1
                else:
                    (ind / f.name).unlink()
            shutil.rmtree(str(acd), ignore_errors=True)
            with (D / name / "compress.log").open("w") as log:
                cmd = [a.autocycler, "compress", "-i", ind, "-a", acd, "--threads", a.threads]
                if mc != 25:
                    cmd += ["--max_contigs", mc]
                rc = run(cmd, log)
            print("compress %s %s: %d assemblies, rc=%d" % (S, name, n, rc), flush=True)
        sets[name] = (acd, mc)
    rows, tasks = [], []
    for name, (acd, mc) in sets.items():
        y = ms.yaml_values(acd / "input_assemblies.yaml")
        # number of assemblies: count of distinct input files in the compress yaml (input_assemblies_count)
        nasm = int(ms.num(y.get("input_assemblies_count"), 0))
        auto = ms.automatic_minimum(nasm) if nasm else 0
        minima = ["auto"] + [str(m) for m in range(auto - 1, 1, -1)]
        for cut in a.cutoffs.split(","):
            for m in minima:
                tasks.append((name, acd, mc, nasm, auto, cut, m))
    print("%s: %d builds, %d at a time, %d trim threads" % (S, len(tasks), a.jobs, trim_threads), flush=True)
    out = D / "builds.tsv"
    cols = ["sample", "set", "assemblies", "auto_min", "cutoff", "min_assemblies", "bases", "contigs", "circular",
            "longest", "n50", "unitigs", "fully_resolved", "shared_pairs", "shared_bp", "largest_shared", "sha256",
            "pass_clusters", "fail_clusters", "pass_cluster_medians", "fail_cluster_top3", "rc", "seconds", "fasta"]
    t0 = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=a.jobs) as ex:
        fut = {ex.submit(build, a.autocycler, acd, D / name / ("c%s_m%s" % (cut, m)), cut, m, trim_threads, mc,
                         a.minimap2 or None): (name, nasm, auto, cut, m) for name, acd, mc, nasm, auto, cut, m in tasks}
        for f in concurrent.futures.as_completed(fut):
            name, nasm, auto, cut, m = fut[f]
            try:
                info = f.result()
            except Exception as e:
                info = {"rc": {"error": str(e)}, "seconds": 0}
            fa = D / name / ("c%s_m%s" % (cut, m)) / "consensus_assembly.fasta"
            r = {"sample": S, "set": name, "assemblies": nasm, "auto_min": auto, "cutoff": cut, "min_assemblies": m,
                 "rc": json.dumps(info.get("rc")), "fasta": str(fa) if fa.exists() else ""}
            r.update({k: v for k, v in info.items() if k != "rc"})
            rows.append(r)
            ms.write_tsv(out, sorted(rows, key=lambda x: (x["set"], x["cutoff"], x["min_assemblies"])), cols)
    print("%s: done %d builds in %d s" % (S, len(rows), time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
