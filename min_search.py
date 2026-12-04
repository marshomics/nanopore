#!/usr/bin/env python3
"""Consensus checks and the automatic choice of autocycler cluster's --min_assemblies (s11b_consensus_check).

README "Consensus checks and the cluster minimum". The stage script runs three phases in the autocycler conda env,
and CheckM2 in its own env between them:

  phase1  metrics of every sample's consensus (min_search/consensus_metrics.tsv); with the search on, the CheckM2
          inputs for consensus genomes without a CheckM2 value (min_search/checkm2_consensus/input)
  phase2  those CheckM2 values into min_search/checkm2_values.tsv; the samples to search and their candidate minima
          (min_search/plan.tsv); every candidate built on a copy of the sample's input_assemblies.gfa (cluster,
          trim, resolve, combine; min_search/<sample>/m<n>/); the CheckM2 inputs for the candidates
  phase3  the candidates' CheckM2 values; per searched sample the decision (min_search/<sample>/candidates.tsv,
          decision.tsv), the chosen candidate installed in autocycler/<sample>/ (Autocycler's own result kept in
          min_search/<sample>/default/) unless consensus/<sample>.fasta was already collected; then the consensus
          checks of every sample (min_search/summary.tsv). With --flye-fallback, the samples for which no minimum
          was acceptable go to min_search/flye_plan.tsv instead, and the checks wait for phase4.
With --flye-fallback, and only when phase3 wrote min_search/flye_plan.tsv, two more phases follow:
  flye    (in the env that has flye) Flye on all filtered reads of each planned sample, again with --genome-size and
          --asm-coverage when Flye stops with "No disjointigs were assembled" (min_search/<sample>/flye/); the
          CheckM2 inputs for the assemblies (min_search/checkm2_flye/input)
  phase4  their CheckM2 values; per sample the same rule as for the candidates; an acceptable Flye assembly is
          installed as autocycler/<sample>/consensus_assembly.* (Autocycler's consensus files kept in
          min_search/<sample>/default/, its clustering left in place) unless consensus/<sample>.fasta was already
          collected; then the consensus checks of every sample (min_search/summary.tsv).

A sample is searched when its consensus is shorter than --fraction x genome_length or CheckM2 puts it below
--min-completeness. A candidate is acceptable when its CheckM2 contamination is at most --max-contamination and its
completeness at least --min-completeness and at least the default's plus --min-gain. Among acceptable candidates,
those within --tolerance of the best completeness - 5 x contamination are compared by contiguity: fully resolved
first, then fewer contigs, then the higher minimum. The Flye assembly is acceptable by the same rule.

Every phase prints events as lines "<LEVEL>\\t<message>" (OK, SKIP, WARN) for the stage's log_event.
Python 3.6 or newer, standard library only.
"""
import argparse
import concurrent.futures
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

SHARED_BLOCK = 5000   # an alignment of at least this many bases between two contigs counts as shared sequence
CONSENSUS_FILES = ("consensus_assembly.fasta", "consensus_assembly.gfa", "consensus_assembly.yaml")
METRIC_COLS = ["sample", "genome_length", "explicit_min", "assemblies", "auto_min", "bases", "contigs", "circular",
               "longest", "n50", "unitigs", "fully_resolved", "shared_pairs", "shared_bp", "largest_shared", "sha256"]
VALUE_COLS = ["sha256", "name", "completeness", "contamination"]
PLAN_COLS = ["sample", "reasons", "default_completeness", "default_contamination", "minima"]
CAND_COLS = ["min_assemblies", "bases", "fraction_of_genome_length", "contigs", "circular", "longest", "n50",
             "unitigs", "fully_resolved", "shared_bp", "completeness", "contamination", "score", "acceptable",
             "reason", "chosen", "build_seconds"]
SUMMARY_COLS = ["sample", "genome_length", "explicit_min", "auto_min", "searched", "reasons", "default_bases",
                "default_completeness", "default_contamination", "decision", "chosen_min_assemblies", "installed",
                "bases", "fraction_of_genome_length", "contigs", "circular", "unitigs", "fully_resolved", "shared_bp",
                "completeness", "contamination", "warnings", "method", "flye_run", "flye_bases", "flye_contigs",
                "flye_circular", "flye_completeness", "flye_contamination", "flye_result"]
# Flye fallback (README "Consensus checks and the cluster minimum")
FLYE_NO_DISJOINTIGS = "No disjointigs were assembled"   # flye 2.9.5 main.py: the disjointig step assembled nothing
FLYE_PLAN_COLS = ["sample", "genome_length", "reads", "default_bases", "default_completeness", "default_contamination",
                  "autocycler"]
FLYE_RUN_COLS = ["run", "arguments", "rc", "seconds", "result"]
FLYE_NAME_COLS = ["contig", "flye_contig", "length", "circular", "coverage"]


# ---------------------------------------------------------------------------- small helpers

def emit(level, msg):
    sys.stdout.write("%s\t%s\n" % (level, " ".join(str(msg).split())))
    sys.stdout.flush()


def read_tsv(path):
    path = Path(path)
    if not path.exists():
        return []
    with path.open() as fh:
        lines = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    if not lines:
        return []
    hdr = lines[0]
    return [dict(zip(hdr, row + [""] * (len(hdr) - len(row)))) for row in lines[1:]]


def write_tsv(path, rows, cols):
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join("" if r.get(c) is None else str(r.get(c)) for c in cols) + "\n")
    os.replace(str(tmp), str(path))


def num(v, default=None):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def fasta_lengths(path):
    out, head, n = [], None, 0
    with open(str(path)) as fh:
        for line in fh:
            if line.startswith(">"):
                if head is not None:
                    out.append((head, n))
                head, n = line[1:].strip(), 0
            else:
                n += len(line.strip())
    if head is not None:
        out.append((head, n))
    return out


def sha256_of(path):
    h = hashlib.sha256()
    with open(str(path), "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def yaml_values(path):
    vals = {}
    path = Path(path)
    if path.exists():
        for line in path.read_text().splitlines():
            if ":" in line and not line.startswith((" ", "-", "#")):
                k, v = line.split(":", 1)
                vals[k.strip()] = v.strip()
    return vals


def reset_dir(d):
    d = Path(d)
    if d.exists():
        shutil.rmtree(str(d))
    d.mkdir(parents=True)
    return d


# ---------------------------------------------------------------------------- consensus metrics

def shared_sequence(fa, minimap2, threads):
    """Pairs of contigs that share at least SHARED_BLOCK bases in one alignment (minimap2 asm5, all against all,
    self and dual mappings skipped) and the bases in such alignments. None when minimap2 is not available."""
    if not minimap2:
        return None
    try:
        p = subprocess.run([minimap2, "-t", str(threads), "-x", "asm5", "-c", "-X", str(fa), str(fa)],
                           stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, universal_newlines=True)
    except OSError:
        return None
    if p.returncode != 0:
        return None
    pairs = {}
    for line in p.stdout.splitlines():
        x = line.split("\t")
        if len(x) < 11 or x[0] == x[5]:
            continue
        block = int(x[10])
        if block >= SHARED_BLOCK:
            key = tuple(sorted((x[0], x[5])))
            pairs[key] = pairs.get(key, 0) + block
    largest = max(pairs.items(), key=lambda kv: kv[1]) if pairs else None
    return {"shared_pairs": len(pairs), "shared_bp": sum(pairs.values()),
            "largest_shared": "%s+%s:%d" % (largest[0][0], largest[0][1], largest[1]) if largest else ""}


def consensus_metrics(d, minimap2, threads):
    """Metrics of <d>/consensus_assembly.fasta (and .yaml): all zero when there is none."""
    d = Path(d)
    fa = d / "consensus_assembly.fasta"
    m = {"bases": 0, "contigs": 0, "circular": 0, "longest": 0, "n50": 0, "unitigs": 0, "fully_resolved": "",
         "shared_pairs": "", "shared_bp": "", "largest_shared": "", "sha256": ""}
    if not fa.exists() or fa.stat().st_size == 0:
        return m
    recs = fasta_lengths(fa)
    lens = sorted((n for _, n in recs), reverse=True)
    total, acc, n50 = sum(lens), 0, 0
    for n in lens:
        acc += n
        if acc * 2 >= total:
            n50 = n
            break
    y = yaml_values(d / "consensus_assembly.yaml")
    m.update({"bases": total, "contigs": len(lens), "longest": lens[0] if lens else 0, "n50": n50,
              "circular": sum(1 for h, _ in recs if "circular=true" in h.lower()),
              "unitigs": int(num(y.get("consensus_assembly_unitigs"), len(lens))),
              "fully_resolved": y.get("consensus_assembly_fully_resolved", ""), "sha256": sha256_of(fa)})
    if len(lens) > 1:
        sh = shared_sequence(fa, minimap2, threads)
        if sh is not None:
            m.update(sh)
    else:
        m.update({"shared_pairs": 0, "shared_bp": 0, "largest_shared": ""})
    return m


def assemblies_in(ac):
    """Number of input assemblies, from clustering/clustering.tsv (None without one)."""
    rows = read_tsv(Path(ac) / "clustering" / "clustering.tsv")
    names = {r.get("file_name") for r in rows if r.get("file_name")}
    return len(names) or None


def automatic_minimum(n):
    """Autocycler 0.8: a quarter of the assemblies, rounded, at least 2 (1 for a single assembly)."""
    return 1 if n == 1 else max(2, (n + 2) // 4)


# ---------------------------------------------------------------------------- CheckM2 values

def load_values(path):
    return {r["sha256"]: (num(r["completeness"]), num(r["contamination"])) for r in read_tsv(path) if r.get("sha256")}


def merge_report(values_path, report, names_to_sha):
    """Add the rows of a CheckM2 quality_report.tsv to checkm2_values.tsv (keyed by the FASTA's sha256)."""
    rows = {r["sha256"]: r for r in read_tsv(values_path) if r.get("sha256")}
    added = 0
    for r in read_tsv(report):
        sha = names_to_sha.get(r.get("Name", ""))
        c, x = num(r.get("Completeness")), num(r.get("Contamination"))
        if sha and c is not None and x is not None:
            rows[sha] = {"sha256": sha, "name": r["Name"], "completeness": c, "contamination": x}
            added += 1
    write_tsv(values_path, list(rows.values()), VALUE_COLS)
    return added


def link_inputs(inp, items):
    """CheckM2 input folder of symlinks <name>.fasta -> FASTA."""
    inp = reset_dir(inp)
    for name, fa in items:
        os.symlink(str(Path(fa).resolve()), str(inp / ("%s.fasta" % name)))
    return len(items)


# ---------------------------------------------------------------------------- candidates

def run_logged(cmd, log):
    log.write("$ %s\n" % " ".join(str(c) for c in cmd))
    log.flush()
    return subprocess.run([str(c) for c in cmd], stdout=log, stderr=subprocess.STDOUT).returncode


def build_candidate(autocycler, ac, cand, m, trim_threads):
    """autocycler cluster / trim / resolve / combine for one minimum, on a copy of the sample's assembly graph,
    with the commands of s09-s11."""
    t0 = time.time()
    cand = reset_dir(cand)
    for f in ("input_assemblies.gfa", "input_assemblies.yaml"):
        if (Path(ac) / f).exists():
            shutil.copy2(str(Path(ac) / f), str(cand / f))
    rc = {"cluster": None, "trim": 0, "resolve": 0, "combine": None}
    with (cand / "build.log").open("w") as log:
        rc["cluster"] = run_logged([autocycler, "cluster", "--autocycler_dir", cand, "--min_assemblies", m], log)
        for c in sorted((cand / "clustering" / "qc_pass").glob("cluster_*")):
            rc["trim"] |= run_logged([autocycler, "trim", "-c", c, "--threads", trim_threads], log)
            rc["resolve"] |= run_logged([autocycler, "resolve", "-c", c], log)
        gfas = sorted(str(p) for p in (cand / "clustering" / "qc_pass").glob("cluster_*/5_final.gfa"))
        if gfas:
            rc["combine"] = run_logged([autocycler, "combine", "-a", cand, "-i"] + gfas, log)
    return {"min_assemblies": m, "rc": rc, "seconds": round(time.time() - t0)}


# ---------------------------------------------------------------------------- the choice

def judge(c, default_completeness, min_completeness, max_contamination, min_gain):
    """The acceptance rule of a candidate (and of the Flye assembly): sets c["acceptable"] and c["reason"] (and
    c["score"] when acceptable) from c["completeness"] and c["contamination"]; returns c["acceptable"]."""
    base = default_completeness if default_completeness is not None else 0.0
    comp, cont = c.get("completeness"), c.get("contamination")
    if comp is None or cont is None:
        c["acceptable"], c["reason"] = False, "no CheckM2 value"
    elif cont > max_contamination:
        c["acceptable"], c["reason"] = False, "contamination %.2f > %g" % (cont, max_contamination)
    elif comp < min_completeness:
        c["acceptable"], c["reason"] = False, "completeness %.2f < %g" % (comp, min_completeness)
    elif comp < base + min_gain:
        c["acceptable"], c["reason"] = False, "completeness %.2f < default %.2f + %g" % (comp, base, min_gain)
    else:
        c["acceptable"], c["reason"] = True, ""
        c["score"] = round(comp - 5 * cont, 2)
    return c["acceptable"]


def choose(cands, default_completeness, min_completeness, max_contamination, min_gain, tolerance):
    """cands: dicts with min_assemblies, completeness, contamination, fully_resolved, contigs. Marks each one
    acceptable or not (with the reason) and returns the chosen one or None."""
    ok = [c for c in cands if judge(c, default_completeness, min_completeness, max_contamination, min_gain)]
    if not ok:
        return None
    best = max(c["score"] for c in ok)
    near = [c for c in ok if c["score"] >= best - tolerance - 1e-9]
    return min(near, key=lambda c: (str(c.get("fully_resolved")).lower() != "true", int(c.get("contigs") or 0),
                                    -int(c["min_assemblies"])))


# ---------------------------------------------------------------------------- installing

def install(ac, sdir, m):
    """Move Autocycler's own clustering and consensus to <sdir>/default/ and the candidate's into the autocycler
    folder; record the minimum. On any error everything is moved back."""
    ac, sdir = Path(ac), Path(sdir)
    cand, dflt = sdir / ("m%d" % m), sdir / "default"
    names = ("clustering",) + CONSENSUS_FILES
    if dflt.exists():
        raise RuntimeError("%s exists already" % dflt)
    missing = [n for n in names if not (cand / n).exists()]
    if missing:
        raise RuntimeError("candidate lacks %s" % ", ".join(missing))
    dflt.mkdir()
    moved_out, moved_in = [], []
    try:
        for n in names:
            if (ac / n).exists():
                shutil.move(str(ac / n), str(dflt / n))
                moved_out.append(n)
        for n in names:
            shutil.move(str(cand / n), str(ac / n))
            moved_in.append(n)
        (ac / "clustering" / "pipeline_min_assemblies.txt").write_text("%d\n" % m)
        (sdir / "chosen_min_assemblies.txt").write_text("%d\n" % m)
    except Exception:
        for n in moved_in:
            shutil.move(str(ac / n), str(cand / n))
        for n in moved_out:
            shutil.move(str(dflt / n), str(ac / n))
        shutil.rmtree(str(dflt), ignore_errors=True)
        try:
            (sdir / "chosen_min_assemblies.txt").unlink()
        except OSError:
            pass
        raise


# ---------------------------------------------------------------------------- the Flye fallback

def flye_attempt(sdir):
    """metrics.json of the sample's Flye fallback ({} when there is none)."""
    f = Path(sdir) / "flye" / "metrics.json"
    try:
        return json.loads(f.read_text()) if f.exists() else {}
    except ValueError:
        return {}


def wants_flye(sdir):
    """True when the sample's recorded decision leaves the Flye fallback to do: Autocycler's consensus was kept (no
    acceptable minimum) and there is no verdict on a Flye assembly yet (not tried, Flye could not be run, or the run
    stopped before the decision; an assembly made already is used again), or an acceptable Flye assembly was not
    installed (consensus already collected, or the installation failed)."""
    d = read_decision(sdir)
    if d.get("decision") == "keep":
        return not d.get("flye_result")
    return d.get("decision") == "not installed" and d.get("method") == "flye"


def run_flye(flye_bin, reads, out, threads, extra, log_path):
    """One flye --nano-hq run on all reads into <out> (made anew). Returns (rc, seconds, stopped with no
    disjointigs). Flye's intermediate folders (alignments of all reads) are removed; its results and log stay."""
    t0 = time.time()
    if out.exists():
        shutil.rmtree(str(out))
    cmd = [flye_bin, "--nano-hq", reads, "--out-dir", out, "--threads", threads] + list(extra)
    with open(str(log_path), "w") as log:
        log.write("$ %s\n" % " ".join(str(c) for c in cmd))
        log.flush()
        try:
            rc = subprocess.run([str(c) for c in cmd], stdout=log, stderr=subprocess.STDOUT).returncode
        except OSError as e:
            log.write("flye could not be started: %s\n" % e)
            rc = None
    text = ""
    for f in (out / "flye.log", Path(log_path)):
        if f.exists():
            text += f.read_text(errors="ignore")
    if out.exists():
        for p in out.iterdir():
            if p.is_dir():
                shutil.rmtree(str(p), ignore_errors=True)
    return rc, round(time.time() - t0), FLYE_NO_DISJOINTIGS in text


def read_fasta(path):
    name, seq = None, []
    with open(str(path)) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                words = line[1:].split()
                name, seq = (words[0] if words else ""), []
            else:
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def flye_consensus(run, out, command):
    """Writes the assembly of a finished flye run (<run>) to <out> in the form of an Autocycler consensus:
    consensus_assembly.fasta (contigs by decreasing length as >1, >2, ... 'length=<n>', with Autocycler's
    'circular=true topology=circular' where Flye's assembly_info.txt says circular), consensus_assembly.gfa (Flye's
    assembly_graph.gfa), consensus_assembly.yaml (bases, contigs as unitigs, the method) and contig_names.tsv (the
    contigs' names in Flye's assembly). Returns the metrics, or None when the assembly is empty."""
    run, out = Path(run), Path(out)
    info = {}
    if (run / "assembly_info.txt").exists():
        for line in (run / "assembly_info.txt").read_text().splitlines():
            x = line.split("\t")
            if len(x) >= 4 and not line.startswith("#"):
                info[x[0]] = (x[3].strip().upper() == "Y", x[2].strip())
    recs = [(n, s) for n, s in read_fasta(run / "assembly.fasta") if s] if (run / "assembly.fasta").exists() else []
    if not recs:
        return None
    recs.sort(key=lambda r: (-len(r[1]), r[0]))
    names = []
    tmp = out / "consensus_assembly.fasta.tmp"
    with tmp.open("w") as fh:
        for i, (n, s) in enumerate(recs, 1):
            circ, cov = info.get(n, (False, ""))
            fh.write(">%d length=%d%s\n" % (i, len(s), " circular=true topology=circular" if circ else ""))
            for j in range(0, len(s), 80):
                fh.write(s[j:j + 80] + "\n")
            names.append({"contig": i, "flye_contig": n, "length": len(s), "circular": "yes" if circ else "no",
                          "coverage": cov})
    os.replace(str(tmp), str(out / "consensus_assembly.fasta"))
    if (run / "assembly_graph.gfa").exists():
        shutil.copy2(str(run / "assembly_graph.gfa"), str(out / "consensus_assembly.gfa"))
    else:
        (out / "consensus_assembly.gfa").write_text("H\tVN:Z:1.0\n")
    total = sum(len(s) for _, s in recs)
    (out / "consensus_assembly.yaml").write_text(
        "consensus_assembly_bases: %d\nconsensus_assembly_unitigs: %d\nconsensus_assembly_method: flye\n"
        "consensus_assembly_command: %s\n" % (total, len(recs), command))
    write_tsv(out / "contig_names.tsv", names, FLYE_NAME_COLS)
    return {"bases": total, "contigs": len(recs), "circular": sum(1 for r in names if r["circular"] == "yes"),
            "longest": len(recs[0][1])}


def flye_sample(a, S, p, fd):
    """The Flye fallback for one sample: flye --nano-hq on all its filtered reads; when Flye stops with "No
    disjointigs were assembled", again with --genome-size <genome_length> --asm-coverage <a.flye_asm_coverage>
    (flye accepts --asm-coverage only with --genome-size). Writes <fd>/runs.tsv, the consensus files of the
    assembly and <fd>/metrics.json (status: assembled, nothing, failed, or error when Flye could not be run)."""
    reads, G = Path(p["reads"]), int(num(p["genome_length"], 0))
    fd = reset_dir(fd)
    info = {"sample": S, "status": "", "reason": "", "run": "", "arguments": "", "sha256": ""}
    runs = []

    def record():
        write_tsv(fd / "runs.tsv", runs, FLYE_RUN_COLS)
        (fd / "metrics.json").write_text(json.dumps(info, indent=1))
        return info

    if not reads.is_file() or reads.stat().st_size == 0:
        info.update(status="error", reason="no reads at %s" % reads)
        return record()
    attempts = [("default", [])]
    if G > 0:
        attempts.append(("asm_coverage", ["--genome-size", str(G), "--asm-coverage", str(a.flye_asm_coverage)]))
    use = None
    for k, (run, extra) in enumerate(attempts):
        if k == 1:
            emit("OK", "%s: Flye stopped with \"%s\"; running it again with %s" % (S, FLYE_NO_DISJOINTIGS, " ".join(extra)))
        rc, secs, empty = run_flye(a.flye_bin, reads, fd / run, a.threads, extra, fd / ("%s.log" % run))
        fa = fd / run / "assembly.fasta"
        ok = rc == 0 and fa.exists() and fa.stat().st_size > 0
        result = ("assembled" if ok else "could not be started" if rc is None else
                  "no disjointigs" if empty else "failed")
        runs.append({"run": run, "arguments": " ".join(extra), "rc": "" if rc is None else rc, "seconds": secs,
                     "result": result})
        if ok:
            use = (run, extra)
            break
        if rc is None:
            info.update(status="error", reason="flye could not be started (%s)" % a.flye_bin)
            return record()
        if not empty:
            info.update(status="failed", reason="flye rc=%s (%s)" % (rc, fd / ("%s.log" % run)))
            return record()
    if use is None:
        info.update(status="nothing", reason="Flye assembled nothing (\"%s\"%s)" % (
            FLYE_NO_DISJOINTIGS, ", also with --asm-coverage" if len(runs) > 1 else ""))
        return record()
    run, extra = use
    command = "flye --nano-hq %s --threads %s%s" % (reads, a.threads, (" " + " ".join(extra)) if extra else "")
    m = flye_consensus(fd / run, fd, command)
    if m is None:
        info.update(status="nothing", reason="Flye's assembly.fasta is empty")
        return record()
    info.update(m)
    info.update(status="assembled", run=run, arguments=" ".join(extra), command=command,
                sha256=sha256_of(fd / "consensus_assembly.fasta"))
    if m["contigs"] > 1:
        sh = shared_sequence(fd / "consensus_assembly.fasta", a.minimap2, a.threads)
        if sh is not None:
            info.update(sh)
    return record()


def install_flye(ac, sdir):
    """Move Autocycler's consensus files to <sdir>/default/ and the Flye assembly's (<sdir>/flye/consensus_assembly.*)
    into the autocycler folder. Autocycler's clustering stays where it is, so s09 and s10 keep it on later runs. On
    any error everything is moved back."""
    ac, sdir = Path(ac), Path(sdir)
    src, dflt = sdir / "flye", sdir / "default"
    if dflt.exists():
        raise RuntimeError("%s exists already" % dflt)
    missing = [n for n in CONSENSUS_FILES if not (src / n).exists()]
    if missing:
        raise RuntimeError("the Flye assembly lacks %s" % ", ".join(missing))
    dflt.mkdir()
    moved_out, moved_in = [], []
    try:
        for n in CONSENSUS_FILES:
            if (ac / n).exists():
                shutil.move(str(ac / n), str(dflt / n))
                moved_out.append(n)
        for n in CONSENSUS_FILES:
            shutil.move(str(src / n), str(ac / n))
            moved_in.append(n)
    except Exception:
        for n in moved_in:
            shutil.move(str(ac / n), str(src / n))
        for n in moved_out:
            shutil.move(str(dflt / n), str(ac / n))
        shutil.rmtree(str(dflt), ignore_errors=True)
        raise


# ---------------------------------------------------------------------------- phases

def sample_rows(a):
    return read_tsv(a.samples)


def phase1(a):
    D = Path(a.search_dir)
    D.mkdir(parents=True, exist_ok=True)
    rows = []
    for s in sample_rows(a):
        ac = Path(a.autocycler) / s["sample"]
        n = assemblies_in(ac)
        r = {"sample": s["sample"], "genome_length": s["genome_length"], "explicit_min": s.get("explicit_min", ""),
             "assemblies": n or "", "auto_min": automatic_minimum(n) if n else ""}
        r.update(consensus_metrics(ac, a.minimap2, a.threads))
        rows.append(r)
    write_tsv(D / "consensus_metrics.tsv", rows, METRIC_COLS)
    if a.minimap2 is None:
        emit("WARN", "minimap2 not found in the autocycler env: shared sequence between contigs is not checked")
    if not a.search:
        return 0
    # a report left by an earlier run must not be read as this run's (names are reused, contents may differ)
    shutil.rmtree(str(D / "checkm2_consensus" / "output"), ignore_errors=True)
    values = load_values(D / "checkm2_values.tsv")
    items = [(r["sample"], Path(a.autocycler) / r["sample"] / "consensus_assembly.fasta") for r in rows
             if not r["explicit_min"] and r["sha256"] and r["sha256"] not in values
             and (final_decision(D / r["sample"]) is None or (a.flye_fallback and wants_flye(D / r["sample"])))]
    n = link_inputs(D / "checkm2_consensus" / "input", items)
    emit("OK", "consensus checks: %d samples, CheckM2 needed for %d consensus genomes" % (len(rows), n))
    return 0


def phase2(a):
    D = Path(a.search_dir)
    rows = read_tsv(D / "consensus_metrics.tsv")
    rep = D / "checkm2_consensus" / "output" / "quality_report.tsv"
    if rep.exists():
        merge_report(D / "checkm2_values.tsv", rep, {r["sample"]: r["sha256"] for r in rows})
    values = load_values(D / "checkm2_values.tsv")
    shutil.rmtree(str(D / "checkm2_candidates" / "output"), ignore_errors=True)
    plan = []
    for r in rows:
        S = r["sample"]
        if r["explicit_min"]:
            emit("SKIP", "%s (autocycler_min_assemblies sets %s; no search)" % (S, r["explicit_min"]))
            continue
        sdir = D / S
        dec = final_decision(sdir)
        if dec is not None:
            emit("SKIP", "%s (searched before: %s%s)" % (S, dec.get("decision"), " --min_assemblies %s" %
                                                         dec["min_assemblies"] if dec.get("min_assemblies") else
                                                         " Flye assembly" if dec.get("method") == "flye" else ""))
            continue
        G, bases = int(num(r["genome_length"], 0)), int(num(r["bases"], 0))
        comp, cont = values.get(r["sha256"], (None, None))
        reasons = []
        if a.fraction > 0 and G > 0 and bases < a.fraction * G:
            reasons.append("size %.1f %% of genome_length" % (100.0 * bases / G))
        if comp is not None and comp < a.min_completeness:
            reasons.append("CheckM2 %.2f %% complete" % comp)
        if not reasons:
            continue
        auto = int(num(r["auto_min"], 0))
        minima = list(range(auto - 1, 1, -1))
        if not minima:
            write_decision(sdir, {"decision": "keep", "reason": "no lower minimum than %s to try" % (auto or "?")})
            emit("WARN", "%s: consensus %d bp (%s); no lower minimum than %s to try" % (S, bases, "; ".join(reasons), auto or "unknown"))
            continue
        plan.append({"sample": S, "reasons": "; ".join(reasons), "default_completeness": "" if comp is None else comp,
                     "default_contamination": "" if cont is None else cont, "minima": ",".join(str(m) for m in minima)})
    write_tsv(D / "plan.tsv", plan, PLAN_COLS)
    if not plan:
        emit("OK", "consensus checks: no sample needs a lower cluster minimum")
        link_inputs(D / "checkm2_candidates" / "input", [])
        return 0
    trim_threads = max(1, min(4, a.threads))
    jobs = max(1, a.threads // trim_threads)
    tasks = [(p["sample"], int(m)) for p in plan for m in p["minima"].split(",")]
    emit("OK", "consensus checks: building %d candidates for %d samples (%s), %d at a time" %
         (len(tasks), len(plan), ", ".join(p["sample"] for p in plan), jobs))
    t0 = time.time()
    results = {}
    pmap = {p["sample"]: p for p in plan}
    remaining = {p["sample"]: len(p["minima"].split(",")) for p in plan}
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as ex:
        fut = {ex.submit(build_candidate, a.autocycler_bin, Path(a.autocycler) / S, D / S / ("m%d" % m), m,
                         trim_threads): (S, m) for S, m in tasks}
        for f in concurrent.futures.as_completed(fut):
            S, m = fut[f]
            try:
                info = f.result()
            except Exception as e:  # a candidate that cannot be built is just not acceptable
                info = {"min_assemblies": m, "rc": {"error": str(e)}, "seconds": 0}
            cand = D / S / ("m%d" % m)
            cand.mkdir(parents=True, exist_ok=True)
            info.update(consensus_metrics(cand, a.minimap2, a.threads))
            (cand / "metrics.json").write_text(json.dumps(info, indent=1))
            results[(S, m)] = info
            remaining[S] -= 1
            if remaining[S] == 0:   # the sample's last candidate: report it now
                p = pmap[S]
                built = [results[(S, int(x))] for x in p["minima"].split(",")]
                failed = [str(b["min_assemblies"]) for b in built if not b.get("sha256")]
                emit("OK", "%s: %s; built --min_assemblies %s in %d s%s" % (
                    S, p["reasons"], p["minima"].replace(",", " "), sum(b["seconds"] for b in built),
                    "; no consensus for %s" % " ".join(failed) if failed else ""))
    items = [("%s__m%d" % (S, m), D / S / ("m%d" % m) / "consensus_assembly.fasta") for S, m in tasks
             if results[(S, m)].get("sha256") and results[(S, m)]["sha256"] not in values]
    link_inputs(D / "checkm2_candidates" / "input", items)
    emit("OK", "consensus checks: candidates built in %d s; CheckM2 needed for %d" % (time.time() - t0, len(items)))
    return 0


def write_decision(sdir, d):
    Path(sdir).mkdir(parents=True, exist_ok=True)
    (Path(sdir) / "decision.tsv").write_text("".join("%s\t%s\n" % (k, v) for k, v in d.items()))


def read_decision(sdir):
    f = Path(sdir) / "decision.tsv"
    return dict(x.split("\t", 1) for x in f.read_text().splitlines() if "\t" in x) if f.exists() else {}


def final_decision(sdir):
    """The recorded decision when it is final for the search of minima (installed, Autocycler's consensus kept, or an
    acceptable Flye assembly that was not installed: no minimum was acceptable, only its installation is left to
    phase4); None otherwise, so a candidate that could not be installed (consensus already collected) is searched for
    again on the next run."""
    d = read_decision(sdir)
    if d.get("decision") in ("installed", "keep"):
        return d
    return d if d.get("decision") == "not installed" and d.get("method") == "flye" else None


def fmt_cx(c, x):
    return "%.2f/%.2f" % (c, x) if c is not None and x is not None else "no CheckM2 value"


def phase3(a):
    D = Path(a.search_dir)
    rows = {r["sample"]: r for r in read_tsv(D / "consensus_metrics.tsv")}
    plan = read_tsv(D / "plan.tsv") if a.search else []
    rep = D / "checkm2_candidates" / "output" / "quality_report.tsv"
    if a.search and rep.exists() and plan:
        names = {}
        for p in plan:
            for m in p["minima"].split(","):
                mj = D / p["sample"] / ("m%s" % m) / "metrics.json"
                if mj.exists():
                    names["%s__m%s" % (p["sample"], m)] = json.loads(mj.read_text()).get("sha256", "")
        merge_report(D / "checkm2_values.tsv", rep, names)
    values = load_values(D / "checkm2_values.tsv")
    installed = {}
    for p in plan:
        S = p["sample"]
        sdir, ac = D / S, Path(a.autocycler) / S
        G = int(num(rows[S]["genome_length"], 0))
        dc, dx = num(p["default_completeness"]), num(p["default_contamination"])
        cands = []
        for m in p["minima"].split(","):
            mj = sdir / ("m%s" % m) / "metrics.json"
            info = json.loads(mj.read_text()) if mj.exists() else {"min_assemblies": int(m), "sha256": ""}
            comp, cont = values.get(info.get("sha256", ""), (None, None))
            cands.append({"min_assemblies": int(m), "bases": info.get("bases", 0), "contigs": info.get("contigs", 0),
                          "fraction_of_genome_length": round(info.get("bases", 0) / G, 3) if G else "",
                          "circular": info.get("circular", 0), "longest": info.get("longest", 0), "n50": info.get("n50", 0),
                          "unitigs": info.get("unitigs", 0), "fully_resolved": info.get("fully_resolved", ""),
                          "shared_bp": info.get("shared_bp", ""), "completeness": comp, "contamination": cont,
                          "score": "", "build_seconds": info.get("seconds", ""), "chosen": False})
        best = choose(cands, dc, a.min_completeness, a.max_contamination, a.min_gain, a.tolerance)
        if best is not None:
            best["chosen"] = True
        write_tsv(sdir / "candidates.tsv", cands, CAND_COLS)
        dflt = "%s bp, CheckM2 %s" % (rows[S]["bases"], fmt_cx(dc, dx))
        if best is None:
            write_decision(sdir, {"decision": "keep", "reason": "no acceptable candidate", "default": dflt})
            if a.flye_fallback:   # phase4 reports the outcome (OK when the Flye assembly replaces the consensus)
                emit("OK", "%s: no lower --min_assemblies (%s) gave a consensus at least %g %% complete with at most %g %% "
                           "contamination (Autocycler's consensus: %s; candidates: %s); a Flye assembly of all reads is "
                           "tried next" % (S, p["minima"].replace(",", " "), a.min_completeness, a.max_contamination,
                                           dflt, sdir / "candidates.tsv"))
            else:
                emit("WARN", "%s: no lower --min_assemblies (%s) gave a consensus at least %g %% complete with at most %g %% "
                             "contamination; Autocycler's consensus is kept (%s). Candidates: %s" % (
                                 S, p["minima"].replace(",", " "), a.min_completeness, a.max_contamination, dflt,
                                 sdir / "candidates.tsv"))
        else:
            m = best["min_assemblies"]
            desc = "--min_assemblies %d: %s bp in %s contigs, CheckM2 %s" % (
                m, best["bases"], best["contigs"], fmt_cx(best["completeness"], best["contamination"]))
            if (Path(a.consensus_dir) / ("%s.fasta" % S)).exists():
                write_decision(sdir, {"decision": "not installed", "min_assemblies": m, "reason":
                                      "consensus/%s.fasta was already collected" % S, "default": dflt})
                emit("WARN", "%s: %s would replace Autocycler's consensus (%s), but consensus/%s.fasta was already "
                             "collected, so it was not installed. See README, Consensus checks and the cluster minimum"
                     % (S, desc, dflt, S))
            else:
                try:
                    install(ac, sdir, m)
                except Exception as e:
                    write_decision(sdir, {"decision": "not installed", "min_assemblies": m, "reason": "install failed: %s" % e,
                                          "default": dflt})
                    emit("WARN", "%s: installing %s failed (%s); Autocycler's consensus is kept" % (S, desc, e))
                else:
                    installed[S] = m
                    write_decision(sdir, {"decision": "installed", "min_assemblies": m, "default": dflt})
                    emit("OK", "%s: %s replaces Autocycler's consensus (%s); Autocycler's result is kept in %s" % (
                        S, desc, dflt, sdir / "default"))
        for c in cands:   # the clustering of candidates not installed is not needed any more
            cl = sdir / ("m%d" % c["min_assemblies"]) / "clustering"
            if cl.exists():
                shutil.rmtree(str(cl), ignore_errors=True)
    # the Flye fallback for the samples for which no minimum is acceptable; phase4 makes the checks then
    fplan_path = D / "flye_plan.tsv"
    if fplan_path.exists():
        fplan_path.unlink()
    if a.search and a.flye_fallback:
        fplan = []
        for S, r in rows.items():
            if r.get("explicit_min") or not wants_flye(D / S):
                continue
            comp, cont = values.get(r.get("sha256", ""), (None, None))
            fplan.append({"sample": S, "genome_length": r["genome_length"],
                          "reads": str(Path(a.reads_dir) / ("%s.fastq" % S)) if a.reads_dir else "",
                          "default_bases": r.get("bases", ""), "default_completeness": "" if comp is None else comp,
                          "default_contamination": "" if cont is None else cont,
                          "autocycler": read_decision(D / S).get("reason", "")})
        if fplan:
            write_tsv(fplan_path, fplan, FLYE_PLAN_COLS)
            emit("OK", "consensus checks: no cluster minimum is acceptable for %d samples (%s); each gets a Flye "
                       "assembly of all its reads" % (len(fplan), ", ".join(p["sample"] for p in fplan)))
            return 0
    return consensus_checks(a, D, rows, values, plan)


def consensus_checks(a, D, rows, values, plan):
    """The checks of every sample's consensus as it is now (replaced or not in this run) and min_search/summary.tsv."""
    planned = {p["sample"]: p for p in plan}
    out, replaced = [], []
    for S, r in rows.items():
        ac, sdir = Path(a.autocycler) / S, D / S
        G = int(num(r["genome_length"], 0))
        fa = ac / "consensus_assembly.fasta"
        now = sha256_of(fa) if fa.exists() and fa.stat().st_size > 0 else ""
        changed = now != r.get("sha256", "")       # replaced in this run (phase3 or phase4)
        fin = consensus_metrics(ac, a.minimap2, a.threads) if changed else r
        comp, cont = values.get(fin.get("sha256", ""), (None, None))
        dec = read_decision(sdir)
        chosen = (sdir / "chosen_min_assemblies.txt").read_text().strip() if (sdir / "chosen_min_assemblies.txt").exists() else ""
        method = "flye" if dec.get("decision") == "installed" and dec.get("method") == "flye" else "autocycler"
        if changed:
            replaced.append("%s: %s" % (S, "Flye" if method == "flye" else (chosen or "?")))
        warns = []
        bases, unitigs, shared = int(num(fin.get("bases"), 0)), int(num(fin.get("unitigs"), 0)), num(fin.get("shared_bp"))
        if a.max_fraction > 0 and G and bases > a.max_fraction * G:
            warns.append("size")
            emit("WARN", "%s: consensus is %d bp, %.1f %% of genome_length %d (more than consensus_max_fraction %g); "
                         "overlapping clusters can hold sequence twice. See README, Consensus checks and the cluster "
                         "minimum" % (S, bases, 100.0 * bases / G, G, a.max_fraction))
        if a.shared_warn_bp > 0 and shared is not None and shared >= a.shared_warn_bp:
            warns.append("shared")
            emit("WARN", "%s: %d bp of the consensus are in more than one contig (%s pairs of contigs; largest %s bp). "
                         "See README, Consensus checks and the cluster minimum" % (
                             S, shared, fin.get("shared_pairs"), fin.get("largest_shared", "").replace(":", ": ")))
        if a.max_unitigs > 0 and unitigs > a.max_unitigs:
            warns.append("unitigs")
            emit("WARN", "%s: consensus has %d unitigs (more than consensus_max_unitigs %d). See README, Consensus "
                         "checks and the cluster minimum" % (S, unitigs, a.max_unitigs))
        if a.search and comp is not None and comp < a.min_completeness and bases >= a.fraction * G:
            warns.append("completeness")
            emit("WARN", "%s: consensus is %.2f %% complete, %.2f %% contamination (CheckM2; below "
                         "consensus_min_completeness %g)%s%s" % (S, comp, cont, a.min_completeness,
                         "; no lower --min_assemblies was acceptable (%s)" % (sdir / "candidates.tsv")
                         if dec.get("decision") == "keep" and (sdir / "candidates.tsv").exists() else "",
                         "; Flye: %s" % dec["flye_result"] if dec.get("decision") == "keep" and dec.get("flye_result") else ""))
        p = planned.get(S, {})
        dvals = values.get(r.get("sha256", ""), (None, None))
        fl = flye_attempt(sdir)
        fc, fx = values.get(fl.get("sha256", ""), (None, None)) if fl.get("sha256") else (None, None)
        out.append({"sample": S, "genome_length": G, "explicit_min": r.get("explicit_min", ""), "auto_min": r.get("auto_min", ""),
                    "searched": "yes" if p else ("before" if dec and not p else "no"), "reasons": p.get("reasons", ""),
                    "default_bases": r.get("bases", ""), "default_completeness": "" if dvals[0] is None else dvals[0],
                    "default_contamination": "" if dvals[1] is None else dvals[1], "decision": dec.get("decision", ""),
                    "chosen_min_assemblies": chosen, "installed": "yes" if changed else "",
                    "bases": bases, "fraction_of_genome_length": round(bases / G, 3) if G else "",
                    "contigs": fin.get("contigs", ""), "circular": fin.get("circular", ""), "unitigs": unitigs,
                    "fully_resolved": fin.get("fully_resolved", ""), "shared_bp": "" if shared is None else int(shared),
                    "completeness": "" if comp is None else comp, "contamination": "" if cont is None else cont,
                    "warnings": ",".join(warns), "method": method,
                    "flye_run": fl.get("run", "") if fl.get("status") == "assembled" else fl.get("status", ""),
                    "flye_bases": fl.get("bases", ""), "flye_contigs": fl.get("contigs", ""),
                    "flye_circular": fl.get("circular", ""), "flye_completeness": "" if fc is None else fc,
                    "flye_contamination": "" if fx is None else fx,
                    "flye_result": dec.get("flye_result", "") or dec.get("flye_error", "")})
    write_tsv(D / "summary.tsv", out, SUMMARY_COLS)
    emit("OK", "consensus checks: %d samples; %d consensus genomes replaced (%s); table %s" % (
        len(out), len(replaced), ", ".join(sorted(replaced)) or "none", D / "summary.tsv"))
    return 0


def phase_flye(a):
    """Flye on all reads of every sample in min_search/flye_plan.tsv (run in the env that has flye); the CheckM2
    inputs for the assemblies without a CheckM2 value."""
    D = Path(a.search_dir)
    plan = read_tsv(D / "flye_plan.tsv")
    shutil.rmtree(str(D / "checkm2_flye" / "output"), ignore_errors=True)
    values = load_values(D / "checkm2_values.tsv")
    items, t0 = [], time.time()
    for p in plan:
        S = p["sample"]
        fd = D / S / "flye"
        prev, fa = flye_attempt(D / S), fd / "consensus_assembly.fasta"
        if prev.get("status") == "assembled" and fa.exists() and sha256_of(fa) == prev.get("sha256"):
            info = prev
            emit("SKIP", "%s (Flye assembly made in an earlier run: %s)" % (S, fd))
        elif prev.get("status") in ("nothing", "failed"):
            info = prev
            emit("SKIP", "%s (Flye tried in an earlier run: %s; remove %s to try again)" % (S, prev.get("reason"), fd))
        else:
            emit("OK", "%s: Flye on all its reads (%s), %d threads" % (S, p["reads"], a.threads))
            info = flye_sample(a, S, p, fd)
            secs = sum(int(num(x.get("seconds"), 0)) for x in read_tsv(fd / "runs.tsv"))
            if info["status"] == "assembled":
                emit("OK", "%s: Flye%s assembled %d bp in %d contigs (%d circular) in %d s" % (
                    S, " with %s" % info["arguments"] if info.get("arguments") else "", info["bases"], info["contigs"],
                    info["circular"], secs))
            else:   # phase4 logs the WARN with the decision
                emit("OK", "%s: no Flye assembly: %s" % (S, info["reason"]))
        if info.get("status") == "assembled" and info.get("sha256") not in values:
            items.append(("%s__flye" % S, fa))
    link_inputs(D / "checkm2_flye" / "input", items)
    emit("OK", "consensus checks: Flye for %d samples in %d s; CheckM2 needed for %d assemblies" % (
        len(plan), time.time() - t0, len(items)))
    return 0


def phase4(a):
    """The decisions on the Flye assemblies (the rule of the candidates) and their installation; then the checks of
    every sample (min_search/summary.tsv)."""
    D = Path(a.search_dir)
    rows = {r["sample"]: r for r in read_tsv(D / "consensus_metrics.tsv")}
    plan = read_tsv(D / "plan.tsv") if a.search else []
    fplan = read_tsv(D / "flye_plan.tsv") if a.search and a.flye_fallback else []
    rep = D / "checkm2_flye" / "output" / "quality_report.tsv"
    if rep.exists() and fplan:
        merge_report(D / "checkm2_values.tsv", rep,
                     {"%s__flye" % p["sample"]: flye_attempt(D / p["sample"]).get("sha256", "") for p in fplan})
    values = load_values(D / "checkm2_values.tsv")
    for p in fplan:
        S = p["sample"]
        sdir, ac = D / S, Path(a.autocycler) / S
        info, auto = flye_attempt(sdir), p.get("autocycler", "")
        dc, dx = num(p["default_completeness"]), num(p["default_contamination"])
        dflt = "%s bp, CheckM2 %s" % (p["default_bases"], fmt_cx(dc, dx))
        st = info.get("status", "error")
        if st != "assembled":
            d = {"decision": "keep", "reason": auto, "default": dflt}
            if st == "error":
                d["flye_error"] = info.get("reason") or "Flye did not run"
            else:
                d["flye_result"] = "no assembly: %s" % info.get("reason")
            write_decision(sdir, d)
            emit("WARN", "%s: no Flye assembly (%s); Autocycler's consensus is kept (%s)%s" % (
                S, info.get("reason") or "Flye did not run", dflt, "; Flye is tried again on the next run" if st == "error" else ""))
            continue
        comp, cont = values.get(info.get("sha256", ""), (None, None))
        c = {"completeness": comp, "contamination": cont}
        judge(c, dc, a.min_completeness, a.max_contamination, a.min_gain)
        desc = "Flye assembly%s (%d bp in %d contigs, %d circular; CheckM2 %s)" % (
            " (%s)" % info["arguments"] if info.get("arguments") else "", info["bases"], info["contigs"],
            info["circular"], fmt_cx(comp, cont))
        if not c["acceptable"]:
            write_decision(sdir, {"decision": "keep", "reason": auto, "flye": desc,
                                  "flye_result": "not acceptable: %s" % c["reason"], "default": dflt})
            emit("WARN", "%s: the %s is not acceptable (%s); Autocycler's consensus is kept (%s). See README, Consensus "
                         "checks and the cluster minimum" % (S, desc, c["reason"], dflt))
        elif (Path(a.consensus_dir) / ("%s.fasta" % S)).exists():
            write_decision(sdir, {"decision": "not installed", "method": "flye", "reason": auto, "flye": desc,
                                  "flye_result": "not installed: consensus/%s.fasta was already collected" % S,
                                  "default": dflt})
            emit("WARN", "%s: the %s would replace Autocycler's consensus (%s), but consensus/%s.fasta was already "
                         "collected, so it was not installed. See README, Consensus checks and the cluster minimum"
                 % (S, desc, dflt, S))
        else:
            try:
                install_flye(ac, sdir)
            except Exception as e:
                write_decision(sdir, {"decision": "not installed", "method": "flye", "reason": auto, "flye": desc,
                                      "flye_result": "install failed: %s" % e, "default": dflt})
                emit("WARN", "%s: installing the %s failed (%s); Autocycler's consensus is kept" % (S, desc, e))
            else:
                write_decision(sdir, {"decision": "installed", "method": "flye", "reason": auto, "flye": desc,
                                      "flye_result": "installed", "default": dflt})
                (sdir / "assembly_method.txt").write_text(
                    "method\tflye\ncommand\t%s\nassembly\t%s\ncontig_names\t%s\nautocycler_consensus\t%s\n" % (
                        info.get("command", ""), ac / "consensus_assembly.fasta", sdir / "flye" / "contig_names.tsv",
                        sdir / "default"))
                emit("OK", "%s: the %s replaces Autocycler's consensus (%s; %s); Autocycler's consensus files are kept "
                           "in %s" % (S, desc, dflt, auto or "no acceptable minimum", sdir / "default"))
    return consensus_checks(a, D, rows, values, plan)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("phase", choices=["phase1", "phase2", "phase3", "flye", "phase4"])
    p.add_argument("--samples", required=True, help="TSV: sample, genome_length, explicit_min")
    p.add_argument("--autocycler", required=True, help="the run's autocycler/ folder")
    p.add_argument("--search-dir", required=True, help="the run's min_search/ folder")
    p.add_argument("--consensus-dir", required=True, help="the run's consensus/ folder")
    p.add_argument("--search", action="store_true", help="search lower minima (autocycler_min_search)")
    p.add_argument("--autocycler-bin", default="autocycler")
    p.add_argument("--minimap2", default="")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--fraction", type=float, default=0.5)
    p.add_argument("--max-fraction", type=float, default=1.25)
    p.add_argument("--min-completeness", type=float, default=90.0)
    p.add_argument("--max-contamination", type=float, default=1.0)
    p.add_argument("--min-gain", type=float, default=10.0)
    p.add_argument("--tolerance", type=float, default=1.0)
    p.add_argument("--shared-warn-bp", type=int, default=20000)
    p.add_argument("--max-unitigs", type=int, default=100)
    p.add_argument("--flye-fallback", action="store_true",
                   help="with --search: a Flye assembly of all reads where no minimum is acceptable (min_search_flye_fallback)")
    p.add_argument("--reads-dir", default="", help="the run's fastq_filtered/ folder (<sample>.fastq)")
    p.add_argument("--flye-bin", default="flye")
    p.add_argument("--flye-asm-coverage", type=int, default=50,
                   help="--asm-coverage of the second Flye run (after 'No disjointigs were assembled')")
    a = p.parse_args(argv)
    a.minimap2 = a.minimap2 or None
    a.threads = max(1, a.threads)
    return {"phase1": phase1, "phase2": phase2, "phase3": phase3, "flye": phase_flye, "phase4": phase4}[a.phase](a)


if __name__ == "__main__":
    sys.exit(main())
