"""Local tests of the Flye fallback of min_search.py (s11b_consensus_check), without Autocycler, Flye or CheckM2.
usage: python3 test_flye_fallback.py [minimap2]     (prints 'PASS <n> checks' when every check holds)

A made-up run of nine samples goes through phase1, phase2, phase3, flye and phase4 as the stage runs them, with
stand-ins for autocycler (as in min_search_validation/checks/test_min_search.py), for flye (behaviour per sample and
run from a spec, every call counted) and for CheckM2's quality_report.tsv:
  A  no minimum acceptable; Flye assembles one circular contig, 99.5/0.2: installed
  B  no minimum acceptable; Flye stops with "No disjointigs were assembled", the second run (--genome-size
     --asm-coverage 50) assembles: installed
  C  no minimum acceptable; the Flye assembly has 5 % contamination: Autocycler's consensus kept
  D  no minimum acceptable; Flye assembles nothing, also with --asm-coverage: kept, Flye not tried again
  E  a minimum is acceptable (m3): installed by phase3, no Flye (as before)
  F  complete consensus: not searched, no Flye
  H  no minimum acceptable, Flye acceptable, but consensus/H.fasta collected: not installed; installed on the run
     after consensus/H.fasta is moved aside, without assembling again
  K  kept by an earlier run (decision.tsv without Flye keys, as 34de4bb wrote it): not searched again, gets Flye
  L  no minimum acceptable; Flye fails (rc 1, no "No disjointigs"): no second run, kept, not tried again
Then: a rerun that changes nothing and runs Flye for nobody; the same run with the fallback off (no Flye, the decisions
of the minima only); a Flye binary that cannot be started (tried again on the next run); install_flye's rollback.
"""
import hashlib, io, json, os, shutil, sys, tempfile
from contextlib import redirect_stdout
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
import min_search as ms  # noqa: E402

CHECKS = []
MM = sys.argv[1] if len(sys.argv) > 1 else shutil.which("minimap2")


def check(name, cond, detail=""):
    CHECKS.append((name, bool(cond)))
    print(("ok   " if cond else "FAIL ") + name + ("" if cond else "  " + str(detail)))


FAKE_AUTOCYCLER = r'''
import json, os, sys, random
from pathlib import Path
spec = json.load(open(os.environ["FAKE_SPEC"]))
cmd, args = sys.argv[1], sys.argv[2:]
def opt(*names):
    for n in names:
        if n in args:
            return args[args.index(n) + 1]
if cmd == "cluster":
    d = Path(opt("--autocycler_dir", "-a")); m = opt("--min_assemblies")
    s = spec["autocycler"][d.parent.name][m]
    c = d / "clustering" / "qc_pass" / "cluster_001"; c.mkdir(parents=True)
    (d / "clustering" / "clustering.yaml").write_text("pass_cluster_count: 1\n")
elif cmd == "trim":
    (Path(opt("-c")) / "2_trimmed.gfa").write_text("H\n")
elif cmd == "resolve":
    (Path(opt("-c")) / "5_final.gfa").write_text("H\n")
elif cmd == "combine":
    d = Path(opt("-a")); s = spec["autocycler"][d.parent.name][d.name[1:]]
    rnd = random.Random(s["bases"] * 7 + s["contigs"])
    n = s["contigs"]; sizes = [s["bases"] // n] * n; sizes[0] += s["bases"] - sum(sizes)
    with open(d / "consensus_assembly.fasta", "w") as fh:
        for i, z in enumerate(sizes):
            fh.write(">%d length=%d\n%s\n" % (i + 1, z, "".join(rnd.choice("ACGT") for _ in range(z))))
    (d / "consensus_assembly.gfa").write_text("H\n")
    (d / "consensus_assembly.yaml").write_text("consensus_assembly_bases: %d\nconsensus_assembly_unitigs: %d\n" % (s["bases"], n))
'''

FAKE_FLYE = r'''
import json, os, sys, random
from pathlib import Path
spec = json.load(open(os.environ["FAKE_SPEC"]))
args = sys.argv[1:]
def opt(n):
    return args[args.index(n) + 1] if n in args else None
reads, out = Path(opt("--nano-hq")), Path(opt("--out-dir"))
S = reads.stem
run = "asm_coverage" if "--asm-coverage" in args else "default"
with open(os.environ["FAKE_FLYE_CALLS"], "a") as fh:
    fh.write("%s\t%s\t%s\n" % (S, run, " ".join(args)))
if "--asm-coverage" in args and "--genome-size" not in args:
    sys.stderr.write("flye: error: --asm-coverage option requires genome size estimate (--genome-size)\n"); sys.exit(2)
out.mkdir(parents=True, exist_ok=True)
(out / "00-assembly").mkdir(exist_ok=True)
(out / "00-assembly" / "draft_assembly.fasta").write_text("")
what = spec["flye"][S][run]
if what == "nodisjointigs":
    (out / "flye.log").write_text("[x] root: ERROR: No disjointigs were assembled - please check if the read type and genome size parameters are correct\n")
    sys.exit(1)
if what == "fail":
    (out / "flye.log").write_text("[x] root: ERROR: Command returned non-zero exit status\n")
    sys.exit(1)
rnd = random.Random(sum(c[0] for c in what))
info = ["#seq_name\tlength\tcov.\tcirc.\trepeat\tmult.\talt_group\tgraph_path"]
with open(out / "assembly.fasta", "w") as fh:
    for i, (z, circ) in enumerate(what):   # written shortest first: the pipeline sorts them
        name = "contig_%d" % (len(what) - i)
        fh.write(">%s\n%s\n" % (name, "".join(rnd.choice("ACGT") for _ in range(z))))
        info.append("%s\t%d\t%d\t%s\tN\t1\t*\t%d" % (name, z, 40 + i, "Y" if circ else "N", i + 1))
(out / "assembly_info.txt").write_text("\n".join(info) + "\n")
(out / "assembly_graph.gfa").write_text("H\tVN:Z:1.0\n")
(out / "flye.log").write_text("[x] root: INFO: Final assembly: %s\n" % (out / "assembly.fasta"))
'''


def sha_tree(d):
    h = hashlib.sha256()
    for p in sorted(Path(d).rglob("*")):
        if p.is_file():
            h.update(str(p.relative_to(d)).encode() + p.read_bytes())
    return h.hexdigest()


def fake_checkm2(inp, out, qual):
    out = Path(out)
    if out.exists():
        shutil.rmtree(str(out))
    files = sorted(Path(inp).glob("*.fasta")) if Path(inp).exists() else []
    if not files:
        return 0
    out.mkdir(parents=True)
    rows = ["Name\tCompleteness\tContamination"] + ["%s\t%s\t%s" % ((f.stem,) + qual[f.stem]) for f in files]
    (out / "quality_report.tsv").write_text("\n".join(rows) + "\n")
    return len(files)


def phase(name, root, extra=(), flye_bin=None):
    a = ["--samples", str(root / "samples.tsv"), "--autocycler", str(root / "autocycler"), "--search-dir",
         str(root / "min_search"), "--consensus-dir", str(root / "consensus"), "--autocycler-bin",
         str(root / "autocycler.sh"), "--threads", "4", "--reads-dir", str(root / "fastq_filtered"),
         "--flye-bin", str(flye_bin or (root / "flye.sh"))] + (["--minimap2", MM] if MM else []) + list(extra)
    buf = io.StringIO()
    with redirect_stdout(buf):
        rc = ms.main([name] + a)
    return rc, [tuple(l.split("\t", 1)) for l in buf.getvalue().splitlines()]


def stage(root, qual, fallback=True, flye_bin=None):
    """The phases in the order of the generated s11b script (fake CheckM2 between them)."""
    fl = ["--search", "--flye-fallback"] if fallback else ["--search"]
    ev = []
    for ph, ck in (("phase1", "checkm2_consensus"), ("phase2", "checkm2_candidates")):
        rc, e = phase(ph, root, fl)
        ev += e
        fake_checkm2(root / "min_search" / ck / "input", root / "min_search" / ck / "output", qual)
    rc3, e = phase("phase3", root, fl)
    ev += e
    rcs = [rc3]
    if fallback and rc3 == 0 and (root / "min_search" / "fallback_plan.tsv").exists():
        rc, e = phase("flye", root, fl, flye_bin)
        ev += e
        rcs.append(rc)
        fake_checkm2(root / "min_search" / "checkm2_flye" / "input", root / "min_search" / "checkm2_flye" / "output", qual)
        rc, e = phase("phase4", root, fl)
        ev += e
        rcs.append(rc)
    return rcs, ev


def flye_calls(root):
    f = root / "flye_calls.tsv"
    return [l.split("\t") for l in f.read_text().splitlines()] if f.exists() else []


G = 200000
NOK = {"5": {"bases": 60000, "contigs": 2}, "4": {"bases": 150000, "contigs": 6}, "3": {"bases": 240000, "contigs": 9},
       "2": {"bases": 300000, "contigs": 12}}          # candidates of a sample without an acceptable minimum
AUTO = {"A": NOK, "B": NOK, "C": NOK, "D": NOK, "H": NOK, "L": NOK,
        "E": {"5": {"bases": 100000, "contigs": 3}, "4": {"bases": 190000, "contigs": 5}, "3": {"bases": 200000, "contigs": 1},
              "2": {"bases": 250000, "contigs": 9}}}
DEFAULT = {S: {"bases": 15000, "contigs": 1} for S in "ABCDEHKL"}
DEFAULT["F"] = {"bases": 200000, "contigs": 1}
FLYE = {"A": {"default": [[3000, False], [196000, True]]},
        "B": {"default": "nodisjointigs", "asm_coverage": [[198000, True]]},
        "C": {"default": [[90000, False], [120000, False]]},
        "D": {"default": "nodisjointigs", "asm_coverage": "nodisjointigs"},
        "H": {"default": [[199000, True]]},
        "K": {"default": [[197000, True]]},
        "L": {"default": "fail", "asm_coverage": [[150000, True]]}}
QUAL = {S: (7.0, 0.0) for S in "ABCDEHKL"}
QUAL["F"] = (99.9, 0.1)
for S in "ABCDHL":
    QUAL.update({"%s__m5" % S: (30.0, 0.0), "%s__m4" % S: (70.0, 0.0), "%s__m3" % S: (99.0, 3.5), "%s__m2" % S: (100.0, 9.0)})
QUAL.update({"E__m5": (50.0, 0.0), "E__m4": (95.0, 0.4), "E__m3": (99.6, 0.2), "E__m2": (100.0, 6.0)})
QUAL.update({"A__flye": (99.5, 0.2), "B__flye": (98.7, 0.3), "C__flye": (99.0, 5.0), "H__flye": (99.2, 0.1),
             "K__flye": (99.4, 0.2)})


def make_run(root):
    """The made-up run: autocycler folders after s11 (24 assemblies each), reads, stand-ins."""
    root.mkdir(parents=True)
    spec = {"autocycler": AUTO, "flye": FLYE}
    (root / "spec.json").write_text(json.dumps(spec))
    (root / "fake_autocycler.py").write_text(FAKE_AUTOCYCLER)
    (root / "fake_flye.py").write_text(FAKE_FLYE)
    for n, f in (("autocycler.sh", "fake_autocycler.py"), ("flye.sh", "fake_flye.py")):
        (root / n).write_text('#!/bin/sh\nexec "%s" "%s" "$@"\n' % (sys.executable, root / f))
        os.chmod(str(root / n), 0o755)
    (root / "consensus").mkdir()
    (root / "fastq_filtered").mkdir()
    rows = ["sample\tgenome_length\texplicit_min"]
    for S in "ABCDEFHKL":
        ac = root / "autocycler" / S
        (ac / "clustering").mkdir(parents=True)
        (ac / "input_assemblies.gfa").write_text("H\n")
        (ac / "input_assemblies.yaml").write_text("input_assemblies_count: 24\n")
        (ac / "clustering" / "clustering.tsv").write_text(
            "node_name\tlength\tcluster\tscore\tfile_name\n" + "".join("x%d\t1\t1\t1\tasm%02d.fasta\n" % (i, i) for i in range(24)))
        (ac / "clustering" / "pipeline_min_assemblies.txt").write_text("automatic\n")
        d = DEFAULT[S]
        import random
        rnd = random.Random(d["bases"] + ord(S))
        (ac / "consensus_assembly.fasta").write_text(">1 length=%d circular=true topology=circular\n%s\n" % (
            d["bases"], "".join(rnd.choice("ACGT") for _ in range(d["bases"]))))
        (ac / "consensus_assembly.gfa").write_text("H\n")
        (ac / "consensus_assembly.yaml").write_text("consensus_assembly_bases: %d\nconsensus_assembly_unitigs: 1\n"
                                                    "consensus_assembly_fully_resolved: true\n" % d["bases"])
        (root / "fastq_filtered" / ("%s.fastq" % S)).write_text("@r1\nACGT\n+\nIIII\n")
        rows.append("%s\t%d\t" % (S, G))
    (root / "samples.tsv").write_text("\n".join(rows) + "\n")
    # K was searched by an earlier run (34de4bb) and kept: its decision has no Flye keys; its CheckM2 value is known
    (root / "min_search" / "K").mkdir(parents=True)
    (root / "min_search" / "K" / "decision.tsv").write_text("decision\tkeep\nreason\tno acceptable candidate\n"
                                                            "default\t15000 bp, CheckM2 7.00/0.00\n")
    (root / "min_search" / "K" / "candidates.tsv").write_text("min_assemblies\n5\n")
    ms.write_tsv(root / "min_search" / "checkm2_values.tsv",
                 [{"sha256": ms.sha256_of(root / "autocycler" / "K" / "consensus_assembly.fasta"), "name": "K",
                   "completeness": 7.0, "contamination": 0.0}], ms.VALUE_COLS)
    (root / "consensus" / "H.fasta").write_text(">1\nACGT\n")   # H was collected already
    os.environ["FAKE_SPEC"] = str(root / "spec.json")
    os.environ["FAKE_FLYE_CALLS"] = str(root / "flye_calls.tsv")


tmp = Path(tempfile.mkdtemp(prefix="flye_fb_test_"))
try:
    R = tmp / "run"
    make_run(R)
    before = {S: sha_tree(R / "autocycler" / S) for S in "ABCDEFHKL"}
    rcs, ev = stage(R, QUAL)
    M = R / "min_search"
    dec = {S: ms.read_decision(M / S) for S in "ABCDEFHKL"}
    calls = flye_calls(R)
    check("phases exit 0 (phase3, flye, phase4)", rcs == [0, 0, 0], rcs)
    fplan = [p["sample"] for p in ms.read_tsv(M / "fallback_plan.tsv")]
    check("Flye plan: A B C D H K L (no acceptable minimum; K kept by an earlier run), not E F",
          fplan == list("ABCDHKL"), fplan)
    check("K not searched again (SKIP searched before: keep)",
          ("SKIP", "K (searched before: keep)") in ev and "K" not in [p["sample"] for p in ms.read_tsv(M / "plan.tsv")], ev)
    check("flye called: A, C, H, K once; B and D twice (No disjointigs, then --asm-coverage); L once (failed otherwise)",
          sorted((c[0], c[1]) for c in calls) == sorted([("A", "default"), ("B", "default"), ("B", "asm_coverage"),
                                                         ("C", "default"), ("D", "default"), ("D", "asm_coverage"),
                                                         ("H", "default"), ("K", "default"), ("L", "default")]), calls)
    retry = [c for c in calls if c[1] == "asm_coverage"]
    check("the second run has --genome-size <genome_length> --asm-coverage 50 and all reads",
          all("--genome-size %d --asm-coverage 50" % G in c[2] and "--nano-hq %s" % (R / "fastq_filtered" / ("%s.fastq" % c[0])) in c[2]
              for c in retry) and len(retry) == 2, retry)
    check("event for the retry of B", any(lv == "OK" and m.startswith('B: Flye stopped with "No disjointigs were assembled"; '
                                                                       "running it again with --genome-size 200000 --asm-coverage 50")
                                          for lv, m in ev), [m for lv, m in ev if m.startswith("B:")])
    acA = R / "autocycler" / "A"
    hdrs = [l for l in (acA / "consensus_assembly.fasta").read_text().splitlines() if l.startswith(">")]
    check("A: Flye assembly installed, contigs by length with Autocycler's headers",
          hdrs == [">1 length=196000 circular=true topology=circular", ">2 length=3000"], hdrs)
    check("A: decision installed, method flye; assembly_method.txt; yaml names the method",
          dec["A"].get("decision") == "installed" and dec["A"].get("method") == "flye"
          and (M / "A" / "assembly_method.txt").read_text().startswith("method\tflye\n")
          and "consensus_assembly_method: flye" in (acA / "consensus_assembly.yaml").read_text(), dec["A"])
    check("A: Autocycler's consensus files in min_search/A/default, its clustering left in autocycler/A",
          all((M / "A" / "default" / f).exists() for f in ms.CONSENSUS_FILES)
          and ms.fasta_lengths(M / "A" / "default" / "consensus_assembly.fasta")[0][1] == 15000
          and (acA / "clustering" / "pipeline_min_assemblies.txt").read_text() == "automatic\n"
          and not (M / "A" / "default" / "clustering").exists())
    names = ms.read_tsv(M / "A" / "flye" / "contig_names.tsv")
    check("A: contig_names.tsv: 1 = Flye's contig_1 (196 kb, circular), 2 = contig_2 (Flye wrote them shortest first)",
          [(r["contig"], r["flye_contig"], r["circular"]) for r in names] == [("1", "contig_1", "yes"), ("2", "contig_2", "no")]
          and (M / "A" / "flye" / "default" / "assembly.fasta").read_text().startswith(">contig_2\n"), names)
    check("A: Flye's intermediate folders removed, its results kept",
          not (M / "A" / "flye" / "default" / "00-assembly").exists() and (M / "A" / "flye" / "default" / "assembly_info.txt").exists())
    runsB = ms.read_tsv(M / "B" / "flye" / "runs.tsv")
    check("B: runs.tsv: default 'no disjointigs', asm_coverage 'assembled'; installed",
          [(r["run"], r["result"]) for r in runsB] == [("default", "no disjointigs"), ("asm_coverage", "assembled")]
          and dec["B"].get("decision") == "installed" and "--asm-coverage 50" in dec["B"].get("flye", ""), (runsB, dec["B"]))
    mC = ms.flye_attempt(M / "C")
    check("C: two-contig Flye assembly measured for shared sequence (minimap2)%s" % ("" if MM else " - skipped, no minimap2"),
          (not MM) or (mC.get("shared_pairs") == 0 and mC.get("shared_bp") == 0), mC)
    check("C: Flye assembly rejected for contamination; autocycler/C unchanged",
          dec["C"].get("decision") == "keep" and dec["C"].get("flye_result", "").startswith("not acceptable: contamination 5.00 > 2")
          and sha_tree(R / "autocycler" / "C") == before["C"], dec["C"])
    check("D: nothing assembled (both runs); kept, autocycler/D unchanged",
          dec["D"].get("decision") == "keep" and dec["D"].get("flye_result", "").startswith("no assembly")
          and sha_tree(R / "autocycler" / "D") == before["D"], dec["D"])
    check("E: --min_assemblies 3 installed by phase3, no Flye", dec["E"].get("decision") == "installed"
          and dec["E"].get("min_assemblies") == "3" and not (M / "E" / "flye").exists(), dec["E"])
    check("F: not searched, unchanged", sha_tree(R / "autocycler" / "F") == before["F"] and not (M / "F").exists())
    check("H: acceptable Flye assembly not installed (consensus/H.fasta collected); autocycler/H unchanged",
          dec["H"].get("decision") == "not installed" and dec["H"].get("method") == "flye"
          and sha_tree(R / "autocycler" / "H") == before["H"], dec["H"])
    check("K: kept by an earlier run, Flye assembly installed", dec["K"].get("decision") == "installed"
          and dec["K"].get("method") == "flye" and dec["K"].get("reason") == "no acceptable candidate", dec["K"])
    runsL = ms.read_tsv(M / "L" / "flye" / "runs.tsv")
    check("L: Flye failed (rc 1 without 'No disjointigs'): no second run, kept",
          [(r["run"], r["result"]) for r in runsL] == [("default", "failed")] and dec["L"].get("decision") == "keep"
          and dec["L"].get("flye_result", "").startswith("no assembly: flye rc=1"), (runsL, dec["L"]))
    summ = {r["sample"]: r for r in ms.read_tsv(M / "summary.tsv")}
    check("summary.tsv: method flye for A, B, K (installed, their Flye CheckM2 values); autocycler for the others",
          {S for S, r in summ.items() if r["method"] == "flye"} == {"A", "B", "K"}
          and summ["A"]["installed"] == "yes" and summ["A"]["completeness"] == "99.5" and summ["A"]["circular"] == "1"
          and summ["B"]["flye_run"] == "asm_coverage" and summ["C"]["flye_contamination"] == "5.0"
          and summ["E"]["method"] == "autocycler" and summ["E"]["chosen_min_assemblies"] == "3"
          and summ["D"]["flye_run"] == "nothing", summ)
    last = [m for lv, m in ev if lv == "OK" and m.startswith("consensus checks: 9 samples")]
    check("final event names the replaced consensus genomes (A, B, K: Flye; E: 3)",
          last and "4 consensus genomes replaced (A: Flye, B: Flye, E: 3, K: Flye)" in last[-1], last)
    warn = [m for lv, m in ev if lv == "WARN"]
    check("WARN for C (not acceptable), D and L (no assembly), H (not installed); none for A, B, E, F, K",
          any(m.startswith("C: the Flye assembly") and "not acceptable" in m for m in warn)
          and any(m.startswith("D: no Flye assembly") for m in warn) and any(m.startswith("L: no Flye assembly") for m in warn)
          and any(m.startswith("H: the Flye assembly") and "already collected" in m for m in warn)
          and not any(m.startswith(("A:", "B:", "E:", "F:", "K:")) for m in warn), warn)

    # a rerun: nothing changes, nobody is searched or assembled again, except H (still collected: not installed)
    after1 = {S: sha_tree(R / "autocycler" / S) for S in "ABCDEFHKL"}
    n_calls = len(flye_calls(R))
    rcs2, ev2 = stage(R, QUAL)
    check("rerun: Flye not run again (H's assembly used again: SKIP)", len(flye_calls(R)) == n_calls
          and any(lv == "SKIP" and m.startswith("H (Flye assembly made in an earlier run") for lv, m in ev2), ev2)
    check("rerun: autocycler folders unchanged", {S: sha_tree(R / "autocycler" / S) for S in "ABCDEFHKL"} == after1)
    check("rerun: H still not installed, nothing searched", ms.read_decision(M / "H").get("decision") == "not installed"
          and ms.read_tsv(M / "plan.tsv") == [] and [p["sample"] for p in ms.read_tsv(M / "fallback_plan.tsv")] == ["H"])
    # H's consensus moved aside (README procedure): installed, without assembling again
    (R / "consensus" / "H.fasta").unlink()
    stage(R, QUAL)
    check("H installed once consensus/H.fasta is moved aside, Flye not run again",
          ms.read_decision(M / "H").get("decision") == "installed" and len(flye_calls(R)) == n_calls
          and ">1 length=199000 circular=true topology=circular" in (R / "autocycler" / "H" / "consensus_assembly.fasta").read_text())
    rcs3, ev3 = stage(R, QUAL)
    check("third run: no Flye plan, nothing changes", not (M / "fallback_plan.tsv").exists() and len(flye_calls(R)) == n_calls
          and all(sha_tree(R / "autocycler" / S) == after1[S] for S in "ABCDEFKL"), ev3)

    # the same run with min_search_flye_fallback: false: Autocycler's minima only
    R2 = tmp / "off"
    make_run(R2)
    before2 = {S: sha_tree(R2 / "autocycler" / S) for S in "ABCDEFHKL"}
    rcs, evo = stage(R2, QUAL, fallback=False)
    d2 = {S: ms.read_decision(R2 / "min_search" / S) for S in "ABCDEFHKL"}
    check("fallback off: no Flye call, no fallback_plan.tsv", not flye_calls(R2) and not (R2 / "min_search" / "fallback_plan.tsv").exists())
    check("fallback off: E installed (m3), A B C D H L kept, K skipped; only E's autocycler folder changed",
          d2["E"].get("decision") == "installed" and all(d2[S].get("decision") == "keep" for S in "ABCDLK")
          and all(sha_tree(R2 / "autocycler" / S) == before2[S] for S in "ABCDFHKL")
          and sha_tree(R2 / "autocycler" / "E") != before2["E"], d2)
    s2 = {r["sample"]: r for r in ms.read_tsv(R2 / "min_search" / "summary.tsv")}
    check("fallback off: summary method autocycler everywhere, no Flye columns filled",
          all(r["method"] == "autocycler" and not r["flye_result"] and not r["flye_bases"] for r in s2.values()), s2)

    # flye cannot be started: the sample keeps Autocycler's consensus and is tried again on the next run
    R3 = tmp / "noflye"
    make_run(R3)
    rcs, ev3 = stage(R3, QUAL, flye_bin=R3 / "no_such_flye")
    dA = ms.read_decision(R3 / "min_search" / "A")
    check("flye missing: A kept with flye_error, tried again next run", dA.get("decision") == "keep" and "flye_error" in dA
          and "flye_result" not in dA and ms.wants_fallback(R3 / "min_search" / "A"), dA)
    rcs, ev4 = stage(R3, QUAL)
    check("flye there on the next run: A installed", ms.read_decision(R3 / "min_search" / "A").get("decision") == "installed")

    # install_flye rolls back when the Flye assembly is incomplete or a move fails half-way
    rb = tmp / "rb"
    (rb / "ac" / "clustering").mkdir(parents=True)
    for f, t in (("consensus_assembly.fasta", ">1\nAC\n"), ("consensus_assembly.gfa", "H\n"), ("consensus_assembly.yaml", "x: 1\n")):
        (rb / "ac" / f).write_text(t)
    (rb / "s" / "flye").mkdir(parents=True)
    (rb / "s" / "flye" / "consensus_assembly.fasta").write_text(">1\nACGT\n")
    t_ac, t_s = sha_tree(rb / "ac"), sha_tree(rb / "s")
    try:
        ms.install_flye(rb / "ac", rb / "s")
        raised = False
    except RuntimeError:
        raised = True
    check("install_flye refuses an incomplete Flye assembly and moves nothing", raised and sha_tree(rb / "ac") == t_ac
          and sha_tree(rb / "s") == t_s and not (rb / "s" / "default").exists())
    (rb / "s" / "flye" / "consensus_assembly.gfa").write_text("H\n")
    (rb / "s" / "flye" / "consensus_assembly.yaml").write_text("consensus_assembly_method: flye\n")
    t_ac, t_s = sha_tree(rb / "ac"), sha_tree(rb / "s")
    real_move, n_moves, failed = ms.shutil.move, [0], []

    def failing_move(a, b):          # the fifth move (the second file moved in) fails
        n_moves[0] += 1
        if n_moves[0] == 5:
            failed.append(b)
            raise OSError("simulated failure")
        return real_move(a, b)
    ms.shutil.move = failing_move
    try:
        ms.install_flye(rb / "ac", rb / "s")
        raised2 = False
    except OSError:
        raised2 = True
    finally:
        ms.shutil.move = real_move
    check("install_flye rolls back a failure half-way", raised2 and len(failed) == 1 and sha_tree(rb / "ac") == t_ac
          and sha_tree(rb / "s") == t_s and not (rb / "s" / "default").exists())
finally:
    shutil.rmtree(str(tmp), ignore_errors=True)

bad = [n for n, ok in CHECKS if not ok]
print(("PASS %d checks" % len(CHECKS)) if not bad else ("FAILED %d of %d checks" % (len(bad), len(CHECKS))))
sys.exit(1 if bad else 0)
