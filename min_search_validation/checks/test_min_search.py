"""Local tests of min_search.py, the engine of s11b_consensus_check.
usage: python3 test_min_search.py [minimap2]     (prints 'PASS <n> checks' when every check holds)

1. choose() on the 64 CheckM2-assessed candidates of run 20250430_1510 (results/retrospective_candidates.tsv,
   results/december_checkm2.tsv) gives the decisions of the retrospective evaluation.
2. phase1-3 end to end on a made-up run, with a stand-in for autocycler and for CheckM2's quality_report.tsv:
   trigger by size and by completeness, candidates built, the choice, installation with Autocycler's result kept,
   the recorded minimum, a rerun that changes nothing, a consensus already collected, an explicit minimum,
   no acceptable candidate, the consensus checks (size, unitigs), and the rollback of a failed installation.
3. shared sequence between contigs with minimap2 (positive and negative control); skipped without minimap2.
"""
import hashlib, io, json, os, random, shutil, subprocess, sys, tempfile
from contextlib import redirect_stdout
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
import min_search as ms  # noqa: E402

CHECKS = []


def check(name, cond, detail=""):
    CHECKS.append((name, bool(cond)))
    print(("ok   " if cond else "FAIL ") + name + ("" if cond else "  " + str(detail)))


# ---------------------------------------------------------------------------- 1. the retrospective decisions
cands = ms.read_tsv(HERE.parent / "results" / "retrospective_candidates.tsv")
dec = {r["Name"]: (float(r["Completeness"]), float(r["Contamination"]))
       for r in ms.read_tsv(HERE.parent / "results" / "december_checkm2.tsv")}
by = {}
for r in cands:
    if r["checkm2_completeness"]:
        by.setdefault(r["sample"], []).append({
            "min_assemblies": int(r["min_assemblies"]), "contigs": int(r["contigs"]), "fully_resolved": r["fully_resolved"],
            "completeness": float(r["checkm2_completeness"]), "contamination": float(r["checkm2_contamination"])})
check("64 assessed candidates of 13 isolates", sum(len(v) for v in by.values()) == 64 and len(by) == 13,
      (sum(len(v) for v in by.values()), len(by)))
EXPECT = {"G0361_i1": 5, "G0032_i2": 3, "G0317_i1": 3, "G0065_i2": 3, "LL_i39": 3, "Helper_aerob": 3,
          "G0416_i3": None, "G0174_i2": None, "G0075_i4": None, "V356_i4": None, "G0391_i2": None,
          "G0393_i1": None, "G0354_i4": None}
got = {}
for s, cs in by.items():
    c = ms.choose([dict(x) for x in cs], dec[s][0], 90, 1.0, 10, 1.0)
    got[s] = c["min_assemblies"] if c else None
check("choose() gives the evaluated minima (6 installed, 7 kept)", got == EXPECT,
      {k: (got.get(k), v) for k, v in EXPECT.items() if got.get(k) != v})
c05 = ms.choose([dict(x) for x in by["G0065_i2"]], dec["G0065_i2"][0], 90, 1.0, 10, 0.5)
check("with tolerance 0.5, G0065_i2 gets 2 (the reason for tolerance 1.0)", c05 and c05["min_assemblies"] == 2)
hx = [dict(x) for x in by["Helper_aerob"]]
ms.choose(hx, dec["Helper_aerob"][0], 90, 1.0, 10, 1.0)
reasons = {x["min_assemblies"]: x["reason"] for x in hx}
check("Helper_aerob m2 rejected for contamination, m5 for completeness",
      reasons[2].startswith("contamination") and reasons[5].startswith("completeness"), reasons)


# ---------------------------------------------------------------------------- 2. end to end
FAKE = r'''
import json, os, sys
from pathlib import Path
spec = json.load(open(os.environ["FAKE_SPEC"]))
cmd, args = sys.argv[1], sys.argv[2:]
def opt(*names):
    for n in names:
        if n in args:
            return args[args.index(n) + 1]
if cmd == "cluster":
    d = Path(opt("--autocycler_dir", "-a")); m = opt("--min_assemblies")
    s = spec[d.parent.name][m]
    if s == "fail":
        sys.exit(1)
    c = d / "clustering" / "qc_pass" / "cluster_001"; c.mkdir(parents=True)
    (c / "1_untrimmed.yaml").write_text("untrimmed_cluster_size: 3\n")
    (d / "clustering" / "clustering.yaml").write_text("pass_cluster_count: 1\n")
elif cmd == "trim":
    (Path(opt("-c")) / "2_trimmed.gfa").write_text("H\n")
elif cmd == "resolve":
    (Path(opt("-c")) / "5_final.gfa").write_text("H\n")
elif cmd == "combine":
    d = Path(opt("-a")); m = d.name[1:]; s = spec[d.parent.name][m]
    write = spec["__writer__"]
    exec(write)
'''
WRITER = r'''
import random
rnd = random.Random(s["bases"] * 7 + s["contigs"])
n = s["contigs"]; sizes = [s["bases"] // n] * n; sizes[0] += s["bases"] - sum(sizes)
with open(d / "consensus_assembly.fasta", "w") as fh:
    for i, z in enumerate(sizes):
        fh.write(">%d length=%d%s\n" % (i + 1, z, " circular=true" if s.get("circular") else ""))
        fh.write("".join(rnd.choice("ACGT") for _ in range(z)) + "\n")
(d / "consensus_assembly.gfa").write_text("H\n")
(d / "consensus_assembly.yaml").write_text("consensus_assembly_bases: %d\nconsensus_assembly_unitigs: %d\nconsensus_assembly_fully_resolved: %s\n"
                                           % (s["bases"], s.get("unitigs", n), "true" if s.get("resolved") else "false"))
'''


def write_consensus(d, s):
    loc = {"s": s, "d": Path(d)}
    exec(WRITER, loc)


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
    out.mkdir(parents=True)
    rows = ["Name\tCompleteness\tContamination\tCompleteness_Model_Used"]
    for f in sorted(Path(inp).glob("*.fasta")):
        c, x = qual[f.stem]
        rows.append("%s\t%s\t%s\tNeural Network" % (f.stem, c, x))
    (out / "quality_report.tsv").write_text("\n".join(rows) + "\n")
    return len(rows) - 1


def run_phase(phase, root, extra=()):
    a = ["--samples", str(root / "samples.tsv"), "--autocycler", str(root / "autocycler"), "--search-dir",
         str(root / "min_search"), "--consensus-dir", str(root / "consensus"), "--autocycler-bin", str(root / "autocycler.sh"),
         "--threads", "4", "--search"] + list(extra)
    buf = io.StringIO()
    with redirect_stdout(buf):
        rc = ms.main([phase] + a)
    return rc, [tuple(l.split("\t", 1)) for l in buf.getvalue().splitlines()]


tmp = Path(tempfile.mkdtemp(prefix="ms_test_"))
try:
    G = 200000   # genome_length of the made-up samples (small, so the test is fast)
    SPEC = {
        # A fails (5 % of genome_length): m3 (resolved, 2 contigs) beats m4 (5 contigs) within the tolerance
        "A": {"default": {"bases": 10000, "contigs": 1, "resolved": True, "circular": True},
              "5": {"bases": 100000, "contigs": 3}, "4": {"bases": 190000, "contigs": 5},
              "3": {"bases": 200000, "contigs": 2, "resolved": True}, "2": {"bases": 240000, "contigs": 9}},
        # B is fine: not searched
        "B": {"default": {"bases": 200000, "contigs": 1, "resolved": True, "circular": True}},
        # C has an explicit minimum: not searched even though it is small
        "C": {"default": {"bases": 10000, "contigs": 1, "resolved": True}},
        # D fails and no candidate is acceptable (all contaminated or incomplete); m3 cannot be clustered
        "D": {"default": {"bases": 20000, "contigs": 1}, "5": {"bases": 60000, "contigs": 2},
              "4": {"bases": 260000, "contigs": 8}, "3": "fail", "2": {"bases": 300000, "contigs": 10}},
        # E fails; its consensus/E.fasta exists (collected already), so the choice is not installed
        "E": {"default": {"bases": 15000, "contigs": 1}, "5": {"bases": 200000, "contigs": 1, "resolved": True},
              "4": {"bases": 200000, "contigs": 1, "resolved": True}, "3": {"bases": 200000, "contigs": 1, "resolved": True},
              "2": {"bases": 210000, "contigs": 3}},
        # F has the size but CheckM2 says 70 % complete (searched by completeness); m4 is acceptable
        "F": {"default": {"bases": 180000, "contigs": 30, "unitigs": 30}, "5": {"bases": 180000, "contigs": 30},
              "4": {"bases": 198000, "contigs": 4}, "3": {"bases": 230000, "contigs": 6}, "2": {"bases": 260000, "contigs": 9}},
        # H is too large and in many unitigs, but complete: not searched, two consensus-check WARNs
        "H": {"default": {"bases": 260000, "contigs": 150, "unitigs": 150}},
    }
    QUAL = {"A": (5.0, 0.0), "A__m5": (50.0, 0.0), "A__m4": (99.0, 0.2), "A__m3": (98.9, 0.3), "A__m2": (100.0, 9.0),
            "B": (99.9, 0.1), "D": (8.0, 0.0), "D__m5": (30.0, 0.0), "D__m4": (99.0, 4.0), "D__m2": (100.0, 12.0),
            "E": (6.0, 0.0), "E__m5": (99.5, 0.2), "E__m4": (99.5, 0.2), "E__m3": (99.5, 0.2), "E__m2": (99.9, 1.5),
            "F": (70.0, 0.1), "F__m5": (70.0, 0.1), "F__m4": (99.0, 0.5), "F__m3": (99.8, 3.0), "F__m2": (100.0, 9.0),
            "H": (99.0, 0.3), "C": (5.0, 0.0)}
    spec = {k: v for k, v in SPEC.items()}
    spec["__writer__"] = WRITER
    (tmp / "spec.json").write_text(json.dumps(spec))
    (tmp / "fake_autocycler.py").write_text(FAKE)
    (tmp / "autocycler.sh").write_text('#!/bin/sh\nexec "%s" "%s" "$@"\n' % (sys.executable, tmp / "fake_autocycler.py"))
    os.chmod(str(tmp / "autocycler.sh"), 0o755)
    os.environ["FAKE_SPEC"] = str(tmp / "spec.json")
    (tmp / "consensus").mkdir()
    rows = ["sample\tgenome_length\texplicit_min"]
    for S, sp in SPEC.items():
        ac = tmp / "autocycler" / S
        (ac / "clustering").mkdir(parents=True)
        (ac / "input_assemblies.gfa").write_text("H\n")
        (ac / "input_assemblies.yaml").write_text("input_assemblies_count: 24\n")
        (ac / "clustering" / "clustering.tsv").write_text(
            "node_name\tlength\tcluster\tscore\tfile_name\n" + "".join("x%d\t1\t1\t1\tasm%02d.fasta\n" % (i, i) for i in range(24)))
        (ac / "clustering" / "pipeline_min_assemblies.txt").write_text("automatic\n")
        write_consensus(ac, sp["default"])
        rows.append("%s\t%d\t%s" % (S, G, "3" if S == "C" else ""))
    (tmp / "samples.tsv").write_text("\n".join(rows) + "\n")
    (tmp / "consensus" / "E.fasta").write_text(">1\nACGT\n")   # E was collected already
    before = {S: sha_tree(tmp / "autocycler" / S) for S in SPEC}

    rc1, ev1 = run_phase("phase1", tmp)
    n1 = fake_checkm2(tmp / "min_search" / "checkm2_consensus" / "input", tmp / "min_search" / "checkm2_consensus" / "output", QUAL)
    rc2, ev2 = run_phase("phase2", tmp)
    n2 = fake_checkm2(tmp / "min_search" / "checkm2_candidates" / "input", tmp / "min_search" / "checkm2_candidates" / "output", QUAL)
    rc3, ev3 = run_phase("phase3", tmp)
    check("phases exit 0", (rc1, rc2, rc3) == (0, 0, 0), (rc1, rc2, rc3))
    check("CheckM2 asked for the 6 consensus genomes without an explicit minimum", n1 == 6, n1)
    plan = {p["sample"]: p for p in ms.read_tsv(tmp / "min_search" / "plan.tsv")}
    check("searched: A, D, E by size; F by completeness; not B, C, H", sorted(plan) == ["A", "D", "E", "F"]
          and plan["F"]["reasons"].startswith("CheckM2") and plan["A"]["reasons"].startswith("size"), plan)
    check("candidates 5..2 for each searched sample (automatic minimum 6 from 24 assemblies)",
          all(p["minima"] == "5,4,3,2" for p in plan.values()), [p["minima"] for p in plan.values()])
    # 16 candidates: D m3 cannot be clustered, and F m5 is identical to F's consensus, whose value is known
    check("CheckM2 asked for the 14 built candidates with a new consensus", n2 == 14, n2)
    dA = ms.read_decision(tmp / "min_search" / "A")
    check("A: m3 installed (resolved, within tolerance of m4)", dA.get("decision") == "installed" and dA.get("min_assemblies") == "3", dA)
    acA = tmp / "autocycler" / "A"
    check("A: autocycler/A holds the m3 consensus, stamp 3, chosen 3",
          ms.fasta_lengths(acA / "consensus_assembly.fasta") == [("1 length=100000", 100000), ("2 length=100000", 100000)]
          and (acA / "clustering" / "pipeline_min_assemblies.txt").read_text() == "3\n"
          and (tmp / "min_search" / "A" / "chosen_min_assemblies.txt").read_text() == "3\n")
    dfl = tmp / "min_search" / "A" / "default"
    check("A: Autocycler's own clustering and consensus kept in min_search/A/default",
          (dfl / "clustering" / "clustering.tsv").exists() and ms.fasta_lengths(dfl / "consensus_assembly.fasta")[0][1] == 10000
          and (dfl / "clustering" / "pipeline_min_assemblies.txt").read_text() == "automatic\n")
    check("A: clustering of the other candidates removed, their consensus kept",
          not (tmp / "min_search" / "A" / "m4" / "clustering").exists() and (tmp / "min_search" / "A" / "m4" / "consensus_assembly.fasta").exists())
    dD = ms.read_decision(tmp / "min_search" / "D")
    candD = {c["min_assemblies"]: c for c in ms.read_tsv(tmp / "min_search" / "D" / "candidates.tsv")}
    check("D: kept (m4 contamination 4, m2 12, m5 30 % complete, m3 no consensus)", dD.get("decision") == "keep"
          and candD["3"]["reason"] == "no CheckM2 value" and candD["4"]["reason"].startswith("contamination"), (dD, candD))
    check("D: autocycler/D unchanged", sha_tree(tmp / "autocycler" / "D") == before["D"])
    dE = ms.read_decision(tmp / "min_search" / "E")
    check("E: m5 chosen (resolved, same score, highest minimum) but not installed (consensus/E.fasta exists)",
          dE.get("decision") == "not installed" and dE.get("min_assemblies") == "5" and sha_tree(tmp / "autocycler" / "E") == before["E"], dE)
    dF = ms.read_decision(tmp / "min_search" / "F")
    check("F: m4 installed (m3 contamination 3 %)", dF.get("decision") == "installed" and dF.get("min_assemblies") == "4", dF)
    check("B, C, H unchanged", all(sha_tree(tmp / "autocycler" / S) == before[S] for S in "BCH"))
    warn = [m for lv, m in ev3 if lv == "WARN"]
    check("WARN: D kept, E not installed, H too large and in 150 unitigs",
          any(m.startswith("D: no lower --min_assemblies") for m in warn) and any(m.startswith("E: --min_assemblies 5") for m in warn)
          and any(m.startswith("H: consensus is 260000 bp") for m in warn) and any(m.startswith("H: consensus has 150 unitigs") for m in warn)
          and not any(m.startswith(("A:", "B:", "F:")) for m in warn), warn)
    check("SKIP for the explicit minimum of C", ("SKIP", "C (autocycler_min_assemblies sets 3; no search)") in ev2, ev2)
    summ = {r["sample"]: r for r in ms.read_tsv(tmp / "min_search" / "summary.tsv")}
    check("summary.tsv: A and F installed with their candidates' CheckM2 values",
          summ["A"]["installed"] == "yes" and summ["A"]["completeness"] == "98.9" and summ["F"]["chosen_min_assemblies"] == "4"
          and summ["B"]["searched"] == "no" and summ["H"]["warnings"] == "size,unitigs", summ)

    # a rerun changes nothing and searches nobody again, except E (not installed before)
    after1 = {S: sha_tree(tmp / "autocycler" / S) for S in SPEC}
    shutil.rmtree(str(tmp / "min_search" / "checkm2_consensus" / "output"))
    r1, e1 = run_phase("phase1", tmp)
    k1 = fake_checkm2(tmp / "min_search" / "checkm2_consensus" / "input", tmp / "min_search" / "checkm2_consensus" / "output", QUAL)
    r2, e2 = run_phase("phase2", tmp)
    k2 = fake_checkm2(tmp / "min_search" / "checkm2_candidates" / "input", tmp / "min_search" / "checkm2_candidates" / "output", QUAL)
    r3, e3 = run_phase("phase3", tmp)
    check("rerun: no new CheckM2 for consensus genomes (values kept by sha256)", k1 == 0, k1)
    check("rerun: SKIP for A, D, F; E searched again (still collected, still not installed)",
          all(any(lv == "SKIP" and m.startswith(S + " (searched before") for lv, m in e2) for S in "ADF")
          and [p["sample"] for p in ms.read_tsv(tmp / "min_search" / "plan.tsv")] == ["E"], e2)
    check("rerun: autocycler folders unchanged", {S: sha_tree(tmp / "autocycler" / S) for S in SPEC} == after1)
    # E's consensus moved aside (README procedure): the next run installs m5
    (tmp / "consensus" / "E.fasta").unlink()
    for ph in ("phase1", "phase2"):
        run_phase(ph, tmp)
    fake_checkm2(tmp / "min_search" / "checkm2_candidates" / "input", tmp / "min_search" / "checkm2_candidates" / "output", QUAL)
    run_phase("phase3", tmp)
    check("E installed once consensus/E.fasta is moved aside", ms.read_decision(tmp / "min_search" / "E").get("decision") == "installed")

    # rollback: a candidate without consensus_assembly.gfa cannot be installed, and nothing moves
    rb = tmp / "rb"
    (rb / "ac" / "clustering").mkdir(parents=True)
    write_consensus(rb / "ac", {"bases": 1000, "contigs": 1})
    (rb / "s" / "m3" / "clustering").mkdir(parents=True)
    write_consensus(rb / "s" / "m3", {"bases": 2000, "contigs": 1})
    (rb / "s" / "m3" / "consensus_assembly.gfa").unlink()
    t_ac, t_c = sha_tree(rb / "ac"), sha_tree(rb / "s" / "m3")
    try:
        ms.install(rb / "ac", rb / "s", 3)
        raised = False
    except RuntimeError:
        raised = True
    check("install refuses an incomplete candidate and moves nothing", raised and sha_tree(rb / "ac") == t_ac
          and sha_tree(rb / "s" / "m3") == t_c and not (rb / "s" / "default").exists())
    # rollback after a failure half-way (the stamp cannot be written: clustering is a file in the candidate)
    rb2 = tmp / "rb2"
    (rb2 / "ac" / "clustering").mkdir(parents=True)
    write_consensus(rb2 / "ac", {"bases": 1000, "contigs": 1})
    (rb2 / "s" / "m3").mkdir(parents=True)
    write_consensus(rb2 / "s" / "m3", {"bases": 2000, "contigs": 1})
    (rb2 / "s" / "m3" / "clustering").write_text("not a folder\n")
    t_ac2, t_c2 = sha_tree(rb2 / "ac"), sha_tree(rb2 / "s" / "m3")
    try:
        ms.install(rb2 / "ac", rb2 / "s", 3)
        raised2 = False
    except Exception:
        raised2 = True
    check("install rolls back a failure half-way", raised2 and sha_tree(rb2 / "ac") == t_ac2 and sha_tree(rb2 / "s" / "m3") == t_c2
          and not (rb2 / "s" / "default").exists() and not (rb2 / "s" / "chosen_min_assemblies.txt").exists())

    # ------------------------------------------------------------------------ 3. shared sequence (minimap2)
    mm = sys.argv[1] if len(sys.argv) > 1 else shutil.which("minimap2")
    if mm:
        rnd = random.Random(1)
        c1 = "".join(rnd.choice("ACGT") for _ in range(100000))
        c2 = "".join(rnd.choice("ACGT") for _ in range(50000))
        pos = tmp / "pos.fasta"
        pos.write_text(">1\n%s\n>2\n%s%s\n" % (c1, c2, c1[10000:35000]))
        neg = tmp / "neg.fasta"
        neg.write_text(">1\n%s\n>2\n%s\n" % (c1, c2))
        sp, sn = ms.shared_sequence(pos, mm, 2), ms.shared_sequence(neg, mm, 2)
        check("shared sequence: 25 kb shared by two contigs is found (pair 1+2)", sp and sp["shared_pairs"] == 1
              and 24000 <= sp["shared_bp"] <= 26000 and sp["largest_shared"].startswith("1+2:"), sp)
        check("shared sequence: none in the negative control", sn and sn["shared_pairs"] == 0 and sn["shared_bp"] == 0, sn)
    else:
        print("minimap2 not found: shared-sequence checks skipped")
        check("minimap2 available for the shared-sequence checks", False)
finally:
    shutil.rmtree(str(tmp), ignore_errors=True)

bad = [n for n, ok in CHECKS if not ok]
print(("PASS %d checks" % len(CHECKS)) if not bad else ("FAILED %d of %d checks" % (len(bad), len(CHECKS))))
sys.exit(1 if bad else 0)
