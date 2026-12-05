"""Local tests of the cutoff tier and of the fallback's choice in min_search.py (s11b_consensus_check), without
Autocycler, Flye or CheckM2.
usage: python3 test_cutoff_tier.py [minimap2]     (prints 'PASS <n> checks' when every check holds)

A made-up run of samples (genome_length 200 kb, 24 input assemblies, so Autocycler's minimum is 6) goes through the
phases in the order of the generated s11b script with --cutoffs 0.1,0.3 and the Flye fallback; stand-ins for
autocycler (each call recorded with its --cutoff), flye and CheckM2's quality_report.tsv. None of the samples has an
acceptable minimum at the default cutoff except E; each candidate at another cutoff not named below is a 3-contig 20 kb
consensus (under half the genome: not assessed by CheckM2).
  T  a candidate at cutoff 0.1 (m3, fully resolved, 99.6/0.2) and an acceptable Flye assembly (99.5/0.3): the
     candidate is installed (contiguity on a tie; recorded cutoff and minimum)
  W  the best candidate at another cutoff 93.9/0.4, Flye 99.96/1.22 (acceptable only by the Flye limit of 2): Flye
  X  the methanogen alone at cutoff 0.1 (m3, 75 contigs, 99.96/0.71); Flye assembles both organisms (100/30.58): X's
     candidate (as G0393_i1)
  N  nothing acceptable at the other cutoffs, Flye 98/4: kept, verdict final
  P  as T, but consensus/P.fasta was collected: not installed, its candidate kept; installed on the run after
     consensus/P.fasta is moved aside, without building or assembling again (also not its cutoff 0.3 m6 build, whose
     clustering had no passing cluster)
  K  kept by an earlier version (34de4bb: decision keep without the fallback's keys): not searched again, gets the
     fallback (its cutoff 0.3 m2 candidate, 99.2/0.1)
  Q  a tie: the candidate at cutoff 0.3 (m4) and the Flye assembly both 99.5/0.3 in 2 contigs, neither fully resolved:
     Autocycler's candidate
  E  a minimum at the default cutoff is acceptable: installed by phase3, no fallback
Then: a rerun that builds and assembles nothing; the Flye limit set to 1 (W gets its candidate instead); a Flye that
cannot be started (T: the candidate is installed and the verdict is final; N: kept, tried again on the next run); the
tier alone (no Flye); install() of a candidate of another cutoff and its rollback.
"""
import hashlib
import io
import json
import os
import shutil
import sys
import tempfile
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


FAKE_AUTOCYCLER = r"""
import json, os, sys, random
from pathlib import Path
spec = json.load(open(os.environ["FAKE_SPEC"]))
cmd, args = sys.argv[1], sys.argv[2:]
def opt(*names):
    for n in names:
        if n in args:
            return args[args.index(n) + 1]
def entry(d):
    s = spec["autocycler"].get(d.parent.name, {})
    key = d.name if d.name.startswith("c") else d.name[1:]
    return s.get(key, {"bases": 20000, "contigs": 3})
if cmd == "cluster":
    d = Path(opt("--autocycler_dir", "-a"))
    with open(os.environ["FAKE_AC_CALLS"], "a") as fh:
        fh.write("%s\t%s\t%s\t%s\n" % (d.parent.name, d.name, opt("--min_assemblies"), opt("--cutoff") or ""))
    if not (d / "input_assemblies.gfa").exists():
        sys.exit(1)
    if entry(d).get("nopass"):   # clustered, but no cluster passes: nothing to trim, resolve or combine
        (d / "clustering" / "qc_pass").mkdir(parents=True)
        (d / "clustering" / "clustering.yaml").write_text("pass_cluster_count: 0\n")
        sys.exit(0)
    c = d / "clustering" / "qc_pass" / "cluster_001"; c.mkdir(parents=True)
    (d / "clustering" / "clustering.yaml").write_text("pass_cluster_count: 1\n")
elif cmd == "trim":
    (Path(opt("-c")) / "2_trimmed.gfa").write_text("H\n")
elif cmd == "resolve":
    (Path(opt("-c")) / "5_final.gfa").write_text("H\n")
elif cmd == "combine":
    d = Path(opt("-a")); s = entry(d)
    rnd = random.Random(s["bases"] * 7 + s["contigs"] + len(d.name))
    n = s["contigs"]; sizes = [s["bases"] // n] * n; sizes[0] += s["bases"] - sum(sizes)
    with open(d / "consensus_assembly.fasta", "w") as fh:
        for i, z in enumerate(sizes):
            fh.write(">%d length=%d%s\n%s\n" % (i + 1, z, " circular=true" if s.get("resolved") else "",
                                                "".join(rnd.choice("ACGT") for _ in range(z))))
    (d / "consensus_assembly.gfa").write_text("H\n")
    (d / "consensus_assembly.yaml").write_text("consensus_assembly_bases: %d\nconsensus_assembly_unitigs: %d\n"
                                               "consensus_assembly_fully_resolved: %s\n" % (
                                                   s["bases"], n, "true" if s.get("resolved") else "false"))
"""

FAKE_FLYE = r"""
import json, os, sys, random
from pathlib import Path
spec = json.load(open(os.environ["FAKE_SPEC"]))
args = sys.argv[1:]
def opt(n):
    return args[args.index(n) + 1] if n in args else None
reads, out = Path(opt("--nano-hq")), Path(opt("--out-dir"))
S = reads.stem
with open(os.environ["FAKE_FLYE_CALLS"], "a") as fh:
    fh.write("%s\t%s\n" % (S, " ".join(args)))
out.mkdir(parents=True, exist_ok=True)
what = spec["flye"][S]
rnd = random.Random(sum(c[0] for c in what))
info = ["#seq_name\tlength\tcov.\tcirc.\trepeat\tmult.\talt_group\tgraph_path"]
with open(out / "assembly.fasta", "w") as fh:
    for i, (z, circ) in enumerate(what):
        name = "contig_%d" % (i + 1)
        fh.write(">%s\n%s\n" % (name, "".join(rnd.choice("ACGT") for _ in range(z))))
        info.append("%s\t%d\t%d\t%s\tN\t1\t*\t%d" % (name, z, 40 + i, "Y" if circ else "N", i + 1))
(out / "assembly_info.txt").write_text("\n".join(info) + "\n")
(out / "assembly_graph.gfa").write_text("H\tVN:Z:1.0\n")
(out / "flye.log").write_text("[x] root: INFO: Final assembly: %s\n" % (out / "assembly.fasta"))
"""

G = 200000
SAMPLES = "TWXNPKQE"
NOK = {"5": {"bases": 60000, "contigs": 2}, "4": {"bases": 150000, "contigs": 6}, "3": {"bases": 240000, "contigs": 9},
       "2": {"bases": 300000, "contigs": 12}}          # default-cutoff candidates of a sample without an acceptable one
AUTO = {S: dict(NOK) for S in SAMPLES}
AUTO["T"]["c0.1_m3"] = {"bases": 199000, "contigs": 1, "resolved": True}
AUTO["P"]["c0.1_m3"] = {"bases": 199000, "contigs": 1, "resolved": True}
AUTO["P"]["c0.3_m6"] = {"nopass": True}
AUTO["W"]["c0.3_m3"] = {"bases": 180000, "contigs": 62}
AUTO["X"]["c0.1_m3"] = {"bases": 214000, "contigs": 75}
AUTO["N"]["c0.3_m4"] = {"bases": 190000, "contigs": 20}
AUTO["K"]["c0.3_m2"] = {"bases": 198000, "contigs": 2}
AUTO["Q"]["c0.3_m4"] = {"bases": 199000, "contigs": 2}
AUTO["E"] = {"5": {"bases": 100000, "contigs": 3}, "4": {"bases": 190000, "contigs": 5}, "3": {"bases": 200000, "contigs": 1},
             "2": {"bases": 250000, "contigs": 9}}
FLYE = {"T": [[3000, False], [196000, True]], "W": [[100000, False], [104000, False]], "X": [[214000, False], [146000, False]],
        "N": [[197000, True]], "P": [[199500, True]], "K": [[197000, True]], "Q": [[150000, True], [49000, False]],
        "E": [[1, False]]}
QUAL = {S: (7.0, 0.0) for S in SAMPLES}
for S in SAMPLES:
    if S != "E":
        QUAL.update({"%s__m5" % S: (30.0, 0.0), "%s__m4" % S: (70.0, 0.0), "%s__m3" % S: (99.0, 3.5),
                     "%s__m2" % S: (100.0, 9.0)})
QUAL.update({"E__m5": (50.0, 0.0), "E__m4": (95.0, 0.4), "E__m3": (99.6, 0.2), "E__m2": (100.0, 6.0)})
QUAL.update({"T__c0.1_m3": (99.6, 0.2), "T__flye": (99.5, 0.3), "P__c0.1_m3": (99.6, 0.2), "P__flye": (99.5, 0.3),
             "W__c0.3_m3": (93.9, 0.4), "W__flye": (99.96, 1.22), "X__c0.1_m3": (99.96, 0.71), "X__flye": (100.0, 30.58),
             "N__c0.3_m4": (85.0, 0.3), "N__flye": (98.0, 4.0), "K__c0.3_m2": (99.2, 0.1), "K__flye": (99.0, 0.2),
             "Q__c0.3_m4": (99.5, 0.3), "Q__flye": (99.5, 0.3)})


def sha_tree(d):
    h = hashlib.sha256()
    for p in sorted(Path(d).rglob("*")):
        if p.is_file():
            h.update(str(p.relative_to(d)).encode() + p.read_bytes())
    return h.hexdigest()


def fake_checkm2(inp, out, assessed):
    out = Path(out)
    if out.exists():
        shutil.rmtree(str(out))
    files = sorted(Path(inp).glob("*.fasta")) if Path(inp).exists() else []
    if not files:
        return 0
    out.mkdir(parents=True)
    assessed.extend(f.stem for f in files)
    rows = ["Name\tCompleteness\tContamination"] + ["%s\t%s\t%s" % ((f.stem,) + QUAL.get(f.stem, (10.0, 0.0)))
                                                    for f in files]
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


def stage(root, cutoffs="0.1,0.3", flye=True, flye_bin=None, flye_limit=None, assessed=None):
    """The phases in the order of the generated s11b script (fake CheckM2 between them)."""
    fl = ["--search", "--cutoffs", cutoffs] + (["--flye-fallback"] if flye else []) + (
        ["--flye-max-contamination", str(flye_limit)] if flye_limit is not None else [])
    assessed = assessed if assessed is not None else []
    ev, rcs = [], []
    for ph, ck in (("phase1", "checkm2_consensus"), ("phase2", "checkm2_candidates")):
        rc, e = phase(ph, root, fl)
        ev += e
        fake_checkm2(root / "min_search" / ck / "input", root / "min_search" / ck / "output", assessed)
    rc3, e = phase("phase3", root, fl)
    ev += e
    rcs.append(rc3)
    if rc3 == 0 and (root / "min_search" / "fallback_plan.tsv").exists():
        if cutoffs:
            rc, e = phase("tier", root, fl)
            ev += e
            rcs.append(rc)
            fake_checkm2(root / "min_search" / "checkm2_tier" / "input", root / "min_search" / "checkm2_tier" / "output",
                         assessed)
        if flye:
            rc, e = phase("flye", root, fl, flye_bin)
            ev += e
            rcs.append(rc)
            fake_checkm2(root / "min_search" / "checkm2_flye" / "input", root / "min_search" / "checkm2_flye" / "output",
                         assessed)
        rc, e = phase("phase4", root, fl)
        ev += e
        rcs.append(rc)
    return rcs, ev


def calls(root, what):
    f = root / ("%s_calls.tsv" % what)
    return [l.split("\t") for l in f.read_text().splitlines()] if f.exists() else []


def make_run(root):
    root.mkdir(parents=True)
    (root / "spec.json").write_text(json.dumps({"autocycler": AUTO, "flye": FLYE}))
    (root / "fake_autocycler.py").write_text(FAKE_AUTOCYCLER)
    (root / "fake_flye.py").write_text(FAKE_FLYE)
    for n, f in (("autocycler.sh", "fake_autocycler.py"), ("flye.sh", "fake_flye.py")):
        (root / n).write_text('#!/bin/sh\nexec "%s" "%s" "$@"\n' % (sys.executable, root / f))
        os.chmod(str(root / n), 0o755)
    (root / "consensus").mkdir()
    (root / "fastq_filtered").mkdir()
    rows = ["sample\tgenome_length\texplicit_min"]
    import random
    for S in SAMPLES:
        ac = root / "autocycler" / S
        (ac / "clustering").mkdir(parents=True)
        (ac / "input_assemblies.gfa").write_text("H\n")
        (ac / "input_assemblies.yaml").write_text("input_assemblies_count: 24\n")
        (ac / "clustering" / "clustering.tsv").write_text(
            "node_name\tlength\tcluster\tscore\tfile_name\n" + "".join("x%d\t1\t1\t1\tasm%02d.fasta\n" % (i, i) for i in range(24)))
        (ac / "clustering" / "pipeline_min_assemblies.txt").write_text("automatic\n")
        rnd = random.Random(15000 + ord(S))
        (ac / "consensus_assembly.fasta").write_text(">1 length=15000 circular=true topology=circular\n%s\n" % (
            "".join(rnd.choice("ACGT") for _ in range(15000))))
        (ac / "consensus_assembly.gfa").write_text("H\n")
        (ac / "consensus_assembly.yaml").write_text("consensus_assembly_bases: 15000\nconsensus_assembly_unitigs: 1\n"
                                                    "consensus_assembly_fully_resolved: true\n")
        (root / "fastq_filtered" / ("%s.fastq" % S)).write_text("@r1\nACGT\n+\nIIII\n")
        rows.append("%s\t%d\t" % (S, G))
    (root / "samples.tsv").write_text("\n".join(rows) + "\n")
    (root / "min_search" / "K").mkdir(parents=True)   # K: searched and kept by 34de4bb
    (root / "min_search" / "K" / "decision.tsv").write_text("decision\tkeep\nreason\tno acceptable candidate\n"
                                                            "default\t15000 bp, CheckM2 7.00/0.00\n")
    ms.write_tsv(root / "min_search" / "checkm2_values.tsv",
                 [{"sha256": ms.sha256_of(root / "autocycler" / "K" / "consensus_assembly.fasta"), "name": "K",
                   "completeness": 7.0, "contamination": 0.0}], ms.VALUE_COLS)
    (root / "consensus" / "P.fasta").write_text(">1\nACGT\n")   # P was collected already
    os.environ["FAKE_SPEC"] = str(root / "spec.json")
    os.environ["FAKE_FLYE_CALLS"] = str(root / "flye_calls.tsv")
    os.environ["FAKE_AC_CALLS"] = str(root / "ac_calls.tsv")


tmp = Path(tempfile.mkdtemp(prefix="cutoff_tier_test_"))
try:
    R = tmp / "run"
    make_run(R)
    before = {S: sha_tree(R / "autocycler" / S) for S in SAMPLES}
    assessed = []
    rcs, ev = stage(R, assessed=assessed)
    M = R / "min_search"
    dec = {S: ms.read_decision(M / S) for S in SAMPLES}
    ac_calls = calls(R, "ac")
    check("phases exit 0 (phase3, tier, flye, phase4)", rcs == [0, 0, 0, 0], rcs)
    fplan = [p["sample"] for p in ms.read_tsv(M / "fallback_plan.tsv")]
    check("fallback plan: T W X N P K Q (no acceptable minimum; K kept by an earlier version), not E",
          fplan == list("TWXNPKQ"), fplan)
    tier_calls = [c for c in ac_calls if c[1].startswith("c")]
    check("tier: every sample of the plan built at --cutoff 0.1 and 0.3 with minima 6 to 2 (70 builds), with --cutoff",
          sorted((c[0], c[1]) for c in tier_calls) == sorted((S, "c%s_m%d" % (cu, m)) for S in "TWXNPKQ"
                                                             for cu in ("0.1", "0.3") for m in range(6, 1, -1))
          and all(c[3] == c[1][1:].split("_")[0] for c in tier_calls), len(tier_calls))
    check("default-cutoff candidates built without --cutoff", all(c[3] == "" for c in ac_calls if c[1].startswith("m")))
    check("tier: the copies of the assembly graph removed once built",
          not any((M / S / ms.cand_name(c, m) / "input_assemblies.gfa").exists() for S in "TWXNPKQ"
                  for c in (0.1, 0.3) for m in range(6, 1, -1)))
    small = [n for n in assessed if "__c" in n and n.split("__")[1] not in ("c0.1_m3", "c0.3_m3", "c0.3_m4", "c0.3_m2")]
    check("tier: candidates under half the genome are not given to CheckM2", small == [], small)
    acT = R / "autocycler" / "T"
    check("T: the candidate at cutoff 0.1 (m3) installed; cutoff and minimum recorded",
          dec["T"].get("decision") == "installed" and dec["T"].get("method") == "autocycler"
          and dec["T"].get("cutoff") == "0.1" and dec["T"].get("min_assemblies") == "3"
          and (acT / "clustering" / "pipeline_min_assemblies.txt").read_text() == "3\n"
          and (acT / "clustering" / "pipeline_cutoff.txt").read_text() == "0.1\n"
          and (M / "T" / "chosen_cutoff.txt").read_text() == "0.1\n"
          and ms.yaml_values(acT / "consensus_assembly.yaml").get("consensus_assembly_bases") in (199000, "199000"),
          dec["T"])
    check("T: Flye acceptable but not chosen; Autocycler's result in min_search/T/default",
          dec["T"].get("flye_result", "").startswith("acceptable, not chosen")
          and (M / "T" / "default" / "consensus_assembly.fasta").exists() and (M / "T" / "default" / "clustering").exists(),
          dec["T"])
    fc = {(r["method"], r["cutoff"], r["min_assemblies"]): r for r in ms.read_tsv(M / "T" / "fallback_candidates.tsv")}
    check("T: fallback_candidates.tsv holds 10 candidates and Flye, the chosen one marked",
          len(fc) == 11 and fc[("autocycler", "0.1", "3")]["chosen"] == "True"
          and fc[("flye", "", "")]["acceptable"] == "True" and fc[("flye", "", "")]["chosen"] == "False", list(fc)[:3])
    check("W: Flye (99.96/1.22) chosen over the candidate at cutoff 0.3 (93.9/0.4) and installed",
          dec["W"].get("decision") == "installed" and dec["W"].get("method") == "flye"
          and dec["W"].get("tier_result", "").startswith("acceptable, not chosen: --cutoff 0.3 --min_assemblies 3")
          and "consensus_assembly_method: flye" in (R / "autocycler" / "W" / "consensus_assembly.yaml").read_text(), dec["W"])
    check("X: the methanogen alone at cutoff 0.1 (75 contigs) installed; the mixed Flye assembly not acceptable",
          dec["X"].get("decision") == "installed" and dec["X"].get("cutoff") == "0.1"
          and dec["X"].get("flye_result", "").startswith("not acceptable: contamination 30.58 > 2"), dec["X"])
    check("N: nothing acceptable; kept, autocycler/N unchanged, verdict final (fallback done)",
          dec["N"].get("decision") == "keep" and dec["N"].get("fallback") == "done"
          and dec["N"].get("tier_result", "").startswith("no acceptable candidate at --cutoff 0.1 0.3")
          and dec["N"].get("flye_result", "").startswith("not acceptable: contamination 4.00 > 2")
          and sha_tree(R / "autocycler" / "N") == before["N"] and not ms.wants_fallback(M / "N"), dec["N"])
    check("N: candidates' clustering removed after the decision",
          not any((M / "N" / ms.cand_name(c, m) / "clustering").exists() for c in (0.1, 0.3) for m in range(6, 1, -1)))
    check("P: chosen candidate not installed (consensus/P.fasta collected); its folder kept whole, the others' clustering gone",
          dec["P"].get("decision") == "not installed" and dec["P"].get("cutoff") == "0.1" and dec["P"].get("fallback") == "done"
          and sha_tree(R / "autocycler" / "P") == before["P"] and (M / "P" / "c0.1_m3" / "clustering").exists()
          and not (M / "P" / "c0.3_m3" / "clustering").exists(), dec["P"])
    check("K: kept by an earlier version: not searched again, gets the fallback; its cutoff 0.3 m2 candidate installed",
          ("SKIP", "K (searched before: keep)") in ev and dec["K"].get("decision") == "installed"
          and dec["K"].get("cutoff") == "0.3" and dec["K"].get("min_assemblies") == "2", dec["K"])
    check("Q: a tie between the candidate at cutoff 0.3 and Flye: Autocycler's candidate installed",
          dec["Q"].get("decision") == "installed" and dec["Q"].get("cutoff") == "0.3" and dec["Q"].get("min_assemblies") == "4"
          and dec["Q"].get("flye_result", "").startswith("acceptable, not chosen"), dec["Q"])
    check("E: --min_assemblies 3 at the default cutoff installed by phase3, no fallback",
          dec["E"].get("decision") == "installed" and dec["E"].get("min_assemblies") == "3" and "cutoff" not in dec["E"]
          and not (M / "E" / "flye").exists() and not any(c[0] == "E" and c[1].startswith("c") for c in ac_calls), dec["E"])
    summ = {r["sample"]: r for r in ms.read_tsv(M / "summary.tsv")}
    check("summary.tsv: chosen_cutoff for T X K, method flye for W, tier_result for N",
          summ["T"]["chosen_cutoff"] == "0.1" and summ["X"]["chosen_cutoff"] == "0.1" and summ["K"]["chosen_cutoff"] == "0.3"
          and summ["W"]["method"] == "flye" and summ["W"]["chosen_cutoff"] == "" and summ["E"]["chosen_cutoff"] == ""
          and summ["N"]["tier_result"].startswith("no acceptable candidate") and summ["T"]["installed"] == "yes", summ)
    last = [m for lv, m in ev if lv == "OK" and m.startswith("consensus checks: 8 samples")]
    check("final event names the replaced consensus genomes with their cutoff",
          last and "6 consensus genomes replaced (E: 3, K: 2 at --cutoff 0.3, Q: 4 at --cutoff 0.3, T: 3 at --cutoff 0.1, "
                   "W: Flye, X: 3 at --cutoff 0.1)" in last[-1], last)
    warn = [m for lv, m in ev if lv == "WARN"]
    check("P: the build without a passing cluster recorded as no consensus; per-sample event counts built candidates",
          any(lv == "OK" and m.startswith("P: 10 candidates at --cutoff 0.1 0.3 (--min_assemblies 6 to 2): 10 built in ")
              and m.endswith("; no consensus for c0.3_m6") for lv, m in ev), [m for lv, m in ev if m.startswith("P:")])
    check("WARN for N (nothing acceptable) and P (not installed); none for T W X K Q E",
          any(m.startswith("N: no candidate at --cutoff 0.1 0.3 is acceptable") and "the Flye assembly" in m for m in warn)
          and any(m.startswith("P: the consensus at --cutoff 0.1 --min_assemblies 3") and "already collected" in m for m in warn)
          and not any(m.startswith(("T:", "W:", "X:", "K:", "Q:", "E:")) for m in warn), warn)

    # a rerun: nothing built or assembled; P still not installed
    after1 = {S: sha_tree(R / "autocycler" / S) for S in SAMPLES}
    n_ac, n_fl = len(calls(R, "ac")), len(calls(R, "flye"))
    rcs2, ev2 = stage(R)
    check("rerun: no autocycler or Flye call; P planned again, its candidates used again",
          len(calls(R, "ac")) == n_ac and len(calls(R, "flye")) == n_fl
          and [p["sample"] for p in ms.read_tsv(M / "fallback_plan.tsv")] == ["P"]
          and any(lv == "OK" and "building 0 candidates" in m and "10 built by an earlier run" in m for lv, m in ev2), ev2)
    check("rerun: autocycler folders unchanged, P still not installed",
          {S: sha_tree(R / "autocycler" / S) for S in SAMPLES} == after1
          and ms.read_decision(M / "P").get("decision") == "not installed")
    (R / "consensus" / "P.fasta").unlink()   # moved aside (README procedure)
    stage(R)
    acP = R / "autocycler" / "P"
    check("P installed once consensus/P.fasta is moved aside, without building or assembling again",
          ms.read_decision(M / "P").get("decision") == "installed" and len(calls(R, "ac")) == n_ac
          and len(calls(R, "flye")) == n_fl and (acP / "clustering" / "pipeline_cutoff.txt").read_text() == "0.1\n")
    rcs3, ev3 = stage(R)
    check("third run: no plan, nothing changes", not (M / "fallback_plan.tsv").exists()
          and all(sha_tree(R / "autocycler" / S) == after1[S] for S in SAMPLES if S != "P"))

    # the Flye limit set to 1: W's Flye assembly (1.22 %) is not acceptable, its candidate at cutoff 0.3 is installed
    R2 = tmp / "limit1"
    make_run(R2)
    stage(R2, flye_limit=1)
    dW = ms.read_decision(R2 / "min_search" / "W")
    check("Flye limit 1: W gets its candidate at cutoff 0.3 (93.9/0.4)", dW.get("decision") == "installed"
          and dW.get("cutoff") == "0.3" and dW.get("flye_result", "").startswith("not acceptable: contamination 1.22 > 1"), dW)

    # Flye cannot be started: T's candidate is installed (final); N is kept and tried again on the next run
    R3 = tmp / "noflye"
    make_run(R3)
    stage(R3, flye_bin=R3 / "no_such_flye")
    dT, dN = ms.read_decision(R3 / "min_search" / "T"), ms.read_decision(R3 / "min_search" / "N")
    check("flye missing: T's candidate installed, Flye's error recorded, verdict final",
          dT.get("decision") == "installed" and dT.get("cutoff") == "0.1" and "flye_error" in dT
          and not ms.wants_fallback(R3 / "min_search" / "T"), dT)
    check("flye missing: N kept without a verdict (tried again)", dN.get("decision") == "keep" and "fallback" not in dN
          and "flye_error" in dN and ms.wants_fallback(R3 / "min_search" / "N"), dN)
    n_ac3 = len(calls(R3, "ac"))
    stage(R3)
    dN2 = ms.read_decision(R3 / "min_search" / "N")
    check("flye there on the next run: N assembled, still not acceptable, verdict final; no candidate rebuilt",
          dN2.get("fallback") == "done" and dN2.get("flye_result", "").startswith("not acceptable")
          and len(calls(R3, "ac")) == n_ac3, dN2)

    # the tier alone (min_search_flye_fallback false)
    R4 = tmp / "tieronly"
    make_run(R4)
    stage(R4, flye=False)
    d4 = {S: ms.read_decision(R4 / "min_search" / S) for S in SAMPLES}
    check("tier alone: no Flye call; T X K Q installed from other cutoffs, W from cutoff 0.3, N kept",
          not calls(R4, "flye") and all(d4[S].get("decision") == "installed" and d4[S].get("cutoff") for S in "TXKQW")
          and d4["N"].get("decision") == "keep" and d4["N"].get("fallback") == "done" and "flye_result" not in d4["N"], d4)

    # no cutoffs and no Flye: phase3 makes the checks, as before the fallback
    R5 = tmp / "none"
    make_run(R5)
    rc5, ev5 = stage(R5, cutoffs="", flye=False)
    check("no fallback: no plan, no tier or Flye call, the samples kept",
          rc5 == [0] and not (R5 / "min_search" / "fallback_plan.tsv").exists() and not calls(R5, "flye")
          and not any(c[1].startswith("c") for c in calls(R5, "ac"))
          and ms.read_decision(R5 / "min_search" / "T").get("decision") == "keep", rc5)

    # install() of a candidate of another cutoff: records the cutoff; a failure half-way is rolled back
    rb = tmp / "rb"
    (rb / "ac" / "clustering").mkdir(parents=True)
    for f, t in (("consensus_assembly.fasta", ">1\nAC\n"), ("consensus_assembly.gfa", "H\n"), ("consensus_assembly.yaml", "x: 1\n")):
        (rb / "ac" / f).write_text(t)
    cd = rb / "s" / "c0.15_m4"
    (cd / "clustering").mkdir(parents=True)
    for f in ms.CONSENSUS_FILES:
        (cd / f).write_text("candidate\n")
    t_ac, t_s = sha_tree(rb / "ac"), sha_tree(rb / "s")
    real_move, n_moves = ms.shutil.move, [0]

    def failing_move(x, y):          # the sixth move (the second one in) fails
        n_moves[0] += 1
        if n_moves[0] == 6:
            raise OSError("simulated failure")
        return real_move(x, y)
    ms.shutil.move = failing_move
    try:
        ms.install(rb / "ac", rb / "s", 4, "c0.15_m4", 0.15)
        raised = False
    except OSError:
        raised = True
    finally:
        ms.shutil.move = real_move
    check("install() of a candidate at another cutoff rolls back a failure half-way", raised
          and sha_tree(rb / "ac") == t_ac and sha_tree(rb / "s") == t_s and not (rb / "s" / "chosen_cutoff.txt").exists())
    ms.install(rb / "ac", rb / "s", 4, "c0.15_m4", 0.15)
    check("install() of a candidate at another cutoff: files moved, minimum and cutoff recorded",
          (rb / "ac" / "clustering" / "pipeline_min_assemblies.txt").read_text() == "4\n"
          and (rb / "ac" / "clustering" / "pipeline_cutoff.txt").read_text() == "0.15\n"
          and (rb / "s" / "chosen_cutoff.txt").read_text() == "0.15\n"
          and (rb / "ac" / "consensus_assembly.fasta").read_text() == "candidate\n"
          and (rb / "s" / "default" / "consensus_assembly.fasta").read_text() == ">1\nAC\n")
    # --cutoffs as min_search_cutoffs could give it: unsorted, repeated, with the default cutoff
    R6 = tmp / "parse"
    make_run(R6)
    stage(R6, cutoffs="0.3,0.1,0.2,0.1", flye=False)
    built = sorted({c[1].split("_")[0] for c in calls(R6, "ac") if c[1].startswith("c")})
    check("--cutoffs 0.3,0.1,0.2,0.1: built at 0.1 and 0.3 only (the default 0.2 left out, each once)",
          built == ["c0.1", "c0.3"] and len([c for c in calls(R6, "ac") if c[0] == "T" and c[1].startswith("c")]) == 10,
          built)
finally:
    shutil.rmtree(str(tmp), ignore_errors=True)

bad = [n for n, ok in CHECKS if not ok]
print(("PASS %d checks" % len(CHECKS)) if not bad else ("FAILED %d of %d checks" % (len(bad), len(CHECKS))))
sys.exit(1 if bad else 0)
