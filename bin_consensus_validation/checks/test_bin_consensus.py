#!/usr/bin/env python3
"""Tests of s17b_bin_consensus (README "A bin as the consensus (s17b_bin_consensus)"):
  part 1  bin_consensus.py on fixtures: the selection rule and every record it keeps;
  part 2  generation: the s17b script, its holds and s18's, the order in submit_all.sh, bin_consensus: false;
  part 3  the generated s17b script run with stubs on a mock run: a sample with a consensus, one without a
          qualifying bin, one with two, one whose bin qualifies while dorado is missing; nothing of the samples
          is changed and every decision is recorded; a second run changes nothing; and a run in which every
          sample has a consensus, where the stage changes nothing (Linux: needs flock).
Usage: python3 test_bin_consensus.py [--tree DIR] [--parts 1,2,3]   exit 0 when all pass"""
import argparse, hashlib, importlib.util, json, os, shutil, stat, subprocess, sys, tempfile
from pathlib import Path

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append(bool(ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  [{detail}]" if detail and not ok else ""))


def load_helper(tree):
    spec = importlib.util.spec_from_file_location("bin_consensus", tree / "bin_consensus.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


GT_HEAD = ["user_genome", "classification", "closest_genome_reference", "closest_genome_ani", "classification_method",
           "note", "warnings"]
CK_HEAD = ["Name", "Completeness", "Contamination", "Completeness_Model_Used", "Genome_Size"]
ARC = "d__Archaea;p__Methanobacteriota;c__Methanobacteria;o__Methanobacteriales;f__Methanobacteriaceae"
BAC = "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae"


def tsv(path, head, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\t".join(head) + "\n" + "".join("\t".join(str(r.get(h, "")) for h in head) + "\n" for r in rows))


def fa(path, contigs):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(f">{n}\n{'ACGT' * (L // 4)}\n" for n, L in contigs))


def run_fixture(base, sample, bins, expected=("Methanocatella", "intestini"), consensus=False):
    """bins: [(n, classification or None, completeness or None, contamination)]; returns the decision dict."""
    d = base / sample
    if d.exists():
        shutil.rmtree(d)
    gt, ck = [], []
    for n, cls, comp, cont in bins:
        bid = f"{sample}_bin.{n}"
        fa(d / "bins" / sample / f"{bid}.fa", [(f"contig_{n}", 4000)])
        if cls is not None:
            gt.append({"user_genome": bid, "classification": cls, "classification_method": "ani_screen",
                       "note": "classification based on ANI only"})
        if comp is not None:
            ck.append({"Name": bid, "Completeness": comp, "Contamination": cont})
    tsv(d / "gtdbtk" / "gtdbtk.ar53.summary.tsv", GT_HEAD, gt)
    tsv(d / "checkm2" / "quality_report.tsv", CK_HEAD, ck)
    tsv(d / "expected.tsv", ["sample", "expected_genus", "expected_species"],
        [{"sample": sample, "expected_genus": expected[0], "expected_species": expected[1]}])
    cons = d / "consensus" / f"{sample}.fasta"
    if consensus:
        fa(cons, [("1", 4000)])
    return d


def part1(tree, base):
    bc = load_helper(tree)
    MI = ARC + ";g__Methanocatella;s__Methanocatella intestini"
    MS = ARC + ";g__Methanocatella;s__Methanocatella smithii"
    EC = BAC + ";g__Escherichia;s__Escherichia coli"

    def dec(sample, bins, **kw):
        d = run_fixture(base / "p1", sample, bins, **kw)
        return bc.decide(sample, d / "bins" / sample, d / "gtdbtk", d / "checkm2" / "quality_report.tsv",
                         d / "expected.tsv", d / "consensus" / f"{sample}.fasta", 90.0, 2.0)

    r = dec("G1", [(1, EC, 14.68, 0.0), (2, MI, 99.78, 0.21), (3, EC, 52.73, 0.01), (4, EC, 33.47, 0.0)])
    check("select: the one bin of the samplesheet's species with >= 90 % and <= 2 % is promoted (G0385_i1-like)",
          r["decision"] == "promote" and r.get("bin") == "G1_bin.2" and r["candidates"] == ["G1_bin.2"], r)
    r = dec("G2", [(1, MI, 90, 2)])
    check("select: exactly 90 % completeness and exactly 2 % contamination qualify", r["decision"] == "promote", r)
    r = dec("G3", [(1, MI, 89.99, 0.1)])
    check("select: 89.99 % completeness does not qualify, and the reason says so",
          r["decision"] == "none" and "< 90" in r["detail"], r)
    r = dec("G4", [(1, MI, 99.0, 2.01)])
    check("select: 2.01 % contamination does not qualify, and the reason says so",
          r["decision"] == "none" and "> 2" in r["detail"], r)
    r = dec("G5", [(1, MS, 99.0, 0.1)])
    check("select: another species of the genus does not qualify (species named in the samplesheet)",
          r["decision"] == "none" and "not Methanocatella intestini" in r["detail"], r)
    r = dec("G6", [(1, MS, 99.0, 0.1)], expected=("Methanocatella", ""))
    check("select: with no species in the samplesheet, a bin of its genus qualifies",
          r["decision"] == "promote" and r.get("bin") == "G6_bin.1", r)
    r = dec("G7", [(1, EC, 99.0, 0.1)])
    check("select: another genus does not qualify, and the reason names it",
          r["decision"] == "none" and "genus Escherichia, not Methanocatella" in r["detail"], r)
    r = dec("G8", [(1, ARC + ";g__Methanocatella_A;s__Methanocatella_A intestini", 99.0, 0.1)])
    check("select: GTDB suffixes (_A) are ignored in genus and species, as in the report",
          r["decision"] == "promote", r)
    r = dec("G9", [(1, MI, 99.0, 0.1), (2, MI, 95.0, 1.0)])
    check("select: two qualifying bins -> ambiguous, both listed, none promoted",
          r["decision"] == "ambiguous" and "G9_bin.1" in r["detail"] and "G9_bin.2" in r["detail"]
          and not r.get("bin"), r)
    r = dec("G10", [])
    check("select: no bins -> none (no bins)", r["decision"] == "none" and r["detail"] == "no bins", r)
    r = dec("G11", [(1, None, 99.0, 0.1)])
    check("select: a bin without a GTDB-Tk row does not qualify", r["decision"] == "none"
          and "no GTDB-Tk row" in r["detail"], r)
    r = dec("G12", [(1, MI, None, None)])
    check("select: a bin without a CheckM2 row does not qualify", r["decision"] == "none"
          and "no CheckM2 row" in r["detail"], r)
    r = dec("G13", [(1, MI, 99.0, 0.1)], consensus=True)
    check("select: a sample that has a consensus is left alone (has_consensus)", r["decision"] == "has_consensus", r)
    r = dec("G14", [(1, MI, 99.0, 0.1)], expected=("", ""))
    check("select: a samplesheet without a genus -> none", r["decision"] == "none" and "no genus" in r["detail"], r)
    r = dec("G15", [(1, "Unclassified", 99.0, 0.1)])
    check("select: an unclassified bin does not qualify", r["decision"] == "none" and "unclassified" in r["detail"], r)

    # draft: contig names kept, length= and circular= from Flye's assembly_info.txt
    d = base / "p1" / "draft"
    fa(d / "b.fa", [("contig_26", 12), ("contig_27", 8)])
    (d / "assembly_info.txt").write_text("#seq_name\tlength\tcov.\tcirc.\trepeat\n"
                                         "contig_26\t12\t100\tY\tN\ncontig_27\t8\t90\tN\tN\n")
    bc.main(["draft", "--bin", str(d / "b.fa"), "--assembly-info", str(d / "assembly_info.txt"), "--out", str(d / "o.fa")])
    hdr = [l for l in (d / "o.fa").read_text().splitlines() if l.startswith(">")]
    check("draft: contig names kept with length= and circular= from assembly_info.txt",
          hdr == [">contig_26 length=12 circular=true", ">contig_27 length=8 circular=false"], hdr)
    bc.main(["draft", "--bin", str(d / "b.fa"), "--out", str(d / "o2.fa")])
    hdr = [l for l in (d / "o2.fa").read_text().splitlines() if l.startswith(">")]
    check("draft: without assembly_info.txt every contig is circular=false",
          hdr == [">contig_26 length=12 circular=false", ">contig_27 length=8 circular=false"], hdr)

    # select-reads
    (d / "r.fq").write_text("@a x=1\nACGT\n+\nIIII\n@b\nAC\n+\nII\n@c y\nACG\n+\nIII\n")
    (d / "names").write_text("a\nc\n")
    bc.main(["select-reads", "--fastq", str(d / "r.fq"), "--names", str(d / "names"), "--out", str(d / "s.fq"),
             "--json", str(d / "s.json")])
    check("select-reads: the named records are kept whole (headers with their comments)",
          (d / "s.fq").read_text() == "@a x=1\nACGT\n+\nIIII\n@c y\nACG\n+\nIII\n"
          and json.loads((d / "s.json").read_text()) == {"names": 2, "reads": 2, "bases": 7})
    (d / "names2").write_text("a\nz\n")
    try:
        bc.main(["select-reads", "--fastq", str(d / "r.fq"), "--names", str(d / "names2"), "--out", str(d / "s2.fq")])
        ok = False
    except SystemExit as e:
        ok = "1 of the 2 names were not found" in str(e)
    check("select-reads: a listed read missing from the FASTQ is an error", ok)

    # checkm2-row: other rows unchanged, replaced on a second call
    k = base / "p1" / "ck"
    tsv(k / "main.tsv", CK_HEAD, [{"Name": "X", "Completeness": 50, "Contamination": 1, "Genome_Size": 10},
                                  {"Name": "Y", "Completeness": 60, "Contamination": 2, "Genome_Size": 11}])
    before = (k / "main.tsv").read_text().splitlines()
    tsv(k / "new" / "quality_report.tsv", CK_HEAD, [{"Name": "S", "Completeness": 99.8, "Contamination": 0.2}])
    bc.main(["checkm2-row", "--report", str(k / "new" / "quality_report.tsv"), "--name", "S", "--into", str(k / "main.tsv")])
    after = (k / "main.tsv").read_text().splitlines()
    check("checkm2-row: the row is added; header and every other row byte-identical",
          after[:3] == before and after[3].startswith("S\t99.8\t0.2") and len(after) == 4, after)
    tsv(k / "new" / "quality_report.tsv", CK_HEAD, [{"Name": "S", "Completeness": 99.9, "Contamination": 0.1}])
    bc.main(["checkm2-row", "--report", str(k / "new" / "quality_report.tsv"), "--name", "S", "--into", str(k / "main.tsv")])
    after = (k / "main.tsv").read_text().splitlines()
    check("checkm2-row: a second call replaces the row (no duplicate)",
          after[:3] == before and len(after) == 4 and after[3].startswith("S\t99.9\t0.1"), after)

    # gtdbtk-row: carried with a note, idempotent, GTDB-Tk's own row kept
    g = base / "p1" / "gt"
    tsv(g / "gtdbtk.ar53.summary.tsv", GT_HEAD, [{"user_genome": "S_bin.2", "classification": MI,
                                                  "classification_method": "ani_screen",
                                                  "note": "classification based on ANI only"},
                                                 {"user_genome": "T", "classification": MS}])
    tsv(g / "gtdbtk.bac120.summary.tsv", GT_HEAD, [{"user_genome": "U", "classification": EC}])
    bac_before = (g / "gtdbtk.bac120.summary.tsv").read_text()
    bc.main(["gtdbtk-row", "--gtdbtk-dir", str(g), "--bin", "S_bin.2", "--name", "S"])
    rows = (g / "gtdbtk.ar53.summary.tsv").read_text().splitlines()
    new = [r for r in rows if r.startswith("S\t")]
    check("gtdbtk-row: the bin's row under the sample's name, with the provenance note, in the bin's summary file",
          len(new) == 1 and MI in new[0] and "classification of S_bin.2 before polishing (s17b_bin_consensus); "
          "classification based on ANI only" in new[0] and len(rows) == 4, rows)
    check("gtdbtk-row: the other summary file is untouched", (g / "gtdbtk.bac120.summary.tsv").read_text() == bac_before)
    bc.main(["gtdbtk-row", "--gtdbtk-dir", str(g), "--bin", "S_bin.2", "--name", "S"])
    check("gtdbtk-row: a second call leaves one row",
          sum(1 for r in (g / "gtdbtk.ar53.summary.tsv").read_text().splitlines() if r.startswith("S\t")) == 1)
    tsv(g / "gtdbtk.ar53.summary.tsv", GT_HEAD, [{"user_genome": "S_bin.2", "classification": MI},
                                                 {"user_genome": "S", "classification": MS, "note": "N/A"}])
    own = (g / "gtdbtk.ar53.summary.tsv").read_text()
    bc.main(["gtdbtk-row", "--gtdbtk-dir", str(g), "--bin", "S_bin.2", "--name", "S"])
    check("gtdbtk-row: a row GTDB-Tk wrote itself for the sample is kept", (g / "gtdbtk.ar53.summary.tsv").read_text() == own)

    # record, update-info, is-installed, polish-row
    rr = base / "p1" / "rec"
    rr.mkdir(parents=True)
    dd = run_fixture(base / "p1", "R1", [(2, MI, 99.78, 0.21)])
    bc.main(["select", "--sample", "R1", "--bins-dir", str(dd / "bins" / "R1"), "--gtdbtk-dir", str(dd / "gtdbtk"),
             "--checkm2", str(dd / "checkm2" / "quality_report.tsv"), "--expected", str(dd / "expected.tsv"),
             "--consensus", str(dd / "consensus" / "R1.fasta"), "--min-completeness", "90", "--max-contamination", "2",
             "--out", str(rr / "selection.json")])
    fa(rr / "cons.fasta", [("contig_2", 4000)])
    (rr / "pinfo.json").write_text(json.dumps({"rounds": 2, "changes": 5, "round_changes": [4, 1], "depth_target": 100,
                                              "depth_realised": 99.5, "reads_used": 10, "draft_length": 4000,
                                              "polished_length": 4000}))
    bc.main(["record", "--summary", str(rr / "summary.tsv"), "--sample", "R1", "--decision", "installed",
             "--selection", str(rr / "selection.json"), "--polish-info", str(rr / "pinfo.json"),
             "--consensus", str(rr / "cons.fasta"), "--info", str(rr / "info.json")])
    info = json.loads((rr / "info.json").read_text())
    check("record: info.json names the bin, its classification and CheckM2 values, the passes and the consensus sha256",
          info["bin"] == "R1_bin.2" and info["bin_species"] == "Methanocatella intestini"
          and info["bin_completeness"] == 99.78 and info["polish_rounds"] == 2
          and info["consensus_sha256"] == hashlib.sha256((rr / "cons.fasta").read_bytes()).hexdigest(), info)
    bc.main(["update-info", "--info", str(rr / "info.json"), "--summary", str(rr / "summary.tsv"),
             "--checkm2-completeness", "99.9", "--checkm2-contamination", "0.1"])
    srow = (rr / "summary.tsv").read_text().splitlines()
    check("record and update-info: the summary row holds the decision, the bin, both CheckM2 pairs and the passes",
          srow[0].split("\t") == bc.SUMMARY_FIELDS
          and srow[1].split("\t")[:9] == ["R1", "installed", "R1_bin.2", MI, "99.78", "0.21", "99.9", "0.1", "2"], srow)
    code = subprocess.run([sys.executable, str(tree / "bin_consensus.py"), "is-installed", "--info", str(rr / "info.json"),
                           "--consensus", str(rr / "cons.fasta")]).returncode
    (rr / "cons2.fasta").write_text(">x\nA\n")
    code2 = subprocess.run([sys.executable, str(tree / "bin_consensus.py"), "is-installed", "--info", str(rr / "info.json"),
                            "--consensus", str(rr / "cons2.fasta")]).returncode
    check("is-installed: 0 for the installed genome, 1 for another", code == 0 and code2 == 1, (code, code2))
    tsv(rr / "polish.tsv", bc.POLISH_FIELDS, [{"sample": "R1", "assembly_method": "none", "passes": 0,
                                               "result": "skipped", "detail": "no consensus"},
                                              {"sample": "R2", "assembly_method": "autocycler", "passes": 0,
                                               "result": "skipped", "detail": "x"}])
    bc.main(["polish-row", "--summary", str(rr / "polish.tsv"), "--sample", "R1", "--passes", "2", "--detail", "d"])
    pr = (rr / "polish.tsv").read_text().splitlines()
    check("polish-row: the sample's row becomes bin/2/polished; the other row is unchanged",
          pr[1] == "R2\tautocycler\t0\tskipped\tx" and pr[2] == "R1\tbin\t2\tpolished\td" and len(pr) == 3, pr)


def write_exec(p, text):
    p.write_text(text)
    p.chmod(p.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


def generate(tree, base, name, samples, overrides=None):
    import yaml
    ss = base / f"{name}.tsv"
    ss.write_text("barcode\tsample\tgenome_length\tgenus\tspecies\tstrain\tkingdom\treference_proteins\tgram\tplasmid\n"
                  + "".join(f"barcode{i + 1:02d}\t{s}\t1000000\t{g}\t{sp}\t{s}\t\t\t\t\n"
                            for i, (s, g, sp) in enumerate(samples)))
    cfg = yaml.safe_load((tree / "pipeline_config.yaml").read_text())
    (base / "pod5").mkdir(exist_ok=True)
    (base / "pod5" / "x.pod5").write_bytes(b"")
    (base / "clair3_model").mkdir(exist_ok=True)
    cfg.update(snv_clair3_model=str(base / "clair3_model"), dorado_binary=str(base / "no_dorado" / "dorado"))
    cfg.update(overrides or {})
    cf = base / f"{name}.yaml"
    cf.write_text(yaml.safe_dump(cfg, sort_keys=False))
    out = base / name
    r = subprocess.run([sys.executable, str(tree / "generate_pipeline.py"), "--pod5-dir", str(base / "pod5"),
                        "--samplesheet", str(ss), "--output-dir", str(out), "--config", str(cf)],
                       capture_output=True, text=True, env={"PYTHONDONTWRITEBYTECODE": "1", "PATH": "/usr/bin:/bin"})
    if r.returncode != 0:
        raise SystemExit(f"generation failed: {r.stderr[-800:]}")
    return out


def hold(script):
    for line in script.read_text().splitlines():
        if line.startswith("#$ -hold_jid "):
            return line.split()[-1]
    return ""


def part2(tree, base):
    samples = [("C1", "Methanocatella", "intestini"), ("N1", "Methanocatella", "intestini")]
    out = generate(tree, base, "gen_on", samples)
    sd = out / "submit_scripts"
    check("generation: s17b_bin_consensus.sh is written, holding on s16_classify and s17_checkm2",
          hold(sd / "s17b_bin_consensus.sh") == "s16_classify,s17_checkm2", hold(sd / "s17b_bin_consensus.sh"))
    check("generation: s18_annotate holds on s16_classify and s17b_bin_consensus",
          hold(sd / "s18_annotate.sh") == "s16_classify,s17b_bin_consensus", hold(sd / "s18_annotate.sh"))
    q = [l.split()[1] for l in (out / "submit_all.sh").read_text().splitlines() if l.startswith("qsub ")]
    check("generation: submit_all.sh submits s17b after s17_checkm2 and right before s18_annotate",
          "s17b_bin_consensus.sh" in q and q.index("s17_checkm2.sh") < q.index("s17b_bin_consensus.sh")
          and q.index("s17b_bin_consensus.sh") + 1 == q.index("s18_annotate.sh"), q)
    check("generation: _bin_consensus.py ships with the scripts", (sd / "_bin_consensus.py").is_file())
    bad = [p.name for p in sorted(sd.glob("*.sh")) + [out / "submit_all.sh"]
           if subprocess.run(["bash", "-n", str(p)], capture_output=True).returncode]
    check("generation: every script passes bash -n", not bad, bad)
    out2 = generate(tree, base, "gen_off", samples, {"bin_consensus": False})
    sd2 = out2 / "submit_scripts"
    q2 = [l.split()[1] for l in (out2 / "submit_all.sh").read_text().splitlines() if l.startswith("qsub ")]
    check("generation: with bin_consensus: false there is no s17b script and s18 holds on s16_classify alone",
          not (sd2 / "s17b_bin_consensus.sh").exists() and "s17b_bin_consensus.sh" not in q2
          and hold(sd2 / "s18_annotate.sh") == "s16_classify", (hold(sd2 / "s18_annotate.sh"), q2))
    return out


def listing(root):
    out = {}
    for p in sorted(root.rglob("*")):
        if p.is_file():
            out[str(p.relative_to(root))] = hashlib.sha256(p.read_bytes()).hexdigest()
    return out


def part3(tree, base):
    MI = ARC + ";g__Methanocatella;s__Methanocatella intestini"
    EC = BAC + ";g__Escherichia;s__Escherichia coli"
    samples = [("C1", "Methanocatella", "intestini"), ("N1", "Methanocatella", "intestini"),
               ("A1", "Methanocatella", "intestini"), ("P1", "Methanocatella", "intestini")]
    out = generate(tree, base, "stub_run", samples)
    # the run's state when s17b starts: C1 has a consensus; N1, A1, P1 do not
    fa(out / "consensus" / "C1.fasta", [("1", 4000)])
    for s in ("C1", "N1", "A1", "P1"):
        (out / "fastq_filtered").mkdir(parents=True, exist_ok=True)
        (out / "fastq_filtered" / f"{s}.fastq").write_text("@r1\nACGT\n+\nIIII\n")
    bins = {"C1": [(1, EC, 95, 1)], "N1": [(1, EC, 99, 0.1), (2, MI, 80, 0.5)],
            "A1": [(1, MI, 99, 0.1), (2, MI, 95, 1)], "P1": [(1, EC, 50, 1), (2, MI, 99.78, 0.21)]}
    gt, ck = [], []
    for s, bl in bins.items():
        for n, cls, comp, cont in bl:
            bid = f"{s}_bin.{n}"
            fa(out / "bins" / s / f"{bid}.fa", [(f"contig_{n}", 4000)])
            gt.append({"user_genome": bid, "classification": cls})
            ck.append({"Name": bid, "Completeness": comp, "Contamination": cont})
    gt.append({"user_genome": "C1", "classification": MI})
    ck.append({"Name": "C1", "Completeness": 99, "Contamination": 0.1})
    tsv(out / "gtdbtk" / "output" / "gtdbtk.ar53.summary.tsv", GT_HEAD,
        [r for r in gt if "Archaea" in r["classification"]])
    tsv(out / "gtdbtk" / "output" / "gtdbtk.bac120.summary.tsv", GT_HEAD,
        [r for r in gt if "Bacteria" in r["classification"]])
    tsv(out / "checkm2" / "output" / "quality_report.tsv", CK_HEAD, ck)
    (out / "pipeline.log").touch()
    home = base / "home3"
    home.mkdir(exist_ok=True)
    (home / ".bashrc").write_text("mamba() { :; }\n")
    keep = lambda k: not (k.startswith(("bin_consensus/", "stdout/")) or k in ("pipeline.log", "pipeline.log.lock"))
    before = {k: v for k, v in listing(out).items() if keep(k)}

    def run():
        pl = out / "pipeline.log"
        n0 = len(pl.read_text().splitlines())
        r = subprocess.run(["bash", str(out / "submit_scripts" / "s17b_bin_consensus.sh")], cwd=out / "submit_scripts",
                           capture_output=True, text=True, timeout=300,
                           env={"HOME": str(home), "PATH": "/usr/bin:/bin"})
        return r.returncode, [l for l in pl.read_text().splitlines()[n0:] if " s17b_bin_consensus " in l]

    rc, lines = run()
    after = {k: v for k, v in listing(out).items() if keep(k)}
    created = sorted(k for k in listing(out) if k not in before and keep(k))
    has = lambda lvl, txt: any(f"[{lvl}] s17b_bin_consensus" in l and txt in l for l in lines)
    check("stub run: the stage exits 0 and ends with its DONE line",
          rc == 0 and any("[DONE] s17b_bin_consensus" in l for l in lines), (rc, lines[-3:]))
    check("stub run: N1 (its bin of the species is 80 % complete) gets no bin, with the reason (SKIP)",
          has("SKIP", "N1: no consensus, and no bin installed instead") and has("SKIP", "80 % complete (< 90)"), lines)
    check("stub run: A1 (two qualifying bins) gets no bin, with both named (WARN)",
          has("WARN", "A1: no consensus, and no bin installed instead, because more than one qualifies")
          and has("WARN", "A1_bin.1") and has("WARN", "A1_bin.2"), lines)
    check("stub run: P1 (bin.2 qualifies) is not installed while dorado is missing, and the WARN says why",
          has("WARN", "P1: P1_bin.2 qualifies, but") and not (out / "consensus" / "P1.fasta").exists(), lines)
    check("stub run: no existing file is changed and no file is created outside bin_consensus/ and the logs",
          after == before and not created, ([k for k in after if after[k] != before.get(k)], created))
    srows = {l.split("\t")[0]: l.split("\t")[1] for l in
             (out / "bin_consensus" / "summary.tsv").read_text().splitlines()[1:]}
    check("stub run: bin_consensus/summary.tsv records every sample's decision",
          srows == {"C1": "has_consensus", "N1": "none", "A1": "ambiguous", "P1": "failed"}, srows)
    check("stub run: one per-sample failure (P1) and the stage still finishes",
          any("[DONE] s17b_bin_consensus stage finished with 1 per-sample failure" in l for l in lines), lines[-2:])
    rc2, lines2 = run()
    after2 = {k: v for k, v in listing(out).items() if keep(k)}
    srows2 = {l.split("\t")[0]: l.split("\t")[1] for l in
              (out / "bin_consensus" / "summary.tsv").read_text().splitlines()[1:]}
    check("stub run, second time: same decisions, nothing of the samples changed",
          rc2 == 0 and after2 == before and srows2 == srows, (rc2, srows2))

    # a run in which every sample has a consensus, with bins that would qualify otherwise: nothing to do
    samples = [("C1", "Methanocatella", "intestini"), ("C2", "Methanocatella", "intestini")]
    out = generate(tree, base, "noop_run", samples)
    gt, ck = [], []
    for s in ("C1", "C2"):
        fa(out / "consensus" / f"{s}.fasta", [("1", 4000)])
        (out / "fastq_filtered").mkdir(parents=True, exist_ok=True)
        (out / "fastq_filtered" / f"{s}.fastq").write_text("@r1\nACGT\n+\nIIII\n")
        fa(out / "bins" / s / f"{s}_bin.1.fa", [("contig_1", 4000)])
        gt += [{"user_genome": f"{s}_bin.1", "classification": MI}, {"user_genome": s, "classification": MI}]
        ck += [{"Name": f"{s}_bin.1", "Completeness": 99.5, "Contamination": 0.2},
               {"Name": s, "Completeness": 99.6, "Contamination": 0.1}]
    tsv(out / "gtdbtk" / "output" / "gtdbtk.ar53.summary.tsv", GT_HEAD, gt)
    tsv(out / "checkm2" / "output" / "quality_report.tsv", CK_HEAD, ck)
    (out / "pipeline.log").touch()
    before = {k: v for k, v in listing(out).items() if keep(k)}
    rc, lines = run()
    after = {k: v for k, v in listing(out).items() if keep(k)}
    created = sorted(k for k in listing(out) if k not in before and keep(k))
    srows = {l.split("\t")[0]: l.split("\t")[1] for l in
             (out / "bin_consensus" / "summary.tsv").read_text().splitlines()[1:]}
    check("no-op run (every sample has a consensus): the stage exits 0 and ends with its DONE line",
          rc == 0 and any("[DONE] s17b_bin_consensus" in l for l in lines), (rc, lines[-3:]))
    check("no-op run: no existing file is changed and no file is created outside bin_consensus/ and the logs",
          after == before and not created, ([k for k in after if after[k] != before.get(k)], created))
    check("no-op run: both samples are recorded as has_consensus and nothing is installed",
          srows == {"C1": "has_consensus", "C2": "has_consensus"}
          and not any((out / "bin_consensus" / s / "info.json").exists() for s in ("C1", "C2")), srows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tree", default=str(Path(__file__).resolve().parents[2]))
    ap.add_argument("--parts", default="1,2,3")
    a = ap.parse_args()
    tree = Path(a.tree).resolve()
    parts = set(a.parts.split(","))
    with tempfile.TemporaryDirectory(prefix="bc_test_") as tmp:
        base = Path(tmp)
        if "1" in parts:
            part1(tree, base)
        if "2" in parts:
            part2(tree, base)
        if "3" in parts:
            part3(tree, base)
    print(f"{sum(RESULTS)} of {len(RESULTS)} checks passed")
    sys.exit(0 if RESULTS and all(RESULTS) else 1)


if __name__ == "__main__":
    main()
