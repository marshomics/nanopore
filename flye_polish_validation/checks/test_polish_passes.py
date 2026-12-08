#!/usr/bin/env python3
"""Tests of polish_tools.py for polishing in passes (s12b_polish, polish_flye_rounds), on synthetic genomes:
finalize for each pass on the previous pass's genome, then combine; install and is-installed on the result.
combine must refuse passes that do not chain (order swapped, a pass made from another genome), a pass genome
changed after finalize, a change table whose rows differ from its info.json, and a genome whose length
changed by more than polish_max_length_change over all passes although each pass stayed within it.

Usage: python3 test_polish_passes.py [path/to/polish_tools.py]   (exit 0 when all pass)
"""
import importlib.util, json, random, subprocess, sys, tempfile
from pathlib import Path

PT = Path(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).resolve().parents[2] / "polish_tools.py").resolve()
spec = importlib.util.spec_from_file_location("polish_tools_t", PT); ptm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ptm)
RESULTS = []
HDR = ["contig", "pos", "ref", "alt", "kind", "hp_len", "depth", "ref_reads", "alt_reads", "qual", "filter"]
OTHER = {b: next(x for x in "ACGT" if x != b) for b in "ACGT"}


def check(name, ok, detail=""):
    RESULTS.append(bool(ok))
    print(("PASS  " if ok else "FAIL  ") + name + ("" if ok else f"  [{detail}]"))


def run(*args):
    return subprocess.run([sys.executable, str(PT), *map(str, args)], capture_output=True, text=True)


def write_fasta(path, recs):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(f">{h}\n" + "".join(s[i:i + 80] + "\n" for i in range(0, len(s), 80)) for h, s in recs))


def make_pass(d, rn, inp_path, inp, chs):
    """One pass: the dorado genome of applying chs to inp (dict contig -> seq), its change table, finalize."""
    rd = d / f"round{rn}"
    (rd / "dorado").mkdir(parents=True, exist_ok=True)
    (rd / "draft.fasta").write_text(inp_path.read_text())
    out = {c: ptm.apply_changes(s, sorted((q, r, a) for cc, q, r, a in chs if cc == c)) for c, s in inp.items()}
    write_fasta(rd / "dorado" / "consensus.fasta", [(c, s) for c, s in out.items()])
    rows = [[c, str(q + 1), r, a, ptm.kind_of(r, a), "1", "100", "8", "92", "21.0", "PASS"] for c, q, r, a in chs]
    (rd / "changes.tsv").write_text("\t".join(HDR) + "\n" + "".join("\t".join(x) + "\n" for x in rows))
    r = run("finalize", "--sample", "S", "--draft", rd / "draft.fasta", "--polished", rd / "dorado" / "consensus.fasta",
            "--changes", rd / "changes.tsv", "--stats", d / "stats.json", "--subsample", d / "sub.subsample.json",
            "--depth", 100, "--max-length-change", 0.002, "--out-polished", rd / "polished.fasta",
            "--out-info", rd / "info.json", "--dorado-version", "2.2.0")
    return rd, out, r


def setup(base, name, seed=3):
    d = base / name
    rnd = random.Random(seed)
    draft = {"1": "".join(rnd.choice("ACGT") for _ in range(3000)), "2": "".join(rnd.choice("ACGT") for _ in range(1500))}
    write_fasta(d / "draft.fasta", [("1 length=3000 circular=true", draft["1"]), ("2 length=1500", draft["2"])])
    (d / "stats.json").write_text(json.dumps({"reads": 300, "bases": 270000, "read_groups": {"": 300}}))
    (d / "sub.subsample.json").write_text(json.dumps({"genome_size": 4500, "total_depth": 60.0, "seed": "polish1",
        "subsamples": {"100": {"fraction": 1.0, "reads": 300, "bases": 270000, "depth": 60.0, "fastq": "x"}}}))
    return d, draft


def combine(d, rounds, out="c", limit=0.002):
    return run("combine", "--sample", "S", "--draft", d / "draft.fasta", "--rounds", *rounds, "--method", "flye",
               "--max-length-change", limit, "--out-polished", d / f"{out}.fasta", "--out-changes", d / f"{out}.tsv",
               "--out-info", d / f"{out}.json")


def main():
    base = Path(tempfile.mkdtemp(prefix="polish_passes_"))
    d, draft = setup(base, "two")
    p1 = [("1", 100, draft["1"][100], OTHER[draft["1"][100]]), ("1", 2000, draft["1"][2000], draft["1"][2000] + "A"),
          ("2", 400, draft["2"][400:402], draft["2"][400])]
    r1, g1, x1 = make_pass(d, 1, d / "draft.fasta", draft, p1)
    p2 = [("2", 900, g1["2"][900], OTHER[g1["2"][900]])]
    r2, g2, x2 = make_pass(d, 2, r1 / "polished.fasta", g1, p2)
    check("finalize ran for both passes, pass 2 on pass 1's genome", x1.returncode == 0 and x2.returncode == 0,
          (x1.stderr + x2.stderr)[-300:])
    c = combine(d, [r1, r2])
    info = json.loads((d / "c.json").read_text()) if (d / "c.json").is_file() else {}
    check("combine: info.json from draft to final genome", c.returncode == 0 and (info.get("rounds"),
          info.get("round_changes"), info.get("changes"), info.get("draft_length"), info.get("polished_length"),
          info.get("assembly_method")) == (2, [3, 1], 4, 4500, sum(map(len, g2.values())), "flye"), f"{c.stderr[-200:]} {info}")
    check("combine: draft and final checksums", info.get("draft_sha256") == ptm.sha256_file(d / "draft.fasta")
          and info.get("polished_sha256") == ptm.sha256_file(d / "c.fasta") == ptm.sha256_file(r2 / "polished.fasta"))
    lines = (d / "c.tsv").read_text().splitlines() if (d / "c.tsv").is_file() else []
    check("combine: changes.tsv has the round column and every change of every pass",
          lines and lines[0].split("\t") == ["round"] + HDR and [l.split("\t")[0] for l in lines[1:]] == ["1", "1", "1", "2"]
          and [l.split("\t")[1:3] for l in lines[1:]] == [["1", "101"], ["1", "2001"], ["2", "401"], ["2", "901"]], lines[:3])
    hdrs = [l for l in (d / "c.fasta").read_text().splitlines() if l.startswith(">")] if (d / "c.fasta").is_file() else []
    check("combine: the final genome keeps the draft's headers with length= updated",
          hdrs == [f">1 length={len(g2['1'])} circular=true", f">2 length={len(g2['2'])}"], hdrs)
    desc = run("describe", "--info", d / "c.json").stdout
    check("describe: changes, passes and lengths", "4 changes (" in desc and "in 2 passes (3 + 1)" in desc
          and f"length 4,500 -> {sum(map(len, g2.values())):,} bp" in desc, desc.strip())
    write_fasta(d / "cons.fasta", [("1 length=3000 circular=true", draft["1"]), ("2 length=1500", draft["2"])])
    inst = run("install", "--info", d / "c.json", "--polished", d / "c.fasta", "--consensus", d / "cons.fasta")
    isin = run("is-installed", "--info", d / "c.json", "--consensus", d / "cons.fasta")
    check("install and is-installed on the combined result", inst.returncode == 0 and isin.returncode == 0
          and (d / "cons.fasta").read_bytes() == (d / "c.fasta").read_bytes(), inst.stderr[-200:])
    one = combine(d, [r1], out="one")
    i1 = json.loads((d / "one.json").read_text()) if (d / "one.json").is_file() else {}
    d1 = run("describe", "--info", d / "one.json").stdout
    check("one pass: rounds 1, describe without passes", one.returncode == 0 and i1.get("rounds") == 1
          and i1.get("changes") == 3 and "pass" not in d1, d1.strip())
    # refusals: nothing may be written by a refused combine
    sw = combine(d, [r2, r1], out="sw")
    check("refused: passes in the wrong order", sw.returncode != 0 and "pass 1: its input is not the draft" in sw.stderr
          and not (d / "sw.fasta").exists(), sw.stderr[-200:])
    e, edraft = setup(base, "other", seed=3)
    q1, h1, _ = make_pass(e, 1, e / "draft.fasta", edraft, p1)
    q2, _, _ = make_pass(e, 2, e / "draft.fasta", edraft, [("1", 50, edraft["1"][50], OTHER[edraft["1"][50]])])
    nc = combine(e, [q1, q2], out="nc")
    check("refused: pass 2 made from the draft, not from pass 1's genome",
          nc.returncode != 0 and "pass 2: its input is not pass 1's genome" in nc.stderr, nc.stderr[-200:])
    f, fdraft = setup(base, "tamper", seed=3)
    t1, tg, _ = make_pass(f, 1, f / "draft.fasta", fdraft, p1)
    (t1 / "polished.fasta").write_text((t1 / "polished.fasta").read_text().replace("A", "C", 1))
    tp = combine(f, [t1], out="tp")
    check("refused: a pass genome changed after finalize", tp.returncode != 0
          and "pass 1: polished.fasta does not match its info.json" in tp.stderr, tp.stderr[-200:])
    h, hdraft = setup(base, "rows", seed=3)
    w1, _, _ = make_pass(h, 1, h / "draft.fasta", hdraft, p1)
    (w1 / "changes.tsv").write_text("\n".join((w1 / "changes.tsv").read_text().splitlines()[:-1]) + "\n")
    rw = combine(h, [w1], out="rw")
    check("refused: change table rows differ from info.json", rw.returncode != 0
          and "changes.tsv has 2 rows, info.json 3" in rw.stderr, rw.stderr[-200:])
    k, kdraft = setup(base, "length", seed=3)
    ins1 = [("1", 500, kdraft["1"][500], kdraft["1"][500] + "ACGTAC")]        # +6 bp: 0.0013 of 4500 per pass
    k1, kg1, kx1 = make_pass(k, 1, k / "draft.fasta", kdraft, ins1)
    ins2 = [("1", 1500, kg1["1"][1500], kg1["1"][1500] + "TTGCAG")]
    k2, kg2, kx2 = make_pass(k, 2, k1 / "polished.fasta", kg1, ins2)
    lc = combine(k, [k1, k2], out="lc", limit=0.002)
    check("refused: +12 bp over 2 passes (0.0027) with each pass within 0.002", kx1.returncode == 0 and kx2.returncode == 0
          and lc.returncode != 0 and "after 2 passes the genome length 4512 differs from the draft (4500)" in lc.stderr
          and not (k / "lc.fasta").exists(), (kx1.stderr + kx2.stderr + lc.stderr)[-300:])
    n = len(RESULTS)
    print(f"\n{sum(RESULTS)} of {n} checks passed")
    if all(RESULTS):
        print("polish passes unit tests passed")
    sys.exit(0 if all(RESULTS) else 1)


if __name__ == "__main__":
    main()
