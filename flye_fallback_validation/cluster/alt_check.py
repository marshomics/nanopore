#!/usr/bin/env python3
"""Alternatives to report (not implemented): (1) each Flye assembly restricted to contigs of at least half the depth
of its longest contig (CheckM2 inputs where that drops contigs); (2) Flye against the acceptable Autocycler candidates
of the same sample (minimap2 asm5 --cs: reference covered, mismatches, indels)."""
import subprocess, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import min_search as ms
B, MM = Path(sys.argv[1]), sys.argv[2]
inp = ms.reset_dir(B / "checkm2" / "alt_input")
rows = []
for S in ["G0075_i4", "G0174_i2", "V356_i4", "G0416_i3", "G0391_i2", "G0393_i1", "G0349_i1", "T002_E_coli"]:
    for V in ("all", "cov50"):
        d = B / "flye" / S / V
        info = {}
        for line in (d / "assembly_info.txt").read_text().splitlines():
            x = line.split("\t")
            if not line.startswith("#") and len(x) > 3:
                info[x[0]] = (int(x[1]), int(x[2]))
        longest = max(info.items(), key=lambda kv: kv[1][0])
        thr = 0.5 * longest[1][1]
        keep = {n for n, (l, c) in info.items() if c >= thr}
        dropped = sorted(set(info) - keep)
        rows.append({"sample": S, "variant": V, "longest_depth": longest[1][1], "threshold": thr,
                     "dropped": ";".join("%s:%d:%dx" % (n, info[n][0], info[n][1]) for n in dropped),
                     "kept_bases": sum(info[n][0] for n in keep)})
        if dropped:
            with (inp / ("%s__flye_%s__halfdepth.fasta" % (S, V))).open("w") as fh:
                for n, s in ms.read_fasta(d / "assembly.fasta"):
                    if n in keep:
                        fh.write(">%s\n%s\n" % (n, s))
ms.write_tsv(B / "assess" / "flye_halfdepth.tsv", rows, ["sample", "variant", "longest_depth", "threshold", "dropped", "kept_bases"])
pairs = [("G0174_i2", "orig/c0.25_m3"), ("V356_i4", "nomini/c0.15_m2"), ("G0391_i2", "orig/c0.15_m3")]
out = []
for S, cand in pairs:
    ref = B / "sweep" / S / cand.split("/")[0] / cand.split("/")[1] / "consensus_assembly.fasta"
    qry = B / "flye" / S / "all" / "assembly.fasta"
    p = subprocess.run([MM, "-x", "asm5", "-c", "--cs", "-t", "8", "--secondary=no", str(ref), str(qry)],
                       stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, universal_newlines=True)
    mm = ins = dele = aln = 0
    iv = {}
    for line in p.stdout.splitlines():
        x = line.split("\t")
        if int(x[11]) < 1:
            continue
        aln += int(x[10])
        cs = next((t[5:] for t in x[12:] if t.startswith("cs:Z:")), "")
        mm += cs.count("*"); ins += cs.count("+"); dele += cs.count("-")
        iv.setdefault(x[5], []).append((int(x[7]), int(x[8])))
    cov = 0
    for t, v in iv.items():
        v.sort(); a = b = None
        for s_, e_ in v:
            if a is None: a, b = s_, e_
            elif s_ <= b: b = max(b, e_)
            else: cov += b - a; a, b = s_, e_
        if a is not None: cov += b - a
    reflen = sum(l for _, l in ms.fasta_lengths(ref))
    out.append({"sample": S, "autocycler_candidate": cand, "reference_bases": reflen, "covered": cov,
                "covered_fraction": round(cov / reflen, 5), "aligned_block": aln, "mismatches": mm, "insertions": ins,
                "deletions": dele, "differences_per_100kb": round(1e5 * (mm + ins + dele) / max(aln, 1), 2)})
ms.write_tsv(B / "assess" / "flye_vs_autocycler_candidates.tsv", out, list(out[0]))
print(rows); print(out)
