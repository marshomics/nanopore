#!/usr/bin/env python3
"""Flye assemblies of step 2: statistics, taxon of each contig (minimap2 asm20 against a panel of the run's
classified genomes), and accuracy against Autocycler's complete consensus for the two controls."""
import subprocess, sys, json
from pathlib import Path
B = Path(sys.argv[1]); MM = sys.argv[2]; out = Path(sys.argv[3])
SAMPLES = ["G0075_i4", "G0174_i2", "V356_i4", "G0416_i3", "G0391_i2", "G0393_i1", "G0349_i1", "T002_E_coli"]
GL = dict(G0075_i4=2000000, G0174_i2=2000000, V356_i4=1800000, G0416_i3=2000000, G0391_i2=2000000, G0393_i1=2000000,
          G0349_i1=2000000, T002_E_coli=5000000)
# panel: (label, taxon, fasta) from the run's GTDB-Tk classes (gtdbtk.*.summary.tsv)
PANEL = [("G0349_i1 consensus", "Methanocatella", B / "data/G0349_i1/consensus.fasta")]
for s in ["G0075_i4", "G0174_i2", "V356_i4", "G0416_i3", "G0391_i2", "G0393_i1"]:
    PANEL.append(("%s consensus" % s, "Methanocatella", B / ("data/%s/consensus.fasta" % s)))
for b in ["G0075_i4_bin.1", "G0075_i4_bin.2", "G0174_i2_bin.1", "G0391_i2_bin.1", "G0393_i1_bin.1", "G0416_i3_bin.2",
          "V356_i4_bin.1"]:
    PANEL.append((b, "Methanocatella", B / ("data/%s/bins/%s.fa" % (b.split("_bin")[0], b))))
for b in ["G0393_i1_bin.2", "G0349_i1_bin.1", "V356_i4_bin.2", "G0416_i3_bin.1"]:
    PANEL.append((b, "UBA5409", B / ("data/%s/bins/%s.fa" % (b.split("_bin")[0], b))))
PANEL.append(("G0349_i1_bin.2", "Escherichia", B / "data/G0349_i1/bins/G0349_i1_bin.2.fa"))
PANEL.append(("T002_E_coli consensus", "Escherichia", B / "data/T002_E_coli/consensus.fasta"))

def fasta(p):
    out, n, s = [], None, []
    for line in open(p):
        if line.startswith(">"):
            if n is not None: out.append((n, "".join(s)))
            n, s = line[1:].split()[0], []
        else:
            s.append(line.strip())
    if n is not None: out.append((n, "".join(s)))
    return out

def n50(ls):
    ls = sorted(ls, reverse=True); t = sum(ls); a = 0
    for x in ls:
        a += x
        if 2 * a >= t: return x
    return 0

panel = out / "panel.fasta"
with open(panel, "w") as fo:
    for i, (lab, tax, f) in enumerate(PANEL):
        if not f.exists():
            print("missing", f, file=sys.stderr); continue
        for n, s in fasta(f):
            fo.write(">p%d|%s|%s|%s\n%s\n" % (i, tax, lab.replace(" ", "_"), n, s))
stats, taxa = [], []
for S in SAMPLES:
    for V in ["all", "cov50"]:
        d = B / "flye" / S / V
        fa = d / "assembly.fasta"
        if not fa.exists():
            stats.append(dict(sample=S, variant=V, status="no assembly")); continue
        recs = fasta(fa)
        info = {}
        for line in open(d / "assembly_info.txt"):
            if line.startswith("#"): continue
            x = line.rstrip("\n").split("\t")
            info[x[0]] = dict(length=int(x[1]), cov=int(x[2]), circ=x[3] == "Y")
        lens = [len(s) for _, s in recs]
        # taxon of each contig: aligned bases per taxon (best mapping per query block, asm20)
        p = subprocess.run([MM, "-x", "asm20", "-t", "8", "--secondary=no", str(panel), str(fa)], stdout=subprocess.PIPE,
                           stderr=subprocess.DEVNULL, universal_newlines=True)
        per = {}
        for line in p.stdout.splitlines():
            x = line.split("\t")
            q, tax, matches = x[0], x[5].split("|")[1], int(x[9])
            per.setdefault(q, {}).setdefault(tax, 0)
            per[q][tax] += matches
        bytax = {}
        for n, s in recs:
            t = per.get(n, {})
            best = max(t.items(), key=lambda kv: kv[1])[0] if t and max(t.values()) >= 0.2 * len(s) else "unassigned"
            bytax[best] = bytax.get(best, 0) + len(s)
            taxa.append(dict(sample=S, variant=V, contig=n, length=len(s), circular=info.get(n, {}).get("circ"),
                             coverage=info.get(n, {}).get("cov"), taxon=best,
                             matches=";".join("%s:%d" % kv for kv in sorted(t.items()))))
        tgt = "Escherichia" if S == "T002_E_coli" else "Methanocatella"
        stats.append(dict(sample=S, variant=V, status="assembled", genome_length=GL[S], bases=sum(lens), contigs=len(lens),
                          circular=sum(1 for n, _ in recs if info.get(n, {}).get("circ")), longest=max(lens), n50=n50(lens),
                          fraction_of_genome_length=round(sum(lens) / GL[S], 3),
                          target_bases=bytax.get(tgt, 0), uba5409_bases=bytax.get("UBA5409", 0),
                          escherichia_bases=bytax.get("Escherichia", 0) if tgt != "Escherichia" else 0,
                          methanocatella_bases=bytax.get("Methanocatella", 0) if tgt != "Methanocatella" else 0,
                          unassigned_bases=bytax.get("unassigned", 0),
                          circular_contigs=";".join("%s:%d:%dx" % (n, len(s), info[n]["cov"]) for n, s in recs if info.get(n, {}).get("circ"))))
# accuracy against Autocycler's complete consensus (controls)
acc = []
for S in ["G0349_i1", "T002_E_coli"]:
    ref = B / "data" / S / "consensus.fasta"
    for V in ["all", "cov50"]:
        fa = B / "flye" / S / V / "assembly.fasta"
        p = subprocess.run([MM, "-x", "asm5", "-c", "--cs", "-t", "8", "--secondary=no", str(ref), str(fa)], stdout=subprocess.PIPE,
                           stderr=subprocess.DEVNULL, universal_newlines=True)
        mm = ins = dele = aln = 0
        tcov = {}
        for line in p.stdout.splitlines():
            x = line.split("\t")
            if int(x[11]) < 1: continue
            aln += int(x[10])
            cs = next((t[5:] for t in x[12:] if t.startswith("cs:Z:")), "")
            i = 0
            while i < len(cs):
                ch = cs[i]
                j = i + 1
                while j < len(cs) and cs[j] not in ":*+-~": j += 1
                tok = cs[i + 1:j]
                if ch == "*": mm += 1
                elif ch == "+": ins += 1
                elif ch == "-": dele += 1
                i = j
            tcov.setdefault(x[5], []).append((int(x[7]), int(x[8])))
        covered = 0
        for t, iv in tcov.items():
            iv.sort(); cs_, ce = None, None
            for s_, e_ in iv:
                if cs_ is None: cs_, ce = s_, e_
                elif s_ <= ce: ce = max(ce, e_)
                else: covered += ce - cs_; cs_, ce = s_, e_
            if cs_ is not None: covered += ce - cs_
        reflen = sum(len(s) for _, s in fasta(ref))
        acc.append(dict(sample=S, variant=V, reference="Autocycler consensus %d bp" % reflen, ref_covered=covered,
                        ref_covered_fraction=round(covered / reflen, 5), aligned_block=aln, mismatches=mm,
                        insertions=ins, deletions=dele, errors_per_100kb=round(1e5 * (mm + ins + dele) / max(aln, 1), 2)))
def wt(path, rows):
    cols = []
    for r in rows:
        for k in r:
            if k not in cols: cols.append(k)
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows: fh.write("\t".join("" if r.get(k) is None else str(r.get(k)) for k in cols) + "\n")
wt(out / "flye_stats.tsv", stats); wt(out / "flye_contig_taxa.tsv", taxa); wt(out / "flye_vs_autocycler.tsv", acc)
print("done", len(stats), len(taxa), len(acc))
