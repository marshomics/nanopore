#!/usr/bin/env python3
"""Where two consensus FASTAs differ: contigs whose sequence is in one and not the other (exact, either strand),
with the closest contig of the other by length; and whether the dropped short Plassembler contigs align to them.
usage: candidate_diff.py A.fasta B.fasta [dropped.fasta] --minimap2 PATH"""
import subprocess
import sys

def fasta(path):
    out, name, buf = {}, None, []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name:
                out[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name:
        out[name] = "".join(buf)
    return out

def rc(s):
    return s[::-1].translate(str.maketrans("ACGTacgt", "TGCAtgca"))

args = [x for x in sys.argv[1:] if not x.startswith("--")]
mm = sys.argv[sys.argv.index("--minimap2") + 1]
args = [x for x in args if x != mm]
A, B = fasta(args[0]), fasta(args[1])
setB = set(B.values()) | {rc(s) for s in B.values()}
setA = set(A.values()) | {rc(s) for s in A.values()}
onlyA = {n: s for n, s in A.items() if s not in setB}
onlyB = {n: s for n, s in B.items() if s not in setA}
print("contigs: A %d (%d bp), B %d (%d bp); only in A: %d (%s); only in B: %d (%s)" % (
    len(A), sum(map(len, A.values())), len(B), sum(map(len, B.values())), len(onlyA),
    ",".join("%s:%d" % (n, len(s)) for n, s in onlyA.items()), len(onlyB), ",".join("%s:%d" % (n, len(s)) for n, s in onlyB.items())))
if len(args) > 2 and (onlyA or onlyB):
    with open("/tmp/_cd_only.fa", "w") as fh:
        for n, s in list(onlyA.items()):
            fh.write(">A_%s\n%s\n" % (n, s))
        for n, s in list(onlyB.items()):
            fh.write(">B_%s\n%s\n" % (n, s))
    r = subprocess.run([mm, "-c", "-x", "map-ont", "/tmp/_cd_only.fa", args[2]], stdout=subprocess.PIPE,
                       stderr=subprocess.DEVNULL, universal_newlines=True)
    hits = [l.split("\t") for l in r.stdout.splitlines()]
    print("dropped short contigs aligned to these contigs: %d hits" % len(hits))
    for f in hits:
        print("  %s (%s bp) -> %s %s-%s of %s bp, identity %.3f" % (f[0], f[1], f[5], f[7], f[8], f[6], int(f[9]) / float(f[10])))
