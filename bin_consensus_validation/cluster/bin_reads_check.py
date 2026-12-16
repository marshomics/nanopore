#!/usr/bin/env python3
"""The reads s17b took as a bin's (bin_consensus/<sample>/reads.names: primary alignments with the bin's contigs as
the only reference) against their primary alignments in s15's depth.bam (the same reads on the whole meta-assembly):
how many lie on the bin's contigs there, on which other contigs (with their bin and length), or are unmapped; and how
many reads with a primary alignment on the bin's contigs in depth.bam s17b did not take.
Usage: bin_reads_check.py --run RUN --sample S --bin BIN --samtools PATH"""
import argparse, collections, glob, os, subprocess

ap = argparse.ArgumentParser()
for k in ("--run", "--sample", "--bin", "--samtools"):
    ap.add_argument(k, required=True)
a = ap.parse_args()
bdir = os.path.join(a.run, "bins", a.sample)
member, length = {}, {}
for f in sorted(glob.glob(os.path.join(bdir, f"{a.sample}_bin.*.fa"))):
    b = os.path.basename(f)[:-3]
    n = None
    for l in open(f):
        if l.startswith(">"):
            n = l[1:].split()[0]
            member[n] = b
            length[n] = 0
        else:
            length[n] += len(l.strip())
asm = os.path.join(a.run, "meta_flye", a.sample, "assembly.fasta")
alen, n = {}, None
for l in open(asm):
    if l.startswith(">"):
        n = l[1:].split()[0]; alen[n] = 0
    else:
        alen[n] += len(l.strip())
sel = set(l.strip() for l in open(os.path.join(a.run, "bin_consensus", a.sample, "reads.names")) if l.strip())
mine = {c for c, b in member.items() if b == a.bin}
prim = {}
p = subprocess.Popen([a.samtools, "view", os.path.join(bdir, "depth.bam")], stdout=subprocess.PIPE, text=True)
for l in p.stdout:
    q, flag, ref = l.split("\t", 3)[:3]
    flag = int(flag)
    if flag & 0x900:
        continue
    prim[q] = "*" if flag & 4 else ref
p.wait()
cat = collections.Counter()
other = collections.Counter()
for q in sel:
    r = prim.get(q)
    if r is None:
        cat["selected, absent from depth.bam"] += 1
    elif r == "*":
        cat["selected, unmapped in depth.bam"] += 1
    elif r in mine:
        cat["selected, primary on the bin's contigs in depth.bam"] += 1
    else:
        cat["selected, primary on another contig in depth.bam"] += 1
        other[r] += 1
not_sel = sum(1 for q, r in prim.items() if r in mine and q not in sel)
print(f"bin {a.bin}: contigs {sorted(mine)}; reads taken by s17b {len(sel):,}; reads in depth.bam {len(prim):,}")
for k, v in sorted(cat.items()):
    print(f"{k}: {v:,}")
print(f"primary on the bin's contigs in depth.bam but not taken by s17b: {not_sel:,}")
print("other contigs of the selected reads (reads, contig, its bin, length):")
for c, v in other.most_common(15):
    print(f"  {v:,}\t{c}\t{member.get(c, 'unbinned')}\t{alen.get(c, 0):,} bp")
