#!/usr/bin/env python3
"""Per-assembly statistics: sample, assembler, subsample, contigs, contigs>=1kb, total, longest, n50 (one row per FASTA)."""
import sys, re
from pathlib import Path
ASM = ("canu", "flye", "metamdbg", "miniasm", "necat", "nextdenovo", "plassembler", "raven")
def lens(p):
    out, n, h = [], 0, False
    with open(p) as fh:
        for line in fh:
            if line.startswith(">"):
                if h: out.append(n)
                n, h = 0, True
            else:
                n += len(line.strip())
    if h: out.append(n)
    return out
def n50(ls):
    ls = sorted(ls, reverse=True); t = sum(ls); a = 0
    for x in ls:
        a += x
        if 2 * a >= t: return x
    return 0
print("set\tsample\tassembler\tsubsample\tfile\tcontigs\tcontigs_1kb\ttotal\tlongest\tn50")
for setname, d in [a.split("=", 1) for a in sys.argv[1:]]:
    for f in sorted(Path(d).glob("*.fasta")):
        parts = f.stem.split("_")
        i = next((k for k, p in enumerate(parts) if p in ASM), None)
        s = "_".join(parts[:i]) if i else f.stem
        asm = parts[i] if i is not None else ""
        sub = parts[i + 1] if i is not None and i + 1 < len(parts) else ""
        ls = lens(f) if f.stat().st_size else []
        print("\t".join(map(str, [setname, s, asm, sub, f.name, len(ls), sum(1 for x in ls if x >= 1000), sum(ls),
                                  max(ls) if ls else 0, n50(ls) if ls else 0])))
