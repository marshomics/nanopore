#!/usr/bin/env python3
"""Compare two MIJAMP preprocessing folders of one sample (s21_mijamp output): genome.fasta (sha256), the records of
mapped.bam (samtools view without the header, md5) and data.bed (the lines found on one side only, each as a share of
that side). Passes when genome and records are the same and the one-sided lines are at most 0.01 % of each side, the
bound of bin_consensus_validation/cluster/e2e_compare.py (two runs of modkit on one mapped.bam differed by up to
0.003 % in no_consensus_validation).
Usage: mijamp_compare.py --before DIR --after DIR --samtools SAMTOOLS     Exit 0 when it passes.
"""
import argparse
import hashlib
import subprocess
import sys

ap = argparse.ArgumentParser()
ap.add_argument("--before", required=True)
ap.add_argument("--after", required=True)
ap.add_argument("--samtools", required=True)
a = ap.parse_args()


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()[:16]


def records(d):
    p = subprocess.run(f"{a.samtools} view {d}/mapped.bam | md5sum", shell=True, capture_output=True, text=True)
    n = subprocess.run([a.samtools, "view", "-c", f"{d}/mapped.bam"], capture_output=True, text=True).stdout.strip()
    return p.stdout.split()[0], int(n)


def lines(p):
    with open(p) as fh:
        return set(fh)


ok = True
g = [sha(f"{d}/genome.fasta") for d in (a.before, a.after)]
print(f"genome.fasta: before {g[0]}, after {g[1]}: {'same' if g[0] == g[1] else 'DIFFERENT'}")
ok &= g[0] == g[1]
r = [records(d) for d in (a.before, a.after)]
print(f"mapped.bam records: before {r[0][1]:,} (md5 {r[0][0]}), after {r[1][1]:,} (md5 {r[1][0]}): "
      f"{'same' if r[0] == r[1] else 'DIFFERENT'}")
ok &= r[0] == r[1]
b, c = lines(f"{a.before}/data.bed"), lines(f"{a.after}/data.bed")
ob, oc = len(b - c), len(c - b)
fb, fc = ob / max(1, len(b)) * 100, oc / max(1, len(c)) * 100
print(f"data.bed: before {len(b):,} lines, after {len(c):,}; on one side only: before {ob} ({fb:.4f} %), "
      f"after {oc} ({fc:.4f} %); bound 0.01 % of each side")
ok &= fb <= 0.01 and fc <= 0.01
print("MIJAMP COMPARE PASS" if ok else "MIJAMP COMPARE FAIL")
sys.exit(0 if ok else 1)
