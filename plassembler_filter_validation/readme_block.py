#!/usr/bin/env python3
"""Print the n-th fenced code block (1-based) of the README section whose heading contains TEXT.
usage: readme_block.py README.md "TEXT" N"""
import re
import sys

path, text, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
lines = open(path).read().splitlines()
start = next(i for i, l in enumerate(lines) if l.startswith("#") and text in l)
level = len(re.match(r"#+", lines[start]).group(0))
blocks, cur = [], None
for l in lines[start + 1:]:
    if cur is None and re.match(r"#{1,%d} " % level, l):
        break
    if l.startswith("```"):
        if cur is None:
            cur = []
        else:
            blocks.append(cur)
            cur = None
        continue
    if cur is not None:
        cur.append(l)
print("\n".join(blocks[n - 1]))
