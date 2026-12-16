#!/usr/bin/env python3
"""Element-level difference of two report.html files (earlier_run_copy.sge's copies): the pages are cut at tags and
table cells, the run folder and the time of writing are replaced, and every changed piece is printed with the section
it is in. usage: report_diff.py <old report.html> <new report.html>"""
import difflib
import re
import sys


def pieces(path):
    t = open(path, errors='replace').read()
    t = re.sub(r'/\S*/r3/(old|new)/run', '<RUN>', t)
    t = re.sub(r'written \d{4}-\d\d-\d\d \d\d:\d\d', 'written <TIME>', t)
    out, sec = [], ''
    for p in re.split(r'(?=<(?:tr|td|th|p|li|h2|h3|figcaption|section|div class="card")\b)', t):
        m = re.search(r'<section id="([^"]+)"', p)
        if m:
            sec = m.group(1)
        out.append((sec, re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', ' ', p)).strip()))
    return out


a, b = pieces(sys.argv[1]), pieces(sys.argv[2])
sm = difflib.SequenceMatcher(a=[x[1] for x in a], b=[x[1] for x in b], autojunk=False)
n = 0
for op, i1, i2, j1, j2 in sm.get_opcodes():
    if op == 'equal':
        continue
    n += 1
    for s, x in a[i1:i2]:
        print(f'- [{s}] {x[:400]}')
    for s, x in b[j1:j2]:
        print(f'+ [{s}] {x[:400]}')
print(f'# {n} changed places; {len(a)} pieces in the old report, {len(b)} in the new')
