#!/usr/bin/env python3
"""Size, sections, tables and rows of report.html files (README "Report"; standard library only).

Usage: report_stats.py <report.html> [...]   -> TSV on stdout: file, bytes, h2 sections, tables, rows (every <tr>),
header rows, body rows, embedded images, inline SVG figures, links to files.
"""
import sys
from html.parser import HTMLParser
from pathlib import Path


class Count(HTMLParser):
    def __init__(self):
        super().__init__()
        self.n = {"h2": 0, "table": 0, "tr": 0, "thead_tr": 0, "tbody_tr": 0, "img": 0, "svg": 0, "file_links": 0}
        self.part = ""

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        if tag in ("h2", "table", "img", "svg"):
            self.n[tag] += 1
        if tag in ("thead", "tbody"):
            self.part = tag
        if tag == "table":
            self.part = ""
        if tag == "tr":
            self.n["tr"] += 1
            self.n["thead_tr" if self.part == "thead" else "tbody_tr"] += 1
        if tag == "a" and a.get("href") and not a["href"].startswith("#"):
            self.n["file_links"] += 1


def main():
    cols = ["h2", "table", "tr", "thead_tr", "tbody_tr", "img", "svg", "file_links"]
    print("file\tbytes\tsections\ttables\trows\theader_rows\tbody_rows\timages\tsvg_figures\tfile_links")
    for f in sys.argv[1:]:
        p = Path(f)
        c = Count()
        c.feed(p.read_text(errors="replace"))
        print("\t".join([f, str(p.stat().st_size)] + [str(c.n[k]) for k in cols]))


if __name__ == "__main__":
    main()
