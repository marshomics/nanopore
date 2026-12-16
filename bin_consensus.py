#!/usr/bin/env python3
"""s17b_bin_consensus: a bin as the consensus of a sample without one (README "A bin as the consensus (s17b_bin_consensus)").

When s12 produced no consensus for a sample, s14 assembled all its filtered reads and s15 binned them. If exactly one
of those bins is of the samplesheet's species (of its genus when the samplesheet names no species) and passes the
quality limits that s11b applies to a Flye fallback, s17b polishes that bin and installs it as the sample's
consensus. This helper makes the decision and keeps the records; the stage script runs the tools.

Subcommands:
  select        decide for one sample: has_consensus, none (with the reason per bin), ambiguous, or promote
  draft         write the bin as the draft: its contig names with length= and circular= (from Flye's assembly_info)
  select-reads  keep the FASTQ records whose names are listed (the reads that map to the bin)
  checkm2-row   put the CheckM2 row of the new consensus into the run's quality_report.tsv
  gtdbtk-row    put the bin's GTDB-Tk row, renamed to the sample and with a provenance note, into its summary file
  polish-row    put the sample's row into polish/summary.tsv
  record        write bin_consensus/<sample>/info.json and the sample's row of bin_consensus/summary.tsv
  is-installed  exit 0 when the consensus is the genome s17b installed (sha256 in info.json)
  field         print one value of a JSON file (for the stage script)
Standard library only.
"""
import argparse
import csv
import hashlib
import json
import os
import re
import sys
from pathlib import Path

VERSION = "1"
STAGE = "s17b_bin_consensus"
SUMMARY_FIELDS = ["sample", "decision", "bin", "classification", "bin_completeness", "bin_contamination",
                  "completeness", "contamination", "passes", "detail"]
POLISH_FIELDS = ["sample", "assembly_method", "passes", "result", "detail"]


def genus_key(g):
    """GTDB suffixes (_A, _D, ...) removed, lower case (as the report's genus_key)."""
    return re.sub(r"_[A-Z]+$", "", (g or "").strip()).lower()


def epithet_key(sp):
    """The last word of a species name, GTDB suffix removed, lower case (as the report's epithet_key)."""
    parts = (sp or "").split()
    return re.sub(r"_[A-Z]+$", "", parts[-1]).lower() if parts else ""


def parse_classification(cls):
    """{'d': ..., 'p': ..., ..., 'g': ..., 's': ...} from a GTDB-Tk classification; empty ranks left out."""
    out = {}
    for part in (cls or "").split(";"):
        part = part.strip()
        if len(part) > 3 and part[1:3] == "__" and part[3:]:
            out[part[0]] = part[3:]
    return out


def read_tsv(path):
    p = Path(path)
    if not p.is_file() or p.stat().st_size == 0:
        return [], []
    with p.open(newline="") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        rows = list(r)
        return list(r.fieldnames or []), rows


def write_tsv(path, fields, rows):
    p = Path(path)
    tmp = p.with_name(p.name + f".{STAGE}.tmp")
    with tmp.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r.get(k)) for k in fields})
    os.replace(tmp, p)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fasta_lengths(path):
    """[(name, length)] of a FASTA."""
    out, name, n = [], None, 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out.append((name, n))
                name, n = line[1:].split()[0] if line[1:].split() else "", 0
            else:
                n += len(line.strip())
    if name is not None:
        out.append((name, n))
    return out


def bin_number(path):
    m = re.search(r"_bin\.(\d+)\.fa$", str(path))
    return int(m.group(1)) if m else 1 << 30


def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def fmt(v):
    return "" if v is None else f"{v:g}"


def load_gtdbtk(gtdbtk_dir):
    """user_genome -> (row, summary file) from <dir>/gtdbtk.*.summary.tsv."""
    out = {}
    for f in sorted(Path(gtdbtk_dir).glob("gtdbtk.*.summary.tsv")):
        _, rows = read_tsv(f)
        for r in rows:
            out[r.get("user_genome", "")] = (r, f)
    return out


def load_checkm2(path):
    _, rows = read_tsv(path)
    return {r.get("Name", ""): r for r in rows}


def load_expected(path, sample):
    _, rows = read_tsv(path)
    for r in rows:
        if (r.get("sample") or "").strip() == sample:
            return (r.get("expected_genus") or "").strip(), (r.get("expected_species") or "").strip()
    return "", ""


def species_label(tax):
    return tax.get("s") or (f"{tax['g']} sp." if tax.get("g") else "unclassified")


# ------------------------------------------------------------------------------------------------ select
def decide(sample, bins_dir, gtdbtk_dir, checkm2_report, expected_tsv, consensus, min_c, max_k):
    """The decision for one sample, as a dict (see module docstring)."""
    d = {"sample": sample, "stage": STAGE, "version": VERSION, "min_completeness": min_c,
         "max_contamination": max_k, "bins": [], "candidates": []}
    if consensus and Path(consensus).is_file() and Path(consensus).stat().st_size > 0:
        d.update(decision="has_consensus", detail="the sample has a consensus")
        return d
    exp_g, exp_s = load_expected(expected_tsv, sample)
    d.update(expected_genus=exp_g, expected_species=exp_s)
    if not genus_key(exp_g):
        d.update(decision="none", detail="the samplesheet names no genus for this sample")
        return d
    bins = sorted(Path(bins_dir).glob(f"{sample}_bin.*.fa"), key=bin_number) if Path(bins_dir).is_dir() else []
    if not bins:
        d.update(decision="none", detail="no bins")
        return d
    gt, ck = load_gtdbtk(gtdbtk_dir), load_checkm2(checkm2_report)
    want = f"{exp_g} {exp_s}".strip() if exp_s else exp_g
    for b in bins:
        bid = b.name[:-len(".fa")]
        row, f = gt.get(bid, (None, None))
        c = ck.get(bid)
        tax = parse_classification(row.get("classification", "")) if row else {}
        comp = num(c.get("Completeness")) if c else None
        cont = num(c.get("Contamination")) if c else None
        reasons = []
        if row is None:
            reasons.append("no GTDB-Tk row")
        elif genus_key(tax.get("g")) != genus_key(exp_g):
            reasons.append(f"genus {tax.get('g') or 'unclassified'}, not {exp_g}")
        elif exp_s and epithet_key(tax.get("s")) != epithet_key(exp_s):
            reasons.append(f"species {tax.get('s') or 'not named'}, not {exp_g} {exp_s}")
        if c is None or comp is None or cont is None:
            reasons.append("no CheckM2 row")
        else:
            if comp < min_c:
                reasons.append(f"{comp:g} % complete (< {min_c:g})")
            if cont > max_k:
                reasons.append(f"{cont:g} % contamination (> {max_k:g})")
        entry = {"bin": bid, "path": str(b), "classification": row.get("classification", "") if row else "",
                 "species": species_label(tax) if row else "", "completeness": comp, "contamination": cont,
                 "gtdbtk_summary": str(f) if f else "", "bp": sum(n for _, n in fasta_lengths(b)),
                 "reasons": reasons}
        d["bins"].append(entry)
        if not reasons:
            d["candidates"].append(bid)
    if len(d["candidates"]) == 1:
        e = next(x for x in d["bins"] if x["bin"] == d["candidates"][0])
        d.update(decision="promote", bin=e["bin"], bin_path=e["path"],
                 detail=(f"{e['bin']} ({e['species']}, {fmt(e['completeness'])} % complete, "
                         f"{fmt(e['contamination'])} % contamination, {e['bp']} bp) is the only bin of {want} "
                         f"with >= {min_c:g} % completeness and <= {max_k:g} % contamination"))
    elif d["candidates"]:
        d.update(decision="ambiguous",
                 detail=(f"{len(d['candidates'])} bins of {want} pass the limits: "
                         + "; ".join(f"{x['bin']} ({x['species']}, {fmt(x['completeness'])} % complete, "
                                     f"{fmt(x['contamination'])} % contamination, {x['bp']} bp)"
                                     for x in d["bins"] if x["bin"] in d["candidates"])))
    else:
        d.update(decision="none",
                 detail=(f"no bin of {want} with >= {min_c:g} % completeness and <= {max_k:g} % contamination: "
                         + "; ".join(f"{x['bin']}: {', '.join(x['reasons'])}" for x in d["bins"])))
    return d


def cmd_select(a):
    d = decide(a.sample, a.bins_dir, a.gtdbtk_dir, a.checkm2, a.expected, a.consensus,
               a.min_completeness, a.max_contamination)
    if a.out:
        Path(a.out).parent.mkdir(parents=True, exist_ok=True)
        with open(a.out + ".tmp", "w") as fh:
            json.dump(d, fh, indent=1)
        os.replace(a.out + ".tmp", a.out)
    print(f"{d['decision']}\t{d.get('bin', '')}\t{d.get('detail', '')}")


# ------------------------------------------------------------------------------------------------ draft
def flye_circular(info_path):
    """contig -> True/False from Flye's assembly_info.txt (column circ.)."""
    out = {}
    p = Path(info_path) if info_path else None
    if not p or not p.is_file():
        return out
    with p.open() as fh:
        header = fh.readline().lstrip("#").rstrip("\n").split("\t")
        try:
            i_name, i_circ = header.index("seq_name"), header.index("circ.")
        except ValueError:
            return out
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > max(i_name, i_circ):
                out[f[i_name]] = f[i_circ].strip().upper() == "Y"
    return out


def cmd_draft(a):
    circ = flye_circular(a.assembly_info)
    seqs, name, buf = [], None, []
    with open(a.bin) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs.append((name, "".join(buf)))
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs.append((name, "".join(buf)))
    if not seqs or not all(s for _, s in seqs):
        raise SystemExit(f"{a.bin}: no sequence")
    tmp = a.out + ".tmp"
    with open(tmp, "w") as fh:
        for n, s in seqs:
            fh.write(f">{n} length={len(s)} circular={'true' if circ.get(n) else 'false'}\n")
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + "\n")
    os.replace(tmp, a.out)
    print(json.dumps({"contigs": len(seqs), "bp": sum(len(s) for _, s in seqs),
                      "circular": sum(1 for n, _ in seqs if circ.get(n))}))


# ------------------------------------------------------------------------------------------------ reads
def cmd_select_reads(a):
    names = set(x.strip() for x in open(a.names) if x.strip())
    n = b = 0
    found = set()
    tmp = a.out + ".tmp"
    with open(a.fastq) as fh, open(tmp, "w") as out:
        while True:
            h = fh.readline()
            if not h:
                break
            s, p, q = fh.readline(), fh.readline(), fh.readline()
            if not q:
                raise SystemExit(f"{a.fastq}: truncated record {h.strip()[:60]}")
            rid = h[1:].split()[0]
            if rid in names:
                out.write(h + s + p + q)
                found.add(rid)
                n += 1
                b += len(s.strip())
    os.replace(tmp, a.out)
    res = {"names": len(names), "reads": n, "bases": b}
    if a.json:
        with open(a.json, "w") as fh:
            json.dump(res, fh)
    print(json.dumps(res))
    if len(found) < len(names):
        raise SystemExit(f"{len(names) - len(found)} of the {len(names)} names were not found in {a.fastq}")


# ------------------------------------------------------------------------------------------------ rows
def cmd_checkm2_row(a):
    fields_new, rows_new = read_tsv(a.report)
    mine = [r for r in rows_new if r.get("Name") == a.name]
    if len(mine) != 1:
        raise SystemExit(f"{a.report}: {len(mine)} rows named {a.name}, expected 1")
    fields, rows = read_tsv(a.into)
    if not fields:
        fields = fields_new
    rows = [r for r in rows if r.get("Name") != a.name] + mine
    write_tsv(a.into, fields, rows)
    print(f"{a.name}\t{mine[0].get('Completeness')}\t{mine[0].get('Contamination')}")


def cmd_gtdbtk_row(a):
    """Prints: carried|kept <TAB> summary file <TAB> classification <TAB> a sentence for the log."""
    gt = load_gtdbtk(a.gtdbtk_dir)
    own = gt.get(a.name)
    if own and STAGE not in (own[0].get("note") or ""):
        print(f"kept\t{own[1].name}\t{own[0].get('classification', '')}\t"
              f"GTDB-Tk's own row of {a.name} kept in {own[1].name}: {own[0].get('classification', '')}")
        return
    if a.bin not in gt:
        raise SystemExit(f"no GTDB-Tk row for {a.bin} in {a.gtdbtk_dir}/gtdbtk.*.summary.tsv")
    row, target = gt[a.bin]
    new = dict(row)
    new["user_genome"] = a.name
    note = f"classification of {a.bin} before polishing ({STAGE})"
    old = (row.get("note") or "").strip()
    new["note"] = note + (f"; {old}" if old and old != "N/A" else "")
    for f in sorted(Path(a.gtdbtk_dir).glob("gtdbtk.*.summary.tsv")):
        fields, rows = read_tsv(f)
        kept = [r for r in rows if r.get("user_genome") != a.name]
        if f == target:
            kept.append(new)
        if f == target or len(kept) != len(rows):
            write_tsv(f, fields, kept)
    print(f"carried\t{target.name}\t{new.get('classification', '')}\t"
          f"GTDB-Tk classification of {a.bin} (before polishing) carried over to {a.name} in {target.name}: "
          f"{new.get('classification', '')}")


def upsert(path, fields, row, key="sample"):
    f, rows = read_tsv(path)
    fields = f or fields
    rows = [r for r in rows if r.get(key) != row[key]] + [row]
    write_tsv(path, fields, rows)


def cmd_polish_row(a):
    upsert(a.summary, POLISH_FIELDS, {"sample": a.sample, "assembly_method": "bin", "passes": a.passes,
                                      "result": "polished", "detail": a.detail})


def cmd_record(a):
    sel = json.load(open(a.selection)) if a.selection and os.path.isfile(a.selection) else {}
    row = {"sample": a.sample, "decision": a.decision, "bin": sel.get("bin", ""), "detail": a.detail or sel.get("detail", "")}
    if a.decision == "installed":
        e = next((x for x in sel.get("bins", []) if x["bin"] == sel.get("bin")), {})
        pol = json.load(open(a.polish_info))
        info = {"sample": a.sample, "stage": STAGE, "version": VERSION, "bin": sel["bin"], "bin_path": sel["bin_path"],
                "bin_classification": e.get("classification", ""), "bin_species": e.get("species", ""),
                "bin_completeness": e.get("completeness"), "bin_contamination": e.get("contamination"),
                "bin_bp": e.get("bp"), "bin_gtdbtk_summary": e.get("gtdbtk_summary", ""),
                "selection": sel, "polish_rounds": pol.get("rounds"), "polish_changes": pol.get("changes"),
                "polish_round_changes": pol.get("round_changes"), "polish_depth_target": pol.get("depth_target"),
                "polish_depth_realised": pol.get("depth_realised"), "polish_reads_used": pol.get("reads_used"),
                "draft_length": pol.get("draft_length"), "polished_length": pol.get("polished_length"),
                "consensus": os.path.abspath(a.consensus), "consensus_sha256": sha256_file(a.consensus)}
        if a.reads_json and os.path.isfile(a.reads_json):
            info["bin_reads"] = json.load(open(a.reads_json))
        if os.path.isfile(a.info):
            old = json.load(open(a.info))
            for k in ("checkm2_completeness", "checkm2_contamination", "mapping"):
                if k in old:
                    info[k] = old[k]
        with open(a.info + ".tmp", "w") as fh:
            json.dump(info, fh, indent=1)
        os.replace(a.info + ".tmp", a.info)
        row.update(classification=info["bin_classification"], bin_completeness=fmt(info["bin_completeness"]),
                   bin_contamination=fmt(info["bin_contamination"]), passes=info["polish_rounds"])
    upsert(a.summary, SUMMARY_FIELDS, row)
    print(f"{a.sample}\t{a.decision}\t{row['bin']}")


def cmd_update_info(a):
    """Add CheckM2 values or the mapping summary to info.json and the summary row."""
    info = json.load(open(a.info))
    if a.checkm2_completeness is not None:
        info["checkm2_completeness"] = a.checkm2_completeness
        info["checkm2_contamination"] = a.checkm2_contamination
    if a.mapping:
        info["mapping"] = a.mapping
    with open(a.info + ".tmp", "w") as fh:
        json.dump(info, fh, indent=1)
    os.replace(a.info + ".tmp", a.info)
    f, rows = read_tsv(a.summary)
    for r in rows:
        if r.get("sample") == info["sample"]:
            if a.checkm2_completeness is not None:
                r["completeness"], r["contamination"] = fmt(a.checkm2_completeness), fmt(a.checkm2_contamination)
    write_tsv(a.summary, f or SUMMARY_FIELDS, rows)


def cmd_is_installed(a):
    try:
        info = json.load(open(a.info))
        ok = info.get("consensus_sha256") == sha256_file(a.consensus)
    except (OSError, ValueError, KeyError):
        ok = False
    sys.exit(0 if ok else 1)


def cmd_field(a):
    d = json.load(open(a.json))
    for k in a.key.split("."):
        d = d.get(k, "") if isinstance(d, dict) else ""
    print(d if not isinstance(d, (dict, list)) else json.dumps(d))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("select")
    p.add_argument("--sample", required=True); p.add_argument("--bins-dir", required=True)
    p.add_argument("--gtdbtk-dir", required=True); p.add_argument("--checkm2", required=True)
    p.add_argument("--expected", required=True); p.add_argument("--consensus", required=True)
    p.add_argument("--min-completeness", type=float, required=True)
    p.add_argument("--max-contamination", type=float, required=True); p.add_argument("--out", default="")
    p = sp.add_parser("draft")
    p.add_argument("--bin", required=True); p.add_argument("--assembly-info", default="")
    p.add_argument("--out", required=True)
    p = sp.add_parser("select-reads")
    p.add_argument("--fastq", required=True); p.add_argument("--names", required=True)
    p.add_argument("--out", required=True); p.add_argument("--json", default="")
    p = sp.add_parser("checkm2-row")
    p.add_argument("--report", required=True); p.add_argument("--name", required=True)
    p.add_argument("--into", required=True)
    p = sp.add_parser("gtdbtk-row")
    p.add_argument("--gtdbtk-dir", required=True); p.add_argument("--bin", required=True)
    p.add_argument("--name", required=True)
    p = sp.add_parser("polish-row")
    p.add_argument("--summary", required=True); p.add_argument("--sample", required=True)
    p.add_argument("--passes", required=True); p.add_argument("--detail", required=True)
    p = sp.add_parser("record")
    p.add_argument("--summary", required=True); p.add_argument("--sample", required=True)
    p.add_argument("--decision", required=True, choices=["has_consensus", "none", "ambiguous", "installed", "failed"])
    p.add_argument("--selection", default=""); p.add_argument("--detail", default="")
    p.add_argument("--polish-info", default=""); p.add_argument("--consensus", default="")
    p.add_argument("--reads-json", default=""); p.add_argument("--info", default="")
    p = sp.add_parser("update-info")
    p.add_argument("--info", required=True); p.add_argument("--summary", required=True)
    p.add_argument("--checkm2-completeness", type=float, default=None)
    p.add_argument("--checkm2-contamination", type=float, default=None)
    p.add_argument("--mapping", default="")
    p = sp.add_parser("is-installed")
    p.add_argument("--info", required=True); p.add_argument("--consensus", required=True)
    p = sp.add_parser("field")
    p.add_argument("--json", required=True); p.add_argument("--key", required=True)
    a = ap.parse_args(argv)
    {"select": cmd_select, "draft": cmd_draft, "select-reads": cmd_select_reads, "checkm2-row": cmd_checkm2_row,
     "gtdbtk-row": cmd_gtdbtk_row, "polish-row": cmd_polish_row, "record": cmd_record,
     "update-info": cmd_update_info, "is-installed": cmd_is_installed, "field": cmd_field}[a.cmd](a)


if __name__ == "__main__":
    main()
