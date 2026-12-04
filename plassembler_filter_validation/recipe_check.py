#!/usr/bin/env python3
"""Checks of the test of README "Applying it to a finished run" (recipe_test.sh).

usage: recipe_check.py --work DIR --filter-run RUN --samples "S1 S2" [--threshold 2000] --out RESULTS.tsv

DIR is recipe_test.sh's work folder (run/, snap_*.txt, events_*.log, archive_listing.txt); RUN is the filter arm
(the new version from the flat assemblies), whose organized Plassembler copies and consensus the recipe must give.
Python 3.6+, standard library only.
"""
import argparse
import hashlib
import re
from pathlib import Path

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append((name, "PASS" if ok else "FAIL", str(detail)))
    print("%s\t%s\t%s" % RESULTS[-1], flush=True)


def snap(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        sha, name = line.split(None, 1)
        out[name[2:] if name.startswith("./") else name] = sha
    return out


def seqs(path):
    out, buf = [], []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            if buf or out:
                out.append("".join(buf))
            buf = []
        else:
            buf.append(line.strip())
    out.append("".join(buf))
    return out


def seqset(path):
    return hashlib.sha256("\n".join(sorted(seqs(path))).encode()).hexdigest() if Path(path).is_file() else ""


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--work", required=True)
    p.add_argument("--filter-run", required=True)
    p.add_argument("--samples", required=True)
    p.add_argument("--threshold", type=int, default=2000)
    p.add_argument("--out", required=True)
    a = p.parse_args(argv)
    W, F = Path(a.work), Path(a.filter_run)
    run = W / "run"
    samples = a.samples.split()
    fin, nomove, moved, after = (snap(W / ("snap_%s.txt" % k)) for k in ("finished", "without_move", "moved", "after"))
    ev0 = (W / "events_without_move.log").read_text()
    ev1 = (W / "events_after_move.log").read_text()
    plass_re = re.compile(r"autocycler/assemblies_fasta/([^/]+)/\1_plassembler_\d+\.fasta$")

    # 1. the new version alone changes nothing
    check("without_move_no_file_changed", fin == nomove,
          "%d files; changed: %s" % (len(fin), [k for k in fin if nomove.get(k) != fin[k]][:5]))
    warns = re.findall(r"\[WARN\] s07_organize (\S+) holds (\d+) Plassembler contigs of %d bp or less" % a.threshold, ev0)
    check("without_move_warns_name_the_copies", len(warns) > 0 and all(w[0].split("/")[0] in samples for w in warns),
          "%d WARN lines: %s" % (len(warns), ", ".join("%s (%s)" % w for w in warns)))
    skips = re.findall(r"\[SKIP\] s08_compress (\S+) \(input_assemblies.gfa exists\)", ev0)
    check("without_move_compress_skips", sorted(skips) == sorted(samples), skips)
    # 2. the README block moved what it lists
    listing = (W / "archive_listing.txt").read_text().splitlines()
    want = []
    for S in samples:
        want += ["./autocycler/%s/input_assemblies.gfa" % S, "./autocycler/%s/input_assemblies.yaml" % S,
                 "./autocycler/%s/clustering" % S, "./autocycler/%s/consensus_assembly.fasta" % S,
                 "./min_search/%s" % S, "./consensus/%s.fasta" % S, "./polish/%s" % S, "./mapping/%s" % S,
                 "./meta_flye/%s" % S, "./bins/%s" % S, "./bakta/%s" % S, "./bakta/%s_bin.1" % S, "./minor/%s" % S,
                 "./phava/%s" % S, "./mijamp/%s" % S]
    want += ["./gtdbtk", "./checkm2", "./sv", "./snv"]
    # only what the finished run had (min_search/<sample> exists only for searched samples)
    want = [w for w in want if w[2:] in fin or any(k.startswith(w[2:] + "/") for k in fin)]
    missing = [w for w in want if w not in listing]
    check("move_aside_moved_listed_items", not missing, "%d of %d items that existed moved; missing: %s" % (
        len(want) - len(missing), len(want), missing))
    left = [k for k in moved if any(k.startswith(w[2:] + "/") or k == w[2:] for w in want)]
    check("move_aside_nothing_left_in_place", not left, left[:5])
    kept = [k for k in fin if k in moved and fin[k] == moved[k]]
    check("move_aside_rest_untouched", all(fin[k] == moved[k] for k in moved if k in fin),
          "%d files untouched" % len(kept))
    # 3. after s07-s12: organized copies and consensus as in the filter arm
    plass_after = sorted(k for k in after if plass_re.search(k))
    same_as_filter = [k for k in plass_after if (F / k).is_file() and
                      hashlib.sha256((F / k).read_bytes()).hexdigest() == after[k]]
    check("plassembler_copies_as_filter_arm", plass_after and len(same_as_filter) == len(plass_after) and
          sorted(str(p.relative_to(F)) for p in F.glob("autocycler/assemblies_fasta/*/*_plassembler_*.fasta")) == plass_after,
          "%d/%d Plassembler copies identical to the filter arm" % (len(same_as_filter), len(plass_after)))
    short_left = [k for k in plass_after if any(len(s) <= a.threshold for s in seqs(run / k))]
    check("no_short_plassembler_contigs_left", not short_left, short_left)
    others = [k for k in fin if k.startswith("autocycler/assemblies_fasta/") and not plass_re.search(k)]
    check("other_copies_untouched", all(after.get(k) == fin[k] for k in others), "%d copies of other assemblers" % len(others))
    refilter = re.findall(r"\[INFO\] s07_organize (\S+) holds \d+ Plassembler contigs .* refiltering", ev1)
    dropped = re.findall(r"\[OK\] s07_organize (\S+): Plassembler contigs of %d bp or less dropped: (\d+) of (\d+) \((\d+) bp\)"
                         % a.threshold, ev1)
    check("refilter_logged", sorted(refilter) == sorted(w[0] for w in warns),
          "refiltered %d copies; dropped per copy: %s" % (len(refilter), "; ".join("%s %s of %s (%s bp)" % d for d in dropped)))
    for S in samples:
        fa = run / "autocycler" / S / "consensus_assembly.fasta"
        ff = F / "autocycler" / S / "consensus_assembly.fasta"
        col = run / "consensus" / ("%s.fasta" % S)
        check("consensus_as_filter_arm_%s" % S, seqset(fa) and seqset(fa) == seqset(ff) and seqset(col) == seqset(fa),
              "final %s / filter arm %s / collected %s" % (seqset(fa)[:12], seqset(ff)[:12], seqset(col)[:12]))
    archived = [k for k in after if k.endswith("stand_in.txt") and k.startswith("before_plassembler_filter_")]
    stand = [k for k in after if k.endswith("stand_in.txt") and not k.startswith("before_plassembler_filter_")]
    check("later_stage_outputs_gone", not stand and len(archived) == 9 * len(samples) + 4,
          "%d stand-ins moved to the archive folder, %d left in place %s" % (len(archived), len(stand), stand[:5]))
    with open(a.out, "w") as fh:
        fh.write("check\tresult\tdetail\n")
        for r in RESULTS:
            fh.write("%s\t%s\t%s\n" % r)
    n = sum(1 for r in RESULTS if r[1] == "FAIL")
    print("%d checks, %d failed" % (len(RESULTS), n))
    return 1 if n else 0


if __name__ == "__main__":
    raise SystemExit(main())
