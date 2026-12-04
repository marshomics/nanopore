#!/usr/bin/env python3
"""CheckM2 inputs for the Autocycler sweep candidates of at least --min-fraction x genome_length (one per distinct
consensus), reproducibility of the run's consensus and s11b candidates, and Flye extras (G0393_i1 subsets by taxon and
by depth; shared sequence between the contigs of every Flye assembly)."""
import argparse, csv, hashlib, os, subprocess, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import min_search as ms
p = argparse.ArgumentParser()
p.add_argument("--base", required=True); p.add_argument("--samples", required=True); p.add_argument("--batch", required=True)
p.add_argument("--min-fraction", type=float, default=0.75); p.add_argument("--minimap2", required=True)
p.add_argument("--extras", action="store_true")
a = p.parse_args()
B = Path(a.base)
GL = dict(G0075_i4=2000000, G0174_i2=2000000, V356_i4=1800000, G0416_i3=2000000, G0391_i2=2000000, G0393_i1=2000000,
          G0349_i1=2000000, T002_E_coli=5000000)
inp = ms.reset_dir(B / "checkm2" / ("cand_input_%s" % a.batch))
seen, rows, repro = {}, [], []
for S in a.samples.split(","):
    for r in ms.read_tsv(B / "sweep" / S / "builds.tsv"):
        name = "%s__%s__c%s__m%s" % (S, r["set"], r["cutoff"], r["min_assemblies"])
        bases = int(ms.num(r["bases"], 0))
        if r["set"] == "orig" and r["cutoff"] == "0.2":
            ref = (B / "data" / S / "orig" / "consensus_assembly.fasta" if r["min_assemblies"] == "auto"
                   else B / "data" / S / "min_search" / ("m%s.fasta" % r["min_assemblies"]))
            repro.append({"sample": S, "build": name, "run_file": str(ref), "same_sha256": (ref.exists() and r["sha256"] == ms.sha256_of(ref)),
                          "run_file_exists": ref.exists()})
        if not r["sha256"] or bases < a.min_fraction * GL[S]:
            continue
        rows.append({"name": name, "sha256": r["sha256"], "checkm2_name": seen.get(r["sha256"], name)})
        if r["sha256"] in seen:
            continue
        seen[r["sha256"]] = name
        os.symlink(r["fasta"], str(inp / ("%s.fasta" % name)))
ms.write_tsv(B / "checkm2" / ("cand_map_%s.tsv" % a.batch), rows, ["name", "sha256", "checkm2_name"])
ms.write_tsv(B / "checkm2" / ("repro_%s.tsv" % a.batch), repro, ["sample", "build", "run_file", "run_file_exists", "same_sha256"])
print("candidates %d, distinct %d, reproducibility rows %d (same sha256: %d)" % (
    len(rows), len(seen), len(repro), sum(1 for x in repro if x["same_sha256"])))
if a.extras:
    # G0393_i1 Flye assemblies restricted to Methanocatella contigs (taxon panel) and to contigs of >= 50x depth
    taxa = ms.read_tsv(B / "assess" / "flye_contig_taxa.tsv")
    for V in ("all", "cov50"):
        fa = B / "flye" / "G0393_i1" / V / "assembly.fasta"
        recs = list(ms.read_fasta(fa))
        tx = {t["contig"]: t for t in taxa if t["sample"] == "G0393_i1" and t["variant"] == V}
        for label, keep in (("methanocatella", lambda t: t["taxon"] == "Methanocatella"),
                            ("depth50", lambda t: int(t["coverage"]) >= 50)):
            out = inp / ("G0393_i1__flye_%s__%s.fasta" % (V, label))
            n = 0
            with out.open("w") as fh:
                for name, seq in recs:
                    if keep(tx[name]):
                        fh.write(">%s\n%s\n" % (name, seq)); n += len(seq)
            print("G0393_i1 %s %s: %d bp" % (V, label, n))
    # shared sequence between contigs of each Flye assembly (as s11b measures a consensus)
    sh = []
    for S in GL:
        for V in ("all", "cov50"):
            fa = B / "flye" / S / V / "assembly.fasta"
            if fa.exists():
                m = ms.shared_sequence(fa, a.minimap2, 8)
                sh.append(dict(sample=S, variant=V, **(m or {})))
    ms.write_tsv(B / "assess" / "flye_shared.tsv", sh, ["sample", "variant", "shared_pairs", "shared_bp", "largest_shared"])
    print("shared:", [(x["sample"], x["variant"], x.get("shared_bp")) for x in sh])
