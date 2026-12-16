#!/usr/bin/env python3
"""Claims checked on the copy of run 20250829_1136 after README "A run made before this version" with this version
(README "A bin as the consensus (s17b_bin_consensus)"; bin_consensus_validation/README.md). Every bound is set here,
before the comparison:
  - the reads s17b took as the bin's: within 1 % of the reads whose primary alignment in s15's depth.bam (all reads
    on the whole meta-assembly) is on the bin's contigs;
  - realised polishing depth within 10 % of polish_depth (100);
  - MIJAMP data.bed of a sample processed in this copy and in the earlier copy: only when mapped.bam (records) and
    genome.fasta are the same, and then the lines found on one side only at most 0.01 % of each side (two runs of
    MIJAMP's modkit pileup on one mapped.bam differed by up to 0.003 % in the earlier release's repeat);
  - CheckM2 values may differ from the earlier copy only for genomes that the earlier release's repeat
    (checkm2_repeat.log) found to vary on identical input.
Usage: e2e_compare.py --e2e DIR --his RUN --r3 RUN --sample S --species "Genus epithet" --since ISO-TIME
                      --checkm2-repeat LOG --samtools PATH --out FILE [--only B5+B6+B10]
                      exit 0 when every claim holds
"""
import argparse, csv, glob, hashlib, json, os, re, subprocess, sys

RES = []


def claim(gate, name, ok, detail=""):
    RES.append((gate, name, bool(ok), str(detail)))
    print(f"{'PASS' if ok else 'FAIL'}  {gate}  {name}" + (f"  [{detail}]" if detail else ""))


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def tsv(p):
    with open(p) as fh:
        r = list(csv.reader(fh, delimiter="\t"))
    return (r[0], [dict(zip(r[0], x)) for x in r[1:]]) if r else ([], [])


def lines(p):
    with open(p) as fh:
        return fh.read().splitlines()


def fasta(p):
    d, n = {}, None
    for l in lines(p):
        if l.startswith(">"):
            n = l[1:].split()[0]
            d[n] = []
        elif n is not None:
            d[n].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}


def files(d):
    out = {}
    for root, _, fs in os.walk(d):
        for f in fs:
            p = os.path.join(root, f)
            out[os.path.relpath(p, d)] = p
    return out


def same_files(a, b, big=50_000_000):
    """file set and content (sha256; size and mtime for files above `big`, which the copy keeps with cp -p)"""
    fa, fb = files(a), files(b)
    if set(fa) != set(fb):
        return False, f"only here {sorted(set(fa) - set(fb))[:4]}, only there {sorted(set(fb) - set(fa))[:4]}"
    bad = []
    for k in fa:
        sa, sb = os.stat(fa[k]), os.stat(fb[k])
        if sa.st_size > big:
            if (sa.st_size, int(sa.st_mtime)) != (sb.st_size, int(sb.st_mtime)):
                bad.append(k)
        elif sha(fa[k]) != sha(fb[k]):
            bad.append(k)
    return not bad, (f"differ: {bad[:4]}" if bad else f"{len(fa)} files")


def log_events(p, since):
    ev = []
    for l in lines(p):
        m = re.match(r"(\S+) \[(\w+)\] (\S+) (.*)$", l)
        if m and m.group(1) >= since:
            ev.append(m.groups())
    return ev


def gtdb_rows(d):
    rows = {}
    for f in sorted(glob.glob(os.path.join(d, "gtdbtk.*.summary.tsv"))):
        for r in tsv(f)[1]:
            rows[r["user_genome"]] = (os.path.basename(f), r)
    return rows


def main():
    ap = argparse.ArgumentParser()
    for k in ("--e2e", "--his", "--r3", "--sample", "--species", "--since", "--checkm2-repeat", "--samtools", "--out"):
        ap.add_argument(k, required=True)
    ap.add_argument("--only", default="all", help="gates separated by + or , (B5 and B6 always run), e.g. B5+B6+B10")
    a = ap.parse_args()
    gate_on = lambda g: a.only == "all" or g in re.split(r"[,+]", a.only)
    E, HIS, R3, S = a.e2e, a.his, a.r3, a.sample
    X = os.path.join(E, "run")
    SB, SA = os.path.join(E, "snap_before_s17b"), os.path.join(E, "snap_after_s17b")
    A = sorted(glob.glob(os.path.join(X, "before_no_consensus_*")))[0]
    samples = [r["sample"] for r in tsv(os.path.join(E, "samplesheet.tsv"))[1]]
    others = [s for s in samples if s != S]
    st = a.samtools
    genus, epithet = a.species.split()

    # ---------------- B5: what s17b installed
    gb = gtdb_rows(SB)
    cand = [g for g, (f, r) in gb.items() if g.startswith(S + "_bin.") and f"s__{genus} {epithet}" in r["classification"]]
    claim("B5", f"exactly one bin of {S} is {a.species} in the GTDB-Tk summaries s17b read", len(cand) == 1, cand)
    BIN = cand[0] if cand else ""
    bf = fasta(os.path.join(X, "bins", S, BIN + ".fa")) if BIN else {}
    blen = sum(len(v) for v in bf.values())
    claim("B5", f"{BIN}: {len(bf)} contigs, {blen:,} bp", len(bf) == 3 and blen == 2063602)
    _, summ = tsv(os.path.join(X, "bin_consensus", "summary.tsv"))
    dec = {r["sample"]: r for r in summ}
    claim("B5", f"bin_consensus/summary.tsv: {S} installed with {BIN}",
          dec.get(S, {}).get("decision") == "installed" and dec[S].get("bin") == BIN, dec.get(S))
    claim("B5", f"bin_consensus/summary.tsv: the other {len(others)} samples has_consensus, nothing else installed",
          set(dec) == set(samples) and all(dec[s]["decision"] == "has_consensus" for s in others),
          {s: dec.get(s, {}).get("decision") for s in samples if dec.get(s, {}).get("decision") != "has_consensus"})
    pi = json.load(open(os.path.join(X, "polish", S, "info.json")))
    bi = json.load(open(os.path.join(X, "bin_consensus", S, "info.json")))
    rel = abs(pi["polished_length"] - pi["draft_length"]) / pi["draft_length"]
    claim("B5", f"polish/{S}/info.json: {pi.get('rounds')} passes, method {pi.get('assembly_method')}, length "
          f"{pi['draft_length']:,} -> {pi['polished_length']:,} bp ({rel * 100:.4f} %), round changes {pi.get('round_changes')}",
          pi.get("rounds") == 2 and pi.get("assembly_method") == "bin" and rel <= 0.001 and pi["draft_length"] == blen)
    dr, dt = float(pi["depth_realised"]), float(pi["depth_target"])
    claim("B5", f"polishing depth realised {dr}x of {dt:g}x (within 10 %)", abs(dr - dt) <= 0.1 * dt and dt == 100)
    # reads of the bin: s17b's selection against the primary alignments on the bin's contigs in s15's depth.bam
    names = set(bf)
    p = subprocess.run(f"{st} view -F 0x904 {os.path.join(X, 'bins', S, 'depth.bam')} | cut -f3 | sort | uniq -c",
                       shell=True, capture_output=True, text=True)
    n_depth = sum(int(l.split()[0]) for l in p.stdout.splitlines() if l.split()[1] in names)
    n_sel = int(bi.get("bin_reads", {}).get("names", -1))
    claim("B5", f"reads taken as the bin's: {n_sel:,}; primary alignments on its contigs in s15's depth.bam: {n_depth:,} "
          f"({(n_sel - n_depth) / max(1, n_depth) * 100:+.2f} %)", n_depth > 0 and abs(n_sel - n_depth) <= 0.01 * n_depth)

    # ---------------- B6: the installed genome, its mapping, its CheckM2 and GTDB-Tk rows
    cons = os.path.join(X, "consensus", S + ".fasta")
    cs = sha(cons)
    claim("B6", f"consensus/{S}.fasta sha256 {cs[:16]} = installed_sha256 = polished_sha256 of polish/{S}/info.json",
          cs == pi.get("installed_sha256") == pi.get("polished_sha256"))
    md = os.path.join(X, "mapping", S)
    need = ["mapped.bam", "mapped.bam.bai", "flagstat.txt", "unmapped.fastq", ".mapping_done"]
    claim("B6", f"mapping/{S}: {', '.join(need)}", all(os.path.exists(os.path.join(md, f)) for f in need),
          [f for f in need if not os.path.exists(os.path.join(md, f))])
    hdr = subprocess.run([st, "view", "-H", os.path.join(md, "mapped.bam")], capture_output=True, text=True).stdout
    sq = {m.group(1): int(m.group(2)) for m in re.finditer(r"@SQ\tSN:(\S+)\tLN:(\d+)", hdr)}
    cf = fasta(cons)
    claim("B6", "mapped.bam's references are the installed genome's contigs", sq == {k: len(v) for k, v in cf.items()}, sq)
    nrec = int(subprocess.run([st, "view", "-c", os.path.join(md, "mapped.bam")], capture_output=True, text=True).stdout)
    claim("B6", f"flagstat total = BAM records ({nrec:,})", lines(os.path.join(md, "flagstat.txt"))[0].split()[0] == str(nrec))

    def map_block(lines_, i0):
        """the commands from the minimap2 line at or after i0 to its samtools fastq line, with continuation lines"""
        i = next(k for k in range(i0, len(lines_)) if lines_[k].strip().startswith("minimap2 "))
        j = next(k for k in range(i, len(lines_)) if "samtools fastq -f 4" in lines_[k])
        keep = [l.strip().rstrip("\\").strip() for l in lines_[i:j + 1]
                if re.match(r"\s*(minimap2 |\| samtools sort|samtools index|samtools flagstat|samtools fastq|/)", l)]
        return keep
    def norm(cmds, sample=None):
        out, thr = [], set()
        for l in cmds:
            thr |= set(re.findall(r"(?:-t|-@) (\d+)", l))
            if sample:
                l = l.replace(f"/{sample}/", "/$S/").replace(f"/{sample}.", "/$S.")
            out.append(re.sub(r"(-t|-@) \d+", r"\1 N", l))
        return out, sorted(thr)
    one = others[0]
    l13 = open(os.path.join(X, "submit_scripts", "s13_map_reads.sh")).read().splitlines()
    k13 = next(k for k, l in enumerate(l13) if f"/mapping/{one}/mapped.bam -" in l)
    k13 = max(k for k in range(k13) if l13[k].strip().startswith("minimap2 "))
    s13_one, t13 = norm(map_block(l13, k13), one)
    l17 = open(os.path.join(X, "submit_scripts", "s17b_bin_consensus.sh")).read().splitlines()
    k17 = next(k for k, l in enumerate(l17) if l.startswith("map_consensus() {"))
    s17_map, t17 = norm(map_block(l17, k17))
    claim("B6", f"s17b maps with s13's commands: minimap2 -ax map-ont, samtools sort, index, flagstat, fastq -f 4 "
          f"({len(s13_one)} lines; thread counts aside: s13 {t13}, s17b {t17})",
          s13_one and s13_one == s17_map and any("minimap2 -ax map-ont" in l for l in s17_map), (s13_one, s17_map))
    hb, cb = tsv(os.path.join(SB, "quality_report.tsv"))
    ha, ca = tsv(os.path.join(SA, "quality_report.tsv"))
    hf, cfin = tsv(os.path.join(X, "checkm2", "output", "quality_report.tsv"))
    before = {r["Name"]: r for r in cb}
    after = {r["Name"]: r for r in ca}
    claim("B6", "CheckM2 report: header kept, every row of before s17b unchanged, one row added",
          hb == ha and all(after.get(k) == v for k, v in before.items()) and set(after) - set(before) == {S}, sorted(set(after) - set(before)))
    ro = after.get(S, {})
    claim("B6", f"CheckM2 of the installed genome: {ro.get('Completeness')} % complete, {ro.get('Contamination')} % "
          f"contamination (bin before polishing: {before.get(BIN, {}).get('Completeness')}/{before.get(BIN, {}).get('Contamination')})",
          ro and float(ro["Completeness"]) >= 90 and float(ro["Contamination"]) <= 2)
    claim("B6", "CheckM2 report unchanged after s17b (final = snapshot after s17b)", (hf, cfin) == (ha, ca))
    ga = gtdb_rows(SA)
    gfin = gtdb_rows(os.path.join(X, "gtdbtk", "output"))
    new = sorted(set(ga) - set(gb))
    claim("B6", "GTDB-Tk summaries: every row of before s17b unchanged, one row added", new == [S] and all(ga.get(k) == v for k, v in gb.items()), new)
    if S in ga and BIN in gb:
        fs, rs = ga[S]
        fb, rb = gb[BIN]
        want = dict(rb, user_genome=S, note=f"classification of {BIN} before polishing (s17b_bin_consensus); " + rb.get("note", ""))
        claim("B6", f"{S}'s row is {BIN}'s ({rb['classification'].split(';')[-1]}) with the provenance note, in {fs}",
              fs == fb and rs == want, (rs.get("note"), rs.get("classification")))
    claim("B6", "GTDB-Tk summaries unchanged after s17b (final = snapshot after s17b)", gfin == ga)

    ev = log_events(os.path.join(X, "pipeline.log"), a.since)
    # ---------------- B7: the later stages
    if gate_on("B7"):
        bd = os.path.join(X, "bakta", S)
        got = [f for f in (f"{S}.gff", f"{S}.faa", f"{S}.gbk", f"{S}.fna") if os.path.getsize(os.path.join(bd, f)) > 0] if os.path.isdir(bd) else []
        claim("B7", f"bakta/{S}/ holds the annotation ({', '.join(got)})", len(got) == 4)
        ph, plan = tsv(os.path.join(X, "bakta", "annotation_plan.tsv"))
        prow = [r for r in plan if S in r.values()]
        pr = prow[0] if prow else {}
        txt = "\t".join(pr.values())
        ssrow = {r["sample"]: r for r in tsv(os.path.join(E, "samplesheet.tsv"))[1]}.get(S, {})
        src = ssrow.get("reference_proteins", "")
        prepared = pr.get("proteins", "")
        expect_name, nsrc, nprep = "", 0, 0
        if src and os.path.exists(src):
            st_ = os.stat(src)
            key_ = f"{os.path.realpath(src)}:{st_.st_size}:{st_.st_mtime_ns}"
            expect_name = f"{os.path.splitext(os.path.basename(src))[0]}.{hashlib.md5(key_.encode()).hexdigest()[:10]}.prokka.faa"
            nsrc = sum(1 for l in open(src) if l.startswith(">"))
        if prepared and os.path.exists(prepared):
            nprep = sum(1 for l in open(prepared) if l.startswith(">"))
        claim("B7", f"annotation plan row of {S}: tool {pr.get('tool')}, {pr.get('domain')}, proteins {os.path.basename(prepared)} "
              f"made from the samplesheet's {src} ({nsrc} proteins there, {nprep} in the copy), source {pr.get('proteins_source')}",
              len(prow) == 1 and pr.get("tool") == "prokka" and pr.get("domain") == "Archaea" and expect_name
              and os.path.basename(prepared) == expect_name and pr.get("proteins_source", "").startswith("samplesheet"))
        lg = open(os.path.join(bd, f"{S}.log")).read() if os.path.exists(os.path.join(bd, f"{S}.log")) else ""
        m = re.search(r"--proteins (\S+)", lg) or re.search(r"Using custom (\S+) database|proteins[=:]\s*(\S+)", lg)
        claim("B7", f"Prokka's log names the proteins and the kingdom ({(m.group(0) if m else 'no --proteins')[:160]})",
              m is not None and re.search(r"--kingdom Archaea", lg) is not None)
        claim("B7", f"{BIN} is not annotated (no bakta/{BIN}/, not in the plan) and is listed as installed",
              not os.path.exists(os.path.join(X, "bakta", BIN)) and not any(BIN in r.values() for r in plan)
              and BIN in open(os.path.join(X, "bakta", "bins_installed_as_consensus.tsv")).read())
        claim("B7", f"s18_annotate logged a SKIP for {BIN}", any(e[1] == "SKIP" and e[2] == "s18_annotate" and BIN in e[3] for e in ev))
        ss = tsv(os.path.join(X, "sv", "sample_summary.tsv"))[1]
        outs = {
            "s18b_sv": any(r.get("sample") == S for r in ss) and os.path.isdir(os.path.join(X, "sv", S)),
            "s18c_snv": os.path.exists(os.path.join(X, "snv", f"self__{S}", ".done")),
            "s18d_minor": os.path.exists(os.path.join(X, "minor", S, ".done")),
            "s18e_phava": os.path.exists(os.path.join(X, "phava", S, ".done")),
            "s21_mijamp": os.path.exists(os.path.join(X, "mijamp", S, "data.bed")) and os.path.getsize(os.path.join(X, "mijamp", S, "data.bed")) > 0,
        }
        claim("B7", f"results for {S} from s18b, s18c, s18d, s18e and s21", all(outs.values()), outs)
        late = ("s18_annotate", "s18b_sv", "s18c_snv", "s18d_minor", "s18e_phava", "s19_aggregate", "s20_report", "s21_mijamp")
        bad = [e for e in ev if e[1] in ("WARN", "FAIL") and e[2] in late and S in e[3]
               and re.search(r"consensus|mapping|mapped|missing|no genome", e[3], re.I) and BIN not in e[3]]
        claim("B7", f"no WARN or FAIL of s18 to s21 about {S}'s consensus or mapping", not bad, [b[3][:160] for b in bad[:3]])
        mj = [s for s in samples if os.path.exists(os.path.join(X, "mijamp", s, "data.bed")) and os.path.getsize(os.path.join(X, "mijamp", s, "data.bed")) > 0]
        claim("B7", f"MIJAMP data.bed for {len(mj)} of {len(samples)} samples", len(mj) == len(samples), sorted(set(samples) - set(mj)))

    # ---------------- B8: the other samples
    if gate_on("B8"):
        d1 = [s for s in others if sha(os.path.join(X, "consensus", s + ".fasta")) != sha(os.path.join(HIS, "consensus", s + ".fasta"))]
        claim("B8", f"consensus FASTA of the {len(others)} others = the run's", not d1, d1)
        d2 = [s for s in others if open(os.path.join(X, "mapping", s, "flagstat.txt")).read() != open(os.path.join(HIS, "mapping", s, "flagstat.txt")).read()]
        claim("B8", "s13 flagstat of the others = the run's", not d2, d2)
        g3 = gtdb_rows(os.path.join(R3, "gtdbtk", "output"))
        keys = [g for g in gfin if not g.startswith(S)]
        d3 = [g for g in keys if g not in g3 or g3[g][1]["classification"] != gfin[g][1]["classification"]]
        claim("B8", f"GTDB-Tk classification of the {len(keys)} genomes of the others = the earlier copy's", not d3 and len(keys) == len([g for g in g3 if not g.startswith(S)]), d3)
        gens = sorted(d for d in os.listdir(os.path.join(HIS, "bakta")) if os.path.isdir(os.path.join(HIS, "bakta", d)) and not d.startswith(S) and d != "proteins_prepared")
        d4 = []
        for g in gens:
            ok, why = same_files(os.path.join(X, "bakta", g), os.path.join(HIS, "bakta", g))
            if not ok:
                d4.append((g, why))
        newdirs = sorted(d for d in os.listdir(os.path.join(X, "bakta")) if os.path.isdir(os.path.join(X, "bakta", d)) and d not in gens and d != "proteins_prepared")
        claim("B8", f"annotation of the {len(gens)} genomes of the others = the run's (every file); new: {newdirs}", not d4 and all(d.startswith(S) for d in newdirs), d4[:3])
        d5 = []
        for stg in ("minor", "phava"):
            for s in others:
                if os.path.isdir(os.path.join(HIS, stg, s)):
                    ok, why = same_files(os.path.join(X, stg, s), os.path.join(HIS, stg, s))
                    if not ok:
                        d5.append((stg, s, why))
        claim("B8", "minority-variant and PhaVa results of the others = the run's", not d5, d5[:3])
        done_his = sorted(s for s in others if os.path.exists(os.path.join(HIS, "mijamp", s, "data.bed")))
        d6 = [s for s in done_his if not same_files(os.path.join(X, "mijamp", s), os.path.join(HIS, "mijamp", s))[0]]
        claim("B8", f"MIJAMP of the {len(done_his)} samples the run had finished: kept as they were", not d6, d6)
        rest = [s for s in others if s not in done_his]
        rows = []
        for s in rest:
            mx, mr = os.path.join(X, "mijamp", s), os.path.join(R3, "mijamp", s)
            gf = sha(os.path.join(mx, "genome.fasta")) == sha(os.path.join(mr, "genome.fasta"))
            md5 = [subprocess.run(f"{st} view {os.path.join(m, 'mapped.bam')} | md5sum", shell=True, capture_output=True, text=True).stdout.split()[0] for m in (mx, mr)]
            bx, br = set(lines(os.path.join(mx, "data.bed"))), set(lines(os.path.join(mr, "data.bed")))
            ox, orr = len(bx - br), len(br - bx)
            rows.append((s, gf, md5[0] == md5[1], ox, orr, len(bx), len(br)))
        okm = all(r[1] and r[2] and r[3] <= 1e-4 * r[5] and r[4] <= 1e-4 * r[6] for r in rows)
        claim("B8", f"MIJAMP of the {len(rest)} samples processed here and in the earlier copy: same genome and mapped.bam "
              f"records; data.bed lines on one side only at most {max([max(r[3], r[4]) for r in rows] or [0])} "
              f"(of {min([min(r[5], r[6]) for r in rows] or [0]):,} or more)", okm and len(rest) == len(others) - len(done_his),
              [r for r in rows if not (r[1] and r[2])] or "")
        hs, his_ev = tsv(os.path.join(A, "sv", "events.tsv"))
        xs, x_ev = tsv(os.path.join(X, "sv", "events.tsv"))
        key = lambda r: tuple(r.items())
        eo = sorted(key(r) for r in x_ev if r["sample"] != S)
        eh = sorted(key(r) for r in his_ev if r["sample"] != S)
        claim("B8", f"SV events of the others ({len(eh)}) = the run's (every column); {S}: {sum(r['sample'] == S for r in x_ev)} events",
              hs == xs and eo == eh, f"{len(set(eo) ^ set(eh))} rows differ" if eo != eh else "")
        _, ssh = tsv(os.path.join(A, "sv", "sample_summary.tsv"))
        ss = tsv(os.path.join(X, "sv", "sample_summary.tsv"))[1]
        claim("B8", "SV sample summary of the others = the run's",
              sorted(key(r) for r in ss if r["sample"] != S) == sorted(key(r) for r in ssh if r["sample"] != S))
        rep = open(a.checkm2_repeat).read()
        m = re.search(r"two runs on the same \d+ genomes differ for: (\[[^\]]*\])", rep)
        vary = set(eval(m.group(1))) if m else set()
        c3 = {r["Name"]: r for r in tsv(os.path.join(R3, "checkm2", "output", "quality_report.tsv"))[1]}
        cx = {r["Name"]: r for r in cfin}
        gk = [g for g in cx if not g.startswith(S)]
        d8 = [g for g in gk if g not in c3 or (cx[g]["Completeness"], cx[g]["Contamination"]) != (c3[g]["Completeness"], c3[g]["Contamination"])]
        claim("B8", f"CheckM2 of the {len(gk)} genomes of the others = the earlier copy's, except where two runs on identical input "
              f"differ ({sorted(vary)}): differ {d8}", set(d8) <= vary and set(gk) <= set(c3))
        done_cmp = sorted(os.path.basename(os.path.dirname(p)) for p in glob.glob(os.path.join(HIS, "snv", "*", ".done")))
        d9 = [c for c in done_cmp if not same_files(os.path.join(X, "snv", c), os.path.join(HIS, "snv", c))[0]]
        sk = [c for c in done_cmp if not any(e[1] == "SKIP" and e[2] == "s18c_snv" and e[3].startswith(c + " (already done)") for e in ev)]
        newc = sorted(os.path.basename(os.path.dirname(p)) for p in glob.glob(os.path.join(X, "snv", "*", ".done")) if os.path.basename(os.path.dirname(p)) not in done_cmp)
        claim("B8", f"SNV: the {len(done_cmp)} comparisons done before were skipped and kept; new: {newc}",
              not d9 and not sk and all(S in c for c in newc) and newc, (d9[:3], sk[:3]))
        _, cmp_h = tsv(os.path.join(HIS, "snv", "comparisons.tsv"))
        _, cmp_x = tsv(os.path.join(X, "snv", "comparisons.tsv"))
        hx = {r["comparison"]: r for r in cmp_x}
        claim("B8", "SNV comparisons.tsv rows of the earlier comparisons unchanged",
              all(hx.get(r["comparison"]) == r for r in cmp_h if r["comparison"] in done_cmp))

    # ---------------- B10 (real data): what s17b changed in the copy
    if gate_on("B10"):
        def snap(d):
            ent = {}
            for l in lines(os.path.join(d, "entries.tsv")):
                y, size, mt, path = l.split("\t", 3)
                ent[path] = (y, size, mt)
            hashed = {}
            for l in lines(os.path.join(d, "sha256.tsv")):
                h, path = l.split("\t", 1)
                hashed[path] = h
            return ent, hashed
        eb, hb_ = snap(SB)
        ea, ha_ = snap(SA)
        changed = []
        for q in sorted(set(eb) | set(ea)):
            b, a_ = eb.get(q), ea.get(q)
            if b is None or a_ is None or b[0] != a_[0]:
                changed.append(q)                       # created, removed or of another type
            elif b[0] == "f" and (q in hb_ or q in ha_):
                if hb_.get(q) != ha_.get(q):
                    changed.append(q)                   # content (files up to 50 MB)
            elif b[0] == "f" and (b[1], b[2]) != (a_[1], a_[2]):
                changed.append(q)                       # size or time (larger files)
            elif b[0] == "l" and b != a_:
                changed.append(q)
        allowed = lambda q: (S in q or q.startswith(("bin_consensus", "stdout/")) or q in (
            "pipeline.log", "pipeline.log.lock", "polish/summary.tsv", "checkm2/output/quality_report.tsv",
            "gtdbtk/output/gtdbtk.ar53.summary.tsv", "gtdbtk/output/gtdbtk.bac120.summary.tsv"))
        bad = [q for q in changed if not allowed(q)]
        claim("B10", f"s17b changed or created {len(changed)} entries, all of {S}, its records, the three tables and the logs: "
              f"{sorted(set(q.split('/')[0] for q in changed))}", not bad, bad[:6])
        psx = {r["sample"]: r for r in tsv(os.path.join(X, "polish", "summary.tsv"))[1]}
        psh = {r["sample"]: r for r in tsv(os.path.join(HIS, "polish", "summary.tsv"))[1]}
        claim("B10", f"polish/summary.tsv: the rows of the others = the run's; {S}: {psx.get(S)}",
              all(psx.get(s) == psh.get(s) for s in others) and psx.get(S, {}).get("assembly_method") == "bin"
              and psx[S].get("passes") == "2")

    # ---------------- B9: provenance in metrics.tsv and the report
    if gate_on("B9"):
        mh, mrows = tsv(os.path.join(X, "reports", "metrics.tsv"))
        iso = [r for r in mrows if r.get("assembly_type") == "isolate_consensus" and r.get("sample") == S]
        claim("B9", f"metrics.tsv: last column source_bin; {S}'s isolate_consensus row: assembly_method "
              f"{iso[0].get('assembly_method') if iso else None}, source_bin {iso[0].get('source_bin') if iso else None}",
              mh and mh[-1] == "source_bin" and len(iso) == 1 and iso[0]["assembly_method"] == "bin" and iso[0]["source_bin"] == BIN)
        others_sb = [r for r in mrows if r.get("source_bin") and r.get("sample") != S]
        claim("B9", "metrics.tsv: no other row has a source_bin", not others_sb, [r.get("genome") for r in others_sb][:3])
        rh, rrows = tsv(os.path.join(X, "reports", "report_assembly.tsv"))
        ra = [r for r in rrows if r.get("sample") == S]
        claim("B9", f"report_assembly.tsv: {S} {ra[0] if ra else None}", ra and "bin" in ra[0].values() and BIN in ra[0].values())
        html = open(os.path.join(X, "reports", "report.html")).read()
        claim("B9", "report.html: 'bin (s17b)' in the assembly table", "bin (s17b)" in html)
        i0 = html.find('<section id="bins">')
        sec = html[i0:html.find("</section>", i0)] if i0 >= 0 else ""
        row = re.search(r"<tr><td>" + re.escape(S) + r"</td>(.*?)</tr>", sec, re.S)
        short = BIN[len(S) + 1:] if BIN.startswith(S + "_") else BIN
        claim("B9", f"report.html, bins section, {S}'s row: {short} marked 'installed as the consensus (s17b)'",
              row is not None and re.search(re.escape(short) + r":[^<]*installed as the consensus \(s17b\)", row.group(1)) is not None,
              re.sub(r"<[^>]+>", " | ", row.group(1))[:300] if row else "no row")
        claim("B9", f"report.html: the classification marked as {BIN}'s before polishing", f"(of {BIN} before polishing, s17b)" in html)
    with open(a.out, "w") as fh:
        fh.write("gate\tclaim\tresult\tdetail\n")
        for g, n, ok, d in RES:
            fh.write(f"{g}\t{n}\t{'PASS' if ok else 'FAIL'}\t{d}\n")
    nf = sum(1 for r in RES if not r[2])
    print(f"{len(RES) - nf} of {len(RES)} claims hold")
    sys.exit(1 if nf else 0)


if __name__ == "__main__":
    main()
