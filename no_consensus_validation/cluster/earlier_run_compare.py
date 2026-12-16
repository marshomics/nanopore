#!/usr/bin/env python3
"""Comparison of the two copies of earlier_run_copy.sge after their stages s14 to s20 have run.
"new": README "A run made before this version" with the tree under test; "old": the control (same steps, earlier
tree, gtdbtk/ moved aside too). Prints one PASS/FAIL line per claim, then details. With checkm2_repeat.sge's log, a
genome's CheckM2 completeness or contamination may differ between the copies when two CheckM2 runs on the same input
also give it differently.
usage: earlier_run_compare.py <r3 folder> <run folder> <sample> [checkm2_repeat.log]   (exit 0 when every claim passes)"""
import ast
import csv
import hashlib
import os
import re
import subprocess
import sys

csv.field_size_limit(1 << 30)


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()[:16]


def table(p, key):
    if not os.path.isfile(p):
        return {}
    with open(p, newline='') as fh:
        return {r[key]: r for r in csv.DictReader(fh, delimiter='\t')}


def gtdbtk_rows(out):
    rows = {}
    for f in ('gtdbtk.ar53.summary.tsv', 'gtdbtk.bac120.summary.tsv'):
        rows.update({k: v['classification'] for k, v in table(os.path.join(out, f), 'user_genome').items()})
    return rows


def new_events(X, listing):
    """pipeline.log lines written after the copy (the copy's size of pipeline.log is in the listing)."""
    size = 0
    for line in open(listing):
        t, s, _, p = line.rstrip('\n').split(' ', 3)
        if p == 'pipeline.log':
            size = int(s)
    with open(os.path.join(X, 'pipeline.log'), 'rb') as fh:
        fh.seek(size)
        return fh.read().decode(errors='replace').splitlines()


def fasta_stats(p):
    n = bp = 0
    for line in open(p):
        if line.startswith('>'):
            n += 1
        else:
            bp += len(line.strip())
    return n, bp


REPEAT = sys.argv[4] if len(sys.argv) > 4 else None


def main():
    T3, RUN, S = sys.argv[1], sys.argv[2], sys.argv[3]
    X = {a: os.path.join(T3, a, 'run') for a in ('new', 'old')}
    res, det = [], []

    def claim(ok, text):
        res.append((bool(ok), text))

    # the README's first block
    sel = {a: open(os.path.join(T3, a, 'block1.out')).read().split() for a in X}
    arch = {a: sorted(d for d in os.listdir(X[a]) if d.startswith('before_no_consensus_')) for a in X}
    moved = {}
    for a in X:
        if len(arch[a]) != 1:
            moved[a] = None
            continue
        A = os.path.join(X[a], arch[a][0])
        moved[a] = sorted(os.listdir(A)) + [f'{d}/{e}' for d in ('bins', 'meta_flye') if os.path.isdir(os.path.join(A, d))
                                            for e in sorted(os.listdir(os.path.join(A, d)))]
    claim(all(sel[a] == [S] for a in X), f'the first block selects {S} only in both copies: {sel}')
    want = ['bins', 'checkm2', 'meta_flye', f'bins/{S}', f'meta_flye/{S}']
    claim(moved['new'] == want and moved['old'] == ['bins', 'checkm2', 'gtdbtk', 'meta_flye', f'bins/{S}', f'meta_flye/{S}'],
          f'moved aside: new {moved["new"]}; old {moved["old"]} (gtdbtk by the control only)')
    ev = {a: new_events(X[a], os.path.join(T3, a, 'listing_copied.txt')) for a in X}
    for a in X:
        ends = [re.sub(r'^\S+ ', '', l) for l in ev[a] if re.search(r'\[(DONE|FAIL)\] s(1[4-9]|20)_', l)]
        det.append(f'{a}: stage ends: {" | ".join(ends)}')
        det.append(f'{a}: {S} events: ' + ' | '.join(re.sub(r'^\S+ ', '', l) for l in ev[a] if S in l)[:3000])
    stages = ['s14_meta_assemble', 's15_bin', 's16_classify', 's17_checkm2', 's18_annotate', 's19_aggregate', 's20_report']
    for a in X:
        ok = all(any(re.search(rf'\[DONE\] {st}(_ctl)? stage finished', l) for l in ev[a]) for st in stages)
        fails = [l for l in ev[a] if '[FAIL]' in l]
        claim(ok and not fails, f'{a}: s14 to s20 each finished (DONE) and no FAIL line ({len(fails)} FAIL lines)')
    # s14 and s15 for the sample
    n14 = [l for l in ev['new'] if 's14_meta_assemble' in l and S in l]
    m = [re.search(r'starting flye --meta on (\d+) filtered reads \(no consensus\) \((\d+) bp\)', l) for l in n14]
    m = [x for x in m if x]
    reads_txt = open(os.path.join(X['new'], 'meta_flye', S, 'reads.txt')).read().strip() if os.path.isfile(os.path.join(X['new'], 'meta_flye', S, 'reads.txt')) else ''
    fr = os.path.join(X['new'], 'fastq_filtered', f'{S}.fastq')
    nreads = sum(1 for _ in open(fr)) // 4
    claim(m and int(m[0].group(1)) == nreads and reads_txt == fr,
          f'new: s14 assembled all {nreads} filtered reads of {S} ({m[0].group(1) if m else "?"} reads, {m[0].group(2) if m else "?"} bp in its log); reads.txt names {reads_txt}')
    asm = os.path.join(X['new'], 'meta_flye', S, 'assembly.fasta')
    bins = sorted(f for f in os.listdir(os.path.join(X['new'], 'bins', S)) if f.endswith('.fa')) if os.path.isdir(os.path.join(X['new'], 'bins', S)) else []
    claim(os.path.isfile(asm) and bins and os.path.isfile(os.path.join(X['new'], 'bins', S, '.binning_done')),
          f'new: assembly {fasta_stats(asm) if os.path.isfile(asm) else None} (contigs, bp), {len(bins)} bins with .binning_done: '
          + ', '.join(f'{b} {fasta_stats(os.path.join(X["new"], "bins", S, b))}' for b in bins))
    s15 = [l for l in ev['new'] if 's15_bin' in l and S in l]
    claim(any(f'mapping the reads s14 assembled ({fr})' in l for l in s15), 'new: s15 mapped the reads s14 assembled for depth')
    mk = os.path.join(X['old'], 'meta_flye', S, '.skipped_low_reads')
    old_marker = open(mk).read().strip() if os.path.isfile(mk) else None
    old_bins = [f for f in os.listdir(os.path.join(X['old'], 'bins', S)) if f.endswith('.fa')] if os.path.isdir(os.path.join(X['old'], 'bins', S)) else []
    claim(old_marker == 'no unmapped reads' and not old_bins, f'old (control): {S} gets the marker "{old_marker}" again and {len(old_bins)} bins')
    # s16
    gt = {a: gtdbtk_rows(os.path.join(X[a], 'gtdbtk', 'output')) for a in X}
    nb = [b[:-3] for b in bins]
    aside = [d for d in os.listdir(os.path.join(X['new'], 'gtdbtk')) if d.startswith('output_incomplete_')]
    claim(all(b in gt['new'] for b in nb) and aside, f'new: s16 moved the earlier output aside ({aside}) and classified the {len(nb)} new bins: '
          + '; '.join(f'{b}: {gt["new"].get(b, "-")}' for b in nb))
    common = sorted(set(gt['new']) & set(gt['old']))
    dif = [g for g in common if gt['new'][g] != gt['old'][g]]
    claim(set(gt['new']) - set(gt['old']) == set(nb) and not set(gt['old']) - set(gt['new']) and not dif,
          f'GTDB-Tk: the {len(common)} genomes of both copies have the same classification ({len(dif)} differ: {dif}); only the new bins are added')
    # s17; with checkm2_repeat.sge's log, a genome whose values CheckM2 itself gives differently in two runs on the
    # same input may differ between the copies
    varying = set()
    if REPEAT:
        for line in open(REPEAT):
            m = re.match(r"# two runs on the same \d+ genomes differ for: (\[.*?\]); on the same \d+: (\[.*?\])", line)
            if m:
                varying = set(ast.literal_eval(m.group(1))) | set(ast.literal_eval(m.group(2)))
    ck = {a: table(os.path.join(X[a], 'checkm2', 'output', 'quality_report.tsv'), 'Name') for a in X}
    cdif = [g for g in sorted(set(ck['new']) & set(ck['old'])) if (ck['new'][g]['Completeness'], ck['new'][g]['Contamination']) != (ck['old'][g]['Completeness'], ck['old'][g]['Contamination'])]
    cvals = '; '.join(f'{g} {ck["old"][g]["Completeness"]}/{ck["old"][g]["Contamination"]} (old) {ck["new"][g]["Completeness"]}/{ck["new"][g]["Contamination"]} (new)' for g in cdif)
    claim(all(b in ck['new'] for b in nb) and set(ck['new']) - set(ck['old']) == set(nb) and set(cdif) <= varying,
          f'CheckM2: new bins assessed (' + '; '.join(f'{b}: {ck["new"].get(b, {}).get("Completeness")}/{ck["new"].get(b, {}).get("Contamination")}' for b in nb)
          + f'); the {len(set(ck["new"]) & set(ck["old"]))} genomes of both copies have the same completeness and contamination '
          + f'({len(cdif)} differ: {cvals or "none"}' + (f'; two CheckM2 runs on the same input differ for {sorted(varying)}' if REPEAT else '') + ')')
    # s18
    s18 = [l for l in ev['new'] if 's18_annotate' in l]
    ann = [b for b in nb if os.path.isdir(os.path.join(X['new'], 'bakta', b)) and any(f.endswith(('.gff3', '.gff')) for f in os.listdir(os.path.join(X['new'], 'bakta', b)))]
    skip18 = [l for l in s18 if '[SKIP]' in l]
    claim(len(ann) == len(nb), f'new: s18 annotated the {len(ann)} of {len(nb)} new bins; {len(skip18)} SKIP lines (genomes with output)')
    det.append('new s18 lines other than SKIP: ' + ' | '.join(re.sub(r'^\S+ ', '', l) for l in s18 if '[SKIP]' not in l)[:3000])
    # s19 metrics and notes
    mt = {a: table(os.path.join(X[a], 'reports', 'metrics.tsv'), 'genome_id') for a in X}
    keys = sorted((set(mt['new']) | set(mt['old'])) - {S} - set(nb))
    mdif = {}
    for g in keys:
        r1, r2 = mt['new'].get(g), mt['old'].get(g)
        if r1 != r2:
            mdif[g] = sorted(k for k in set(r1 or {}) | set(r2 or {}) if (r1 or {}).get(k) != (r2 or {}).get(k))
    claim(all(g in varying and set(cols) <= {'completeness', 'contamination'} for g, cols in mdif.items()),
          f'metrics.tsv: the {len(keys)} rows of the other genomes are the same in both copies ({len(mdif)} differ: {mdif}'
          + (', only in CheckM2 values that two CheckM2 runs on the same input give differently)' if mdif else ')'))
    srow = {a: mt[a].get(S, {}) for a in X}
    det.append(f'metrics row of {S}: new ' + str({k: srow['new'].get(k) for k in ('filtered_reads', 'genome_length_bp', 'meta_assembly_contigs', 'meta_assembly_length_bp', 'n_bins')})
               + ' old ' + str({k: srow['old'].get(k) for k in ('filtered_reads', 'genome_length_bp', 'meta_assembly_contigs', 'meta_assembly_length_bp', 'n_bins')}))
    claim(all(b in mt['new'] for b in nb), f'metrics.tsv: rows for the new bins: ' + '; '.join(f'{b} {mt["new"].get(b, {}).get("classification", "-")[-60:]}' for b in nb))
    nt = {}
    for a in X:
        p = os.path.join(X[a], 'reports', 'consensus_bin_notes.tsv')
        nt[a] = dict(l.split('\t', 1) for l in open(p).read().splitlines() if '\t' in l) if os.path.isfile(p) else {}
    # the samplesheet's genus of the sample, and the new bins GTDB-Tk puts in it (genus names without GTDB suffixes)
    gkey = lambda g: re.sub(r'_[A-Z]+$', '', re.sub(r'^g__', '', g.strip())).lower()
    genus = ''
    for line in open(os.path.join(T3, 'samplesheet.tsv')):
        f = line.rstrip('\r\n').split('\t')
        if len(f) > 3 and f[1] == S:
            genus = f[3]
    same = [b for b in nb if gkey(dict(x.split('__', 1) for x in gt['new'].get(b, '').split(';') if '__' in x).get('g', '')) == gkey(genus)]
    named = sorted(set(re.findall(r'(\S+_bin\.\d+) \(', nt['new'].get(S, ''))))
    claim(named == sorted(same) and S not in nt['old'] and {k: v for k, v in nt['new'].items() if k != S} == nt['old'],
          f'consensus_bin_notes.tsv: new bins of the samplesheet genus ({genus}): {same}; the note for {S} names {named} '
          f'(new only), the other notes are the same in both copies: {nt["new"].get(S, "-")[:400]}')
    # s20
    html = {a: open(os.path.join(X[a], 'reports', 'report.html'), errors='replace').read() for a in X}
    fr_n = int(srow['new'].get('filtered_reads') or 0)
    cell = f'all {fr_n:,} (no main assembly)'
    iso = 'probably the isolate (s19)'
    claim(cell in html['new'] and cell not in html['old'] and ((iso in html['new']) == bool(same)) and iso not in html['old'],
          f'report: the bins row of {S} reads "{cell}" (new only); "{iso}" appears in the new report {"(bins of the genus)" if same else "not at all (no bin of the genus)"}: {iso in html["new"]}')
    d = subprocess.run(['diff', os.path.join(X['old'], 'reports', 'report.html'), os.path.join(X['new'], 'reports', 'report.html')], capture_output=True, text=True).stdout
    det.append(f'report.html: {sum(1 for l in d.splitlines() if l[:1] in "<>")} differing lines (diff old new); lines of the new report that differ and do not name {S}: '
               + str([l[:200] for l in d.splitlines() if l.startswith('>') and S not in l][:12]))
    # bins of the other samples: as in the run
    bad = []
    nbins = 0
    for dp, _, fs in os.walk(os.path.join(RUN, 'bins')):
        for f in fs:
            if f.endswith('.fa') and not f.startswith(S + '_'):
                rel = os.path.relpath(os.path.join(dp, f), RUN)
                nbins += 1
                if not all(sha(os.path.join(X[a], rel)) == sha(os.path.join(RUN, rel)) for a in X):
                    bad.append(rel)
    claim(not bad, f'the {nbins} bins of the other samples are the run\'s in both copies ({len(bad)} differ)')
    # the run itself
    now = subprocess.run(f"cd '{RUN}' && find . -printf '%y %s %T@ %P\\n' | LC_ALL=C sort -k4", shell=True, capture_output=True, text=True).stdout
    before = open(os.path.join(T3, 'run_listing_before.txt')).read()
    claim(now == before, f'the run is unchanged: listing of {len(before.splitlines())} entries before the copies and now are {"identical" if now == before else "different"}')
    for ok, t in res:
        print(('PASS  ' if ok else 'FAIL  ') + t)
    print(f'{sum(ok for ok, _ in res)} of {len(res)} claims pass')
    for t in det:
        print('# ' + t)
    return 0 if all(ok for ok, _ in res) else 1


if __name__ == '__main__':
    sys.exit(main())
