#!/usr/bin/env python3
"""Plassembler cluster counts of the s19 report on finished runs: the candidate parser (cluster GFAs,
falling back to the s09 log) against the HEAD parser (s09 log), each taken from an s19_aggregate.sh
its generator wrote; then the candidate with the s09 log removed, with the clustering folders
removed, and with every log section duplicated (HEAD on the duplicated log as positive control).
usage: count_test.py <candidate s19_aggregate.sh> <HEAD s19_aggregate.sh> <workdir> <out.json> <run root>..."""
import hashlib, json, re, shutil, sys
from pathlib import Path

CAND_S19, HEAD_S19, WORK, OUT = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4])
RUNS = [Path(p) for p in sys.argv[5:]]
SEC = re.compile(r'--autocycler_dir\s+\S+/([^/\s]+)\s*$')


def blob(p):
    d = Path(p).read_bytes()
    return hashlib.sha1(b'blob %d\0' % len(d) + d).hexdigest()


def parser(script):
    lines = Path(script).read_text().splitlines()
    i0 = next(i for i, l in enumerate(lines) if l.strip().startswith('def load_plassembler_clusters'))
    ind = len(lines[i0]) - len(lines[i0].lstrip())
    i1 = next(i for i in range(i0 + 1, len(lines))
              if lines[i].strip() and len(lines[i]) - len(lines[i].lstrip()) <= ind)
    code = '\n'.join(l[ind:] for l in lines[i0:i1])

    def run(root, samples):
        g = {'re': re, 'Path': Path, 'ROOT': Path(root), 'SAMPLES': list(samples)}
        exec(code, g)
        return g['load_plassembler_clusters']()
    return run


def log_sections(root, sample):
    """[clusters, Plassembler passing clusters] per clustering section of the sample in the log."""
    log = Path(root) / 'stdout' / 's09_cluster.log'
    secs, cur, inc, plass = [], None, False, False
    if not log.exists():
        return secs
    for line in log.read_text(errors='ignore').splitlines():
        s = line.strip()
        m = SEC.search(s)
        if m:
            cur = m.group(1)
            if cur == sample and (not secs or secs[-1][0] > 0):
                secs.append([0, 0])
            inc = plass = False
            continue
        if cur != sample or not secs:
            continue
        if re.match(r'^Cluster \d+:$', s):
            secs[-1][0] += 1
            inc, plass = True, False
        elif inc and '_plassembler_' in s:
            plass = True
        elif inc and s.startswith('passed QC'):
            secs[-1][1] += int(plass)
            inc = False
        elif inc and s.startswith('failed QC'):
            inc = False
    return secs


def gfa_count(root, sample):
    """qc_pass clusters with a path whose FN:Z: source file is a Plassembler assembly."""
    qc = Path(root) / 'autocycler' / sample / 'clustering' / 'qc_pass'
    n = 0
    for cdir in sorted(qc.glob('cluster_*')) if qc.is_dir() else []:
        gfa = cdir / '1_untrimmed.gfa'
        if gfa.is_file() and any(l.startswith('P\t') and re.search(r'\tFN:Z:\S*_plassembler_\d+\.fasta(\t|$)', l.rstrip('\n'))
                                 for l in open(gfa, errors='ignore')):
            n += 1
    return n


cand, head = parser(CAND_S19), parser(HEAD_S19)
out = {'code': {'cand_s19': blob(CAND_S19), 'head_s19': blob(HEAD_S19)}, 'runs': []}
if WORK.exists():
    shutil.rmtree(WORK)
for k, root in enumerate(RUNS):
    clu = sorted(p.parent.name for p in (root / 'autocycler').glob('*/clustering') if p.is_dir())
    logs = set()
    log = root / 'stdout' / 's09_cluster.log'
    if log.exists():
        logs = {m.group(1) for m in map(SEC.search, (l.strip() for l in log.read_text(errors='ignore').splitlines())) if m}
    samples = sorted(set(clu) | (logs & {p.name for p in (root / 'autocycler').iterdir() if p.is_dir()}))
    w = WORK / f'run{k}'
    nolog, noclu, dup = w / 'nolog', w / 'noclust', w / 'dup'
    for s in clu:
        (nolog / 'autocycler' / s).mkdir(parents=True, exist_ok=True)
        (nolog / 'autocycler' / s / 'clustering').symlink_to(root / 'autocycler' / s / 'clustering')
    for d in (noclu, dup):
        (d / 'stdout').mkdir(parents=True, exist_ok=True)
    if log.exists():
        (noclu / 'stdout' / 's09_cluster.log').symlink_to(log)
        text = log.read_text(errors='ignore')
        (dup / 'stdout' / 's09_cluster.log').write_text(text + ('' if text.endswith('\n') else '\n') + text)
    res = {'root': str(root), 'samples': []}
    c0, h0 = cand(root, samples), head(root, samples)
    c_nolog, c_noclu, c_dup, h_dup = cand(nolog, samples), cand(noclu, samples), cand(dup, samples), head(dup, samples)
    for s in samples:
        res['samples'].append({'sample': s, 'has_clustering': s in clu, 'sections': log_sections(root, s),
                               'gfa_count': gfa_count(root, s) if s in clu else None,
                               'cand': c0.get(s), 'head': h0.get(s), 'cand_nolog': c_nolog.get(s),
                               'cand_noclust': c_noclu.get(s), 'cand_dup': c_dup.get(s), 'head_dup': h_dup.get(s)})
    out['runs'].append(res)
json.dump(out, open(OUT, 'w'), indent=1)
for r in out['runs']:
    print(r['root'], [(x['sample'], x['cand'], x['head'], len(x['sections'])) for x in r['samples']])
