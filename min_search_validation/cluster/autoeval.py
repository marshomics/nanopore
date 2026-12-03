"""Retrospective test of an automatic choice of --min_assemblies, one December-run isolate per call.
usage: autoeval.py <sample>   (writes <W>/autoeval/<sample>.json)
For every minimum from 2 to the automatic one: autocycler cluster on a copy of the sample's assembly graph, the
pipeline's s10/s11 commands (trim, resolve, combine), then consensus size, contigs, unitigs, fully_resolved, and pairs
of contigs sharing >= 5 kb (minimap2 asm5, -X). Also the December consensus itself and read-length statistics of the
filtered reads. The December run is only read (copies are made in <W>/autoeval/work, removed after each minimum)."""
import json, os, re, shutil, subprocess, sys, time
from pathlib import Path
S = sys.argv[1]
W = Path('/ebio/abt3_scratch/jmarsh/software/science/recluster')
R = Path('/ebio/abt3_scratch/<user>/output/20250430_1510')
AC = '/ebio/abt3_scratch/jmarsh/software/science/autocycler_env_test/env/bin/autocycler'
MM = '/tmp/global2/jmarsh/code/conda_envs/mmseqs/bin/minimap2'
OUT = W / 'autoeval'; WORK = OUT / 'work'; WORK.mkdir(parents=True, exist_ok=True)


def run(cmd):
    return subprocess.run(cmd, capture_output=True, text=True)


def fasta_lengths(p):
    out, name, n = [], None, 0
    for line in open(p):
        if line.startswith('>'):
            if name is not None:
                out.append((name, n))
            name, n = line[1:].strip(), 0
        else:
            n += len(line.strip())
    if name is not None:
        out.append((name, n))
    return out


def shared_5kb(fa):
    al = run([MM, '-t', '2', '-x', 'asm5', '-c', '-X', str(fa), str(fa)]).stdout.splitlines()
    return [[x[0], x[5], int(x[10])] for x in (l.split('\t') for l in al) if x[0] != x[5] and int(x[10]) >= 5000]


def describe(d):
    fa, y = d / 'consensus_assembly.fasta', d / 'consensus_assembly.yaml'
    if not fa.exists() or not fa.stat().st_size:
        return {'bases': 0, 'contigs': 0}
    lens = fasta_lengths(fa)
    yy = dict(re.findall(r'^consensus_assembly_(bases|unitigs|fully_resolved): (\S+)', y.read_text(), re.M)) if y.exists() else {}
    sh = shared_5kb(fa)
    return {'bases': sum(l for _, l in lens), 'contigs': len(lens), 'circular': sum('circular=true' in h for h, _ in lens),
            'longest': max(l for _, l in lens), 'unitigs': int(yy.get('unitigs', 0)), 'fully_resolved': yy.get('fully_resolved') == 'true',
            'pairs_sharing_5kb': len({tuple(sorted(p[:2])) for p in sh}), 'shared_5kb_bases': sum(p[2] for p in sh)}


rows = Path('/ebio/abt3_scratch/<user>/software/metadata_tables/Nanopore_20250430_Table.tsv').read_text().replace('\r', '').splitlines()
hdr = rows[0].split('\t')
row = next(dict(zip(hdr, r.split('\t'))) for r in rows[1:] if r.split('\t')[hdr.index('sample')] == S)
G = int(row['genome_length'])
ac = R / 'autocycler' / S
tsv = (ac / 'clustering' / 'clustering.tsv').read_text().splitlines()
fi = tsv[0].split('\t').index('file_name')
n_asm = len({l.split('\t')[fi] for l in tsv[1:] if l.strip()})
auto = 1 if n_asm == 1 else max(2, (n_asm + 2) // 4)
res = {'sample': S, 'genome_length': G, 'assemblies': n_asm, 'auto_min': auto, 'started': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}
# the December consensus as it is
dec = WORK / f'{S}_december'; shutil.rmtree(dec, ignore_errors=True); dec.mkdir()
shutil.copy(R / 'consensus' / f'{S}.fasta', dec / 'consensus_assembly.fasta')
if (ac / 'consensus_assembly.yaml').exists():
    shutil.copy(ac / 'consensus_assembly.yaml', dec / 'consensus_assembly.yaml')
res['december'] = describe(dec); shutil.rmtree(dec)
# every minimum from 2 to the automatic one
res['candidates'] = {}
for m in range(2, auto + 1):
    d = WORK / f'{S}_m{m}'; shutil.rmtree(d, ignore_errors=True); d.mkdir()
    for f in ('input_assemblies.gfa', 'input_assemblies.yaml'):
        shutil.copy(ac / f, d / f)
    t0 = time.time()
    rc = run([AC, 'cluster', '-a', str(d), '--min_assemblies', str(m)]).returncode
    passing = []
    for y in sorted(d.glob('clustering/qc_pass/cluster_*/1_untrimmed.yaml')):
        t = y.read_text()
        passing.append([int(re.search(r'^untrimmed_cluster_size: (\d+)', t, re.M).group(1)),
                        int(re.search(r'^untrimmed_cluster_median: (\d+)', t, re.M).group(1))])
        c = y.parent
        run([AC, 'trim', '-c', str(c)]); run([AC, 'resolve', '-c', str(c)])
    gfas = sorted(str(p) for p in d.glob('clustering/qc_pass/cluster_*/5_final.gfa'))
    rc2 = run([AC, 'combine', '-a', str(d), '-i', *gfas]).returncode if gfas else None
    x = describe(d)
    x.update({'cluster_rc': rc, 'combine_rc': rc2, 'passing_clusters': passing, 'seconds': round(time.time() - t0)})
    res['candidates'][m] = x
    shutil.rmtree(d)
# read lengths of the filtered reads
lens = []
with open(R / 'fastq_filtered' / f'{S}.fastq') as fq:
    for i, line in enumerate(fq):
        if i % 4 == 1:
            lens.append(len(line) - 1)
lens.sort(reverse=True)
tot, acc, n50 = sum(lens), 0, 0
for l in lens:
    acc += l
    if acc >= tot / 2:
        n50 = l; break
res['reads'] = {'reads': len(lens), 'bases': tot, 'n50': n50, 'depth': round(tot / G, 1),
                'depth_ge10kb': round(sum(l for l in lens if l >= 10000) / G, 1),
                'depth_ge20kb': round(sum(l for l in lens if l >= 20000) / G, 1), 'longest': lens[0] if lens else 0}
res['finished'] = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
(OUT / f'{S}.json').write_text(json.dumps(res, indent=1))
print(S, 'auto', auto, 'december', res['december'].get('bases'), 'reads N50', n50, 'done')
