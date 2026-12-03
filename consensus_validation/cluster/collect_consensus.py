"""Collect the evidence of the consensus tests into <W>/evidence/consensus.json (run on a compute node after every
step). Paths in the December run are written as /ebio/abt3_scratch/<user>/... (the checks do not need them)."""
import hashlib, json, os, re, subprocess, sys, tempfile
from datetime import datetime, timezone
from pathlib import Path
W = Path('/ebio/abt3_scratch/jmarsh/software/science/recluster')
E, RUN = W / 'evidence', W / 'rc' / 'run'
R = '/ebio/abt3_scratch/<user>/output/20250430_1510'
NPY = '/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python'
MM = '/tmp/global2/jmarsh/code/conda_envs/mmseqs/bin'
AC = '/ebio/abt3_scratch/jmarsh/software/science/autocycler_env_test/env/bin/autocycler'
STUB = '/ebio/abt3_scratch/jmarsh/software/science/annot_fix/mini/pod5_stub'
POD5 = '/ebio/abt3_projects2/Gut_nanopore/data/raw_data/20250430_1510_P2S-02398-B_PAY77961_c7fdc6c5/pod5'
HEAD, TIP = 'd4c3ed2', '5ec8316'
SAMPLES, CONTROL = ['G0032_i2', 'G0065_i2', 'G0361_i1'], 'G0349_i1'
MINS = {'G0032_i2': 3, 'G0065_i2': 3, 'G0361_i1': 5}
STAGES = ['s09_cluster', 's10_trim_resolve', 's11_combine', 's12_collect', 's13_map_reads', 's14_meta_assemble', 's15_bin',
          's16_classify', 's17_checkm2', 's18_annotate', 's18b_sv', 's18c_snv', 's18d_minor', 's18e_phava', 's19_aggregate',
          's20_report', 's21_mijamp']
res, errors = {'collected': datetime.now(timezone.utc).isoformat(timespec='seconds')}, []
(W / 'tmp').mkdir(exist_ok=True)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def blob(p):
    d = Path(p).read_bytes()
    return hashlib.sha1(b'blob %d\0' % len(d) + d).hexdigest()


def fasta(p):
    out, name, buf = [], None, []
    for line in Path(p).read_text().splitlines():
        if line.startswith('>'):
            if name is not None:
                out.append((name, ''.join(buf)))
            name, buf = line[1:], []
        else:
            buf.append(line.strip())
    if name is not None:
        out.append((name, ''.join(buf)))
    return out


def tsv(p):
    rows = Path(p).read_text().replace('\r', '').splitlines()
    hdr = rows[0].split('\t')
    return [dict(zip(hdr, r.split('\t'))) for r in rows[1:] if r.strip()]


def run(cmd, **kw):
    return subprocess.run(cmd, capture_output=True, text=True, **kw)


def section(name):
    def deco(f):
        try:
            res[name] = f()
        except Exception as e:   # a failed section is reported, the others are still collected
            errors.append(f'{name}: {type(e).__name__}: {e}')
        return f
    return deco


def paf(ref, qry, preset, extra=()):
    r = run([f'{MM}/minimap2', '-x', preset, '-c', *extra, str(ref), str(qry)])
    return [l.split('\t') for l in r.stdout.splitlines()]


def union(iv):
    tot, s0, e0 = 0, None, None
    for s, e in sorted(iv):
        if s0 is None or s > e0:
            tot += (e0 - s0) if s0 is not None else 0
            s0, e0 = s, e
        else:
            e0 = max(e0, e)
    return tot + ((e0 - s0) if s0 is not None else 0)


def normalize(text, path):
    return text.replace(str(path), '<OUT>')


def regenerate(tree, cfg, ss, pod5):
    d = Path(tempfile.mkdtemp(prefix='bind_', dir=str(W / 'tmp')))
    out = d / 'out'
    r = run([NPY, str(W / 'trees' / tree / 'generate_pipeline.py'), '--pod5-dir', pod5, '--samplesheet', str(ss),
             '--output-dir', str(out), '--config', str(cfg)])
    return out, r.returncode


@section('meta')
def _():
    return {'autocycler': run([AC, '--version']).stdout.strip(), 'minimap2': run([f'{MM}/minimap2', '--version']).stdout.strip(),
            'host': os.uname().nodename}


@section('trees')
def _():
    return {t: {f: blob(W / 'trees' / t / f) for f in ('generate_pipeline.py', 'README.md')}
            for t in sorted(os.listdir(W / 'trees'))}


@section('scripts')
def _():
    return {p.name: sha(p) for p in sorted((W / 'scripts').iterdir()) if p.is_file()}


@section('steps')
def _():
    return (E / 'steps.log').read_text().splitlines()


@section('regen')   # K2
def _():
    runs = {}
    for f in sorted((W / 'regen').glob('files_*.txt')):
        tag = f.stem[len('files_'):]
        runs[tag] = {'files': dict(l.rsplit(' ', 1) for l in f.read_text().splitlines()),
                     's09': (W / 'regen' / f's09_{tag}.txt').read_text().splitlines()}
    return {'gen': [l for l in (W / 'logs' / 'regen.log').read_text().splitlines() if l.startswith('GEN ')], 'runs': runs}


@section('sw')   # K3: the WARN lines, and what the samplesheet and the clustering copies say
def _():
    logs = {}
    for t in (HEAD, TIP):
        lines = (W / 'sw' / t / 'pipeline.log').read_text().splitlines()
        logs[t] = [l.split(' ', 1)[1] for l in lines if ' s12_collect' in l and re.search(r'\[(WARN|DONE|FAIL|ERROR)\]', l)]
    exp = {}
    for row in tsv(W / 'ss' / 'ss_dec.tsv'):
        s = row['sample']
        cl = W / 'sw' / TIP / 'autocycler' / s / 'clustering'
        seqs = fasta(W / 'sw' / TIP / 'consensus' / f'{s}.fasta')
        y = (cl / 'clustering.yaml').read_text()
        rows = tsv(cl / 'clustering.tsv')
        failed = []
        for u in cl.glob('qc_fail/cluster_*/1_untrimmed.yaml'):
            med = int(re.search(r'^untrimmed_cluster_median: (\d+)', u.read_text(), re.M).group(1))
            cid = int(u.parent.name.split('_')[1])
            failed.append({'cluster': u.parent.name, 'median': med,
                           'assemblies': len({r['file_name'] for r in rows if int(r['all_clusters']) == cid})})
        exp[s] = {'bp': sum(len(x) for _, x in seqs), 'contigs': len(seqs), 'genome_length': int(row['genome_length']),
                  'pass': int(re.search(r'^pass_cluster_count: (\d+)', y, re.M).group(1)),
                  'fail': int(re.search(r'^fail_cluster_count: (\d+)', y, re.M).group(1)),
                  'assemblies': len({r['file_name'] for r in rows}), 'failed': failed}
    return {'logs': logs, 'expected': exp}


@section('k4')   # K4: s09 with the setting and the old clustering in place
def _():
    log = (E / 'pipeline_k4.log').read_text().splitlines()
    return {'s09': [l.split(' ', 1)[1] for l in log if ' s09_cluster' in l],
            'snap_unchanged': (E / 'snap_k4_before.txt').read_bytes() == (E / 'snap_k4_after.txt').read_bytes(),
            'snap_files': len((E / 'snap_k4_after.txt').read_text().splitlines())}   # a new stamp would add a line


@section('procedure')   # K6, K7: the README procedure and the stages after it
def _():
    before = (E / 'pipeline_proc_before.log').read_text().splitlines()
    after = (E / 'pipeline_after.log').read_text().splitlines()
    assert after[:len(before)] == before, 'pipeline.log was not appended to'
    new = after[len(before):]
    stage = {}
    for s in STAGES:
        ls = [l.split(' ', 1)[1] for l in new if re.search(rf' {re.escape(s)}( |$)', l)]
        runs = []
        for l in ls:   # one list per submission of the stage, split at its [START] line
            if l.startswith('[START]') or not runs:
                runs.append([])
            runs[-1].append(l)
        last = runs[-1] if runs else []
        stage[s] = {'lines': last[:400], 'n': len(last), 'runs': len(runs), 'earlier_runs': [r[:50] for r in runs[:-1]],
                    'done': [l for l in last if '[DONE]' in l], 'fail': [l for l in last if re.search(r'\[(FAIL|ERROR)\]', l)],
                    'warn': [l for l in last if '[WARN]' in l]}
    archive = sorted(p for p in RUN.glob('before_recluster_*') if p.is_dir())
    moved = sorted(str(p.relative_to(archive[-1])) for p in archive[-1].glob('**/*') if p.is_symlink() or p.is_file()) if archive else []
    holds = {}
    for s in STAGES:
        p = E / f'rc__{s}__proc.sh'
        if p.exists():
            holds[s] = [l for l in p.read_text().splitlines() if l.startswith('#$') and ('hold_jid' in l or l.startswith('#$ -N'))]
    return {'stages': stage, 'holds': holds, 'move_out': (E / 'proc_move.out').read_text(), 'submit_out': (E / 'proc_submit.out').read_text(),
            'archive': [p.name for p in archive], 'moved_top': sorted({'/'.join(m.split('/')[:3]) for m in moved}),
            'moved_files': len(moved), 'snap': {t: len((E / f'snap_{t}.txt').read_text().splitlines()) for t in ('proc_before', 'proc_moved', 'after')}}


@section('consensus')   # K6
def _():
    out = {}
    ref_nd = W / 'ident' / 'g361' / 'ref_2067k.fa'
    for s in SAMPLES + [CONTROL]:
        a = RUN / 'autocycler' / s
        fa = RUN / 'consensus' / f'{s}.fasta'
        seqs = fasta(fa)
        y = (a / 'consensus_assembly.yaml').read_text()
        st = a / 'clustering' / 'pipeline_min_assemblies.txt'
        d = {'contigs': [[h, len(x)] for h, x in seqs], 'bases': sum(len(x) for _, x in seqs), 'sha256': sha(fa),
             'same_as_autocycler': fa.read_bytes() == (a / 'consensus_assembly.fasta').read_bytes(),
             'yaml': {k: v for k, v in re.findall(r'^(consensus_assembly_(?:bases|unitigs|fully_resolved)): (\S+)', y, re.M)},
             'stamp': st.read_text().strip() if st.exists() else None,
             'passing': sorted([int(re.search(r'^untrimmed_cluster_size: (\d+)', p.read_text(), re.M).group(1)),
                                int(re.search(r'^untrimmed_cluster_median: (\d+)', p.read_text(), re.M).group(1))]
                               for p in (a / 'clustering').glob('qc_pass/cluster_*/1_untrimmed.yaml'))}
        if s in MINS:
            pre = W / 'sweep2' / f'{s}_m{MINS[s]}' / 'consensus_assembly.fasta'
            d['same_as_scratch_copy'] = pre.exists() and pre.read_bytes() == (a / 'consensus_assembly.fasta').read_bytes()
        al = paf(fa, fa, 'asm5', ('-X',))
        d['self_overlaps_5kb'] = [[x[0], x[2], x[3], x[5], x[7], x[8], x[10]] for x in al if x[0] != x[5] and int(x[10]) >= 5000]
        if s == 'G0032_i2':
            chrom = max(seqs, key=lambda t: len(t[1]))
            q = Path(tempfile.mkdtemp(dir=str(W / 'tmp'))) / 'q.fa'; q.write_text(f'>{chrom[0].split()[0]}\n{chrom[1]}\n')
            al = [x for x in paf(RUN / 'consensus' / f'{CONTROL}.fasta', q, 'asm10') if int(x[10]) >= 1000]
            d['vs_G0349_i1'] = {'chromosome': len(chrom[1]), 'covered': union([(int(x[2]), int(x[3])) for x in al]),
                                'identity': sum(int(x[9]) for x in al) / max(1, sum(int(x[10]) for x in al))}
        if s in ('G0032_i2', 'G0065_i2'):   # every place of the consensus the sample's element circle aligns to
            src, name = {'G0032_i2': ('G0032_i2_m7', '19'), 'G0065_i2': ('G0065_i2_m4', '2')}[s]
            circ = dict((h.split()[0], x) for h, x in fasta(W / 'sweep2' / src / 'consensus_assembly.fasta'))[name]
            q = Path(tempfile.mkdtemp(dir=str(W / 'tmp'))) / 'element.fa'; q.write_text(f'>element\n{circ}\n')
            al = [x for x in paf(fa, q, 'asm5', ('-N', '50', '-p', '0.1')) if int(x[10]) >= 1000]
            d['element_hits'] = {'circle': len(circ), 'hits': [[x[2], x[3], x[4], x[5].split()[0], x[7], x[8], round(int(x[9]) / int(x[10]), 4)] for x in al]}
        if s == 'G0361_i1':
            al = [x for x in paf(ref_nd, fa, 'asm5', ('--secondary=no',)) if int(x[10]) >= 1000]
            d['vs_nextdenovo_03'] = {'reference': 2066946, 'covered': union([(int(x[7]), int(x[8])) for x in al]),
                                     'aligned': sum(int(x[8]) - int(x[7]) for x in al)}
        out[s] = d
    snap = lambda t: dict(reversed(l.split('  ', 1)) for l in (E / f'snap_{t}.txt').read_text().splitlines())
    b, f = snap('proc_before'), snap('after')
    keep = [p for p in b if f'/{CONTROL}' in p or p.startswith(f'consensus/{CONTROL}')]
    out['control_unchanged'] = {'files': len(keep), 'changed': [p for p in keep if f.get(p) != b[p]]}
    return out


@section('downstream')   # K7
def _():
    out = {}
    gt = {}
    for dom in ('ar53', 'bac120'):
        p = RUN / 'gtdbtk' / 'output' / f'gtdbtk.{dom}.summary.tsv'
        if p.exists():
            for r in tsv(p):
                gt[r['user_genome']] = [dom, r.get('classification', '')]
    q = list((RUN / 'checkm2').glob('**/quality_report.tsv'))
    cm = {r['Name']: [r.get('Completeness'), r.get('Contamination')] for r in tsv(q[0])} if q else {}
    for s in SAMPLES + [CONTROL]:
        d = {}
        mp = RUN / 'mapping' / s
        d['mapping'] = {'done': (mp / '.mapping_done').exists(), 'flagstat': (mp / 'flagstat.txt').read_text().splitlines()[:8] if (mp / 'flagstat.txt').exists() else None}
        mf = RUN / 'meta_flye' / s / 'assembly.fasta'
        d['meta_flye'] = [len(x) for _, x in fasta(mf)] if mf.exists() and mf.stat().st_size else []
        bins = sorted((RUN / 'bins' / s).glob(f'{s}_bin.*.fa'))
        d['bins'] = {p.stem: sum(len(x) for _, x in fasta(p)) for p in bins}
        d['bins_done'] = (RUN / 'bins' / s / '.binning_done').exists()
        d['gtdbtk'] = {g: v for g, v in gt.items() if g == s or g.startswith(f'{s}_bin.')}
        d['checkm2'] = {g: v for g, v in cm.items() if g == s or g.startswith(f'{s}_bin.')}
        ann = {}
        for g in [s] + [p.stem for p in bins]:
            t = RUN / 'bakta' / g / f'{g}.txt'
            lg = RUN / 'bakta' / g / f'{g}.log'
            ann[g] = {'txt': t.read_text().splitlines()[:40] if t.exists() else None,
                      'log_head': lg.read_text(errors='replace').splitlines()[:6] if lg.exists() else None,
                      'gff_sha256': sha(RUN / 'bakta' / g / f'{g}.gff') if (RUN / 'bakta' / g / f'{g}.gff').exists() else None}
        d['annotation'] = ann
        d['sv'] = sorted(p.name for p in (RUN / 'sv' / s).iterdir()) if (RUN / 'sv' / s).is_dir() else None
        ev = RUN / 'sv' / 'events.tsv'
        d['sv_events'] = [r for r in tsv(ev) if s in r.values()][:50] if ev.exists() else None
        cmpf = RUN / 'snv' / 'comparisons.tsv'
        d['snv_comparisons'] = [r for r in tsv(cmpf) if any(s in v for v in r.values())] if cmpf.exists() else None
        mn = RUN / 'minor' / s
        d['minor'] = {'done': (mn / '.done').exists(), 'files': sorted(p.name for p in mn.iterdir()) if mn.is_dir() else None,
                      'summary': (mn / 'summary.tsv').read_text().splitlines()[:5] if (mn / 'summary.tsv').exists() else None}
        ph = RUN / 'phava' / s
        d['phava'] = {'done': (ph / '.done').exists(), 'invertons_lines': len((ph / 'invertons.tsv').read_text().splitlines()) if (ph / 'invertons.tsv').exists() else None}
        mj = RUN / 'mijamp' / s
        d['mijamp'] = sorted([p.name, p.stat().st_size] for p in mj.iterdir()) if mj.is_dir() else None
        out[s] = d
    return out


@section('bind')   # each script that ran, regenerated from its tree and compared byte for byte
def _():
    (W / 'tmp').mkdir(exist_ok=True)
    out = {}
    o, rc = regenerate(TIP, W / 'cfg' / 'cfg_rc_set.yaml', W / 'ss' / 'ss_rc.tsv', STUB)
    for s in STAGES:
        p = E / f'rc__{s}__proc.sh'
        if p.exists():
            out[f'proc {s}'] = normalize((o / 'submit_scripts' / f'{s}.sh').read_text(), o) == normalize(p.read_text(), RUN)
    out['k4 s09_cluster'] = normalize((o / 'submit_scripts' / 's09_cluster.sh').read_text(), o) == normalize((E / 'rc__s09_cluster__k4.sh').read_text(), RUN)
    out['gen_rc'] = rc
    for t in (HEAD, TIP):
        o, rc = regenerate(t, W / 'cfg' / 'cfg_dec.yaml', W / 'ss' / 'ss_dec.tsv', POD5)
        out[f'sw {t} s12_collect'] = normalize((o / 'submit_scripts' / 's12_collect.sh').read_text(), o) == \
            normalize((E / f'sw_{t}__s12_collect.sh').read_text(), W / 'sw' / t)
    return out


@section('values')   # K5: the logs of the sweep, the pre-checks and the element test
def _():
    keep = lambda f, pat: [l for l in (W / 'logs' / f).read_text().splitlines() if re.match(pat, l)]
    return {'sweep': keep('sweep.log', r'(START|SWEEP|END)'),
            'precheck': keep('precheck.log', r'(START|PRE|END)'),
            'precheck2': keep('precheck2.log', r'(START|PRE|SELFN|REF|END)'),
            'precheck2_self_5kb': [l for l in keep('precheck2.log', r'SELF ') if int(l.rsplit('len=', 1)[1]) >= 5000],
            'elementcheck': keep('elementcheck.log', r'(START|PRE|INPUT|ELEMENT|CORECHECK|MAPPED|SPAN|DEPTH|END)'),
            'readcheck_superseded': keep('readcheck.log', r'(START|REFLEN|MAPPED|SPAN|END)')}


@section('readme_scratch')   # K8
def _():
    lines = [l for l in (W / 'logs' / 'k6.log').read_text().splitlines() if re.match(r'(START|BLOCK|K6 |K6CONTIG|END)', l)]
    runs = {}
    for d in sorted((E / 'k6').iterdir()):
        y = (d / 'clustering.yaml').read_text() if (d / 'clustering.yaml').exists() else ''
        m = re.search(r'^pass_cluster_count: (\d+)', y, re.M)
        runs[d.name] = {'pass_cluster_count': int(m.group(1)) if m else None, 'run_sh_sha256': sha(d / 'run.sh')}
    return {'lines': lines, 'readme_blob': blob(W / 'trees' / TIP / 'README.md'), 'runs': runs}


@section('fingerprint')   # K9
def _():
    load = lambda t: {l.split('\t')[0]: l.split('\t')[1:] for l in (E / f'fp_{t}.tsv').read_text().splitlines()}
    after = load('after')
    out = {'files_after': len(after), 'owner': {t: (E / f'fp_owner_{t}.txt').read_text().strip()
                                                for t in ('before', 'after') if (E / f'fp_owner_{t}.txt').exists()}}
    for t in ('before', 'before2'):
        b = load(t)
        out[t] = {'files': len(b), 'missing': sorted(set(b) - set(after))[:20], 'new': sorted(set(after) - set(b))[:20],
                  'changed': sorted(p for p in set(b) & set(after) if b[p] != after[p])[:20]}
    return out


res['errors'] = errors
text = json.dumps(res, indent=1, sort_keys=True)
text = text.replace('/ebio/abt3_scratch/<user>', '/ebio/abt3_scratch/<user>').replace('<user>', '<user>')
(E / 'consensus.json').write_text(text + '\n')
print('sections', sorted(k for k in res if k not in ('errors', 'collected')), 'errors', errors)
