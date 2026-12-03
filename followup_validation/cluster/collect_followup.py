"""Collect the follow-up tests into evidence/followup.json."""
import hashlib, json, re, subprocess, sys
from pathlib import Path
AF2 = Path('/ebio/abt3_scratch/jmarsh/software/science/followup_fix'); E = AF2 / 'evidence'
NPY = '/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python'
POD5 = '/ebio/abt3_scratch/jmarsh/software/science/annot_fix/mini/pod5_stub'
SHARED = '/ebio/abt3_projects2/Gut_nanopore/data/models'
TIP = '2bb89f4'   # the final tip; 7eb6945 and ff04049 runs stay as earlier rounds and positive controls
ev = {}
blob = lambda p: subprocess.run(['git', 'hash-object', str(p)], capture_output=True, text=True).stdout.strip()
ev['trees'] = {t.name: {f: blob(t / f) for f in ('generate_pipeline.py', 'polish_tools.py', 'snv_tools.py', 'minor_variants.py')}
               for t in sorted((AF2 / 'trees').iterdir())}
# ---- steps and bindings
steps = (E / 'steps.log').read_text().splitlines()
ev['steps'] = steps
gens = {m.group(1): dict(tree=m.group(2), cfg=m.group(3), run=m.group(4), ss=m.group(5), rc=int(m.group(6)), blob=m.group(7))
        for m in (re.match(r'STEP (\S+) gen tree=(\S+) cfg=(\S+) run=(\S+) ss=(\S+) rc=(\d+) blob=(\S+)', l) for l in steps) if m}
subs = {m.group(1): dict(run=m.group(2), stage=m.group(3), sha=m.group(4), job=m.group(5))
        for m in (re.match(r'STEP (\S+) qsub run=(\S+) (\S+) sha=(\S+) Your job (\d+)', l) for l in steps) if m}
bind = {}
for st, sb in subs.items():
    g = gens[st]; saved = E / f"{sb['run']}__{sb['stage']}__{st}.sh"
    root = AF2 / 'bind' / f"{g['tree']}_{g['cfg']}_{g['ss']}_{sb['run']}"
    if not (root / 'submit_scripts').exists():
        root.parent.mkdir(exist_ok=True)
        subprocess.run([NPY, str(AF2 / 'trees' / g['tree'] / 'generate_pipeline.py'), '--pod5-dir', POD5, '--samplesheet',
                        str(AF2 / g['ss']), '--output-dir', str(root), '--config', str(AF2 / 'cfg' / g['cfg'])], check=True, capture_output=True)
    regen = (root / 'submit_scripts' / f"{sb['stage']}.sh").read_bytes().replace(str(root).encode(), str(AF2 / 'runs' / sb['run']).encode())
    bind[st] = dict(g, **sb, saved_sha=hashlib.sha256(saved.read_bytes()).hexdigest(), bound=regen == saved.read_bytes(),
                    tree_blob=ev['trees'][g['tree']]['generate_pipeline.py'])
ev['bind'] = bind
# ---- attempts per run and stage
att = {}
for run in sorted(p.name for p in (AF2 / 'runs').iterdir()):
    log = AF2 / 'runs' / run / 'pipeline.log'
    if not log.exists():
        continue
    for l in log.read_bytes().decode('utf-8', 'replace').split('\n'):   # bytes: read_text() would turn \r into \n
        p = l.split(' ', 3)
        if len(p) < 3 or p[2] == 'submit_all':
            continue
        if p[1] == '[START]':
            att.setdefault(run, {}).setdefault(p[2], []).append([])
        if att.get(run, {}).get(p[2]):
            att[run][p[2]][-1].append(l)
ev['attempts'] = att
ev['cr'] = {run: (AF2 / 'runs' / run / 'pipeline.log').read_bytes().count(b'\r') for run in att}
# ---- SNV outputs
def snv(run):
    d = AF2 / 'runs' / run / 'snv'; out = {'complete': (d / '.complete').exists(), 'comparisons': {}}
    ct = d / 'comparisons.tsv'
    if ct.exists():
        rows = ct.read_text().splitlines(); h = rows[0].split('\t')
        for r in rows[1:]:
            f = dict(zip(h, r.split('\t'))); out['comparisons'][f['comparison']] = {k: f.get(k) for k in ('status', 'n_calls', 'n_snp', 'n_indel', 'kind')}
    for c in sorted(p for p in d.glob('*') if p.is_dir() and not p.name.startswith('_')):
        dl = c / 'dorado_polish.log'; dp = c / 'dorado_polish'
        x = out['comparisons'].setdefault(c.name, {})
        x.update(done=(c / '.done').exists(), calls_tsv=(c / 'calls.tsv').exists(),
                 dorado_files=sorted(p.name for p in dp.iterdir()) if dp.exists() else [],
                 download_failed='Failed to download polish model' in dl.read_text(errors='replace') if dl.exists() else None)
        lg = d / f'{c.name}.log'
        x['log_tail'] = lg.read_text(errors='replace').strip().splitlines()[-1][:300] if lg.exists() else ''
    dl = d / 'polish_model_download.log'
    out['model_download_log'] = dl.read_text(errors='replace').strip().splitlines()[-3:] if dl.exists() else None
    return out
# ---- polishing outputs
def pol(run):
    d = AF2 / 'runs' / run / 'polish'; out = {}
    for s in ('G0349_i1', 'Helper_aerob'):
        x = {}
        for tag, p in (('final', d / s), ('tmp', d / f'{s}.tmp')):
            if not p.exists():
                continue
            pl = p / 'polish.log'; dl = p / 'dorado_polish.log'; v = p / 'variants.vcf'
            src = re.findall(r'"source": "(\w+)"', pl.read_text()) if pl.exists() else []
            x[tag] = dict(source=src[-1] if src else None, info=(p / 'info.json').exists(),
                          vcf_plain=v.exists() and v.read_bytes()[:16].startswith(b'##fileformat'),
                          dorado_files=sorted(q.name for q in (p / 'dorado').iterdir()) if (p / 'dorado').exists() else [],
                          download_failed='Failed to download polish model' in dl.read_text(errors='replace') if dl.exists() else None,
                          log_last=pl.read_text(errors='replace').strip().split('\n')[-1][:300] if pl.exists() else None)
        out[s] = x
    dl = d / 'polish_model_download.log'
    out['model_download_log'] = dl.read_text(errors='replace').strip().splitlines()[-3:] if dl.exists() else None
    so = AF2 / 'runs' / run / 'stdout' / 's12b_polish.log'
    out['cannot_stat'] = [l.replace(str(AF2 / 'runs' / run), '<run>') for l in so.read_text(errors='replace').split('\n') if 'cannot stat' in l] if so.exists() else []
    return out
ev['snv'] = {r: snv(r) for r in ('snv_head', 'snv_cand', 'snv_tip', 'snv_d21', 'snv_t3', 'snv_d21_t3') if (AF2 / 'runs' / r / 'snv').exists()}
ev['polish'] = {r: pol(r) for r in ('pol_head', 'pol_cand', 'pol_tip', 'pol_d21', 'pol_t3', 'pol_d21_t3') if (AF2 / 'runs' / r / 'polish').exists()}
# ---- minority variants: engines and the stage run
def sites(p):
    rows = (p / 'sites.tsv').read_text().splitlines(); h = rows[0].split('\t'); i = h.index('effect'); j = h.index('locus_tag')
    eff = {}
    for r in rows[1:]:
        f = r.split('\t'); k = 'intergenic' if f[i].startswith('intergenic') else f[i]; eff[k] = eff.get(k, 0) + 1
    g = (p / 'groups.tsv').read_text().splitlines(); gh = g[0].split('\t')
    return dict(n=len(rows) - 1, effects=eff, locus_tags=sum(1 for r in rows[1:] if r.split('\t')[j]),
                sites_sha=hashlib.sha256((p / 'sites.tsv').read_bytes()).hexdigest(),
                groups_sha=hashlib.sha256((p / 'groups.tsv').read_bytes()).hexdigest(),
                groups_genes=[r.split('\t')[gh.index('genes')] for r in g[1:]][:5],
                engine_version=re.findall(r'engine_version\t?([\d.]+)', (p / 'summary.tsv').read_text()) or
                               [dict(zip(*[l.split('\t') for l in (p / 'summary.tsv').read_text().splitlines()[:2]])).get('engine_version')])
me = AF2 / 'minor_engine'
ev['minor_engine'] = {p.name: sites(p) for p in sorted(me.iterdir()) if p.is_dir() and (p / 'sites.tsv').exists()}
ev['minor_engine_log'] = [l for l in (AF2 / 'logs' / 'minor_engine.log').read_text().splitlines() if l.startswith(('OPTS', 'VER', 'RUN'))]
ev['minor_stage'] = {s: sites(AF2 / 'runs' / 'minor_t3' / 'minor' / s) for s in ('G0349_i1', 'Helper_aerob')
                     if (AF2 / 'runs' / 'minor_t3' / 'minor' / s / 'sites.tsv').exists()}
# ---- probes, checks, submission, generation
ev['probe_compute'] = [l for l in (AF2 / 'logs' / 'probe2.log').read_text().splitlines() if not l.startswith('/ebio/abt3/jmarsh/.bash')]
ev['probe_login'] = (E / 'probe_login.txt').read_text().splitlines()
ev['probe_compute_t3'] = [l for l in (AF2 / 'logs' / 'probe3.log').read_text().splitlines() if not l.startswith('/ebio/abt3/jmarsh/.bash')]
ev['probe_login_t3'] = (E / f'probe_login_{TIP}.txt').read_text().splitlines()
ev['reason_test'] = {t: (E / f'reason_test_{t}.txt').read_text().split('\n') for t in ('7eb6945', TIP)}
ev['checks'] = {v: (E / f'chk_{v}.txt').read_text().splitlines() for v in ('S0', 'S1', 'D21', 'dec')}
ev['check_blob'] = blob(AF2 / 'trees' / TIP / 'generate_pipeline.py')
ev['submit'] = {c: dict(out=(E / f'submit_{c}.txt').read_text().splitlines(), qsub=(E / f'qsub_{c}.log').read_text().splitlines())
                for c in ('S0', 'S0skip', 'S1')}
ev['submit_expected'] = {v: [l.split()[1] for l in (AF2 / 'chk' / v / 'submit_all.sh').read_text().splitlines() if l.startswith('qsub ')]
                         for v in ('S0', 'S1')}
log = (AF2 / 'logs' / 'regen4.log').read_text()
gen = {}
for m in re.finditer(r'^GEN (\S+) (\S+) rc=(\d+) scripts=(\d+) bashn_fail=(\d+) blob=(\S+)$', log, re.M):
    tree, v, rc, n, bad, b = m.groups(); R = AF2 / 'regen4'
    files = dict(l.rsplit(' ', 1) for l in (R / f'files_{tree}_{v}.txt').read_text().splitlines() if l.strip())
    ss = R / f'{tree}_{v}' / 'submit_scripts'
    gen[f'{tree}_{v}'] = dict(tree=tree, variant=v, rc=int(rc), scripts=int(n), bashn_fail=int(bad), blob=b, files=files,
        s18c_ensure=(ss / 's18c_snv.sh').read_text().count('ensure_polish_model'),
        s12b_ensure=(ss / 's12b_polish.sh').read_text().count('ensure_polish_model') if (ss / 's12b_polish.sh').exists() else None)
ev['gen'] = gen
ev['chk_summary'] = (E / 'chk_summary.txt').read_text().splitlines()
ev['plans'] = {}
for run in ('ts_head', 'ts_t3'):
    rows = (AF2 / 'runs' / run / 'bakta' / 'annotation_plan.tsv').read_text().splitlines(); h = rows[0].split('\t')
    ev['plans'][run] = {r.split('\t')[0]: dict(zip(h, r.split('\t')))['proteins_source'] for r in rows[1:]}
ev['gen_cfg'] = [l for l in log.splitlines() if l.startswith('CFG ')]
# ---- shared models folder and the December run's folders
cur = subprocess.run(f"find {SHARED} -maxdepth 2 -printf '%p\\t%s\\t%T@\\n' | sort", shell=True, capture_output=True, text=True).stdout.splitlines()
bef = (E / 'models_shared_before.tsv').read_text().splitlines()
strip = lambda L: [x for x in L if x.split('\t')[0] != SHARED]
ev['models_shared'] = dict(entries_before=len(bef), entries_after=len(cur), identical_except_root=set(strip(bef)) == set(strip(cur)),
                           changed_except_root=sorted(set(strip(bef)) ^ set(strip(cur)))[:20],
                           root_before=[x for x in bef if x.split('\t')[0] == SHARED], root_after=[x for x in cur if x.split('\t')[0] == SHARED])
fpb, fpa = E / 'fp_before.tsv', E / 'fp_after.tsv'
if fpa.exists():
    b, a = fpb.read_text().splitlines(), fpa.read_text().splitlines()
    ev['fingerprint'] = dict(files_before=len(b), files_after=len(a), identical=b == a, changed=sorted(set(b) ^ set(a))[:20])
    ev['fp_owner'] = (E / 'fp_owner_after.txt').read_text().strip().splitlines()
json.dump(ev, open(E / 'followup.json', 'w'), indent=1)
print('collected:', {k: (len(v) if hasattr(v, '__len__') else v) for k, v in ev.items()})
