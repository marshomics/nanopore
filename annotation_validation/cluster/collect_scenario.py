"""Collect the two-sample scenario (steps A..D, control, fingerprints) into evidence/scenario.json."""
import hashlib, json, re, shutil, subprocess, sys
from pathlib import Path
from urllib.parse import unquote

AF = Path(sys.argv[1]); M = AF / 'mini'; RUN = M / 'run'; E = AF / 'evidence'
NPY = '/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python'
ev = {'steps': (E / 'steps.log').read_text().splitlines()}

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

# events of every attempt of every stage (an attempt starts at its [START])
att = {}
for l in (RUN / 'pipeline.log').read_text().splitlines():
    p = l.split(' ', 3)
    if len(p) < 3 or p[2] == 'submit_all':
        continue
    if p[1] == '[START]':
        att.setdefault(p[2], []).append([])
    if att.get(p[2]):
        att[p[2]][-1].append(l)
ev['attempts'] = att

# bind each submitted script to the generator tree and config it claims
bind = {}
claims = {'s18_A.sh': ('950593b', 'cfg_A.yaml')}
for st in ('s18b_sv', 's18d_minor', 's18e_phava'):
    claims[f'{st}_A2.sh'] = ('950593b', 'cfg_A.yaml')
claims['s18_annotate_B.sh'] = ('2af3af2', 'cfg_A.yaml')
claims['s18d_minor_C2.sh'] = ('2af3af2', 'cfg_C.yaml')
for st in ('s18_annotate', 's18b_sv', 's18d_minor', 's18e_phava'):
    claims[f'{st}_C3.sh'] = ('2af3af2', 'cfg_C.yaml')
claims['s18_annotate_D.sh'] = ('2af3af2', 'cfg_C.yaml')
for name, (tree, cfg) in claims.items():
    saved = E / name
    if not saved.exists():
        bind[name] = {'exists': False}
        continue
    root = M / 'bind' / f'{tree}_{cfg}'
    if not root.exists():
        root.parent.mkdir(exist_ok=True)
        subprocess.run([NPY, str(AF / 'trees' / tree / 'generate_pipeline.py'), '--pod5-dir', str(M / 'pod5_stub'),
                        '--samplesheet', str(M / 'ss.tsv'), '--output-dir', str(root / 'run'), '--config', str(M / cfg)],
                       check=True, capture_output=True)
    stage = re.sub(r'_(A|A2|B|C2|C3|D)\.sh$', '', name)
    stage = 's18_annotate' if stage == 's18' else stage
    regen = (root / 'run' / 'submit_scripts' / f'{stage}.sh').read_text().replace(str(root / 'run'), str(RUN))
    bind[name] = {'exists': True, 'sha256': sha(saved), 'tree': tree, 'cfg': cfg,
                  'bound': regen == saved.read_text(),
                  'blob': subprocess.run(['git', 'hash-object', str(AF / 'trees' / tree / 'generate_pipeline.py')],
                                         capture_output=True, text=True).stdout.strip()}
ev['bind'] = bind

# annotation plan and outputs
plan = (RUN / 'bakta' / 'annotation_plan.tsv').read_text().splitlines()
hdr = plan[0].split('\t')
ev['plan'] = {r.split('\t')[0]: dict(zip(hdr, r.split('\t'))) for r in plan[1:]}

def gff_stats(gff, src_re):
    n = {'cds': 0, 'from_ref': 0, 'tag': 0, 'multispecies': 0}
    ex = []
    for line in open(gff):
        if line.startswith('##FASTA'):
            break
        if line.startswith('#'):
            continue
        f = line.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'CDS':
            continue
        n['cds'] += 1
        a = f[8]
        m = re.search(r'similar to AA sequence:([^:;]+):', a)
        if m and re.fullmatch(src_re, m.group(1)):
            n['from_ref'] += 1
            pm = re.search(r'(?:^|;)product=([^;]*)', a)
            prod = unquote(pm.group(1)) if pm else ''
            if re.search(r'\]\s*$', prod):
                n['tag'] += 1
            if prod.startswith('MULTISPECIES'):
                n['multispecies'] += 1
            if len(ex) < 3:
                ex.append(prod)
    n['examples'] = ex
    return n

def prokka_command(log):
    for l in open(log):
        if 'Command:' in l:
            return l.split('Command:', 1)[1].strip()
    return ''

out = {}
g = RUN / 'bakta' / 'G0349_i1' / 'G0349_i1.gff'
if g.exists():
    out['converted'] = gff_stats(g, r'Mintestini\.[0-9a-f]{10}\.prokka\.faa')
    out['converted_command'] = prokka_command(RUN / 'bakta' / 'G0349_i1' / 'G0349_i1.log')
cg = AF / 'control' / 'out' / 'G0349_i1.gff'
if cg.exists():
    out['control'] = gff_stats(cg, r'Mintestini\.faa')
    out['control_command'] = prokka_command(AF / 'control' / 'out' / 'G0349_i1.log')
    out['control_log'] = (AF / 'control' / 'ctrl.log').read_text().splitlines()[-3:]
tsv = RUN / 'bakta' / 'Helper_aerob' / 'Helper_aerob.tsv'
if tsv.exists():
    t = tsv.read_text()
    out['helper_userprotein'] = t.count('UserProtein')
    out['helper_cds'] = sum(1 for l in t.splitlines() if l.split('\t')[1:2] == ['cds'])
ev['outputs'] = out

# downstream gene context for G0349_i1, before (moved aside) and after
def ds(root):
    r = {}
    inv = root / 'phava' / 'G0349_i1' / 'invertons.tsv'
    if inv.exists():
        rows = inv.read_text().splitlines(); h = rows[0].split('\t'); i = h.index('left_gene')
        r['phava_rows'] = len(rows) - 1
        r['phava_left_gene'] = sum(1 for x in rows[1:] if x.split('\t')[i] not in ('', 'NA'))
    sites = root / 'minor' / 'G0349_i1' / 'sites.tsv'
    if sites.exists():
        rows = sites.read_text().splitlines(); h = rows[0].split('\t'); i = h.index('locus_tag')
        r['minor_rows'] = len(rows) - 1
        r['minor_locus_tag'] = sum(1 for x in rows[1:] if x.split('\t')[i] != '')
    st = root / 'sv' / 'samples.tsv'
    if st.exists():
        for x in st.read_text().splitlines():
            f = x.split('\t')
            if f and f[0] == 'G0349_i1':
                r['sv_gff'] = f[3] if len(f) > 3 else ''
    return r
ev['downstream'] = {'before': ds(RUN / 'before_reannotation'), 'after': ds(RUN)}

# envs and fingerprints
ev['envbuild'] = (E / 'envbuild_summary.txt').read_text().splitlines() if (E / 'envbuild_summary.txt').exists() else []
fb, fa = E / 'fp_before.tsv', E / 'fp_after.tsv'
if fb.exists() and fa.exists():
    b, a = fb.read_text().splitlines(), fa.read_text().splitlines()
    ev['fingerprint'] = {'files_before': len(b), 'files_after': len(a), 'identical': b == a,
                         'changed': sorted(set(b) ^ set(a))[:20]}
ev['fp_owner_line'] = (E / 'fp_owner.txt').read_text().strip() if (E / 'fp_owner.txt').exists() else ''
ev['check_C'] = (E / 'check_C.txt').read_text().splitlines() if (E / 'check_C.txt').exists() else []
json.dump(ev, open(E / 'scenario.json', 'w'), indent=1)
print('collected:', {k: (len(v) if hasattr(v, '__len__') else v) for k, v in ev.items()})
