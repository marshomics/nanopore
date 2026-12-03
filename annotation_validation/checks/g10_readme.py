"""G10: README statements match the candidate code and the evidence."""
import re, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RESULTS, cand_text, fail, head_text, load

def flat(t):  # whitespace-normalised, with shell-comment markers at line starts removed
    return ' '.join(' '.join(re.sub(r'^\s*#+ ?', '', l) for l in t.splitlines()).split())
rd = cand_text('README.md').decode(); gp = cand_text('generate_pipeline.py').decode()
fc, fh = flat(rd), flat(head_text('README.md').decode())
def need(s, what):
    if flat(s) not in fc:
        fail(f'README lacks {what}: {s[:90]}')
# (a) key and fallback, in README and code
need('Bakta runs in `conda_env_bakta` (default `prokka`) and Prokka in `conda_env_prokka`, which defaults to `conda_env_bakta`.', 'conda_env_prokka fallback')
if 'prokka_env = str(cfg.get("conda_env_prokka") or bakta_env)' not in gp:
    fail('generator fallback differs')
# (b) install recipe equals the commands that built the test envs
env = (RESULTS / 'envbuild_summary.txt').read_text().splitlines()
cmd = {l.split(': ', 1)[0]: l.split(': ', 1)[1] for l in env if l.startswith('CMD')}
ch = re.search(r'^CHANNELS="([^"]+)"', rd, re.M).group(1)
creates = re.findall(r'^mamba create -n (\S+) (.*?) \\\n\s+(\S+)\n', rd, re.M)
got = {n: f'mamba create -p envs/{"bakta" if n == "prokka" else n} {a.replace("$CHANNELS", ch)} {p}'
       for n, a, p in creates if n in ('prokka', 'prokka_archaea')}
if got.get('prokka') != cmd.get('CMD1') or got.get('prokka_archaea') != cmd.get('CMD2'):
    fail(f'README recipe {got} differs from the tested commands {cmd}')
for want in ('rc1=0', 'rc2=0', 'ENV bakta has bakta: bakta 1.12.2', 'ENV prokka_archaea has prokka: prokka 1.15.6'):
    if want not in env:
        fail(f'env build evidence lacks {want}')
# (c) verification loop
if not re.search(r'^for env in [^\n]*\bprokka prokka_archaea\b', rd, re.M):
    fail('verification loop lacks prokka_archaea')
# (d) names of the check and its result file
for s in ('submit_scripts/check_annotation_env.sh', 'annotation_env_check.txt'):
    if s not in rd or s.rsplit('/', 1)[-1] not in gp:
        fail(f'{s} not named in both README and generator')
# (e) Prokka cleaning and cache naming
need('Prokka reads `>SeqID EC~~~gene~~~product~~~COG` and otherwise takes all the text after the ID as the product', 'Prokka header rule')
need('the organism tag (nested brackets included) and RefSeq\'s `MULTISPECIES: ` prefix are removed', 'cleaning')
need('`<output>/bakta/proteins_prepared/<name>.<hash>.<tool>.faa`, cached per source file (path, size and modification time)', 'cache naming')
if 'return workdir / f"{p.stem}.{hashlib.md5(key.encode()).hexdigest()[:10]}.{tool}.faa"' not in gp:
    fail('generator cache naming differs')
# (f) stale statements: present at HEAD (positive control), gone now
stale = ('Prokka gets the file as-is because it tolerates plain FASTA.',
         'Both tools live in the same conda env (`conda_env_bakta`, default `prokka`).',
         "Env name is 'prokka' for back-compat; the actual tool installed is Bakta.",
         '# --proteins references converted for Bakta (cached)')
for s in stale:
    if flat(s) not in fh:
        fail(f'positive control: HEAD README lacks {s}')
    if flat(s) in fc:
        fail(f'README still has {s}')
# (g) solver and database statements against the dry-run logs and the Bakta 1.9.4 source
need('Bakta 1.12 requires blast >= 2.17, beside which Prokka 1.15.6\'s perl-bioperl cannot be installed (2026-12: mamba finds no solution for bakta=1.12.2 prokka=1.15.6 with either channel order, and an unpinned `bakta prokka` installs Bakta 1.9.4, which cannot read the version 6 database)', 'solver note')
sv = load('solves.json')['logs']
BF, CF = ['bioconda', 'conda-forge'], ['conda-forge', 'bioconda']
def sel(specs, chans=None):
    return [k for k, v in sv.items() if v['specs'] == specs and (chans is None or v['channels'] == chans)]
pin = ['bakta=1.12.2', 'prokka=1.15.6']
bf, cf = sel(pin, BF), sel(pin, CF)
if not bf or not cf or not all(sv[k]['no_solution'] for k in bf + cf):
    fail(f'no-solution evidence: bioconda-first {bf}, conda-forge-first {cf}')
un = sel(['bakta', 'prokka'])
if not un or not all(sv[k]['bakta'] == '1.9.4' for k in un):
    fail(f'unpinned evidence {[(k, sv[k]["bakta"]) for k in un]}')
req = {v['bakta_requires_blast_217'] for v in sv.values()} - {''}
if not {'1.12.0', '1.12.2'} <= req:
    fail(f'Bakta versions shown to require blast >=2.17.0: {req}')
bl = sel(['blast>=2.17', 'prokka=1.15.6'])
if {tuple(sv[k]['channels']) for k in bl} != {tuple(BF), tuple(CF)} or not all(sv[k]['no_solution'] and sv[k]['prokka_perl_bioperl_blocked'] for k in bl):
    fail(f'blast >=2.17 with prokka evidence {bl}')
po = sel(['prokka=1.15.6'])
if not po or not all(sv[k]['prokka'] == '1.15.6' for k in po):
    fail('prokka alone does not solve')
src = (RESULTS / 'bakta194_schema.txt').read_text()
for s in ("__version__ = '1.9.4'", '__db_schema_version__ = 5', "elif(db_info['major'] > bakta.__db_schema_version__):", "'major': 6"):
    if s not in src:
        fail(f'Bakta 1.9.4 / DB evidence lacks {s}')
# (h) procedure and skip conditions
need('mkdir <output-dir>/before_reannotation && mv <output-dir>/{sv,snv,minor,phava} <output-dir>/before_reannotation/', 'move step')
need('for s in s18_annotate s18b_sv s18c_snv s18d_minor s18e_phava s19_aggregate s20_report; do [ -f $s.sh ] && qsub $s.sh; done', 'submit loop')
for code in ('[ -s "$SV_DIR/events.tsv" ] && [ -f "$SV_DIR/.complete" ]', '[ -s "$SNV_DIR/comparisons.tsv" ] && [ -f "$SNV_DIR/.complete" ]',
             '[ -f "$MINOR_DIR/{s.sample}/.done" ]', '[ -f "$PHAVA_DIR/{s.sample}/.done" ]'):
    if code not in gp:
        fail(f'generator skip condition not found: {code}')
print(f'install commands = tested commands; stale statements {len(stale)} at HEAD, 0 now; solver logs: '
      f'{len(bf)} bioconda-first and {len(cf)} conda-forge-first without solution, unpinned Bakta 1.9.4 (schema 5 vs DB major 6), '
      f'blast>=2.17 blocks prokka in {len(bl)} channel orders')
print('G10 README matches code')
