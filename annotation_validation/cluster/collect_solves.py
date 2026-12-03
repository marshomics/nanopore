"""Collect the dry-run solver logs behind the README's install note into evidence/solves.json."""
import hashlib, json, re, shlex, sys, time
from pathlib import Path
AF = Path(sys.argv[1]); T = Path('/ebio/abt3_scratch/jmarsh/software/science/prokka_proteins_test')

def parse(cmd):
    toks = shlex.split(cmd.split('>')[0] if "'" not in cmd else cmd.split(' > ')[0])
    last = max(i for i, t in enumerate(toks) if t == '-c')
    return {'channels': [toks[i + 1] for i, t in enumerate(toks) if t == '-c'],
            'strict': '--strict-channel-priority' in toks, 'specs': toks[last + 2:]}

def rec(log, cmd, source):
    t = log.read_text()
    added = {m.group(1): m.group(2) for m in re.finditer(r'^\s*\+ (\S+) +(\S+) ', t, re.M)}
    req = re.search(r'bakta (1\.12\.\d)\*\*\s+is (?:not )?installable (?:because|and) it requires\n(?:\u2502[^\n]*\n)*?\u2502  \u251c\u2500 blast >=2\.17\.0', t)
    blk = re.search(r'prokka 1\.15\.6\*\*\s+is not installable because it requires\n(?:[ \u2502][^\n]*\n)*?   [\u251c\u2514]\u2500 perl-bioperl >=1\.7\.2\s+but there are no viable options', t)
    return dict(parse(cmd), command=cmd, command_source=source, sha256=hashlib.sha256(t.encode()).hexdigest(),
                mtime_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime(log.stat().st_mtime)),
                no_solution='Could not solve' in t, dns_error='Could not resolve host' in t,
                bakta=added.get('bakta', ''), prokka=added.get('prokka', ''), blast=added.get('blast', ''),
                bakta_requires_blast_217=req.group(1) if req else '', prokka_perl_bioperl_blocked=bool(blk))

out, excluded = {}, {}
for n in ('solve', 'solve2', 'solve3', 'solve_cf', 'solve_cfstrict', 'solve_po'):
    sge = T / f'{n}.sge'
    cmd = next(l.strip() for l in sge.read_text().splitlines() if ' create ' in l and '--dry-run' in l)
    out[f'prokka_proteins_test/{n}.txt'] = rec(T / f'{n}.txt', cmd, str(sge))
script = Path(__file__).resolve().parent / 'build_envs.sh'  # the login-node job script
loop = re.search(r'for spec in (.*); do', script.read_text()).group(1)
specs = re.findall(r'"([^"|]+)\|([^"]+)"', loop)
for i, (ch, pk) in enumerate(specs, 1):
    log = AF / 'logs' / f'solve_{i}.txt'
    r = rec(log, f'mamba create -n solve_check_{i} --dry-run --yes {ch} {pk}', f'{script} (loop spec {i})')
    (excluded if r['dns_error'] else out)[f'annot_fix/logs/solve_{i}.txt'] = r
for tag, ch in (('bf', '-c bioconda -c conda-forge'), ('cf', '-c conda-forge -c bioconda')):
    out[f'annot_fix/logs/solve_blast_{tag}.txt'] = rec(AF / 'logs' / f'solve_blast_{tag}.txt',
        f"mamba create -n solve_check_{tag} --dry-run --yes {ch} 'blast>=2.17' prokka=1.15.6", 'interactive login-node command')
json.dump({'logs': out, 'excluded': excluded}, open(AF / 'evidence' / 'solves.json', 'w'), indent=1)
for k, v in list(out.items()) + [('EXCLUDED ' + k, v) for k, v in excluded.items()]:
    print(k, '|', ' '.join(v['channels']), '| strict' if v['strict'] else '|', ' '.join(v['specs']), '| nosolve' if v['no_solution'] else '|',
          'dns' if v['dns_error'] else '', f"bakta={v['bakta']} prokka={v['prokka']} blast={v['blast']} req217={v['bakta_requires_blast_217']} bioperl_blocked={v['prokka_perl_bioperl_blocked']}")
