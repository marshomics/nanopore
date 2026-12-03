"""Set up the follow-up tests: model folder, test runs (copies and read-only links), configs, sample sheets."""
import os, re, shutil, sys
from pathlib import Path
AF2 = Path('/ebio/abt3_scratch/jmarsh/software/science/followup_fix')
AF = Path('/ebio/abt3_scratch/jmarsh/software/science/annot_fix'); SRC = AF / 'mini' / 'run'
MODEL = 'dna_r10.4.1_e8.2_400bps_polish_bacterial_methylation@v2.0'
CLAIR3 = '/tmp/global2/jmarsh/code/conda_envs/clair3_models/r1041_e82_400bps_sup_v520'
D21 = '/ebio/abt3_scratch/jmarsh/software/dorado_212/dorado-2.1.2-linux-x64/bin/dorado'
assert Path(CLAIR3, 'pileup.pt').is_file() and Path(CLAIR3, 'full_alignment.pt').is_file(), 'clair3 model'
# folder holding the @v2.0 model (downloaded earlier by the login-node probe test into polish_probe/proxy_models)
mv2 = AF2 / 'models_v2'
if not (mv2 / MODEL / 'weights.pt').is_file():
    shutil.copytree(AF / 'polish_probe' / 'proxy_models' / MODEL, mv2 / MODEL)
# configs
base = (AF / 'mini' / 'cfg_C.yaml').read_text()
def setk(t, k, v):
    t2, n = re.subn(rf'(?m)^{k}:.*$', f'{k}: {v}', t)
    assert n == 1, k
    return t2
base = setk(base, 'snv_clair3_model', CLAIR3)
cfgs = {'S0': {}, 'S1': {'polish_models_dir': str(mv2)},
        'P0': {'polish_enabled': 'true', 'polish_install': 'false'},
        'P1': {'polish_enabled': 'true', 'polish_install': 'false', 'polish_models_dir': str(mv2)},
        'D21': {'dorado_binary': D21}, 'C3P': {'snv_caller': 'C3P'}}
(AF2 / 'cfg').mkdir(exist_ok=True)
for n, kv in cfgs.items():
    t = base
    for k, v in kv.items():
        t = setk(t, k, v)
    (AF2 / 'cfg' / f'cfg_{n}.yaml').write_text(t)
# sample sheets: as before, and one without Helper_aerob's reference_proteins
ss = (AF / 'mini' / 'ss.tsv').read_text().splitlines()
hdr = ss[0].split('\t'); ri = hdr.index('reference_proteins'); si = hdr.index('sample')
(AF2 / 'ss.tsv').write_text('\n'.join(ss) + '\n')
rows = [ss[0]] + ['\t'.join(f[:ri] + [''] + f[ri + 1:]) if f[si] == 'Helper_aerob' else '\t'.join(f)
                  for f in (l.split('\t') for l in ss[1:])]
(AF2 / 'ss_noref.tsv').write_text('\n'.join(rows) + '\n')
# test runs
def make_run(name, annotated=('G0349_i1', 'Helper_aerob')):
    R = AF2 / 'runs' / name
    if R.exists():
        return R
    for d in ('consensus', 'gtdbtk'):
        shutil.copytree(SRC / d, R / d)
    for s in ('G0349_i1', 'Helper_aerob'):
        (R / 'fastq_filtered').mkdir(parents=True, exist_ok=True)
        os.symlink(SRC / 'fastq_filtered' / f'{s}.fastq', R / 'fastq_filtered' / f'{s}.fastq')
        (R / 'mapping' / s).mkdir(parents=True, exist_ok=True)
        for f in (SRC / 'mapping' / s).iterdir():
            os.symlink(f, R / 'mapping' / s / f.name)
        if s in annotated:
            shutil.copytree(SRC / 'bakta' / s, R / 'bakta' / s)
    return R
for n in ('snv_head', 'snv_cand', 'pol_head', 'pol_cand', 'ts_head', 'ts_cand'):
    make_run(n)
make_run('minor_cand', annotated=('Helper_aerob',))
print('setup done:', sorted(p.name for p in (AF2 / 'runs').iterdir()), sorted(p.name for p in (AF2 / 'cfg').iterdir()))
print('models_v2:', sorted(os.listdir(mv2 / MODEL)))
print('ss_noref Helper_aerob row:', [l for l in rows if l.split('\t')[si] == 'Helper_aerob'][0].split('\t')[ri] == '')
