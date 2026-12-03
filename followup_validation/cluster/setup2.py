"""Second setup: tip runs (7eb6945) in new folders, dorado 2.1.2 regression runs, cfg_P21."""
import re, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
exec(compile(Path(__file__).with_name('setup.py').read_text().split('# test runs')[0], 'setup', 'exec'))
src = (AF2 / 'cfg' / 'cfg_D21.yaml').read_text()
t = setk(setk(src, 'polish_enabled', 'true'), 'polish_install', 'false')
(AF2 / 'cfg' / 'cfg_P21.yaml').write_text(t)
exec(compile('def make_run' + Path(__file__).with_name('setup.py').read_text().split('def make_run')[1].split('for n in')[0], 'mk', 'exec'))
for n in ('snv_tip', 'pol_tip', 'ts_tip', 'snv_d21', 'pol_d21'):
    make_run(n)
make_run('minor_tip', annotated=('Helper_aerob',))
print('runs:', sorted(p.name for p in (AF2 / 'runs').iterdir()))
print('cfg_P21 keys:', [l for l in t.splitlines() if re.match(r'^(polish_enabled|polish_install|dorado_binary|polish_models_dir):', l)])
