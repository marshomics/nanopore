"""Third setup: runs of the final tip (2bb89f4) in new folders, like the 7eb6945 runs of setup2.py."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
exec(compile(Path(__file__).with_name('setup.py').read_text().split('# configs')[0], 'setup', 'exec'))
exec(compile('def make_run' + Path(__file__).with_name('setup.py').read_text().split('def make_run')[1].split('for n in')[0], 'mk', 'exec'))
for n in ('snv_t3', 'pol_t3', 'ts_t3', 'snv_d21_t3', 'pol_d21_t3'):
    make_run(n)
make_run('minor_t3', annotated=('Helper_aerob',))
print('runs:', sorted(p.name for p in (AF2 / 'runs').iterdir()))
