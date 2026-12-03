'''H1: polish_tools.py model (candidate) against stub dorado programs.'''
import gzip, json, os, stat, struct, subprocess, sys, tempfile
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import cand_text, fail

T = Path(tempfile.mkdtemp(prefix='h1_'))
pt = T / 'polish_tools.py'; pt.write_bytes(cand_text('polish_tools.py'))
cap = T / 'capture.json'
STUB = '#!' + sys.executable + '''
import json, os, shutil, sys, time
a = sys.argv[1:]
md = a[a.index('--models-directory') + 1]
shutil.copyfile(a[1], %(cap)r + '.bam')
json.dump({'argv': a, 'md_writable': os.access(md, os.W_OK), 'md_entries': os.listdir(md),
           'md_mode': oct(os.stat(md).st_mode & 0o777), 'bai': os.path.exists(a[1] + '.bai')}, open(%(cap)r, 'w'))
mode = %(mode)r
if mode == 'sleep':
    time.sleep(30)
if mode == 'resolve':
    print('[2026-12-03 10:44:00.882] [info] Auto resolving the model.')
    print('[2026-12-03 10:44:00.882] [debug] Resolved model from input data: TESTMODEL@v9')
    print("[2026-12-03 10:44:01.015] [error] Failed to download polish model: 'TESTMODEL@v9'.")
sys.exit(1)
'''
def stub(mode):
    p = T / f'dorado_{mode}'
    p.write_text(STUB % {'cap': str(cap), 'mode': mode})
    p.chmod(p.stat().st_mode | stat.S_IXUSR)
    return p
def probe(dorado, models, timeout=120):
    r = subprocess.run([sys.executable, str(pt), 'model', '--dorado', str(dorado), '--basecall-model',
                        'dna_r10.4.1_e8.2_400bps_sup@v5.2.0', '--models-dir', str(models), '--timeout', str(timeout)],
                       capture_output=True, text=True, env={**os.environ, 'TMPDIR': str(T / 'tmp')})
    return r.returncode, r.stdout.strip().splitlines()[-1] if r.stdout.strip() else ''
(T / 'tmp').mkdir()
M = T / 'models'; M.mkdir()
listing = lambda: sorted((str(p.relative_to(M)), p.stat().st_size) for p in M.rglob('*'))
res = stub('resolve')
# (a) missing, incomplete, empty weights, complete
rc, out = probe(res, M)
if (rc, out) != (1, f'MISSING TESTMODEL@v9 {M}'):
    fail(f'(a) absent model: {rc} {out!r}')
d = M / 'TESTMODEL@v9'; d.mkdir(); (d / 'config.toml').write_text('x')
rc, out = probe(res, M)
if (rc, out) != (1, f'MISSING TESTMODEL@v9 {M}'):
    fail(f'(a) model without weights.pt: {rc} {out!r}')
(d / 'weights.pt').write_bytes(b'')
rc, out = probe(res, M)
if (rc, out) != (1, f'MISSING TESTMODEL@v9 {M}'):
    fail(f'(a) empty weights.pt: {rc} {out!r}')
(d / 'weights.pt').write_bytes(b'w')
before = listing()
rc, out = probe(res, M)
if (rc, out) != (0, f'OK TESTMODEL@v9 {d}'):
    fail(f'(a) complete model: {rc} {out!r}')
if listing() != before:
    fail('(a) the models folder changed')
# (b) what dorado was given
c = json.load(open(cap)); a = c['argv']
want = ['polish', None, None, '--bacteria', '--models-directory', None, '-x', 'cpu', '-t', '1', '-o', None, '--vcf', '--any-bam', '-v']
if len(a) != len(want) or any(w is not None and w != x for w, x in zip(want, a)):
    fail(f'(b) dorado arguments {a}')
probe_dir = a[5]
if Path(probe_dir).resolve() == M.resolve() or not Path(probe_dir).resolve().is_relative_to((T / 'tmp').resolve()):
    fail(f'(b) --models-directory {probe_dir} is not a folder of its own under TMPDIR')
if c['md_writable'] or c['md_entries'] or c['md_mode'] != '0o555' or not c['bai']:
    fail(f"(b) probe models folder writable={c['md_writable']} entries={c['md_entries']} mode={c['md_mode']} bai={c['bai']}")
raw = gzip.decompress(open(str(cap) + '.bam', 'rb').read())
lt = struct.unpack('<i', raw[4:8])[0]; hdr = raw[8:8 + lt].decode()
if raw[:4] != b'BAM\x01' or '@RG\tID:probe\tPL:ONT\tDS:basecall_model=dna_r10.4.1_e8.2_400bps_sup@v5.2.0\tSM:probe' not in hdr:
    fail(f'(b) BAM header {hdr!r}')
if os.listdir(T / 'tmp'):
    fail(f"(b) temporary folder left: {os.listdir(T / 'tmp')}")
# (c) errors
rc, out = probe(stub('silent'), M)
if rc != 2 or not out.startswith('ERROR dorado polish named no model (exit 1)'):
    fail(f'(c) silent dorado: {rc} {out!r}')
rc, out = probe(T / 'no_such_dorado', M)
if rc != 2 or not out.startswith('ERROR dorado not found'):
    fail(f'(c) missing dorado: {rc} {out!r}')
rc, out = probe(stub('sleep'), M, timeout=2)
if rc != 2 or out != 'ERROR dorado polish named no model within 2 s':
    fail(f'(c) slow dorado: {rc} {out!r}')
if os.listdir(T / 'tmp'):
    fail(f"(c) temporary folders left: {os.listdir(T / 'tmp')}")
print('missing, incomplete, empty and complete model; dorado arguments, read-only empty probe folder, BAM header, cleanup; three error cases')
print('H1 model probe correct')
