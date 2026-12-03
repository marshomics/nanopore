"""Shared helpers of the checks: the commits under test (read through git) and the results."""
import hashlib, importlib.util, json, os, shutil, subprocess, sys, tempfile
from pathlib import Path

FOLDER = Path(__file__).resolve().parent.parent
REPO = FOLDER.parent
RESULTS = FOLDER / 'results'
GIT = os.environ.get('GIT') or shutil.which('git') or 'git'
HEAD = '950593b3e3b47b45e26a1cd3115ce62d01413392'   # before the fixes
CAND = '2af3af284ccc9f2bc64d1b663631153363715786'   # the four fixes (last of ce293cc, 4ccfb18, 74ed52a, 2af3af2)


def fail(msg):
    print('FAIL', msg)
    sys.exit(1)


def git_blob(data):
    return hashlib.sha1(b'blob %d\0' % len(data) + data).hexdigest()


def show(commit, rel):
    r = subprocess.run([GIT, '-C', str(REPO), 'show', f'{commit}:{rel}'], capture_output=True)
    if r.returncode:
        fail(f'no {rel} in {commit[:7]}')
    return r.stdout


def head_text(rel):
    return show(HEAD, rel)


def cand_text(rel):
    return show(CAND, rel)


def cand_blob(rel):
    return git_blob(cand_text(rel))


def load_generator(text, name):
    """Import a generate_pipeline.py given as bytes; returns the module."""
    d = Path(tempfile.mkdtemp(prefix='gen_'))
    f = d / f'{name}.py'
    f.write_bytes(text)
    spec = importlib.util.spec_from_file_location(name, f)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


def resolver_ns(gen_module):
    ns = {'__name__': 'resolver'}
    exec(compile(gen_module.ANNOTATION_PLAN_PY, 'resolver', 'exec'), ns)
    return ns


def load(name):
    p = RESULTS / name
    if not p.exists():
        fail(f'result {name} missing')
    return json.load(open(p))
