"""Shared helpers of the checks: the commits under test (read through git) and the results."""
import hashlib, json, os, shutil, subprocess, sys, tarfile, tempfile
from pathlib import Path

FOLDER = Path(__file__).resolve().parent.parent
REPO = FOLDER.parent
RESULTS = FOLDER / 'results'
GIT = os.environ.get('GIT') or shutil.which('git') or 'git'
HEAD = 'd4c3ed21557c02ffd920734436323fd958925b7c'   # before these changes
COMMITS = ['2ba5ee1e6eabca02a9a013645060c6e81a4f447f',   # size check in s12, per-sample --min_assemblies
           '61ee5675e1665a50ab1641196f5c54269187cc0e']   # README: choosing the minimum on a scratch copy
CAND = COMMITS[-1]
# The cluster tests ran a tree labelled 5ec8316 (results are keyed by it): CAND before one README sentence on the
# stages' holds was reworded. k2 compares its generator blob with CAND's, k8 its README commands with CAND's.
TESTED = '5ec8316'
TEST = '/ebio/abt3_scratch/jmarsh/software/science/recluster'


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


def tree(commit):
    """The commit's files in a temporary folder (git archive), removed at exit."""
    d = Path(tempfile.mkdtemp(prefix=f'tree_{commit[:7]}_'))
    r = subprocess.run([GIT, '-C', str(REPO), 'archive', '--format=tar', commit], capture_output=True)
    if r.returncode:
        fail(f'git archive {commit[:7]}')
    tf = d / 't.tar'; tf.write_bytes(r.stdout)
    with tarfile.open(tf) as t:
        t.extractall(d)
    tf.unlink()
    import atexit; atexit.register(shutil.rmtree, d, True)
    return d


def load(name):
    p = RESULTS / name
    if not p.exists():
        fail(f'result {name} missing')
    return json.load(open(p)) if name.endswith('.json') else p.read_text()
