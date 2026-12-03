"""Shared helpers of the checks: the commits under test (read through git) and the results."""
import hashlib, json, os, shutil, subprocess, sys
from pathlib import Path

FOLDER = Path(__file__).resolve().parent.parent
REPO = FOLDER.parent
RESULTS = FOLDER / 'results'
GIT = os.environ.get('GIT') or shutil.which('git') or 'git'
HEAD = '9c08bb4243d8748be6881b6e36c5a54fed974bfd'   # before the fixes
COMMITS = ['e7cbe7b81331c0053d731960482e7145f1ce5402',   # dorado polishing model check
           '975bde057d86ea9ddb52ab9a06e7489843c92492',   # type-strain DB message
           'ff04049ef2495dc23d1e6ce12ec7e7b146ceea51',   # minority variants without annotation
           '7eb6945f2b88a8fb4e870136650722eb37ebf172',   # dorado 2.2 variants.vcf.gz
           '2bb89f4a6b6c6fb3cdc5885b64a229b72d7e6da2']   # curl's progress meter out of the WARN
CAND = COMMITS[-1]                                        # the tip: the files every candidate claim is about
AF2 = '/ebio/abt3_scratch/jmarsh/software/science/followup_fix'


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


def head_blob(rel):
    return git_blob(head_text(rel))


def load(name):
    p = RESULTS / name
    if not p.exists():
        fail(f'result {name} missing')
    return json.load(open(p)) if name.endswith('.json') else p.read_text()
