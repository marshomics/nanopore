"""Shared loader for the scenario gates: results/scenario.json bound to HEAD and the candidate."""
import hashlib, re, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RESULTS, cand_blob, fail, git_blob, head_text, load

AF = '/ebio/abt3_scratch/jmarsh/software/science/annot_fix'
RUN = f'{AF}/mini/run'
ev = load('scenario.json')
HEAD_BLOB = git_blob(head_text('generate_pipeline.py'))
CAND_BLOB = cand_blob('generate_pipeline.py')

def bound(name, tree):
    b = ev['bind'].get(name, {})
    want = HEAD_BLOB if tree == 'head' else CAND_BLOB
    if not b.get('exists') or not b.get('bound') or b.get('blob') != want:
        fail(f'{name}: not the script the {tree} generator writes ({b})')

def attempt(stage, i):
    a = ev['attempts'].get(stage, [])
    if len(a) <= i:
        fail(f'{stage}: attempt {i + 1} missing ({len(a)} attempts)')
    return a[i]

def has(lines, pat):
    return any(re.search(pat, l) for l in lines)
