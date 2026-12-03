'''Shared loader for the cluster checks: results/followup.json bound to the commits.'''
import re, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import AF2, CAND, COMMITS, HEAD, cand_blob, fail, git_blob, head_blob, load, show

ev = load('followup.json')
SHORT = {c[:7]: c for c in [HEAD] + COMMITS}
MODEL22 = 'dna_r10.4.1_e8.2_400bps_polish_bacterial_methylation@v2.0'
MODEL21 = 'dna_r10.4.1_e8.2_400bps_polish_bacterial_methylation_v5.0.0'
SHARED = '/ebio/abt3_projects2/Gut_nanopore/data/models'

def tree_ok(tree, files=('generate_pipeline.py',)):
    '''the uploaded tree is the commit: its files' blobs equal git's'''
    for f in files:
        if ev['trees'][tree][f] != git_blob(show(SHORT[tree], f)):
            fail(f'tree {tree}: {f} is not the commit')

def bound(step, tree):
    b = ev['bind'].get(step)
    if not b or b['tree'] != tree or not b['bound'] or b['rc'] != 0:
        fail(f'{step}: not the script {tree} generates ({b})')
    tree_ok(tree)
    return b

def attempts(run, stage):
    return ev['attempts'].get(run, {}).get(stage, [])

def has(lines, pat):
    return any(re.search(pat, l) for l in lines)

def secs(a):
    from datetime import datetime
    t = [datetime.strptime(l.split(' ', 1)[0], '%Y-%m-%dT%H:%M:%SZ') for l in (a[0], a[-1])]
    return (t[1] - t[0]).total_seconds()
