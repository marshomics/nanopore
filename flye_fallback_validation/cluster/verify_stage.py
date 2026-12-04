"""Compare the autocycler folders of a stage test with the snapshot before, and summarise min_search/summary.tsv,
the Flye folders and consensus/ (s12). usage: verify_stage.py <label> <step>"""
import hashlib, sys
from pathlib import Path
A = Path('/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb')
LABEL, STEP = sys.argv[1], sys.argv[2]
run, E = A / LABEL / 'run', A / LABEL / 'evidence'


def tree_sha(d):
    h = hashlib.sha256()
    for p in sorted(Path(d).rglob('*')):
        if p.is_file() and not p.is_symlink():
            h.update(str(p.relative_to(d)).encode() + b'\0' + p.read_bytes())
    return h.hexdigest()


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest() if Path(p).exists() else ''


before = dict(l.split('\t') for l in (E / 'snap_before.tsv').read_text().splitlines() if l)
out = ['sample\tautocycler_folder\tconsensus_replaced\tclustering_moved\tdecision\tmethod\tflye_result\tcollected_equals_autocycler']
for s, h in before.items():
    ac = run / 'autocycler' / s
    now = tree_sha(ac)
    dec = {}
    f = run / 'min_search' / s / 'decision.tsv'
    if f.exists():
        dec = dict(x.split('\t', 1) for x in f.read_text().splitlines() if '\t' in x)
    dflt = run / 'min_search' / s / 'default'
    cons_changed = (dflt / 'consensus_assembly.fasta').exists() and sha(dflt / 'consensus_assembly.fasta') != sha(ac / 'consensus_assembly.fasta')
    cl_moved = (dflt / 'clustering').exists()
    col = run / 'consensus' / f'{s}.fasta'
    out.append('\t'.join([s, 'unchanged' if now == h else 'changed', str(cons_changed), str(cl_moved),
                          dec.get('decision', ''), dec.get('method', ''), dec.get('flye_result', ''),
                          ('yes' if sha(col) == sha(ac / 'consensus_assembly.fasta') else 'no') if col.exists() else 'not collected']))
(E / f'verify_{STEP}.tsv').write_text('\n'.join(out) + '\n')
print('\n'.join(out))
print('unchanged:', sum(1 for l in out[1:] if '\tunchanged\t' in l), 'of', len(out) - 1)
