#!/usr/bin/env python3
"""Topology readers of snv_tools, minor_variants, sv_genotype and phava_tools on a corpus of FASTA
headers, for a candidate tree and the HEAD tree (positive control: the HEAD snv_tools reader).
usage: topology_test.py <candidate tree> <HEAD tree> <out.json>"""
import ast, hashlib, json, re, sys
from pathlib import Path

CAND, HEAD, OUT = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
# (header, expected topology from the rule: circular=true/yes/y/1 or topology=circular)
CORPUS = [
    ('1 length=1788726 circular=true topology=circular', True),   # Autocycler consensus, Tube15
    ('1 length=2483246 circular=true topology=circular', True),   # Autocycler consensus, B4_no3
    ('1 length=3283269', False),                                  # BW29427_SC_ara_C03, linear > 1 Mb
    ('239 length=1257880', False),                                # BW29427_SC_ara_C03, linear > 1 Mb
    ('17 length=46031', False),                                   # linear, small
    ('1 length=1788725 circular=true topology=circular', True),   # polished: length rewritten
    ('1 length=1788726 depth=1.00x circular=true topology=circular', True),   # 0.8.1 combine --reads
    ('2 length=3283269 depth=0.98x', False),                      # 0.8.1 combine --reads, linear
    ('NZ_CP029256.1 Methanobrevibacter smithii chromosome, complete genome', False),   # NCBI, untagged
    ('NZ_CP029256 circular=true', True),                          # tagged external reference
    ('contig_1 circular=false', False),
    ('contig_1 topology=linear', False),
    ('contig_1 topology=circular', True),
    ('contig_1 Circular=True', True),
    ('contig_1 circular=Y', True),
    ('contig_1 circular=yes', True),
    ('contig_1 circular=1', True),
    ('contig_1 circular=no topology=circular', False),            # explicit circular= decides
    ('contig_1', False),
]
LINEAR_BIG = ['1 length=3283269', '239 length=1257880']


def blob(p):
    d = Path(p).read_bytes()
    return hashlib.sha1(b'blob %d\0' % len(d) + d).hexdigest()


def load(path, names):
    """Top-level functions/classes `names` of a module, executed without its imports."""
    tree = ast.parse(Path(path).read_text())
    nodes = [n for n in tree.body if getattr(n, 'name', None) in names]
    g = {'re': re}
    exec(compile(ast.Module(nodes, []), str(path), 'exec'), g)
    return g


def length_of(h):
    m = re.search(r'length=(\d+)', h)
    return int(m.group(1)) if m else (2_000_000 if 'complete genome' in h else 1000)


res = {}
for mod in ('snv_tools', 'minor_variants', 'phava_tools'):
    f = load(CAND / f'{mod}.py', {'is_circular'})['is_circular']
    res[mod] = [f(h) for h, _ in CORPUS]
sv = load(CAND / 'sv_genotype.py', {'is_circular', 'Contig'})['Contig']
res['sv_genotype'] = [sv(h.split()[0], h.partition(' ')[2], 'ACGT').circular for h, _ in CORPUS]
head_snv = load(HEAD / 'snv_tools.py', {'is_circular'})['is_circular']
head = [head_snv(h, length_of(h)) for h, _ in CORPUS]
code = {f'{t}/{m}.py': blob(root / f'{m}.py') for t, root in (('cand', CAND), ('head', HEAD))
        for m in ('snv_tools', 'minor_variants', 'sv_genotype', 'phava_tools')}
json.dump({'code': code, 'corpus': [h for h, _ in CORPUS], 'expected': [e for _, e in CORPUS],
           'results': res, 'head_snv': head, 'linear_big': LINEAR_BIG}, open(OUT, 'w'), indent=1)
bad = [(m, h) for m, v in res.items() for (h, e), x in zip(CORPUS, v) if x != e]
print(f'{len(CORPUS)} headers, {len(bad)} disagreements with the rule:', bad)
print('HEAD snv_tools on the linear >1 Mb headers:', [head[[h for h, _ in CORPUS].index(x)] for x in LINEAR_BIG])
