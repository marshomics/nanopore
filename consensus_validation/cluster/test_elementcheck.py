"""Synthetic test of elementcheck.py: a 300 kb chromosome with an attB core (835 bp) at 150 kb, and an element
circle (core + 15,070 bp body) integrated there by recombination in the core (Campbell model), on either
strand, with the circle's coordinate 0 inside the body. elementcheck.py must find the locus and the core,
rebuild the empty chromosome exactly, and count 25 control reads at each junction (0 at the backgrounds).
Locus and core may be a few bases longer where flank and element agree by chance (5 bp allowed)."""
import os, random, re, subprocess, sys
from pathlib import Path
here = Path(__file__).resolve().parent
rnd = random.Random(7)
comp = str.maketrans('ACGT', 'TGCA')
rc = lambda s: s[::-1].translate(comp)
seq = lambda n: ''.join(rnd.choice('ACGT') for _ in range(n))
left, right, core, body = seq(150000), seq(149165), seq(835), seq(14235)
circle = core + body                                         # 15,070 bp
ok = True
for strand in ('+', '-'):
    ins = core + body + core if strand == '+' else rc(core + body + core)
    empty = left + (core if strand == '+' else rc(core)) + right
    integ = left + ins + right
    rot = 9000; c0 = circle[rot:] + circle[:rot]           # coordinate 0 inside the body
    d = Path(f'/tmp/ec_test_{strand}'.replace('+', 'plus').replace('-', 'minus')); d.mkdir(exist_ok=True)
    (d / 'int.fasta').write_text(f'>chr\n{integ}\n'); (d / 'circ.fasta').write_text(f'>c\n{c0}\n')
    r = subprocess.run([sys.executable, str(here / 'elementcheck.py'), 'SYN', str(d / 'int.fasta'), 'longest',
                        str(d / 'circ.fasta'), 'c', str(d / 'work'), '2', 'control'],
                       capture_output=True, text=True, env=dict(os.environ))
    print(r.stdout, r.stderr[-2000:])
    m = re.search(r'locus (\d+)-(\d+) \((\d+) bp\), core (\d+) bp', r.stdout)
    refs = {}
    for blk in (d / 'work' / 'refs.fa').read_text().split('>')[1:]:
        name, s = blk.split('\n', 1); refs[name] = s.replace('\n', '')
    spans = dict(re.findall(r'SPAN \S+ (\S+) \S+ reads=(\d+)', r.stdout))
    checks = {
        'exit 0': r.returncode == 0,
        # alignment ends may run a few bases on where flank and element agree by chance: allow 5 bp
        'locus = 150000-165905 (+-5 bp)': m is not None and abs(int(m.group(1)) - 150000) <= 5 and abs(int(m.group(2)) - 165905) <= 5,
        'core = 835 (+5 bp)': m is not None and 835 <= int(m.group(4)) <= 840,
        'EMPTY = original chromosome': refs.get('EMPTY') == empty,
        'CIRC is the circle turned': refs.get('CIRC') in (circle + circle) and len(refs.get('CIRC', '')) == len(circle),
        'core centred in CIRC (+-5 bp)': core in refs.get('CIRC', '')[7535 - 417 - 5:7535 - 417 + 835 + 5],
        'CORECHECK True': 'identical: True' in r.stdout,
        'junction counts 25': all(spans.get(k) == '25' for k in ('int_left', 'int_right', 'empty_site', 'circle')),
        'background counts 0': all(spans.get(k) == '0' for k in ('background_int_100k', 'background_empty_100k')),
    }
    for k, v in checks.items():
        print(f'TEST strand {strand}: {k}: {"PASS" if v else "FAIL"}'); ok &= v
print('ALL PASS' if ok else 'SOME FAIL')
