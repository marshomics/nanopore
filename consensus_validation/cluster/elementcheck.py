"""Reads for the integrated and the excised state of a mobile element.
usage: elementcheck.py <sample> <int.fasta> <int contig|longest> <circle.fasta> <circle contig> <workdir> <threads>
INT: a chromosome with the element integrated. The locus [L, R) is where the circle aligns to INT (alignments
>= 1 kb, identity >= 0.95, within one circle length of the longest one). Site-specific integration leaves the
core of the att site at both ends of the locus, so R - L = circle length + core length k. EMPTY: INT without
one circle length from L (one core copy stays, as in an empty attB site). CIRC: the circle turned so that its
core is in the middle. Reads (all of the sample) are mapped to INT+EMPTY+CIRC; a read supports a junction when
one of its alignments covers the core and 1 kb beyond it on both sides (unique read names):
int_left = chromosome|core|element, int_right = element|core|chromosome, empty_site = chromosome|core|chromosome,
circle = element|core|element (an excised circle, or element copies in tandem).
Depth: aligned bases per base; element = locus of INT plus CIRC over the circle length, chromosome = the rest
of INT plus EMPTY over the chromosome length without the locus."""
import os, subprocess, sys
from pathlib import Path
S, INTFA, INTC, CFA, CC, D, T = sys.argv[1:8]
MM = os.environ.get('MINIMAP2_DIR', '/tmp/global2/jmarsh/code/conda_envs/mmseqs/bin')
FQ = f'/ebio/abt3_scratch/<user>/output/20250430_1510/fastq_filtered/{S}.fastq'
D = Path(D); D.mkdir(parents=True, exist_ok=True)

def fasta(p):
    seqs, name = {}, None
    for line in open(p):
        line = line.rstrip('\n')
        if line.startswith('>'):
            name = line[1:].split()[0]; seqs[name] = []
        elif name is not None:
            seqs[name].append(line)
    return {k: ''.join(v) for k, v in seqs.items()}

def paf(cmd):
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    return [l.split('\t') for l in out.splitlines()]

ints = fasta(INTFA)
INTC = max(ints, key=lambda k: len(ints[k])) if INTC == 'longest' else INTC
INT, C0 = ints[INTC], fasta(CFA)[CC]
print(f'INPUT {S} INT = {INTFA} contig {INTC}; circle = {CFA} contig {CC}')
(D / 'int.fa').write_text(f'>INT\n{INT}\n'); (D / 'c0.fa').write_text(f'>C0\n{C0}\n')
al = [a for a in paf([f'{MM}/minimap2', '-x', 'asm5', '-c', str(D / 'int.fa'), str(D / 'c0.fa')])
      if int(a[10]) >= 1000 and int(a[9]) / int(a[10]) >= 0.95]
best = max(al, key=lambda a: int(a[10]))
loc = [a for a in al if abs(int(a[7]) - int(best[7])) <= len(C0)]
for a in sorted(loc, key=lambda a: int(a[7])):
    print(f'ELEMENTALN {S} circle {a[2]}-{a[3]} {a[4]} INT {a[7]}-{a[8]} id={int(a[9]) / int(a[10]):.4f}')
L, R = min(int(a[7]) for a in loc), max(int(a[8]) for a in loc)
CL = len(C0); k = max(0, (R - L) - CL)                     # core length
first = min(loc, key=lambda a: int(a[7]))                  # circle piece at the start of the locus
cs = int(first[2]) % CL if first[4] == '+' else (int(first[3]) - k) % CL   # circle position where the core starts
H = CL // 2; s0 = (cs + k // 2 - H) % CL                   # turn the circle so that the core is centred
CIRC = C0[s0:] + C0[:s0]
cc = H - k // 2                                            # core start in CIRC
EMPTY = INT[:L] + INT[L + CL:]                             # one core copy stays, at [L, L + k)
assert len(EMPTY) == len(INT) - CL and len(CIRC) == CL and CIRC[cc:cc + k] == (C0 + C0)[cs:cs + k]
rc = lambda s: s[::-1].translate(str.maketrans('ACGTacgt', 'TGCAtgca'))
same = (CIRC[cc:cc + k] if first[4] == '+' else rc(CIRC[cc:cc + k])) == INT[L:L + k] == INT[R - k:R]
print(f'CORECHECK {S} core of the circle and both core copies in INT identical: {same}')
print(f'ELEMENT {S} INT {len(INT)} bp, circle {CL} bp, locus {L}-{R} ({R - L} bp), core {k} bp '
      f'(INT {L}-{L + k} and {R - k}-{R}; circle {cs}-{cs + k}, strand {first[4]}), EMPTY {len(EMPTY)} bp')
(D / 'refs.fa').write_text(f'>INT\n{INT}\n>EMPTY\n{EMPTY}\n>CIRC\n{CIRC}\n')
M = 1000
if len(sys.argv) > 8 and sys.argv[8] == 'control':
    # positive control: 25 error-free 6 kb reads across each junction, each starting 1.2-3.8 kb before the
    # window, half of them reverse-complemented; every count below should be 25 (backgrounds: 0)
    import random
    rnd = random.Random(1); comp = str.maketrans('ACGTacgt', 'TGCAtgca'); out = []
    for name, ref, a in (('int_left', INT, L - M), ('int_right', INT, R - k - M), ('empty_site', EMPTY, L - M),
                         ('circle', CIRC, cc - M)):
        for i in range(25):
            s = a - rnd.randint(200, 2800); r = ref[s:s + 2 * M + k + 3000]
            r = r[::-1].translate(comp) if i % 2 else r
            out.append(f'@{name}_{i}\n{r}\n+\n{"5" * len(r)}\n')
    FQ = str(D / 'control.fastq'); Path(FQ).write_text(''.join(out)); S = S + '_control'
reads = paf([f'{MM}/minimap2', '-t', T, '-x', 'map-ont', '--secondary=no', str(D / 'refs.fa'), FQ])
print(f'MAPPED {S} {len(set(a[0] for a in reads))} reads with alignments')

def span(ref, a, b):
    return len({x[0] for x in reads if x[5] == ref and int(x[7]) <= a and int(x[8]) >= b})

for name, ref, a, b in (('int_left', 'INT', L - M, L + k + M), ('int_right', 'INT', R - k - M, R + M),
                        ('empty_site', 'EMPTY', L - M, L + k + M), ('circle', 'CIRC', cc - M, cc + k + M),
                        ('background_int_100k', 'INT', 100000 - M, 100000 + k + M),
                        ('background_empty_100k', 'EMPTY', 100000 - M, 100000 + k + M)):
    print(f'SPAN {S} {name} {ref}:{a}-{b} reads={span(ref, a, b)}')
e = c = 0
for a in reads:
    ts, te = int(a[7]), int(a[8])
    if a[5] == 'CIRC':
        e += te - ts
    elif a[5] == 'INT':
        ov = max(0, min(te, R) - max(ts, L)); e += ov; c += te - ts - ov
    else:
        c += te - ts
dc, de = c / (len(INT) - (R - L)), e / len(C0)   # each read lands on one of the two copies
print(f'DEPTH {S} chromosome {dc:.1f}x element {de:.1f}x element/chromosome {de / dc:.2f}')
