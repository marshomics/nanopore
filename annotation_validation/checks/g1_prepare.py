"""G1: prepare_proteins of the candidate resolver vs HEAD on a fixture corpus."""
import os, subprocess, sys, tempfile, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import cand_text, fail, head_text, load_generator, resolver_ns

cand = resolver_ns(load_generator(cand_text('generate_pipeline.py'), 'gen_cand'))
head = resolver_ns(load_generator(head_text('generate_pipeline.py'), 'gen_head'))

T = Path(tempfile.mkdtemp(prefix='g1_'))
seq = 'MKVLAAGIVGLLLAQSTPAAAQ\nMKVLAAGIVG\n'
plain = [  # (header after '>', expected cleaned product)
    ('WP_000001.1 chorismate mutase [Escherichia coli]', 'chorismate mutase'),
    ('WP_000002.1 MULTISPECIES: multiprotein bridging factor aMBF1 [Methanobrevibacter]', 'multiprotein bridging factor aMBF1'),
    ('WP_000003.1 4Fe-4S binding protein [Methanobrevibacter intestini]', '4Fe-4S binding protein'),
    ('WP_000004.1 hypothetical protein [Escherichia coli str. K-12 substr. MG1655]', 'hypothetical protein'),
    ('WP_000005.1 [Escherichia coli]', 'hypothetical protein'),
    ('WP_000006.1', 'hypothetical protein'),
    ('WP_000007.1 protein [2Fe-2S] ferredoxin [Methanobrevibacter smithii]', 'protein [2Fe-2S] ferredoxin'),
]
nested = [('WP_000008.1 bile acid dehydratase [[Clostridium] scindens ATCC 35704]', 'bile acid dehydratase')]
def write(p, headers):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(''.join(f'>{h}\n{seq}' for h in headers))
    return p
refseq = write(T / 'in' / 'refseq.faa', [h for h, _ in plain + nested])
refseq_nn = write(T / 'in' / 'refseq_nonnested.faa', [h for h, _ in plain])
prokka_fmt = write(T / 'in' / 'prokka_fmt.faa', ['P1 2.7.2.4~~~thrA~~~aspartokinase~~~COG0460', 'P2 ~~~~~~DNA gyrase subunit B~~~'])
bakta_fmt = write(T / 'in' / 'bakta_fmt.faa', ['B1 thrA~~~aspartokinase~~~EC:2.7.2.4,UniRef:UniRef90_P00561', 'B2 ~~~DNA gyrase subunit B~~~'])
gbk = T / 'in' / 'ref.gbk'
gbk.write_text('''LOCUS       TEST1                    60 bp    DNA     linear   BCT 01-JAN-2026
FEATURES             Location/Qualifiers
     CDS             1..30
                     /locus_tag="T_0001"
                     /gene="abcA"
                     /product="ABC transporter
                     ATP-binding protein"
                     /EC_number="7.6.2.1"
                     /db_xref="UniProtKB:Q00001"
                     /translation="MKVLAAGIVG"
     CDS             31..60
                     /locus_tag="T_0002"
                     /pseudo
                     /product="pseudo thing"
                     /translation="MKV"
ORIGIN
        1 atgaaagtgc tggcggcggg cattgtgggc atgaaagtgc tggcggcggg cattgtgggc
//
''')

def prep(ns, src, tool, wd):
    return ns['prepare_proteins'](str(src), tool, Path(wd))

def headers(p):
    return [l[1:].rstrip('\n') for l in open(p) if l.startswith('>')]
def seqs(p):
    return [l for l in open(p) if not l.startswith('>')]

# (a) Prokka + RefSeq FASTA
p, how = prep(cand, refseq, 'prokka', T / 'c')
if p == str(refseq) or not how.startswith('converted('):
    fail(f'(a) candidate did not convert RefSeq FASTA for Prokka: {how}')
exp = [f'{h.split(" ", 1)[0]} ~~~~~~{prod}~~~' for h, prod in plain + nested]
if headers(p) != exp:
    fail(f'(a) Prokka headers differ: {headers(p)[:3]} vs {exp[:3]}')
if seqs(p) != seqs(refseq):
    fail('(a) sequences changed')
hp, hhow = prep(head, refseq, 'prokka', T / 'h')
if hp != str(refseq):
    fail(f'(a) positive control: HEAD converted for Prokka ({hhow})')
# (b) Prokka-format and GenBank pass through for Prokka
for f, want in ((prokka_fmt, 'asis'), (gbk, 'genbank')):
    q, how = prep(cand, f, 'prokka', T / 'c')
    if q != str(f) or how != want:
        fail(f'(b) {f.name} for Prokka: {how}')
# (c) Bakta-format rewritten for Prokka
q, how = prep(cand, bakta_fmt, 'prokka', T / 'c')
if headers(q) != ['B1 2.7.2.4~~~thrA~~~aspartokinase~~~', 'B2 ~~~~~~DNA gyrase subunit B~~~']:
    fail(f'(c) Bakta-format for Prokka: {headers(q)}')
# Prokka-format rewritten for Bakta keeps gene, product and EC
q, how = prep(cand, prokka_fmt, 'bakta', T / 'c')
if headers(q) != ['P1 thrA~~~aspartokinase~~~EC:2.7.2.4', 'P2 ~~~DNA gyrase subunit B~~~']:
    fail(f'(c) Prokka-format for Bakta: {headers(q)}')
# (d) Bakta copies identical to HEAD's (non-nested RefSeq, GenBank); Bakta-format passes
for f in (refseq_nn, gbk):
    cq, ch = prep(cand, f, 'bakta', T / 'c')
    hq, hh = prep(head, f, 'bakta', T / 'h')
    if not cq or Path(cq).read_bytes() != Path(hq).read_bytes():
        fail(f'(d) Bakta copy of {f.name} differs from HEAD ({ch} vs {hh})')
q, how = prep(cand, bakta_fmt, 'bakta', T / 'c')
if q != str(bakta_fmt):
    fail('(d) Bakta-format file not used as-is for Bakta')
cq, _ = prep(cand, refseq, 'bakta', T / 'c')
if headers(cq)[-1] != 'WP_000008.1 ~~~bile acid dehydratase~~~RefSeq:WP_000008.1':
    fail(f'(d) nested organism tag kept for Bakta: {headers(cq)[-1]}')
# (e) same name in two folders, and an edited file
a = write(T / 'd1' / 'same.faa', ['WP_1.1 alpha protein [X]'])
b = write(T / 'd2' / 'same.faa', ['WP_2.1 beta protein [Y]'])
for tool in ('bakta', 'prokka'):
    pa, _ = prep(cand, a, tool, T / f'e_{tool}')
    pb, _ = prep(cand, b, tool, T / f'e_{tool}')
    if pa == pb or 'alpha' not in Path(pa).read_text() or 'beta' not in Path(pb).read_text():
        fail(f'(e) {tool}: same-named files share a copy')
ha, _ = prep(head, a, 'bakta', T / 'e_head')
hb, _ = prep(head, b, 'bakta', T / 'e_head')
if ha != hb or 'beta' in Path(hb).read_text():
    fail('(e) positive control: HEAD did not reuse the first copy for the second same-named file')
pa1, _ = prep(cand, a, 'prokka', T / 'e_edit')
write(a, ['WP_1.1 alpha protein [X]', 'WP_3.1 gamma protein [X]'])
os.utime(a, (time.time() + 5, time.time() + 5))
pa2, how2 = prep(cand, a, 'prokka', T / 'e_edit')
if pa1 == pa2 or 'gamma' not in Path(pa2).read_text():
    fail(f'(e) edited file reused the old copy ({how2})')
# (f) Prokka's own header rule on every converted header
conv, _ = prep(cand, refseq, 'prokka', T / 'f')
perl = r'''while (<>) { next unless /^>/; chomp; s/^>\S+\s?//; my $p = $_; my ($EC,$gene,$COG) = ('','',''); if ($p =~ m/~~~/) { ($EC,$gene,$p,$COG) = split m/~~~/, $p; } print join("\t", $EC // '', $gene // '', $p // ''), "\n"; }'''
r = subprocess.run(['perl', '-e', perl, conv], capture_output=True, text=True)
got = [tuple(l.split('\t')) for l in r.stdout.splitlines()]
want = [('', '', prod) for _, prod in plain + nested]
if r.returncode or got != want:
    fail(f'(f) Prokka reads {got[:3]} instead of {want[:3]}')
r0 = subprocess.run(['perl', '-e', perl, refseq], capture_output=True, text=True)
if not any('[' in l for l in r0.stdout.splitlines()):
    fail('(f) positive control: Prokka rule on the unconverted file shows no organism tag')
# (g) missing and empty
empty = T / 'in' / 'empty.faa'; empty.write_text('')
noheader = T / 'in' / 'noheader.faa'; noheader.write_text('MKV\n')
for f in (T / 'in' / 'absent.faa', empty, noheader):
    for tool in ('bakta', 'prokka'):
        if prep(cand, f, tool, T / 'g') != prep(head, f, tool, T / 'g2') and not (tool == 'prokka' and f == noheader):
            fail(f'(g) {f.name} {tool}: {prep(cand, f, tool, T / "g")} vs HEAD {prep(head, f, tool, T / "g2")}')
if prep(cand, noheader, 'prokka', T / 'g') != ('', 'empty'):
    fail(f'(g) FASTA without a header for Prokka: {prep(cand, noheader, "prokka", T / "g")}')
if prep(cand, '', 'prokka', T / 'g') != ('', 'none'):
    fail('(g) empty source')
print(f'converted {len(plain) + len(nested)} RefSeq headers for Prokka; HEAD passed them as-is')
print('G1 prepare_proteins correct')
