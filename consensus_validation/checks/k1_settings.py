'''K1: autocycler_min_assemblies and consensus_min_fraction in the candidate generator, on a stub run.'''
import os, re, shutil, subprocess, sys, tempfile
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CAND, HEAD, fail, tree

work = Path(tempfile.mkdtemp(prefix='k1_'))
pod5 = work / 'pod5'; pod5.mkdir()
for i in (1, 2):
    (pod5 / f'stub_{i}.pod5').write_bytes(b'\0' * 1000)
ss = work / 'ss.tsv'
ss.write_text('barcode\tsample\tgenome_length\tgenus\tspecies\tstrain\n'
              'barcode01\tS1\t2000000\tMethanocatella\tintestini\tS1\n'
              'barcode02\tS2\t2000000\tMethanocatella\tintestini\tS2\n'
              'barcode03\tS3\t4500000\tEscherichia\tcoli\tS3\n')

def gen(root, extra, tag):
    cfg = re.sub(r'(?m)^snv_enabled:.*$', 'snv_enabled: false', (root / 'pipeline_config.yaml').read_text())
    cp = work / f'cfg_{tag}.yaml'; cp.write_text(cfg + '\n' + extra + '\n')
    out = work / f'out_{root.name}_{tag}'
    r = subprocess.run([sys.executable, str(root / 'generate_pipeline.py'), '--pod5-dir', str(pod5), '--samplesheet', str(ss),
                        '--output-dir', str(out), '--config', str(cp)], capture_output=True, text=True,
                       env=dict(os.environ, PYTHONDONTWRITEBYTECODE='1'))
    return r, out

def cluster_opts(out):
    s09 = (out / 'submit_scripts' / 's09_cluster.sh').read_text()
    return {m.group(1): m.group(2) for m in re.finditer(r'autocycler cluster --autocycler_dir \S+/autocycler/(S\d)( --min_assemblies \d+)?\n', s09)}

cand, head = tree(CAND), tree(HEAD)
want = {'unset': ('', {'S1': None, 'S2': None, 'S3': None}),
        'empty': ('autocycler_min_assemblies: {}', {'S1': None, 'S2': None, 'S3': None}),
        'map': ('autocycler_min_assemblies:\n  S2: 7', {'S1': None, 'S2': ' --min_assemblies 7', 'S3': None}),
        'int': ('autocycler_min_assemblies: 5', {s: ' --min_assemblies 5' for s in ('S1', 'S2', 'S3')})}
for tag, (extra, opts) in want.items():
    r, out = gen(cand, extra, tag)
    if r.returncode:
        fail(f'{tag}: rc {r.returncode} {r.stderr[-300:]}')
    if cluster_opts(out) != opts:
        fail(f'{tag}: s09 options {cluster_opts(out)} != {opts}')
    s09 = (out / 'submit_scripts' / 's09_cluster.sh').read_text()
    if s09.count('pipeline_min_assemblies.txt') != 6:   # read and written once per sample
        fail(f'{tag}: the minimum is not recorded and compared for every sample')
for extra, key in (('autocycler_min_assemblies: 0', 'autocycler_min_assemblies'), ('autocycler_min_assemblies: -3', 'autocycler_min_assemblies'),
                   ('autocycler_min_assemblies: 2.5', 'autocycler_min_assemblies'), ('autocycler_min_assemblies: "7"', 'autocycler_min_assemblies'),
                   ('autocycler_min_assemblies: true', 'autocycler_min_assemblies'), ('autocycler_min_assemblies:\n  S9: 5', 'autocycler_min_assemblies: not samples of the samplesheet: S9'),
                   ('autocycler_min_assemblies:\n  S2: 0', 'autocycler_min_assemblies: the value for S2'),
                   ('consensus_min_fraction: 1.5', 'consensus_min_fraction'), ('consensus_min_fraction: x', 'consensus_min_fraction')):
    tag = 'bad_' + re.sub(r'\W+', '_', extra)
    r, out = gen(cand, extra, tag)
    if r.returncode == 0 or key not in r.stderr or out.exists():
        fail(f'{extra!r}: rc {r.returncode}, message {r.stderr.strip()[-200:]!r}, output dir written: {out.exists()}')
for extra, frac in (('', '0.5'), ('consensus_min_fraction: 0.3', '0.3'), ('consensus_min_fraction: 0', '0')):
    r, out = gen(cand, extra, 'frac' + frac)
    calls = re.findall(r'^check_consensus_size "(S\d)" \S+ (\d+) \S+ (\S+)$', (out / 'submit_scripts' / 's12_collect.sh').read_text(), re.M)
    if r.returncode or calls != [('S1', '2000000', frac), ('S2', '2000000', frac), ('S3', '4500000', frac)]:
        fail(f'consensus_min_fraction {frac}: {calls}')

# s12_collect.sh does not depend on autocycler_min_assemblies: its size check reads the minimum s09 recorded
def s12(tag):
    out = work / f'out_{cand.name}_{tag}'
    return (out / 'submit_scripts' / 's12_collect.sh').read_text().replace(str(out), '<OUT>')
if not (s12('unset') == s12('empty') == s12('map') == s12('int')):
    fail('s12_collect.sh changes with autocycler_min_assemblies')

# the size check reports the minimum recorded in clustering/pipeline_min_assemblies.txt (none or not a number:
# Autocycler's automatic value), run with bash on a fake clustering: 6 assemblies, a passing 5 kb element in all
# six and a failed 2 Mb chromosome cluster in five of them; consensus 5,000 bp of genome_length 2,000,000
text = s12('unset')
fn = text[text.index('check_consensus_size() {'):]
fn = fn[:fn.index('\n}\n') + 3]
ac = work / 'ac'; (ac / 'clustering' / 'qc_fail' / 'cluster_002').mkdir(parents=True)
(ac / 'clustering' / 'clustering.yaml').write_text('pass_cluster_count: 1\nfail_cluster_count: 1\n')
rows, i = ['node_name\tpassing_clusters\tall_clusters\tsequence_id\tfile_name\tcontig_name\tlength\ttrusted\tcluster_weight\tconsensus_weight'], 0
for a in range(1, 7):
    i += 1; rows.append(f'{i}__a{a}\t1\t1\t{i}\ta{a}.fasta\tc1\t5000\tfalse\t1\t1')
    if a <= 5:
        i += 1; rows.append(f'{i}__a{a}\tnone\t2\t{i}\ta{a}.fasta\tc2\t2000000\tfalse\t1\t1')
(ac / 'clustering' / 'clustering.tsv').write_text('\n'.join(rows) + '\n')
(ac / 'clustering' / 'qc_fail' / 'cluster_002' / '1_untrimmed.yaml').write_text('untrimmed_cluster_size: 5\nuntrimmed_cluster_median: 2000000\n')
fa = work / 'cons.fasta'; fa.write_text('>1\n' + 'ACGT' * 1250 + '\n')
bash = os.environ.get('BASH_FOR_CHECKS') or shutil.which('bash')
base = ('[WARN] S1: consensus is 5000 bp in 1 contigs, 0.2 % of genome_length 2000000; Autocycler passed 1 of 2 '
        'clusters with min_assemblies {}; longest failed clusters (median length, assemblies): 2000000 bp in 5. '
        'See README, Consensus smaller than the genome')
stamp = ac / 'clustering' / 'pipeline_min_assemblies.txt'
for content, shown in ((None, '2 (automatic, 6 assemblies)'), ('automatic\n', '2 (automatic, 6 assemblies)'),
                       ('5\n', '5 (autocycler_min_assemblies, 6 assemblies)'), (' 7 \r\n', '7 (autocycler_min_assemblies, 6 assemblies)'),
                       ('seven\n', '2 (automatic, 6 assemblies)')):
    stamp.unlink(missing_ok=True)
    if content is not None:
        stamp.write_text(content)
    r = subprocess.run([bash, '-c', 'set -e; log_event() { echo "[$1] $2"; }\n' + fn + f'\ncheck_consensus_size S1 {fa} 2000000 {ac} 0.5'],
                       capture_output=True, text=True)
    if r.returncode or r.stdout.strip() != base.format(shown) or r.stderr:
        fail(f'stamp {content!r}: rc {r.returncode}, {r.stdout.strip()!r}, stderr {r.stderr.strip()!r}')
bash_version = subprocess.run([bash, '-c', 'echo $BASH_VERSION'], capture_output=True, text=True).stdout.strip()
# positive control: d4c3ed2 ignores the setting
r, out = gen(head, 'autocycler_min_assemblies:\n  S2: 7', 'map')
if r.returncode or set(cluster_opts(out).values()) != {None} or 'check_consensus_size' in (out / 'submit_scripts' / 's12_collect.sh').read_text():
    fail('positive control: d4c3ed2 already passes --min_assemblies or checks the size')
print('unset, empty, per-sample and global forms written as intended; 9 invalid values stop the generator before any file; '
      'consensus_min_fraction passed to s12; s12_collect.sh the same with and without the setting; the size check '
      f'reports the minimum s09 recorded (5 stamp states, bash {bash_version}); d4c3ed2 ignores the setting')
print('K1 settings parsed and validated')
