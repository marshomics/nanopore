#!/usr/bin/env python3
"""The s06 assembly batches, check_autocycler_env.sh and submit_all.sh of a generated pipeline, run
against stub programs. Only the two lines that activate the conda env are replaced (by a PATH holding
the stub env); everything else runs as generated. Scenarios:
  A  outcome classes: assembly, Plassembler without plasmids, nonzero exit, failure line with an empty
     or a non-empty FASTA, a killed assembler, output that is not FASTA, no output
  B  resubmission: failed assemblies again, and empty .done markers left by the earlier logic
  C  env check: minipolish missing, the Python package raven instead of the assembler, no database
  D  submit_all.sh with a stub qsub: incomplete env, SKIP_ENV_CHECK=1, complete env
usage: stub_test.py <generator> <config> <pod5 dir> <new work dir> <out.json>"""
import hashlib, json, os, re, shutil, subprocess, sys
from pathlib import Path

GEN, CFG, POD5, W, OUT = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4]), Path(sys.argv[5])
SAMPLE = 'S1'
ASMS = ['canu', 'flye', 'metamdbg', 'miniasm', 'necat', 'nextdenovo', 'plassembler', 'raven']
PROGS = ['canu', 'flye', 'metaMDBG', 'miniasm', 'minipolish', 'minimap2', 'racon', 'necat', 'nextDenovo', 'nextPolish',
         'plassembler', 'chopper', 'dnaapler', 'fastp', 'mash', 'samtools', 'unicycler']
LABEL = re.compile(r'^(S1_[a-z]+_0[1-4])\b')


def blob(p):
    d = Path(p).read_bytes()
    return hashlib.sha1(b'blob %d\0' % len(d) + d).hexdigest()


def write_exec(path, text):
    path.write_text(text)
    path.chmod(0o755)


if W.exists():
    sys.exit(f'STOP: {W} exists')
W.mkdir(parents=True)
(W / 'ss.tsv').write_text('barcode\tsample\tgenome_length\tgenus\tspecies\tstrain\tkingdom\treference_proteins\tgram\tplasmid\n'
                          f'barcode01\t{SAMPLE}\t2000000\tTestus\tstubbi\tT1\tBacteria\t\t\t\n')
r = subprocess.run([sys.executable, str(GEN), '--pod5-dir', str(POD5), '--samplesheet', str(W / 'ss.tsv'),
                    '--output-dir', str(W / 'out'), '--config', str(CFG)], capture_output=True, text=True)
if r.returncode:
    sys.exit('generation failed: ' + r.stderr[-500:])
OUTD = W / 'out'
SUB = OUTD / 'submit_scripts'
ASSEMB = OUTD / 'autocycler' / 'assemblies'
batches = sorted(SUB.glob('s06_assemble_batch_*.sh'))
generated = {p.name: blob(p) for p in batches + [SUB / 'check_autocycler_env.sh', OUTD / 'submit_all.sh']}

# stub env -------------------------------------------------------------------------------
ENV = W / 'env'
(ENV / 'bin').mkdir(parents=True)
(ENV / 'conda-meta').mkdir()
(ENV / 'plassembler_db').mkdir()
(ENV / 'plassembler_db' / 'plsdb_stub.msh').write_text('stub\n')
for p in PROGS:
    write_exec(ENV / 'bin' / p, '#!/bin/sh\nexit 0\n')
RAVEN_ASM = '#!/bin/sh\nif [ "$1" = --help ]; then echo "usage: raven [options ...] <sequences>"; echo "    --graphical-fragment-assembly <string>"; fi\nexit 0\n'
RAVEN_PY = '#!/bin/sh\nif [ "$1" = --help ]; then echo "Usage: raven [options]"; echo "  -h, --help  show this help message and exit"; fi\nexit 0\n'
write_exec(ENV / 'bin' / 'raven', RAVEN_ASM)
write_exec(ENV / 'bin' / 'autocycler', r'''#!/bin/bash
# stub: autocycler helper <assembler> --reads R --out_prefix P --threads T --genome_size G
P=""
while [ $# -gt 0 ]; do case "$1" in --out_prefix) P=$2; shift 2 ;; *) shift ;; esac; done
label=$(basename "$P")
echo "$label" >> "$STUB_DIR/calls.log"
b=$(awk -F'\t' -v l="$label" '$1 == l {print $2}' "$STUB_DIR/plan.tsv"); b=${b:-ok}
case $b in
    ok) printf '>1 length=8\nACGTACGT\n' > "$P.fasta"; echo "assembly written" ;;
    rc1) echo "Error: required program 'stub' not found in \$PATH" >&2; exit 1 ;;
    failline_empty) : > "$P.fasta"; echo "raven failed with status exit status: 2" >&2 ;;
    failline_partial) printf '>1\nACGT\n' > "$P.fasta"; echo "/opt/env/bin/necat failed with status exit status: 1" >&2 ;;
    signal) echo "flye failed with status signal: 9 (SIGKILL)" >&2 ;;
    notfasta) echo "not a fasta file" > "$P.fasta" ;;
    nooutput) echo "nothing assembled" ;;
esac
exit 0
''')
QBIN = W / 'qsub_bin'
QBIN.mkdir()
write_exec(QBIN / 'qsub', '#!/bin/sh\necho "$*" >> "$STUB_DIR/qsub_calls.log"\necho 12345\n')

# replace the activation lines --------------------------------------------------------------
env_name = None
patches = {}
for p in batches + [SUB / 'check_autocycler_env.sh']:
    lines = p.read_text().split('\n')
    i = lines.index('. ~/.bashrc')
    m = re.match(r'^OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 mamba activate (\S+)$', lines[i + 2])
    if not m or not lines[i + 1].startswith('# one BLAS thread'):
        sys.exit(f'{p.name}: activation lines not found')
    env_name = m.group(1)
    old = [lines[i], lines[i + 2]]
    lines[i] = f'export PATH="{ENV}/bin:/usr/bin:/bin"'
    lines[i + 2] = f'export CONDA_PREFIX="{ENV}" CONDA_DEFAULT_ENV="{env_name}"'
    p.write_text('\n'.join(lines))
    patches[p.name] = {'replaced': old, 'with': [lines[i], lines[i + 2]]}


def log_lines():
    f = OUTD / 'pipeline.log'
    return f.read_text().splitlines() if f.exists() else []


def run_batches(plan):
    (W / 'plan.tsv').write_text(''.join(f'{k}\t{v}\n' for k, v in plan.items()))
    (W / 'calls.log').write_text('')
    start = len(log_lines())
    rcs = {}
    for b in batches:
        stage_log = OUTD / 'stdout' / (b.stem + '.log')
        stage_log.parent.mkdir(exist_ok=True)
        with open(stage_log, 'a') as fh:
            rcs[b.stem] = subprocess.run(['bash', str(b)], cwd=str(SUB), stdout=fh, stderr=subprocess.STDOUT,
                                         env={'STUB_DIR': str(W), 'HOME': os.environ.get('HOME', '/tmp'),
                                              'PATH': '/usr/bin:/bin'}).returncode
    return start, rcs


def observe(start, rcs):
    ev = log_lines()[start:]
    events = {}
    stage = []
    for line in ev:
        m = re.match(r'^\S+ \[(\w+)\] (\S+) ?(.*)$', line)
        if not m:
            continue
        level, job, msg = m.groups()
        lm = LABEL.match(msg)
        if lm:
            events.setdefault(lm.group(1), []).append([level, msg])
        else:
            stage.append([level, job, msg])
    labels = {}
    for asm in ASMS:
        for sub in ('01', '02', '03', '04'):
            lab = f'{SAMPLE}_{asm}_{sub}'
            p = ASSEMB / lab
            fa, done, failed = Path(f'{p}.fasta'), Path(f'{p}.done'), Path(f'{p}.failed')
            labels[lab] = {
                'fasta_bytes': fa.stat().st_size if fa.exists() else None,
                'fasta_first': fa.read_text()[:1] if fa.exists() and fa.stat().st_size else None,
                'done': done.read_text() if done.exists() else None,
                'failed_lines': failed.read_text().splitlines() if failed.exists() else [],
                'partial': Path(f'{p}.fasta.partial').exists(),
                'helper_log': Path(f'{p}.helper.log').exists(),
                'events': events.get(lab, []),
            }
    calls = [c for c in (W / 'calls.log').read_text().split('\n') if c]
    return {'labels': labels, 'stage_events': stage, 'calls': calls, 'batch_rc': rcs}


result = {'code': {'generator': blob(GEN)}, 'generated': generated, 'patches': patches, 'env_name': env_name,
          'batches': [b.stem for b in batches]}
# A ------------------------------------------------------------------------------------------
plan_a = {f'{SAMPLE}_{a}_{s}': 'ok' for a in ASMS for s in ('01', '02', '03', '04')}
plan_a.update({'S1_flye_02': 'rc1', 'S1_flye_03': 'failline_empty', 'S1_flye_04': 'failline_partial',
               'S1_metamdbg_01': 'nooutput', 'S1_metamdbg_02': 'notfasta', 'S1_metamdbg_03': 'signal',
               'S1_necat_01': 'failline_empty', 'S1_plassembler_01': 'nooutput', 'S1_plassembler_03': 'failline_empty',
               'S1_plassembler_04': 'rc1', 'S1_raven_01': 'failline_empty'})
result['A'] = {'plan': plan_a, **observe(*run_batches(plan_a))}
# B ------------------------------------------------------------------------------------------
stale = {'S1_raven_02': 'empty_done', 'S1_canu_02': 'empty_done_organized', 'S1_plassembler_02': 'empty_done',
         'S1_miniasm_02': 'user_done'}
for lab, kind in stale.items():
    for ext in ('.fasta', '.done'):
        Path(f'{ASSEMB / lab}{ext}').unlink(missing_ok=True)
    if kind == 'user_done':
        Path(f'{ASSEMB / lab}.done').write_text('skipped: test\n')
    else:
        Path(f'{ASSEMB / lab}.done').write_text('')
    if kind == 'empty_done_organized':
        org = OUTD / 'autocycler' / 'assemblies_fasta' / SAMPLE
        org.mkdir(parents=True, exist_ok=True)
        (org / f'{lab}.fasta').write_text('>1\nACGT\n')
plan_b = {k: ('nooutput' if k == 'S1_plassembler_01' else 'ok') for k in plan_a}
result['B'] = {'plan': plan_b, 'stale': stale, **observe(*run_batches(plan_b))}
# C ------------------------------------------------------------------------------------------
shutil.rmtree(ASSEMB)
shutil.rmtree(OUTD / 'autocycler' / 'assemblies_fasta', ignore_errors=True)
(ENV / 'bin' / 'minipolish').unlink()
write_exec(ENV / 'bin' / 'raven', RAVEN_PY)
(ENV / 'plassembler_db' / 'plsdb_stub.msh').unlink()
plan_c = {k: 'ok' for k in plan_a}
result['C'] = {'plan': plan_c, 'removed': ['minipolish', 'raven assembler (Python package raven instead)', 'plassembler_db/*.msh'],
               **observe(*run_batches(plan_c))}
# D ------------------------------------------------------------------------------------------
n_qsub_lines = sum(1 for l in (OUTD / 'submit_all.sh').read_text().splitlines() if l.startswith('qsub '))


def submit(extra):
    (W / 'qsub_calls.log').write_text('')
    start = len(log_lines())
    env = {'STUB_DIR': str(W), 'HOME': os.environ.get('HOME', '/tmp'), 'PATH': f'{QBIN}:/usr/bin:/bin', **extra}
    p = subprocess.run(['bash', str(OUTD / 'submit_all.sh')], capture_output=True, text=True, env=env)
    calls = [c for c in (W / 'qsub_calls.log').read_text().split('\n') if c]
    check = (OUTD / 'autocycler_env_check.txt')
    return {'rc': p.returncode, 'stderr': p.stderr[-2000:], 'qsub_calls': calls,
            'log': log_lines()[start:], 'env_check': check.read_text() if check.exists() else None}


result['D'] = {'qsub_lines': n_qsub_lines, 'incomplete': submit({})}
check_file = OUTD / 'autocycler_env_check.txt'
if check_file.exists():
    check_file.unlink()
result['D']['skip_check'] = submit({'SKIP_ENV_CHECK': '1'})
write_exec(ENV / 'bin' / 'minipolish', '#!/bin/sh\nexit 0\n')
write_exec(ENV / 'bin' / 'raven', RAVEN_ASM)
(ENV / 'plassembler_db' / 'plsdb_stub.msh').write_text('stub\n')
result['D']['complete'] = submit({})
json.dump(result, open(OUT, 'w'), indent=1)
for s in 'ABC':
    print(s, 'calls', len(result[s]['calls']), 'batch rc', sorted(set(result[s]['batch_rc'].values())))
print('D', {k: (v['rc'], len(v['qsub_calls'])) for k, v in result['D'].items() if isinstance(v, dict)}, 'qsub lines', n_qsub_lines)
