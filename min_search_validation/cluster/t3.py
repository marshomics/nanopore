"""Real-data tests of s04_filter's read length check and of s14_meta_assemble / s15_bin with little unmapped
sequence, run by the generated stage scripts of a working tree. Copies only: the December run and rc2 are read.
A  t3/s04/run gets copies of the December filtered reads of the 24 isolates; s04_filter.sh runs twice (the second
   run must reuse fastq_filtered/<S>.read_lengths.tsv). Expected: a warning for exactly the 14 isolates with less
   than 10-fold of reads >= 10 kb in the earlier independent count (annot3 autoeval, Python), with the same values,
   and the same value for all 24 in read_lengths.tsv. The FASTQ copies are removed afterwards.
B  t3/meta/run gets copies of rc2's unmapped reads of LL_i39, G0317_i1 and Helper_aerob and two synthetic samples:
   Sparse_ecoli, 110 reads of 2-3 kb taken evenly from rc2's Helper_aerob filtered reads (about 0.06-fold of 5 Mb,
   so almost no overlaps), and Helper_plus, Helper_aerob's 139 unmapped reads (197,723 bp, on which flye found no
   disjointigs in rc2) and the first 5 Sparse_ecoli reads, to pass the 200,000 bp limit. s14 and s15 run twice, their output
   appended to the stage log as SGE does (-o, -j y), so the stage's error scan reads flye's messages.
usage: t3.py <tree label> A|B"""
import re, shutil, subprocess, sys, time
from pathlib import Path
W = Path('/ebio/abt3_scratch/jmarsh/software/science/recluster')
R = Path('/ebio/abt3_scratch/<user>/output/20250430_1510')
STUB = Path('/ebio/abt3_scratch/jmarsh/software/science/annot_fix/mini/pod5_stub')
NPY = '/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python'
TREE, PART = sys.argv[1], sys.argv[2]
E = W / 'evidence_t3'
E.mkdir(exist_ok=True)
# depth of reads >= 10 kb (bases / genome_length), annot3/autoeval_table.tsv column depth_ge10kb
EXP = {'Copy_Cutter_Epi400': 25.3, 'ElectroMAX_St614': 51.3, 'G0032_i2': 6.1, 'G0065_i2': 8.8, 'G0075_i4': 0.3,
       'G0174_i2': 0.8, 'G0317_i1': 0.1, 'G0333_i1': 5.5, 'G0349_i1': 10.7, 'G0354_i4': 17.6, 'G0361_i1': 5.1,
       'G0363_i4': 257.8, 'G0380_i2': 7.2, 'G0391_i2': 0.3, 'G0393_i1': 2.5, 'G0411_i1': 20.7, 'G0416_i3': 0.5,
       'Helper_aerob': 1.6, 'Helper_anaerob': 87.3, 'LL_i39': 4.7, 'T002_E_coli': 38.9, 'T112_E_coli': 14.4,
       'T150_E_coli': 39.0, 'V356_i4': 0.3}
res = []


def ok(name, cond, detail=''):
    res.append(bool(cond))
    print(('PASS ' if cond else 'FAIL ') + name + ('' if cond else '  ' + str(detail)[:600]), flush=True)


def inside(p):
    p = Path(p).resolve()
    assert str(p).startswith(str(W) + '/'), f'refusing to write outside {W}: {p}'
    return p


def setk(t, k, v):
    t2, n = re.subn(rf'(?m)^{k}:.*$', f'{k}: {v}', t)
    assert n == 1, k
    return t2


def generate(run, ss):
    shutil.rmtree(inside(run), ignore_errors=True)
    cfg = (W / 'cfg' / 'cfg_ms.yaml').read_text()
    for k, v in (('flye_meta_threads', '8'), ('minimap2_threads', '8')):
        cfg = setk(cfg, k, v)
    (W / 'cfg' / 'cfg_t3.yaml').write_text(cfg)
    g = subprocess.run([NPY, str(W / 'trees' / TREE / 'generate_pipeline.py'), '--pod5-dir', str(STUB), '--samplesheet',
                        str(ss), '--output-dir', str(inside(run)), '--config', str(W / 'cfg' / 'cfg_t3.yaml')],
                       capture_output=True, text=True)
    assert g.returncode == 0, g.stderr[-800:]


def stage(run, name, tag):
    t0 = time.time()
    (run / 'stdout').mkdir(exist_ok=True)
    with open(run / 'stdout' / f'{name}.log', 'a') as fh:     # as SGE's -o <stage log> -j y: appended, both streams
        p = subprocess.run(['bash', str(run / 'submit_scripts' / f'{name}.sh')], stdout=fh, stderr=subprocess.STDOUT,
                           cwd=str(run))
    dt = time.time() - t0
    shutil.copy2(run / 'stdout' / f'{name}.log', E / f'{tag}.stage_log')
    ev = [l for l in (run / 'pipeline.log').read_text().splitlines() if f' {name} ' in l]
    print(f'{tag}: rc {p.returncode}, {dt:.0f} s, {len(ev)} events', flush=True)
    return p.returncode, dt, ev


def since(ev, before):
    return ev[len(before):]


if PART == 'A':
    run = W / 't3' / 's04' / 'run'
    generate(run, W / 'ss' / 'ss_dec.tsv')
    ff = inside(run / 'fastq_filtered')
    ff.mkdir(parents=True, exist_ok=True)
    for s in EXP:
        shutil.copy2(R / 'fastq_filtered' / f'{s}.fastq', ff / f'{s}.fastq')
    assert not [p for p in run.rglob('*') if p.is_symlink()]
    rc, dt, ev1 = stage(run, 's04_filter', 't3_s04_run1')
    warn = {}
    for l in ev1:
        m = re.search(r'\[WARN\] s04_filter (\S+): reads of at least 10000 bp cover genome_length (\d+) ([\d.]+)-fold', l)
        if m:
            warn[m.group(1)] = float(m.group(3))
    exp_warn = {s for s, d in EXP.items() if d < 10}
    ok('s04 run 1: rc 0, all 24 "filtered fastq exists" SKIP', rc == 0 and
       sum('(filtered fastq exists)' in l for l in ev1) == 24, (rc, ev1[-3:]))
    ok(f's04 run 1: warning for exactly the {len(exp_warn)} isolates under 10-fold', set(warn) == exp_warn,
       (sorted(set(warn) - exp_warn), sorted(exp_warn - set(warn))))
    ok('s04 run 1: warned depths equal the independent count', all(warn[s] == EXP[s] for s in warn),
       {s: (warn[s], EXP[s]) for s in warn if warn[s] != EXP[s]})
    gl = {r.split('\t')[1]: int(r.split('\t')[2]) for r in (W / 'ss' / 'ss_dec.tsv').read_text().splitlines()[1:] if r.strip()}
    dep, mt = {}, {}
    for s in EXP:
        st = ff / f'{s}.read_lengths.tsv'
        d = dict(l.split('\t') for l in st.read_text().splitlines())
        dep[s] = float('%.1f' % (int(d['bases_in_reads_ge_10000']) / gl[s]))
        mt[s] = st.stat().st_mtime
    ok('s04 run 1: read_lengths.tsv of all 24 give the independent depth', all(dep[s] == EXP[s] for s in EXP),
       {s: (dep[s], EXP[s]) for s in EXP if dep[s] != EXP[s]})
    rc2, dt2, ev = stage(run, 's04_filter', 't3_s04_run2')
    ev2 = since(ev, ev1)
    w1 = sorted(l.split('] ', 1)[1] for l in ev1 if '[WARN]' in l)
    w2 = sorted(l.split('] ', 1)[1] for l in ev2 if '[WARN]' in l)
    ok(f's04 run 2: rc 0, counts reused (read_lengths.tsv unchanged), same warnings; {dt2:.0f} s vs {dt:.0f} s',
       rc2 == 0 and all((ff / f'{s}.read_lengths.tsv').stat().st_mtime == mt[s] for s in EXP) and w1 == w2,
       (rc2, len(w1), len(w2)))
    print('example warning:', [l for l in ev1 if 'WARN' in l and 'G0317_i1' in l][0])
    print('stage end:', [l for l in ev1 if '[DONE]' in l or 'WARN' in l and 'warn' in l.lower() and 's04_filter:' in l][-1:])
    for s in EXP:
        (ff / f'{s}.fastq').unlink()
    print('FASTQ copies removed')
else:
    run = W / 't3' / 'meta' / 'run'
    rows = (W / 'ss' / 'ss_dec.tsv').read_text().splitlines()
    keep = [r for r in rows[1:] if r.split('\t')[1] in ('LL_i39', 'G0317_i1', 'Helper_aerob')]
    sparse = next(r for r in keep if r.split('\t')[1] == 'Helper_aerob').split('\t')
    sparse[0], sparse[1], sparse[5] = 'barcode90', 'Sparse_ecoli', 'Sparse_ecoli'
    plus = list(sparse)
    plus[0], plus[1], plus[5] = 'barcode91', 'Helper_plus', 'Helper_plus'
    ss = inside(W / 'ss' / 'ss_t3meta.tsv')
    ss.write_text('\n'.join([rows[0]] + keep + ['\t'.join(sparse), '\t'.join(plus)]) + '\n')
    generate(run, ss)
    for s in ('LL_i39', 'G0317_i1', 'Helper_aerob'):
        d = inside(run / 'mapping' / s)
        d.mkdir(parents=True, exist_ok=True)
        shutil.copy2(W / 'rc2' / 'run' / 'mapping' / s / 'unmapped.fastq', d / 'unmapped.fastq')
    src = W / 'rc2' / 'run' / 'fastq_filtered' / 'Helper_aerob.fastq'
    n = 0
    with open(src) as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1 and 2000 <= len(line.strip()) <= 3000:
                n += 1
    step, picked, bases = n // 110, [], 0
    with open(src) as fh:
        k = 0
        while len(picked) < 110:
            rec = [fh.readline() for _ in range(4)]
            if not rec[0]:
                break
            if 2000 <= len(rec[1].strip()) <= 3000:
                if k % step == 0:
                    picked.append(''.join(rec))
                    bases += len(rec[1].strip())
                k += 1
    d = inside(run / 'mapping' / 'Sparse_ecoli')
    d.mkdir(parents=True, exist_ok=True)
    (d / 'unmapped.fastq').write_text(''.join(picked))
    print(f'Sparse_ecoli: {len(picked)} reads, {bases} bp (every {step}th of {n} reads of 2-3 kb)')
    d = inside(run / 'mapping' / 'Helper_plus')
    d.mkdir(parents=True, exist_ok=True)
    real = (W / 'rc2' / 'run' / 'mapping' / 'Helper_aerob' / 'unmapped.fastq').read_text()
    (d / 'unmapped.fastq').write_text(real + ''.join(picked[:5]))
    print('Helper_plus: the 139 Helper_aerob unmapped reads and the first 5 Sparse_ecoli reads,',
          197723 + sum(len(r.split('\n')[1]) for r in picked[:5]), 'bp')
    assert not [p for p in run.rglob('*') if p.is_symlink()]
    rc, dt, e14 = stage(run, 's14_meta_assemble', 't3_s14_run1')
    for l in e14:
        print('  ', l.split(' ', 1)[1][:260])
    rc, dt, e15 = stage(run, 's15_bin', 't3_s15_run1')
    for l in e15:
        print('  ', l.split(' ', 1)[1][:260])
    j14, j15 = ' '.join(e14), ' '.join(e15)
    ok('s14: Helper_aerob skipped, 139 unmapped reads hold 197723 bp',
       'INFO] s14_meta_assemble Helper_aerob: the 139 unmapped reads hold 197723 bp, less than the smallest bin' in j14)
    ok('s14: Sparse_ecoli: flye ran and assembled nothing (INFO with flye\'s reason)',
       'INFO] s14_meta_assemble Sparse_ecoli: flye --meta assembled nothing from the 110 unmapped reads (flye: No ' in j14,
       [l for l in e14 if 'Sparse_ecoli' in l])
    ok('s14: Helper_plus: flye ran and assembled nothing (INFO with flye\'s reason)',
       'INFO] s14_meta_assemble Helper_plus: flye --meta assembled nothing from the 144 unmapped reads (flye: No ' in j14,
       [l for l in e14 if 'Helper_plus' in l])
    ok('s14/s15: no SCAN events (flye\'s abort lines are in the stage log but not reported)',
       '[SCAN]' not in j14 + j15 and 'were assembled' in (E / 't3_s14_run1.stage_log').read_text(),
       [l for l in e14 + e15 if 'SCAN' in l])
    ok('s14: LL_i39 and G0317_i1 assembled', 'LL_i39: flye --meta produced' in j14 and 'G0317_i1: flye --meta produced' in j14)
    ok('s14: finished successfully, no WARN', 'stage finished successfully' in j14 and '[WARN]' not in j14,
       [l for l in e14 if 'WARN' in l or 'DONE' in l])
    ok('s15: G0317_i1 meta-assembly under 200000 bp in contigs >= 1500 bp, no MetaBAT2',
       'INFO] s15_bin G0317_i1: the meta-assembly has less than 200000 bp' in j15)
    ok('s15: Helper_aerob, Sparse_ecoli and Helper_plus have no meta-assembly', 'Helper_aerob: no meta-assembly' in j15
       and 'Sparse_ecoli: no meta-assembly' in j15 and 'Helper_plus: no meta-assembly' in j15)
    ok('s15: LL_i39 binned', re.search(r'LL_i39: metabat2 produced [1-9]\d* bins', j15))
    ok('s15: finished successfully, no WARN', 'stage finished successfully' in j15 and '[WARN]' not in j15,
       [l for l in e15 if 'WARN' in l or 'DONE' in l])
    _, _, a14 = stage(run, 's14_meta_assemble', 't3_s14_run2')
    _, _, a15 = stage(run, 's15_bin', 't3_s15_run2')
    r14, r15 = since(a14, e14), since(a15, e15)
    for l in r14 + r15:
        print('  ', l.split(' ', 1)[1][:260])
    j = ' '.join(r14)
    ok('rerun s14: reasons from the skip files', 'Helper_aerob (no meta-assembly: the 139 unmapped reads hold 197723 bp' in j
       and 'Sparse_ecoli (no meta-assembly: flye --meta assembled nothing from the 110 unmapped reads (flye: No' in j
       and 'Helper_plus (no meta-assembly: flye --meta assembled nothing from the 144 unmapped reads (flye: No' in j
       and j.count('(meta assembly exists)') == 2, r14)
    ok('rerun s15: all 5 SKIP, finished successfully', ' '.join(r15).count('(binning previously completed)') == 5
       and 'stage finished successfully' in ' '.join(r15), r15)
print('TOTAL %d/%d' % (sum(res), len(res)))
