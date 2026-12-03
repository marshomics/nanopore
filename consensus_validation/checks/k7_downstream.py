'''K7: the stages after s12 in the test run, for the re-clustered samples and the control G0349_i1.'''
import re, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import fail, load

res = load('consensus.json')
st, down, cons = res['procedure']['stages'], res['downstream'], res['consensus']
NEW, CONTROL = ('G0032_i2', 'G0065_i2', 'G0361_i1'), 'G0349_i1'
for s in ('s13_map_reads', 's14_meta_assemble', 's15_bin', 's16_classify', 's17_checkm2', 's18_annotate', 's18b_sv', 's18c_snv',
          's18d_minor', 's18e_phava', 's19_aggregate', 's20_report', 's21_mijamp'):
    if len(st[s]['done']) != 1 or 'finished successfully' not in st[s]['done'][0] or st[s]['fail']:
        fail(f'{s}: {st[s]["done"]} {st[s]["fail"][:3]}')
    if not res['bind'].get(f'proc {s}'):
        fail(f'{s}.sh that ran is not the candidate\'s')
    if st[s]['runs'] != (2 if s == 's21_mijamp' else 1):
        fail(f'{s} ran {st[s]["runs"]} times')
# s21 ran first while the test run's bams/ was empty (setup copied reads, not the per-barcode BAMs): it skipped the three
# samples for that reason only; it ran again after their BAMs were copied (cluster/mijamp_rerun.sh)
first = [l for l in st['s21_mijamp']['earlier_runs'][0] if not l.startswith(('[START]', '[OK] s21_mijamp MIJAMP', '[SKIP]'))]
want = [f'[WARN] s21_mijamp {s}: no demux BAM matching any of: barcode{b}, NB{b}, skipping' for s, b in zip(NEW, (10, 11, 14))]
if [l for l in first if l.startswith('[WARN]')] != want or not first[-1].startswith('[DONE] s21_mijamp stage finished with 3 per-sample'):
    fail(f'first s21 run: {first}')
if not any(re.fullmatch(r'STEP mijamp Your job \d+ \("s21_mijamp"\) has been submitted', l) for l in res['steps']):
    fail('s21 rerun step not recorded')
facts = []
for s in NEW:
    d = down[s]
    if not d['mapping']['done'] or not d['mapping']['flagstat']:
        fail(f'{s} mapping: {d["mapping"]}')
    gt = d['gtdbtk'].get(s)
    if not gt or gt[0] != 'ar53' or not gt[1].startswith('d__Archaea'):
        fail(f'{s} GTDB-Tk: {gt}')
    comp = float(d['checkm2'][s][0])
    if s != 'G0361_i1' and comp < 90:
        fail(f'{s} CheckM2 completeness {comp}')
    a = st['s18_annotate']['lines']
    plan = [l for l in a if l.startswith(f'[OK] s18_annotate {s}: prokka (Archaea, ') and l.endswith('proteins=samplesheet+reformatted)')]
    if len(plan) != 1 or f'[OK] s18_annotate {s} annotated by prokka' not in a:
        fail(f'{s} annotation lines: {[l for l in a if f" {s}" in l]}')
    txt = d['annotation'][s]['txt'] or []
    cds = int(next(l.split(': ')[1] for l in txt if l.startswith('CDS: ')))
    if s != 'G0361_i1' and cds < 1700:
        fail(f'{s}: {cds} CDS')
    if not d['sv'] or not [l for l in st['s18b_sv']['lines'] if l.startswith(f'[OK] s18b_sv {s}: ')]:
        fail(f'{s} SV: {d["sv"]}')
    if not [l for l in st['s18c_snv']['lines'] if re.match(rf'\[OK\] s18c_snv \S*{s}\S*: ', l)]:
        fail(f'{s} SNV: no comparison')
    if not d['minor']['done'] or not [l for l in st['s18d_minor']['lines'] if l.startswith(f'[OK] s18d_minor {s}: ') and 'called' in l]:
        fail(f'{s} minority variants: {d["minor"]}')
    if not d['phava']['done'] or not d['phava']['invertons_lines']:
        fail(f'{s} PhaVa: {d["phava"]}')
    if not d['mijamp'] or not any(n.endswith('.bam') and size > 0 for n, size in d['mijamp']):
        fail(f'{s} MIJAMP: {d["mijamp"]}')
    facts.append(f'{s} {gt[1].split(";")[-1] or gt[1].split(";")[-2]} {comp:.1f}% complete, {cds} CDS')
for stage in ('s13_map_reads', 's14_meta_assemble', 's15_bin', 's18_annotate', 's18d_minor', 's18e_phava', 's21_mijamp'):
    lines = st[stage]['lines']
    if not any(l.startswith(f'[SKIP] {stage} {CONTROL}') for l in lines) or any(l.startswith(f'[OK] {stage} {CONTROL}') for l in lines):
        fail(f'{stage} did not skip {CONTROL}: {[l for l in lines if CONTROL in l][:4]}')
ctl = cons['control_unchanged']
if ctl['changed']:
    fail(f'control files changed: {ctl["changed"][:5]}')
# the run-wide stages make every sample's results again (the README says so): the control's too
c = down[CONTROL]
if (CONTROL not in c['gtdbtk'] or CONTROL not in c['checkm2']
        or not [l for l in st['s18b_sv']['lines'] if l.startswith(f'[OK] s18b_sv {CONTROL}: ')]
        or not [l for l in st['s18c_snv']['lines'] if re.match(rf'\[OK\] s18c_snv self__{CONTROL}: ', l)]):
    fail(f'{CONTROL}: GTDB-Tk, CheckM2, SV or SNV not made again')
print('; '.join(facts) + f'; every stage s13-s21 finished successfully with the candidate\'s scripts; SV, SNV, minority variants, '
      f'PhaVa and MIJAMP results for the three; the per-sample stages (s13, s14, s15, s18, s18d, s18e, s21) skipped {CONTROL} '
      f'and its {ctl["files"]} per-sample files are unchanged, while the run-wide stages (s16, s17, s18b, s18c) made its '
      f'GTDB-Tk, CheckM2, SV and SNV results again')
print('K7 downstream recomputed')
