"""G5: candidate s18 with conda_env_prokka runs Prokka from that env with the converted reference."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from scen import *
bound('s18_annotate_C3.sh', 'cand')
a = attempt('s18_annotate', 2)
P = re.escape(f'{AF}/envs/prokka_archaea')
for pat in (rf'\[OK\] s18_annotate prokka: prokka 1\.15\.6 \(conda env {P}\)$',
            r'\[SKIP\] s18_annotate Helper_aerob \(bakta output exists\)$',
            r'\[OK\] s18_annotate G0349_i1: prokka \(Archaea, Methanocatella intestini, proteins=samplesheet\+reformatted\)$',
            r'\[OK\] s18_annotate G0349_i1 annotated by prokka$',
            r'\[DONE\] s18_annotate stage finished successfully$'):
    if not has(a, pat):
        fail(f'attempt 3 lacks {pat}')
row = ev['plan'].get('G0349_i1', {})
if row.get('proteins_source') != 'samplesheet+reformatted' or not re.fullmatch(
        rf'{re.escape(RUN)}/bakta/proteins_prepared/Mintestini\.[0-9a-f]{{10}}\.prokka\.faa', row.get('proteins', '')):
    fail(f'plan row {row}')
o = ev['outputs']
if not o.get('converted_command', '').startswith(f'{AF}/envs/prokka_archaea/bin/prokka '):
    fail(f'Prokka command {o.get("converted_command", "")[:120]}')
if 'ENV bakta has no prokka' not in (RESULTS / 'envbuild_summary.txt').read_text().splitlines():
    fail('the Bakta-only env is not shown to lack prokka')
cv, ct = o.get('converted'), o.get('control')
if not cv or not ct:
    fail('converted or control statistics missing')
if not o.get('control_command', '').startswith(f'{AF}/envs/prokka_archaea/bin/prokka '):
    fail('control was not run with the same Prokka env')
if ct['tag'] <= 1000:
    fail(f'positive control: unconverted run has only {ct["tag"]} tagged products')
if cv['tag'] or cv['multispecies']:
    fail(f'converted run still has {cv["tag"]} tagged and {cv["multispecies"]} MULTISPECIES products')
if abs(cv['from_ref'] - ct['from_ref']) > 0.01 * ct['from_ref']:
    fail(f'products from the reference: converted {cv["from_ref"]} vs unconverted {ct["from_ref"]}')
print(f'from reference: converted {cv["from_ref"]} / {cv["cds"]} CDS, unconverted {ct["from_ref"]} / {ct["cds"]} CDS; '
      f'organism tags {cv["tag"]} vs {ct["tag"]}')
print('G5 Prokka env and clean products')
