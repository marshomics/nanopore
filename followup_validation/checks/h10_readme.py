'''H10: README statements match the candidate and the measurements.'''
import re, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import cand_text, fail, head_text, load
def flat(t):
    return ' '.join(' '.join(re.sub(r'^\s*#+ ?', '', l) for l in t.splitlines()).split())
rd, rh = flat(cand_text('README.md').decode()), flat(head_text('README.md').decode())
gp = cand_text('generate_pipeline.py').decode()
ev = load('followup.json')
fixed = '`<dorado_bin> download --model dna_r10.4.1_e8.2_400bps_polish_bacterial_methylation_v5.0.0`'
if fixed not in rh or fixed in rd:
    fail('fixed model download command: not at 9c08bb4 (positive control) or still in the README')
need = ['whose model depends on the dorado version (2.1.2 picks dna_r10.4.1_e8.2_400bps_polish_bacterial_methylation_v5.0.0, 2.2.0 picks dna_r10.4.1_e8.2_400bps_polish_bacterial_methylation@v2.0)',
        '`bash <output-dir>/submit_scripts/check_polish_model.sh` names the model your dorado needs',
        'polish_models_dir (submit_scripts/check_polish_model.sh, result in polish_model_check.txt)',
        'Before the first sample it polishes, the stage checks that the model dorado picks is in `polish_models_dir`',
        'With `DP`, `INT` or `UNI` the polishing model is checked before the first comparison',
        'dorado 2.2 writes it as `variants.vcf.gz`, earlier versions as `variants.vcf`, and both are read',
        'on a contig without annotated features (a sample without annotation) the effect is `no_annotation`',
        'the effect is `no_annotation` on a contig without annotated features, and s18d_minor logs a `WARN` for a sample without an annotation GFF',
        'Without a type-strain DB, `s18_annotate` logs how many genomes go without `--proteins`']
for s in need:
    if flat(s) not in rd:
        fail(f'README lacks: {s[:90]}')
for s in ('check_polish_model.sh', 'polish_model_check.txt'):
    if s not in gp:
        fail(f'generator does not write {s}')
rows = {l.split('\t')[1]: l.split('\t') for l in ev['probe_compute'] if l.startswith('PROBE\t')}
if not (rows['d21_shared'][4].startswith('2.1.2') and 'polish_bacterial_methylation_v5.0.0' in rows['d21_shared'][5]
        and rows['d22_shared'][4].startswith('2.2.0') and 'polish_bacterial_methylation@v2.0' in rows['d22_shared'][5]):
    fail('the version statement is not what the probes measured')
if '"$W/dorado/variants.vcf.gz"' not in gp:
    fail('generator does not read variants.vcf.gz')
print(f'{len(need)} statements present, fixed v5.0.0 download command gone; model per dorado version as measured by the probes')
print('H10 README matches code')
