"""Write the README's re-clustering commands (section "Consensus smaller than the genome") as two scripts,
with only the output folder and the samples filled in: <evidence>/proc_move.sh and <evidence>/proc_submit.sh."""
import hashlib, re, sys
from pathlib import Path
readme, run, samples, ev = Path(sys.argv[1]), sys.argv[2], sys.argv[3], Path(sys.argv[4])
t = readme.read_text()
sec = t.split('## Consensus smaller than the genome', 1)[1].split('\n## ', 1)[0]
blocks = re.findall(r'```bash\n(.*?)```', sec, re.S)
assert len(blocks) == 2, f'{len(blocks)} bash blocks in the section'
move, submit = blocks
first = 'R=<output-dir>; SAMPLES="<sample> <sample>"\n'
assert move.startswith(first), move[:80]
(ev / 'proc_move.sh').write_text(f'R={run}; SAMPLES="{samples}"\n' + move[len(first):])
(ev / 'proc_submit.sh').write_text(f'R={run}\n' + submit)
for name, b in (('move', move), ('submit', submit)):
    print(f'BLOCK {name} sha256={hashlib.sha256(b.encode()).hexdigest()} lines={len(b.splitlines())}')
