#!/usr/bin/env python3
"""Rule R7 criterion 1: GPU cards per host from nvidia-smi, against the default exclusion list.

Reads results/inventory/node*.log (inventory.sge: nvidia-smi --query-gpu=index,name,memory.total),
node*_runlog.txt (a pipeline.log line that recorded the host's cards) and the queue instances'
gpumem from results/scheduler/queue_limits.txt (qstat -F). Hosts without either record are listed as
not measured.

Usage: check_inventory.py <results dir> <generator> <out.tsv>
"""
import ast, glob, os, re, sys

res, generator, out = sys.argv[1:4]
src = open(generator).read()
m = re.search(r'^BASECALL_EXCLUDE_HOSTS_DEFAULT\s*=\s*(\(.*?\)|\[.*?\])', src, re.S | re.M)
default = set(ast.literal_eval(m.group(1)))

inst = {}
cur = None
for line in open(os.path.join(res, 'scheduler', 'queue_limits.txt')):
    mm = re.match(r'^(\S+\.q)@(node\d+)\s', line)
    if mm:
        cur = mm.group(2); inst.setdefault(cur, {'queues': [], 'gpumem': ''})['queues'].append(mm.group(1))
        continue
    mm = re.match(r'^\s+hf:gpumem=(\S+)', line)
    if mm and cur:
        inst[cur]['gpumem'] = mm.group(1)
gpu_hosts = sorted(h for h, v in inst.items() if v['gpumem'])

cards = {}
for f in glob.glob(os.path.join(res, 'inventory', 'node*.log')):
    host, rows = None, []
    for line in open(f):
        mm = re.match(r'^host=(node\d+)', line)
        if mm:
            host = mm.group(1)
        mm = re.match(r'^\d+, (.+), (\d+) MiB$', line.strip())
        if mm:
            rows.append((mm.group(1), int(mm.group(2))))
    if host and rows:
        cards[host] = (rows, 'nvidia-smi (' + os.path.basename(f) + ')')
for f in glob.glob(os.path.join(res, 'inventory', 'node*_runlog.txt')):
    text = open(f).read()
    mm = re.search(r'on (node\d+), GPUs: ([^\n]+)', text)
    host = mm.group(1)
    rows = [(n.strip(), int(mem)) for n, mem in re.findall(r'([^;,]+), (\d+) MiB', mm.group(2))]
    if host not in cards:
        cards[host] = (rows, 'pipeline.log record (' + os.path.basename(f) + ')')

fails, lines = [], []
for h in gpu_hosts:
    q = ','.join(sorted(inst[h]['queues']))
    if h in cards:
        rows, how = cards[h]
        names = sorted(set(n for n, _ in rows)); mems = sorted(set(m for _, m in rows))
        small = max(mems) < 12288
        if small != (h in default):
            fails.append(f'{h}: cards {mems} MiB, in default list: {h in default}')
        lines.append([h, q, inst[h]['gpumem'], str(len(rows)), ';'.join(names), ';'.join(map(str, mems)), how,
                      'yes' if h in default else 'no', 'ok' if small == (h in default) else 'FAIL'])
    else:
        lines.append([h, q, inst[h]['gpumem'], '', '', '', 'not measured', 'yes' if h in default else 'no', 'not measured'])
with open(out, 'w') as fh:
    fh.write('host\tqueues\tgpumem_advertised\tcards\tcard\tmemory_mib\tsource\tin_default_exclusion\tresult\n')
    for r in lines:
        fh.write('\t'.join(r) + '\n')
for r in lines:
    print('\t'.join(r))
nm = [r[0] for r in lines if r[-1] == 'not measured']
print(f'gpu_hosts={len(lines)} measured={len(lines) - len(nm)} not_measured={",".join(nm) or "-"} failures={len(fails)}')
for f in fails:
    print('FAIL', f)
sys.exit(1 if fails else 0)
