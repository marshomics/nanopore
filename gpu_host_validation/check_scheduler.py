#!/usr/bin/env python3
"""Rule R7 criterion 3 (as restated in amendment A1): compare the scheduler's verdict for every
generated s01_basecall.sh on every GPU queue instance with the verdict expected from the inputs.

Expected verdict: the job fits a queue instance if and only if the host is not excluded, the job's
h_rt fits the queue's h_rt and the job's gpumem fits the host's gpumem. Every excluded host must be
refused with the reason "offers only qf:hostname=<host>"; scripts with basecall_exclude_hosts: []
must never be refused for that reason.

A refusal for another request (gpumem or the queue's h_rt) can come before the host exclusion is
evaluated; such cases are listed as "exclusion not reached" and do not count as observations of the
exclusion.

Usage: check_scheduler.py <gen dir> <queue limits file> <generator> <out.tsv>
"""
import re, sys, os, ast

gen, limits_file, generator, out = sys.argv[1:5]
LABEL_CFG = {'new_shipped': 'cfg_shipped_new.yaml', 'new_empty': 'cfg_new_empty.yaml',
             'new_single12': 'cfg_new_single12.yaml', 'new_single12_empty': 'cfg_new_single12_empty.yaml',
             'new_run': 'cfg_run.yaml'}

def hms(s):
    if re.fullmatch(r'\d+', s):
        return int(s)
    h, m, sec = (int(x) for x in s.split(':'))
    return h * 3600 + m * 60 + sec

def mem_g(s):
    m = re.fullmatch(r'([\d.]+)([GMK]?)', s)
    v = float(m.group(1)); u = m.group(2)
    return v if u == 'G' else v / 1024 if u == 'M' else v / 1024 ** 2 if u == 'K' else v / 1024 ** 3

# Default exclusion list, read from the generator source.
src = open(generator).read()
m = re.search(r'^BASECALL_EXCLUDE_HOSTS_DEFAULT\s*=\s*(\(.*?\)|\[.*?\])', src, re.S | re.M)
default = list(ast.literal_eval(m.group(1)))

# Queue instance limits (qstat -f -F h_rt,gpumem,ngpu).
inst = {}
cur = None
for line in open(limits_file):
    mm = re.match(r'^(\S+\.q)@(node\d+)\s', line)
    if mm:
        cur = (mm.group(1), mm.group(2)); inst[cur] = {}
        continue
    mm = re.match(r'^\s+(\w\w):(\w+)=(\S+)', line)
    if mm and cur:
        inst[cur][mm.group(2)] = mm.group(3)

def cfg_exclusions(cfg_path):
    for line in open(cfg_path):
        mm = re.match(r'^basecall_exclude_hosts:\s*(.*)$', line)
        if mm:
            v = mm.group(1).split('#')[0].strip()
            if v in ('[]', '', 'null', '~'):
                return [], 'config []'
            return [x.strip().strip('"\'') for x in v.strip('[]').split(',') if x.strip()], 'config list'
    return default, 'default (key absent)'

rows, fails, strict_miss = [], [], []
for lab, cfgname in LABEL_CFG.items():
    exp_excl, src_excl = cfg_exclusions(os.path.join(gen, cfgname))
    script = open(os.path.join(gen, lab, 'submit_scripts', 's01_basecall.sh')).read()
    hl = re.findall(r'^#\$ -l h=(\S+)$', script, re.M)
    act_excl = [] if not hl else [x.lstrip('!') for x in hl[0].split('&')]
    if sorted(act_excl) != sorted(exp_excl) or len(hl) > 1:
        fails.append(f'{lab}: script excludes {act_excl}, config ({src_excl}) says {exp_excl}')
    lreq = ','.join(re.findall(r'^#\$ -l (\S+)$', script, re.M))
    job_hrt = hms(re.search(r'h_rt=([\d:]+)', lreq).group(1))
    job_gpumem = mem_g(re.search(r'gpumem=([\d.]+[GMK]?)', lreq).group(1))
    for fn in sorted(os.listdir(os.path.join(gen, 'qsubv'))):
        if not fn.startswith(lab + '_node'):
            continue
        host = fn[len(lab) + 1:-4]
        text = open(os.path.join(gen, 'qsubv', fn)).read()
        verdict = 'found' if 'verification: found suitable queue(s)' in text else \
                  'refused' if 'verification: no suitable queues' in text else 'none'
        qs = [q for (q, h) in inst if h == host]
        q = qs[0]
        lim = inst[(q, host)]
        q_hrt = hms(lim['h_rt']); h_gpumem = mem_g(lim['gpumem'])
        reasons = []
        if re.search(rf'cannot run in queue "{re.escape(q)}@{host}" because it offers only qf:hostname={host}\b', text):
            reasons.append('hostname')
        if re.search(rf'\(-l h_rt=\d+\) cannot run in queue "{re.escape(q)}" because of cluster queue', text):
            reasons.append('queue h_rt')
        # SGE reports a host-level refusal as 'cannot run in queue "<host>"'.
        if re.search(rf'cannot run in queue "({re.escape(q)}@)?{host}" because it offers only hf:gpumem', text):
            reasons.append('gpumem')
        other_fails = []
        if job_hrt > q_hrt:
            other_fails.append('queue h_rt')
        if job_gpumem > h_gpumem:
            other_fails.append('gpumem')
        expect = 'found' if (host not in exp_excl and not other_fails) else 'refused'
        ok = verdict == expect
        if verdict == 'refused' and not reasons:
            ok = False
        if not exp_excl and 'hostname' in reasons:
            ok = False
        if host not in exp_excl and 'hostname' in reasons:
            ok = False
        if host in exp_excl:
            if 'hostname' in reasons:
                note = 'exclusion observed'
            elif other_fails and set(reasons) & set(other_fails):
                note = 'refused earlier for ' + '+'.join(reasons) + '; exclusion not reached'
                strict_miss.append(f'{lab} {host}')
            else:
                note = 'excluded host not refused for hostname'
                ok = False
        else:
            note = '-'
        if not ok:
            fails.append(f'{lab} {host}: scheduler {verdict} {reasons}, expected {expect}')
        rows.append([lab, src_excl, host, q, f'{job_hrt}', f'{q_hrt}', f'{job_gpumem:g}G', f'{h_gpumem:g}G',
                     'yes' if host in exp_excl else 'no', expect, verdict, '+'.join(reasons) or '-', note, 'ok' if ok else 'FAIL'])
with open(out, 'w') as fh:
    fh.write('script\texclusions_from\thost\tqueue\tjob_h_rt_s\tqueue_h_rt_s\tjob_gpumem\thost_gpumem\texcluded\texpected\tscheduler\trefusal_reason\texclusion\tresult\n')
    for r in rows:
        fh.write('\t'.join(r) + '\n')
n_obs = sum(1 for r in rows if r[12] == 'exclusion observed')
print(f'cases={len(rows)} failures={len(fails)} exclusion_observed={n_obs} exclusion_not_reached={len(strict_miss)}')
for s in strict_miss:
    print('NOT_REACHED', s)
for f in fails:
    print('FAIL', f)
from collections import Counter
for k, v in sorted(Counter((r[0], r[10], r[11], r[12]) for r in rows).items()):
    print(*k, v, sep='\t')
sys.exit(1 if fails else 0)
