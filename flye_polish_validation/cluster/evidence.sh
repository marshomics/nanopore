#!/bin/bash
# After s12b_polish on the copy: its log lines, polish/summary.tsv, each polished sample's passes and files,
# and every consensus against the record made before (functional.sh).
set -u
REL=/ebio/abt3_scratch/jmarsh/software/science/recluster/release
C=$REL/runC; E=$REL/evidence_polish
NPY=/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python
t0=$(cat $E/submitted_at.txt)
awk -v t=$t0 '$1 >= t && $3 == "s12b_polish"' $C/pipeline.log > $E/events.log
echo "== s12b events"; cut -d' ' -f2- $E/events.log | sed "s#$C#<run>#g" | cut -c1-330
echo "== polish/summary.tsv"; cat $C/polish/summary.tsv
echo "== polished samples"
$NPY - $C $E/consensus_before.tsv <<'EOF'
import json, hashlib, os, sys
C, before = sys.argv[1], sys.argv[2]
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
rec = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in open(before)}
pol = sorted(d for d in os.listdir(os.path.join(C, "polish")) if os.path.isfile(os.path.join(C, "polish", d, "info.json")))
for s in pol:
    d = os.path.join(C, "polish", s)
    i = json.load(open(os.path.join(d, "info.json")))
    rounds = sorted(x for x in os.listdir(d) if x.startswith("round"))
    cons = sha(os.path.join(C, "consensus", s + ".fasta"))
    print("\t".join(map(str, [s, rec[s][1], "rounds=%s" % i.get("rounds"), "round_changes=%s" % i.get("round_changes"),
          "changes=%s" % i["changes"], "kinds=%s" % i["change_kinds"], "length=%s->%s" % (i["draft_length"], i["polished_length"]),
          "folders=%s" % ",".join(rounds), "draft=before:%s" % (i["draft_sha256"] == rec[s][2]),
          "installed:%s" % (i.get("installed_sha256") == cons == i["polished_sha256"]),
          "reads=%s depth=%s" % (i["reads_used"], i["depth_realised"])])))
    for r in rounds:
        ri = json.load(open(os.path.join(d, r, "info.json")))
        print("   %s: %s changes, %s -> %s bp, files %s" % (r, ri["changes"], ri["draft_length"], ri["polished_length"],
              ",".join(sorted(os.listdir(os.path.join(d, r))))))
same = [s for s in rec if s not in pol and sha(os.path.join(C, "consensus", s + ".fasta")) == rec[s][2]]
print("not polished and unchanged: %d of %d: %s" % (len(same), len(rec) - len(pol), " ".join(sorted(same))))
print("polished: %s; all from Flye: %s" % (" ".join(pol), all(rec[s][1] == "flye" for s in pol)))
EOF
