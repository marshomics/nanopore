"""README "Resume" force re-run example on an empty-file replica of the copy's tree (G0075_i4 renamed Mmobile)."""
import os, subprocess, sys
from pathlib import Path
REL = Path("/ebio/abt3_scratch/jmarsh/software/science/recluster/release")
T = REL / "resume_check"
subprocess.run(["rm", "-rf", str(T)], check=True)
out = T / "out"
out.mkdir(parents=True)
paths = [l.split("\t")[0].replace("G0075_i4", "Mmobile") for l in (REL / "evidence_runC" / "manifest_after_step1.tsv").read_text().splitlines() if l]
for p in paths:
    q = out / p
    q.parent.mkdir(parents=True, exist_ok=True)
    q.touch()
before = set(paths)
cmd = (REL / "scripts" / "readme_resume_rm.sh").read_text().replace("<output-dir>", str(out))
(T / "rm.sh").write_text(cmd)
r = subprocess.run(["bash", str(T / "rm.sh")], capture_output=True, text=True)
left = {str(p.relative_to(out)) for p in out.rglob("*") if p.is_file()}
removed = sorted(before - left)
print("rm rc", r.returncode, r.stderr[:300])
print("files before %d, after %d, removed %d" % (len(before), len(left), len(removed)))
from collections import Counter
cnt = Counter("/".join(x.split("/")[:2]) if not x.startswith("consensus/") else x for x in removed)
for k, v in sorted(cnt.items()):
    print("  removed %5d  %s" % (v, k))
print("removed paths not of Mmobile:", sum(1 for x in removed if "Mmobile" not in x))
lm = sorted({"/".join(x.split("/")[:3]) for x in left if "Mmobile" in x})
print("Mmobile paths left (first 3 levels):", len(lm))
for x in lm[:30]:
    print("  ", x)
