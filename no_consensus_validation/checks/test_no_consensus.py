#!/usr/bin/env python3
"""Stub tests of s14_meta_assemble and s15_bin for every input case (README "Samples without a consensus") and of
s21_mijamp with a sample without a genome after a processed one.

The stage scripts are generated from a tree and run as written, with stub tools: HOME holds a .bashrc that defines
`mamba` as a no-op and puts a folder of stubs first on PATH (flye, minimap2, samtools,
jgi_summarize_bam_contig_depths, metabat2; MIJAMP's scripts/preprocess sits in the stub mijamp_dir). The stubs log
their arguments, so the tests see which reads each stage used. With --old, the same cases run with an earlier tree
as a positive control: its scripts must show the old behaviour (skip markers without input, s21 ending with exit 2).
Nothing is submitted. Runs on Linux (bash, coreutils).

Usage: python3 test_no_consensus.py [--tree DIR] [--old DIR]   (DIR holds generate_pipeline.py and
       pipeline_config.yaml; --tree defaults to this file's tree)                     exit 0 when all pass
"""
import argparse, os, stat, subprocess, sys, tempfile
from pathlib import Path
import yaml

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append(bool(ok))
    print(("PASS  " if ok else "FAIL  ") + name + ("" if ok else f"  [{str(detail)[:400]}]"), flush=True)


def write_exec(p, text):
    p.write_text(text)
    p.chmod(p.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


STUBS = {
    "flye": r'''#!/bin/bash
# flye --meta --nano-hq READS --out-dir DIR --threads N: two contigs of 150 kb
echo "flye $*" >> "$STUBLOG"
out=""; reads=""
while [ $# -gt 0 ]; do case "$1" in --out-dir) out="$2"; shift 2 ;; --nano-hq) reads="$2"; shift 2 ;; *) shift ;; esac; done
mkdir -p "$out"
s=$(head -c 150000 /dev/zero | tr '\0' 'A')
printf '>contig_1\n%s\n>contig_2\n%s\n' "$s" "$s" > "$out/assembly.fasta"
echo "flye stub done" > "$out/flye.log"
''',
    "minimap2": r'''#!/bin/bash
echo "minimap2 $*" >> "$STUBLOG"
printf '@HD\tVN:1.6\n'
''',
    "samtools": r'''#!/bin/bash
echo "samtools $*" >> "$STUBLOG"
case "$1" in
  --version) echo "samtools 1.18"; exit 0 ;;
  sort) out=""; while [ $# -gt 0 ]; do case "$1" in -o) out="$2"; shift 2 ;; *) shift ;; esac; done; cat > /dev/null; echo bam > "$out" ;;
  index) touch "$2.bai" 2>/dev/null; for a in "$@"; do case "$a" in *.bam) touch "$a.bai" ;; esac; done ;;
  view)
    out=""; for a in "$@"; do [ "$prev" = "-o" ] && out="$a"; prev="$a"; done
    if [ -n "$out" ]; then echo bam > "$out"; else
      s=$(head -c 1000 /dev/zero | tr '\0' 'C')
      for i in 1 2 3 4 5; do printf 'r%s\t0\tc\t1\t60\t1000M\t*\t0\t0\t%s\t*\n' "$i" "$s"; done
    fi ;;
esac
exit 0
''',
    "jgi_summarize_bam_contig_depths": r'''#!/bin/bash
echo "jgi $*" >> "$STUBLOG"
out=""; while [ $# -gt 0 ]; do case "$1" in --outputDepth) out="$2"; shift 2 ;; *) shift ;; esac; done
printf 'contigName\tcontigLen\ttotalAvgDepth\n' > "$out"
''',
    "metabat2": r'''#!/bin/bash
echo "metabat2 $*" >> "$STUBLOG"
o=""; while [ $# -gt 0 ]; do case "$1" in -o) o="$2"; shift 2 ;; *) shift ;; esac; done
printf '>contig_1\nACGT\n' > "$o.1.fa"; printf '>contig_2\nACGT\n' > "$o.2.fa"
''',
}
PREPROCESS = r'''#!/bin/bash
# MIJAMP scripts/preprocess -b BAM -g GENOME -t N -y T -o DIR
echo "preprocess $*" >> "$STUBLOG"
o=""; while [ $# -gt 0 ]; do case "$1" in -o) o="$2"; shift 2 ;; *) shift ;; esac; done
mkdir -p "$o"; echo "chr 1 2" > "$o/data.bed"
'''


def fastq(path, n, length):
    with open(path, "w") as fh:
        seq = "A" * length
        for i in range(n):
            fh.write(f"@r{i}\n{seq}\n+\n{'I' * length}\n")


class Env:
    def __init__(self, base):
        self.base = base
        self.stub = base / "stubbin"
        self.stub.mkdir()
        for name, text in STUBS.items():
            write_exec(self.stub / name, text)
        self.home = base / "home"
        self.home.mkdir()
        (self.home / ".bashrc").write_text(f'export PATH="{self.stub}:$PATH"\nmamba() {{ :; }}\n')
        self.mij = base / "mijamp_stub"
        (self.mij / "scripts").mkdir(parents=True)
        write_exec(self.mij / "scripts" / "preprocess", PREPROCESS)
        (base / "pod5").mkdir()
        (base / "pod5" / "x.pod5").write_bytes(b"")
        (base / "clair3_model").mkdir()

    def generate(self, tree, name, samples):
        ss = self.base / f"{name}.tsv"
        ss.write_text("barcode\tsample\tgenome_length\tgenus\tspecies\tstrain\tkingdom\treference_proteins\tgram\tplasmid\n"
                      + "".join(f"barcode{i + 1:02d}\t{s}\t1000\tMethanocatella\tsmithii\t{s}\tArchaea\t\t\t\n"
                                for i, s in enumerate(samples)))
        shipped = yaml.safe_load((tree / "pipeline_config.yaml").read_text())
        cfg = dict(shipped, snv_clair3_model=str(self.base / "clair3_model"), mijamp_dir=str(self.mij))
        cf = self.base / f"{name}.yaml"
        cf.write_text(yaml.safe_dump(cfg, sort_keys=False))
        out = self.base / name
        r = subprocess.run([sys.executable, str(tree / "generate_pipeline.py"), "--pod5-dir", str(self.base / "pod5"),
                            "--samplesheet", str(ss), "--output-dir", str(out), "--config", str(cf)],
                           capture_output=True, text=True, env={"PYTHONDONTWRITEBYTECODE": "1", "PATH": "/usr/bin:/bin"})
        if r.returncode != 0:
            raise SystemExit(f"generation failed ({tree}): {r.stderr[-800:]}")
        return out

    def run(self, out, stage, errexit=False):
        log = self.base / f"stub_{out.name}_{stage}.log"
        cmd = ["bash"] + (["-e"] if errexit else []) + [str(out / "submit_scripts" / f"{stage}.sh")]
        pl = out / "pipeline.log"
        before = pl.read_text().count("\n") if pl.is_file() else 0
        r = subprocess.run(cmd, cwd=out / "submit_scripts", capture_output=True, text=True, timeout=300,
                           env={"HOME": str(self.home), "PATH": "/usr/bin:/bin", "STUBLOG": str(log)})
        lines = pl.read_text().splitlines()[before:] if pl.is_file() else []
        return r.returncode, [l for l in lines if f" {stage} " in l], (log.read_text() if log.is_file() else "")


def has(lines, level, text):
    return any(f"[{level}]" in l and text in l for l in lines)


def setup_meta(out):
    """C1 consensus, mapped, 150 unmapped reads of 2 kb; C2 no consensus, 150 filtered reads; C3 neither;
    C4 consensus without s13's mapping; C5 consensus, mapped, no unmapped read; C6 no consensus, 50 reads."""
    for d in ("consensus", "mapping", "fastq_filtered"):
        (out / d).mkdir(exist_ok=True)
    for s in ("C1", "C4", "C5"):
        (out / "consensus" / f"{s}.fasta").write_text(">1\nACGT\n")
    for s in ("C1", "C5"):
        (out / "mapping" / s).mkdir(exist_ok=True)
        (out / "mapping" / s / ".mapping_done").write_text("")
        (out / "mapping" / s / "flagstat.txt").write_text("1 + 0 in total\n")
    fastq(out / "mapping" / "C1" / "unmapped.fastq", 150, 2000)
    (out / "mapping" / "C5" / "unmapped.fastq").write_text("")
    fastq(out / "fastq_filtered" / "C1.fastq", 400, 2000)
    fastq(out / "fastq_filtered" / "C2.fastq", 150, 2000)
    fastq(out / "fastq_filtered" / "C4.fastq", 400, 2000)
    fastq(out / "fastq_filtered" / "C5.fastq", 400, 2000)
    fastq(out / "fastq_filtered" / "C6.fastq", 50, 2000)


def setup_mijamp(out):
    """M1 annotated genome; M2 no genome (no annotation, no consensus); M3 consensus only. All have a demux BAM."""
    (out / "bams").mkdir(exist_ok=True)
    for i, s in enumerate(("M1", "M2", "M3"), 1):
        (out / "bams" / f"run_barcode{i:02d}.bam").write_text("bam")
    (out / "bakta" / "M1").mkdir(parents=True, exist_ok=True)
    (out / "bakta" / "M1" / "M1.fna").write_text(">1\n" + "A" * 1000 + "\n")
    (out / "consensus").mkdir(exist_ok=True)
    (out / "consensus" / "M3.fasta").write_text(">1\n" + "A" * 1000 + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tree", type=Path, default=Path(__file__).resolve().parents[2])
    ap.add_argument("--old", type=Path, default=None)
    a = ap.parse_args()
    base = Path(tempfile.mkdtemp(prefix="no_consensus_"))
    E = Env(base)
    new = a.tree.resolve()
    print(f"tree {new}; old {a.old}; work {base}")

    # ---- s14 / s15, new tree
    out = E.generate(new, "meta_new", ["C1", "C2", "C3", "C4", "C5", "C6"])
    setup_meta(out)
    M, MF, B = out / "mapping", out / "meta_flye", out / "bins"
    rc, l14, st = E.run(out, "s14_meta_assemble")
    check("s14 new: exit 0 and 2 per-sample failures (C3, C4)", rc == 0 and has(l14, "DONE", "with 2 per-sample failures"), l14[-2:])
    check("s14 new: C1 (consensus) assembles s13's unmapped reads, as before",
          has(l14, "OK", "C1: starting flye --meta on 150 unmapped reads (300000 bp)")
          and f"--nano-hq {M}/C1/unmapped.fastq " in st
          and (MF / "C1" / "reads.txt").read_text().strip() == f"{M}/C1/unmapped.fastq", st)
    check("s14 new: C2 (no consensus) assembles all its filtered reads and records them in reads.txt",
          has(l14, "OK", "C2: starting flye --meta on 150 filtered reads (no consensus) (300000 bp)")
          and f"--nano-hq {out}/fastq_filtered/C2.fastq " in st
          and (MF / "C2" / "reads.txt").read_text().strip() == f"{out}/fastq_filtered/C2.fastq"
          and (MF / "C2" / "assembly.fasta").is_file())
    check("s14 new: C3 (no consensus, no reads) is a WARN and leaves no skip marker",
          has(l14, "WARN", "C3: no consensus and no filtered reads") and not (MF / "C3" / ".skipped_low_reads").exists())
    check("s14 new: C4 (consensus, not mapped) is a WARN and leaves no skip marker",
          has(l14, "WARN", "C4: s13 has not mapped the reads to the consensus") and not (MF / "C4" / ".skipped_low_reads").exists())
    check("s14 new: C5 (mapped, no unmapped read) is the INFO and marker of before",
          has(l14, "INFO", "C5: no unmapped reads, skipping meta-assembly")
          and (MF / "C5" / ".skipped_low_reads").read_text().strip() == "no unmapped reads")
    check("s14 new: C6 (no consensus, 50 reads) is skipped with the reason in its marker",
          has(l14, "INFO", "C6: only 50 filtered reads (no consensus) (< 100), skipping meta-assembly")
          and (MF / "C6" / ".skipped_low_reads").read_text().strip() == "only 50 filtered reads (no consensus) (< 100)")
    rc, l15, st = E.run(out, "s15_bin")
    check("s15 new: exit 0 and 2 per-sample failures (C3, C4)", rc == 0 and has(l15, "DONE", "with 2 per-sample failures"), l15[-2:])
    check("s15 new: C1 maps the unmapped reads for depth (message of before) and bins",
          has(l15, "OK", "C1: mapping unmapped reads to meta-assembly for depth") and f"{M}/C1/unmapped.fastq" in st
          and (B / "C1" / "C1_bin.1.fa").is_file() and (B / "C1" / ".binning_done").is_file(), st)
    check("s15 new: C2 maps the reads s14 assembled (all filtered reads) and bins",
          has(l15, "OK", f"C2: mapping the reads s14 assembled ({out}/fastq_filtered/C2.fastq) to meta-assembly for depth")
          and f"minimap2 -ax map-ont -t 20 {MF}/C2/assembly.fasta {out}/fastq_filtered/C2.fastq" in st
          and (B / "C2" / "C2_bin.2.fa").is_file() and (B / "C2" / ".binning_done").is_file(), st)
    check("s15 new: C3 and C4 (s14 recorded nothing) are WARNs without .binning_done",
          has(l15, "WARN", "C3: s14 has not assessed this sample") and has(l15, "WARN", "C4: s14 has not assessed this sample")
          and not (B / "C3" / ".binning_done").exists() and not (B / "C4" / ".binning_done").exists())
    check("s15 new: C5 and C6 (s14's marker) skip binning with .binning_done, as before",
          has(l15, "INFO", "C5: no meta-assembly, skipping binning") and has(l15, "INFO", "C6: no meta-assembly, skipping binning")
          and (B / "C5" / ".binning_done").is_file() and (B / "C6" / ".binning_done").is_file())
    rc, l14b, _ = E.run(out, "s14_meta_assemble")
    rc2, l15b, _ = E.run(out, "s15_bin")
    check("second run: C1, C2, C5, C6 skipped; C3 and C4 assessed again (WARN)",
          all(has(l14b, "SKIP", f"{s} (") for s in ("C1", "C2", "C5", "C6")) and has(l14b, "WARN", "C3: no consensus")
          and has(l14b, "WARN", "C4: s13 has not mapped") and all(has(l15b, "SKIP", f"{s} (binning previously completed)")
                                                               for s in ("C1", "C2", "C5", "C6")), l14b + l15b)
    fastq(out / "fastq_filtered" / "C3.fastq", 150, 2000)
    rc, l14c, _ = E.run(out, "s14_meta_assemble")
    rc, l15c, _ = E.run(out, "s15_bin")
    check("C3 repaired (its filtered reads appear): the next s14 and s15 assemble and bin it",
          has(l14c, "OK", "C3: starting flye --meta on 150 filtered reads (no consensus)")
          and has(l15c, "OK", "C3: mapping the reads s14 assembled") and (B / "C3" / ".binning_done").is_file(), l14c + l15c)

    # ---- s21, new tree
    out = E.generate(new, "mij_new", ["M1", "M2", "M3"])
    setup_mijamp(out)
    rc, l21, st = E.run(out, "s21_mijamp")
    check("s21 new: M1, M2 (no genome), M3: exit 0, 1 per-sample failure",
          rc == 0 and has(l21, "DONE", "with 1 per-sample failures"), (rc, l21[-3:]))
    check("s21 new: M1 and M3 (genome from the consensus) processed, M2 a WARN",
          has(l21, "OK", "M1: MIJAMP preprocessing done") and has(l21, "OK", "M3: MIJAMP preprocessing done")
          and has(l21, "OK", f"genome={out}/consensus/M3.fasta [consensus]") and has(l21, "WARN", "M2: no usable genome fasta")
          and (out / "mijamp" / "M3" / "data.bed").is_file(), l21)
    out = E.generate(new, "mij_new_e", ["M1", "M2", "M3"])
    setup_mijamp(out)
    rc, l21e, _ = E.run(out, "s21_mijamp", errexit=True)
    check("s21 new under bash -e: still all three samples, exit 0 (the genome search's ls cannot end the stage)",
          rc == 0 and has(l21e, "OK", "M3: MIJAMP preprocessing done") and has(l21e, "DONE", "with 1 per-sample failures"),
          (rc, l21e[-3:]))

    # ---- positive controls with the old tree
    if a.old:
        old = a.old.resolve()
        out = E.generate(old, "meta_old", ["C1", "C2", "C3", "C4", "C5", "C6"])
        setup_meta(out)
        MF, B = out / "meta_flye", out / "bins"
        rc, l14, _ = E.run(out, "s14_meta_assemble")
        rc2, l15, _ = E.run(out, "s15_bin")
        check("old tree (control): C2 without a consensus gets 'no unmapped reads' and no meta-assembly",
              has(l14, "INFO", "C2: no unmapped reads") and (MF / "C2" / ".skipped_low_reads").read_text().strip() == "no unmapped reads"
              and not (MF / "C2" / "assembly.fasta").exists(), l14)
        check("old tree (control): C3 and C4 without input get the skip marker, and s15 marks them done",
              (MF / "C3" / ".skipped_low_reads").exists() and (MF / "C4" / ".skipped_low_reads").exists()
              and (B / "C3" / ".binning_done").exists() and (B / "C4" / ".binning_done").exists())
        check("old tree (control): C1 assembled from the same unmapped reads as the new tree",
              has(l14, "OK", "C1: starting flye --meta on 150 unmapped reads (300000 bp)"))
        out = E.generate(old, "mij_old", ["M1", "M2", "M3"])
        setup_mijamp(out)
        rc, l21, _ = E.run(out, "s21_mijamp")
        check("old tree (control): s21 ends with exit 2 after M1, M3 not processed",
              rc == 2 and has(l21, "FAIL", "stage exited with code 2") and has(l21, "OK", "M1: MIJAMP preprocessing done")
              and not (out / "mijamp" / "M3").exists(), (rc, l21[-3:]))
    n = len(RESULTS)
    print(f"{sum(RESULTS)} of {n} checks passed")
    sys.exit(0 if all(RESULTS) else 1)


if __name__ == "__main__":
    main()
