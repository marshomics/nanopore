#!/usr/bin/env python3
"""Generation tests of s12b_polish (polish_flye, polish_flye_rounds, polish_enabled) with the shipped
pipeline_config.yaml: which configurations write s12b_polish.sh, which genomes the script polishes in how
many passes, what s13_map_reads waits for, that check_polish_model.sh is written, that invalid values are
refused, and that every script passes bash -n. snv_clair3_model is pointed at an empty folder so that the
generation does not depend on the cluster's paths; nothing is submitted.

Usage: python3 test_polish_generation.py [path/to/generate_pipeline.py]   (exit 0 when all pass)
"""
import subprocess, sys, tempfile
from pathlib import Path
import yaml

GP = Path(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).resolve().parents[2] / "generate_pipeline.py").resolve()
RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append(bool(ok))
    print(("PASS  " if ok else "FAIL  ") + name + ("" if ok else f"  [{detail}]"))


def main():
    base = Path(tempfile.mkdtemp(prefix="polish_gen_"))
    (base / "pod5").mkdir()
    (base / "pod5" / "x.pod5").write_bytes(b"")
    (base / "clair3_model").mkdir()
    (base / "ss.tsv").write_text(
        "barcode\tsample\tgenome_length\tgenus\tspecies\tstrain\tkingdom\treference_proteins\tgram\tplasmid\n"
        "barcode01\tS1\t2000000\tMethanobrevibacter\tsmithii\tS1\tArchaea\t\t\t\n"
        "barcode02\tS2\t5000000\tEscherichia\tcoli\tS2\tBacteria\t\t\t\n")
    shipped = yaml.safe_load((GP.parent / "pipeline_config.yaml").read_text())
    check("the shipped pipeline_config.yaml has no polish_flye key and polish_enabled: false",
          "polish_flye" not in shipped and "polish_flye_rounds" not in shipped and shipped.get("polish_enabled") is False)
    out = {}
    for name, extra in [("default", {}), ("off", {"polish_flye": False}), ("all", {"polish_enabled": True}),
                        ("r3", {"polish_flye_rounds": 3}), ("r0", {"polish_flye_rounds": 0}),
                        ("r6", {"polish_flye_rounds": 6}), ("rbool", {"polish_flye_rounds": True}),
                        ("fstr", {"polish_flye": "yes"})]:
        c = dict(shipped, snv_clair3_model=str(base / "clair3_model"), **extra)
        (base / f"{name}.yaml").write_text(yaml.safe_dump(c, sort_keys=False))
        r = subprocess.run([sys.executable, str(GP), "--pod5-dir", str(base / "pod5"), "--samplesheet",
                            str(base / "ss.tsv"), "--output-dir", str(base / name), "--config", str(base / f"{name}.yaml")],
                           capture_output=True, text=True, env={"PYTHONDONTWRITEBYTECODE": "1", "PATH": "/usr/bin:/bin"})
        sd = base / name / "submit_scripts"
        s12b = sd / "s12b_polish.sh"
        out[name] = (r, s12b.read_text() if s12b.is_file() else None,
                     (sd / "s13_map_reads.sh").read_text() if (sd / "s13_map_reads.sh").is_file() else "")
    r, s, s13 = out["default"]
    check("defaults: generation succeeds and writes s12b_polish.sh", r.returncode == 0 and s is not None, r.stderr[-300:])
    s = s or ""
    check("defaults: Flye genomes in 2 passes, Autocycler genomes skipped (polish_enabled false)",
          s.count('if [ "$method" = flye ] && [ true = true ]; then passes=2') == 2
          and s.count("elif [ false = true ]; then passes=1") == 2
          and s.count("only consensus genomes from Flye are polished") == 2)
    check("defaults: the method is read from autocycler/<sample>/consensus_assembly.yaml as s19 reads it",
          s.count("consensus_assembly_method: flye[[:space:]]*$' ") == 2 and "/autocycler/S1/consensus_assembly.yaml" in s)
    check("defaults: every pass maps the same subsample to the previous genome, then combine",
          'for r in $(seq 1 "$PASSES")' in s and 'IN="$RD/polished.fasta"' in s and '"$PT" combine' in s
          and "sub.d100.fastq" in s)
    check("defaults: the log line names what is polished",
          "polishing consensus genomes from Flye in 2 passes, at 100x on cpu with 16 threads" in s)
    check("defaults: polish/summary.tsv written at the end", 'mv "$SUMMARY_TMP" "$POLISH_DIR/summary.tsv"' in s)
    check("defaults: s13_map_reads waits for s12b_polish", "#$ -hold_jid s12b_polish" in s13, s13[:300])
    check("defaults: check_polish_model.sh written", (base / "default" / "submit_scripts" / "check_polish_model.sh").is_file())
    bad = [p.name for p in sorted((base / "default" / "submit_scripts").glob("*.sh"))
           if subprocess.run(["bash", "-n", str(p)], capture_output=True).returncode != 0]
    check("defaults: every script passes bash -n", not bad, bad)
    r, s, s13 = out["off"]
    check("polish_flye: false (polish_enabled false): no s12b; s13 waits for s12_collect",
          r.returncode == 0 and s is None and "#$ -hold_jid s12_collect" in s13, r.stderr[-200:])
    r, s, _ = out["all"]
    check("polish_enabled: true: Flye genomes in 2 passes, every other genome in 1",
          r.returncode == 0 and s and "elif [ true = true ]; then passes=1" in s
          and "polishing consensus genomes from Flye in 2 passes, every other consensus genome in 1 pass" in s)
    r, s, _ = out["r3"]
    check("polish_flye_rounds: 3", r.returncode == 0 and s and "then passes=3" in s)
    for name, msg in (("r0", "polish_flye_rounds must be a whole number from 1 to 5, got 0"),
                      ("r6", "polish_flye_rounds must be a whole number from 1 to 5, got 6"),
                      ("rbool", "polish_flye_rounds must be a whole number from 1 to 5, got True"),
                      ("fstr", "polish_flye must be true or false, got 'yes'")):
        r = out[name][0]
        check(f"refused: {name}", r.returncode != 0 and msg in (r.stdout + r.stderr), (r.stdout + r.stderr)[-200:])
    print(f"\n{sum(RESULTS)} of {len(RESULTS)} checks passed")
    if all(RESULTS):
        print("polish generation checks passed")
    sys.exit(0 if all(RESULTS) else 1)


if __name__ == "__main__":
    main()
