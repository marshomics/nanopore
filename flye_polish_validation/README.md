# Polishing Flye assemblies in two passes (s12b_polish)

Tests of `s12b_polish` with the defaults `polish_flye: true` and `polish_flye_rounds: 2`: it polishes the consensus
genomes that s11b took from Flye in two `dorado polish --bacteria` passes and leaves Autocycler consensus genomes as
they are (`polish_enabled: false`). The main README ("Consensus polishing") summarises the results.

## Files

| file | what it does |
|---|---|
| `checks/test_polish_passes.py` | `polish_tools.py` on synthetic genomes: `finalize` for each pass on the previous pass's genome, `combine`, `describe`, `install`; `combine` refuses passes that do not chain, a pass genome changed after `finalize`, a change table that differs from its `info.json`, and a length change over all passes beyond `polish_max_length_change` (13 checks) |
| `checks/test_polish_generation.py` | generation with the shipped `pipeline_config.yaml` and variants of it: `s12b_polish.sh` written by default, Flye genomes in 2 passes, Autocycler genomes skipped, s13 waits for s12b, `check_polish_model.sh` written; `polish_flye: false` (no s12b, s13 waits for s12_collect); `polish_enabled: true`; `polish_flye_rounds: 3`; 0, 6, `true` and a string refused (17 checks) |
| `cluster/functional.sh` | on a copy of run 20250430_1510: records every consensus (assembly method, sha256), generates the copy's scripts with the tree under test and the test configuration, runs `check_polish_model.sh` and submits `s12b_polish.sh` |
| `cluster/evidence.sh` | after s12b: its `pipeline.log` lines, `polish/summary.tsv`, the passes and files of each polished sample, and every consensus against the record |
| `cluster/accuracy.sge` | one array task per Flye genome: hold-out reads, Clair3 PASS calls of those reads on the draft and on the genomes of pass 1 and pass 2, and a third pass outside the pipeline |
| `cluster/report_check.sh` | generates the copy's scripts again with the tree under test (s12b_polish.sh must not change), runs s19_aggregate and s20_report, then `report_validation/check_report.py` |
| `cluster/tests_release.sge` | the release's regression run: the earlier suites, the two files above, and generation with copies of a colleague's configuration and with the test configuration |
| `results/` | what these produced (below) |

The cluster scripts use the paths of the test folders on the cluster (`REL=...` at their top) and `T` for the tree
under test.

```
bash flye_polish_validation/cluster/functional.sh                    # then wait for s12b_polish
bash flye_polish_validation/cluster/evidence.sh > $REL/evidence_polish/functional.txt
qsub flye_polish_validation/cluster/accuracy.sge
bash flye_polish_validation/cluster/report_check.sh submit           # then wait for s20_report
bash flye_polish_validation/cluster/report_check.sh check
qsub flye_polish_validation/cluster/tests_release.sge
python3 flye_polish_validation/checks/test_polish_passes.py
python3 flye_polish_validation/checks/test_polish_generation.py
```

## The copy

A copy of run 20250430_1510 with the consensus genomes of the s07-to-s12 rerun of 5 December, nothing mapped or
annotated. s11b had taken four of them from Flye (CheckM2 completeness/contamination of the drafts):

| sample | GTDB-Tk species (the colleague's run) | draft | CheckM2 |
|---|---|---|---|
| G0075_i4 | Methanocatella intestini | 2,035,161 bp in 3 contigs | 99.92/0.14 |
| G0391_i2 | Methanocatella intestini | 2,076,418 bp in 14 contigs | 99.96/1.22 |
| G0416_i3 | Methanocatella intestini | 2,025,600 bp in 5 contigs | 99.93/0.40 |
| V356_i4 | Methanocatella smithii | 1,812,038 bp in 2 contigs | 99.79/0.13 |

## Results

**s12b on the copy** (`results/functional.txt`, `results/consensus_before.tsv`). With the defaults and dorado 2.2.0
(model `dna_r10.4.1_e8.2_400bps_polish_bacterial_methylation@v2.0`, CPU, 16 threads, 100×), s12b polished the four
Flye genomes in two passes each, 276–288 s per genome, installed the final genomes and kept the drafts; it skipped the
other 20 samples (Autocycler consensus, `polish_enabled` false) and left their consensus files unchanged. Each sample
has `round1/` and `round2/`; `polish/summary.tsv` has 4 rows `polished` (2 passes) and 20 `skipped`.

| sample | changes, pass 1 + pass 2 | by kind (both passes) | dorado filter | length after polishing |
|---|---|---|---|---|
| G0075_i4 | 1 + 0 | INS 1 | PASS 1 | 2,035,162 |
| G0391_i2 | 141 + 30 | COMPLEX 1, DEL 16, INS 9, MNP 20, SNP 125 | LowVQ 3, PASS 168 | 2,076,400 |
| G0416_i3 | 96 + 44 | COMPLEX 9, DEL 19, INS 13, MNP 15, SNP 84 | LowVQ 14, PASS 126 | 2,025,587 |
| V356_i4 | 52 + 11 | COMPLEX 9, DEL 13, INS 13, MNP 4, SNP 24 | LowVQ 6, PASS 57 | 1,812,023 |

**Hold-out reads** (`results/holdout_calls.tsv`, `results/accuracy/<sample>.log`). Each task draws, with the seed and
draft of s12b, the same 100× polishing subsample (checked: the same reads and bases as s12b's) and a disjoint hold-out
set from the other end of the hash range, of min(100, total depth − 101)×. The hold-out reads are mapped to the draft
and to the genomes of pass 1 and pass 2 (`minimap2 -ax lr:hq`), and Clair3 (model `r1041_e82_400bps_sup_v520`,
`--haploid_precise --include_all_ctgs --no_phasing_for_fa`) counts PASS calls: sites where the reads not used for
polishing disagree with the genome (H in the main README). A third dorado pass on the genome of pass 2 with the
polishing reads counts what further passes would still change.

| sample | filtered reads | hold-out | H draft (SNP/indel) | H pass 1 | H pass 2 | a third pass would change |
|---|---|---|---|---|---|---|
| G0075_i4 | 116× | 15× | 0 | 0 | 0 | 0 |
| G0391_i2 | 105× | 4× | 111 (99/12) | 53 (47/6) | 50 (44/6) | 11 |
| G0416_i3 | 321× | 100× | 38 (33/5) | 9 (6/3) | 0 | 3 |
| V356_i4 | 254× | 100× | 44 (28/16) | 5 (1/4) | 6 (5/1) | 13 |
| sum | | | 193 | 67 | 56 | 27 |

The two genomes with 100× of hold-out reads went from 82 to 14 to 6. The test ran twice (array jobs 6633005 and
6633014) with the same table; in the first, the four tasks wrote to one log file and overwrote each other's lines,
so each task now writes its own (`results/accuracy/`).

**Report** (`results/check_report_copy.tsv`). After s12b, `report_check.sh` generated the copy's scripts again with the tree under test (its `s12b_polish.sh` is
byte-identical to the one that ran: `results/report_check.txt`) and ran s19_aggregate and s20_report;
`check_report.py` passed 248 of 248 checks, 40 of them on the polishing table and its change file, and the
contig counts of the four polished genomes. A first report, written before a fix in this release, showed their
circular contigs as "?": their FASTA headers carry no topology, and the report took s11b's count only for a
genome of s11b's length; it now also takes it for the genome s12b_polish installed from that draft (polishing
keeps the contigs; `report_validation/test_report_unit.py`, section 13).

**Regressions** (`results/tests_release.log`). The last run of `tests_release.sge` on the tree: cutoff tier 34 checks, Flye fallback 35,
min_search 29, report unit tests 45 of 45, `test_polish_passes.py` 13 of 13, `test_polish_generation.py` 17 of 17, s07
fixtures 31 of 31; generation with copies of a colleague's configuration and with the test configuration, 223 scripts
each (`s12b_polish.sh` added, s13 waits for it), all pass `bash -n`; GTDB-Tk resume, 6 cases.
