# Flye fallback of s11b_consensus_check: validation

The main assembly of an isolate is Autocycler's consensus. In run 20250430_1510 (24 isolates; `<user>` is the
colleague's account), `s11b_consensus_check` (README "Consensus checks and the cluster minimum") found no acceptable
`--min_assemblies` for six isolates: G0075_i4, G0174_i2, V356_i4, G0416_i3 and G0391_i2 (consensus a 188 to 247 kb
element, CheckM2 12 to 14 % complete) and G0393_i1 (1.72 Mb in 385 unitigs, 86.21 % complete). This folder holds
what was tried on copies of those isolates and the tests of the fallback that came of it.

1. What Autocycler can still change (input sets, `autocycler cluster --cutoff`, `--min_assemblies`).
2. Flye on all filtered reads.
3. The fallback in `min_search.py` / `s11b_consensus_check`, its local tests and the stage on copies of the run.

Part 3 tested the first form of the fallback: Flye alone, judged with the candidates' 1 % contamination limit, which
kept G0391_i2 (1.22 %) and G0393_i1. The fallback now also builds every minimum at other cutoffs and judges Flye's
assembly with `min_search_flye_max_contamination` (2 %), and the best acceptable one is installed; with these defaults
all six isolates get a genome. Its tests, on copies of the run as well, are in `cutoff_tier_validation/README.md`.
The Flye part of the engine is unchanged; `checks/test_flye_fallback.py` runs it with no other cutoffs.

Everything ran on copies under `/ebio/abt3_scratch/jmarsh/software/science/recluster/asm_fb`; the run itself was
only read. `results/fingerprints.txt` has the fingerprint of the run (file count, checksum, jmarsh-owned files)
before and after every test.

## 1. What Autocycler can still change

`cluster/ac_sweep.py` (one SGE job per isolate, `cluster/make_jobs.py`) builds, on copies, the consensus of four
input sets with the commands of s07 to s11 (as `min_search.py` builds a candidate: `autocycler cluster`, `trim` and
`resolve` of every passing cluster, `combine`), for every `autocycler cluster --cutoff` of 0.1, 0.15, 0.2
(Autocycler's default), 0.25, 0.3 and 0.4 and every `--min_assemblies` from Autocycler's own (flag left out) down
to 2:

| input set | made from the s06 assemblies (`autocycler/assemblies/<sample>_*.fasta`) |
|---|---|
| `orig` | the run's own `autocycler/<sample>/input_assemblies.gfa` (s07: contigs of at least 1,000 bp, the 25 longest of each assembly) |
| `nocap` | s07's filter without the 25-contig cap; `autocycler compress` and `cluster` with `--max_contigs 1000` (uncapped, six of the seven isolates have more than 25 contigs of at least 1 kb per assembly on average, 29.2 to 47.4, which both commands refuse by default) |
| `nomini` | as `orig`, without the four miniasm assemblies (0.4 to 1.5 Mb each: partial) |
| `nocap_nomini` | both |

The control is G0349_i1, whose Autocycler consensus is complete (2,047,735 bp, one circular contig, CheckM2
99.94/0.15). Builds of at least 0.75 x `genome_length` were assessed with CheckM2, one per distinct consensus
(`cluster/cand_prep.py`, `cluster/cand_ck2.sge`), and judged by the rule of the stage: contamination at most 1 %,
completeness at least 90 % and at least the default's plus 10.

- The rebuilt defaults and minima of the `orig` set at cutoff 0.2 are byte for byte the run's consensus and the
  run's s11b candidates (sha256; 32 of 32: the six isolates' defaults and minima, the control's default;
  `results/sweep_reproducibility.tsv`).
- Autocycler's own consensus (its minimum, cutoff 0.2) does not change without the cap or without miniasm for the
  five small ones (the same 188 to 247 kb element) or the control. G0393_i1's is the same without the cap (1.72 Mb
  in 385 unitigs) but 605,674 bp in 139 contigs without miniasm.
- Lower minima and other cutoffs:

| sample | builds | assessed | acceptable | best |
|---|---|---|---|---|
| G0075_i4 | 108 | 60 | 0 | 93.40/1.54 (`nocap`, cutoff 0.25, minimum 4; 319 contigs) |
| G0174_i2 | 108 | 40 | 12 (two consensus sequences) | 2 circular contigs, fully resolved, at cutoff 0.25, 0.3 or 0.4 with minimum 3, every input set: 2,056,122 bp, 99.97/0.29 (`orig`, `nomini`, `nocap_nomini`), or 2,055,048 bp, 99.96/0.29 (`nocap`) |
| V356_i4 | 108 | 46 | 3 | 34 contigs, 99.76/0.13, minimum 2: 1,812,469 bp at cutoff 0.15 (`nomini`, `nocap_nomini`) or 1,812,580 bp at cutoff 0.1 (`nocap`); none from `orig` |
| G0416_i3 | 108 | 49 | 0 | 92.24/3.09 (`nocap`, cutoff 0.4, minimum 5); 99.94/5.82 (`orig`, cutoff 0.2, minimum 2; 8 contigs) |
| G0391_i2 | 108 | 60 | 2 | 1,971,385 bp in 78 contigs, 93.91/0.40 (`orig`, cutoff 0.15, minimum 3) |
| G0393_i1 | 102 of 132 (`nocap` 33 of 36 and `nocap_nomini` 3 of 30 built; the sweep was stopped) | 67 | 7 | 2,147,577 bp in 75 contigs, 99.96/0.71: cutoff 0.1, minimum 3 (`orig`, `nomini`); also cutoff 0.15 minimum 4 (212 contigs) and 0.25 minimum 5 (394 to 395 contigs); the methanogen alone (as its Flye contigs of that genus, 99.97/0.71) |
| G0349_i1 (control) | 131 | 131 | (complete already) | all 99.94 to 99.99 % complete; 110 builds are its default (99.94/0.15), lower minima at some cutoffs reach 1.28 % contamination |

So Autocycler's options recover G0174_i2 cleanly (2 circular contigs) and G0393_i1 in 75 contigs, both by the
cutoff on the run's own input; V356_i4 only without miniasm or the cap (34 contigs) and G0391_i2 in part (93.9 %
complete in 62 to 78 contigs); G0075_i4 and G0416_i3 not at all. Searching cutoffs in s11b would multiply its
builds and CheckM2 runs by about six (the 34de4bb stage built 58 candidates in 1,176 s); it was not implemented
(see "Alternatives").

## 2. Flye on all filtered reads

`flye --nano-hq fastq_filtered/<sample>.fastq --threads 8` (flye 2.9.5) for the six and two complete controls
(G0349_i1, T002_E_coli), and the same with `--genome-size <genome_length> --asm-coverage 50` (flye 2.9.5 main.py
refuses `--asm-coverage` without `--genome-size`). All 16 runs finished (exit 0, 2 to 15 minutes, at most 5.7 GB);
none stopped with "No disjointigs were assembled", so none needed the second run. The second run gave the same
CheckM2 values for the six isolates and T002_E_coli; for G0349_i1 it gave 99.93/0.77 in 2 contigs that share
12,325 bp, against 99.92/0.33 in 1 contig (`results/flye_runs.tsv`, `results/flye_stats.tsv`,
`results/flye_checkm2.tsv`, `results/flye_shared.tsv`).

| sample | Autocycler's consensus (CheckM2) | same-genus bins (CheckM2) | Flye, all reads | CheckM2 | rule |
|---|---|---|---|---|---|
| G0075_i4 | 211,180 bp (12.70/0.00) | 75.41/0.24, 18.72/0.00 | 2,035,161 bp in 3 contigs, N50 1,248,115 | 99.92/0.14 | accepted |
| G0174_i2 | 191,923 bp (12.09/0.00) | 87.09/0.45 | 2,063,414 bp in 2 contigs, 2,061,277 bp circular | 99.97/0.29 | accepted |
| V356_i4 | 206,552 bp (12.59/0.00) | 86.05/0.19 | 1,812,038 bp in 2 contigs, N50 1,605,983 | 99.79/0.13 | accepted |
| G0416_i3 | 187,576 bp (12.24/0.00) | 26.80/0.05 | 2,025,600 bp in 5 contigs, N50 818,794 | 99.93/0.40 | accepted |
| G0391_i2 | 246,806 bp (14.03/0.00) | 84.72/0.37 | 2,076,437 bp in 14 contigs, N50 429,598 | 99.96/1.22 | contamination 1.22 > 1 |
| G0393_i1 | 1,722,507 bp in 385 unitigs (86.21/0.02) | 10.91/0.00 | 3,647,406 bp in 13 contigs | 100.00/30.58 | contamination 30.58 > 1 |
| G0349_i1 (control) | 2,047,735 bp, 1 circular (99.94/0.15) | | 2,047,117 bp in 1 linear contig | 99.92/0.33 | |
| T002_E_coli (control) | 4,757,693 bp, 2 circular (100.00/0.03) | | 4,757,693 bp in 2 circular contigs | 100.00/0.03 | |

- Organisms (`cluster/flye_assess.py`; every Flye contig mapped with minimap2 `asm20` to the run's consensus
  genomes and bins of known GTDB-Tk genus): the five Methanocatella assemblies are Methanocatella only. G0393_i1's
  holds both organisms of its culture: 2,191,572 bp Methanocatella (contigs at 73 to 106x, plus four small ones of
  2 to 7 kb at 19 to 23x) and 1,455,834 bp UBA5409 (the culture's second organism, its 97.84 % bin; contigs at 23 to 30x).
- Accuracy against Autocycler (minimap2 `asm5 --cs`): T002_E_coli identical; G0349_i1 2 indels over 2,047,117 bp,
  99.97 % of the reference covered, but Flye did not close the circle. On the failing isolates Flye differs from
  the acceptable Autocycler builds of step 1 by 3.54 (G0174_i2), 3.15 (V356_i4) and 10.87 (G0391_i2) per 100 kb
  (`results/flye_vs_autocycler.tsv`, `results/flye_vs_autocycler_candidates.tsv`); with short reads either may
  carry the errors.
- G0391_i2's 1.22 % contamination: no two contigs share 5 kb or more (`results/flye_shared.tsv`), and without its
  one low-depth contig (contig_11, 20,725 bp at 33x) it stays 99.96/1.22. The 11 consensus genomes of this species
  in the run that are at least 99 % complete have 0.10 to 0.77 %.

## 3. The fallback

`min_search.py` and `s11b_consensus_check` (README "Consensus checks and the cluster minimum", "The Flye fallback"):
where no minimum is acceptable (or there is none to try), Flye on all filtered reads in `conda_env_flye_meta`, once
more with `--genome-size <genome_length> --asm-coverage 50` after "No disjointigs were assembled", CheckM2, and the
rule of the candidates unchanged; `min_search_flye_fallback: false` turns it off. Samples kept by an earlier
version get the fallback without a new search.

Local tests (no cluster): `checks/test_flye_fallback.py` (35 checks, stand-ins for Flye, Autocycler and CheckM2)
and `../min_search_validation/checks/test_min_search.py` (29 checks, unchanged) pass; the generator writes all
scripts with the fallback on and off and `bash -n` passes for each (88 scripts); with the fallback off the s11b
script runs the same commands as before.

Stage tests on copies of the 24 isolates (`cluster/setup_stage.py`, `cluster/stage_fb.sge`,
`cluster/stage_fbkept.sge`, `cluster/verify_stage.py`; the generated stage scripts were run with bash inside an
8-slot SGE job; evidence in `results/stage_fresh/` and `results/stage_kept/`):

- **fresh** (no `min_search/`; the Autocycler folders and filtered reads of all 24 isolates copied): s11b took 4,046
  s: CheckM2 for the 24 consensus genomes, 6 samples searched (5 by size, G0393_i1 by completeness), 25 candidates
  built in 375 s, CheckM2 for 20, none acceptable; Flye for the six (230 to 896 s each, 3,234 s in all; no retry
  needed), CheckM2 for the six, and four Flye assemblies installed: G0075_i4, G0174_i2, V356_i4 and G0416_i3
  (99.79 to 99.97 % complete, 0.13 to 0.40 % contamination, 2 to 5 contigs). G0391_i2 (99.96/1.22) and G0393_i1
  (100.00/30.58) kept Autocycler's consensus. The other 20 autocycler folders stayed byte for byte
  (`verify_after_s12.tsv`), Autocycler's consensus files of the four are in `min_search/<sample>/default/`, their
  clustering stayed in place. Run again (38 s): no CheckM2, no search, no Flye, nothing changed. s12 collected the
  24 consensus genomes as installed; its size `WARN` came only for G0391_i2.
- **kept** (the state 34de4bb left: `min_search/<sample>/` decisions, `checkm2_values.tsv` and the collected
  `consensus/<sample>.fasta` of the run copied): s11b (2,946 s) did not search again (`SKIP ... searched before`)
  and ran Flye for the six kept samples; the four acceptable assemblies were not installed (`WARN ... would replace
  ... was already collected`) and no autocycler folder changed. After the README's move-aside block for the four
  samples those `WARN`s name, the next s11b (30 s) installed them without assembling again (`SKIP ... Flye
  assembly made in an earlier run`), s12 collected them, and a third s11b (28 s) changed nothing.

Flye gave the same assemblies in both stage tests except for small differences (V356_i4 1,812,038 and 1,811,713
bp; G0391_i2 2,085,166 and 2,085,169 bp); CheckM2 values were the same. The run's fingerprint was the same before
and after every test, with no jmarsh-owned file (`results/fingerprints.txt`).

## Alternatives (not implemented)

- **The rule for Flye.** It is the rule of the candidates. G0391_i2's Flye assembly is 99.96 % complete with 1.22
  % contamination (both Flye runs, both stage tests). A contamination limit of 1.5 % for Flye assemblies alone
  (`min_search_max_contamination` also judges the Autocycler candidates) would let it replace a 14 % consensus;
  its bin is 84.72/0.37. The 11 consensus genomes of the species in this run that are at least
  99 % complete have 0.10 to 0.77 %, and the cause of the 1.22 % was not found (no shared sequence between
  contigs; not the one low-depth contig), so the limit was kept. No case for accepting a large gain below 90 %
  came up: every Flye assembly of the six was at least 99.79 % complete.
- **Contigs by depth.** Restricted to contigs of at least half the depth of its longest contig, G0393_i1's Flye
  assembly drops the second organism (23 to 30x against 73 to 106x) and is 2,176,095 bp, 99.96/0.71: acceptable.
  The same filter changes no other Flye assembly here except G0391_i2's (one contig dropped, still 1.22 %). It
  would also drop a genuine low-copy plasmid, and it was tried on one mixed culture only.
- **`--cutoff` in the search of minima.** Tried only where no minimum at Autocycler's cutoff is acceptable (so that
  no decision of the present search changes), cutoffs 0.1 to 0.4 would recover G0174_i2 (2 circular contigs;
  Flye also recovers it), G0393_i1 (75 contigs, 99.96/0.71; Flye cannot, its assembly holds both organisms) and
  G0391_i2 at 93.9 % in 62 to 78 contigs. Before the Flye fallback, it would give each of the six a genome at
  least 93.9 % complete, at about six times the builds and CheckM2 runs of the search for such samples. It needs
  a second round of builds and CheckM2 in the stage and its own validation, so it was left out of this change.
  For G0393_i1 by hand now: `autocycler cluster -a <copy> --cutoff 0.1 --min_assemblies 3`, then trim, resolve
  and combine as in "Consensus smaller than the genome" of the main README.

## Files

- `cluster/`: the scripts as run (`make_jobs.py` writes the per-sample job scripts of steps 1 and 2).
- `checks/test_flye_fallback.py`: the local tests.
- `results/assessed.tsv`: every candidate and assembly assessed (sample, method, parameters, size, contigs,
  circular, N50, CheckM2 completeness and contamination, the rule's verdict).
- `results/input_assemblies.tsv`: contigs, size, longest and N50 of every s06 assembly and s07 output of the seven
  isolates.
- `results/sweep_reproducibility.tsv`: the rebuilt defaults and minima against the run's (sha256).
- `results/flye_*.tsv`: Flye runs, statistics, CheckM2, taxa of the contigs, shared sequence, comparisons with
  Autocycler, the depth filter.
- `results/stage_fresh/`, `results/stage_kept/`: events, before/after tables, `summary.tsv`, per-sample Flye files.
- `results/fingerprints.txt`: the run's fingerprint before and after the tests.
