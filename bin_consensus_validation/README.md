# A bin as the consensus (s17b_bin_consensus)

Tests of the stage that gives a sample without a consensus its one bin of the samplesheet's species (of its genus
when none is named) with CheckM2 >= 90 % completeness and <= 2 % contamination: polished in two dorado passes,
installed as `consensus/<sample>.fasta`, mapped as s13 maps, assessed by CheckM2, classified with the bin's GTDB-Tk
row, and then treated as a consensus by every later stage; with its provenance in `reports/metrics.tsv` and the
report. The main README ("A bin as the consensus (s17b_bin_consensus)", "A run made before this version") summarises
the results.

## Files

| file | what it does |
|---|---|
| `checks/test_bin_consensus.py` | part 1: `bin_consensus.py` on fixtures (the selection rule in every case and every record it keeps); part 2: generation (the s17b script and its holds, s18's holds, the order in `submit_all.sh`, `bin_consensus: false`); part 3: the generated s17b script run with stub tools on mock runs, on Linux: a sample with a consensus, one without a qualifying bin, one with two, one whose bin qualifies while dorado is missing, run twice, and a run in which every sample has a consensus (46 checks) |
| `cluster/tests_release.sge` | the release's regression run: these tests, the suites of earlier releases, and generation with copies of a colleague's config and with the test config compared with f9fc63b's |
| `cluster/gen_diff.py` | that comparison: both trees write into the same folder in turn, with `bin_consensus` at its default and with false; only the declared files may differ, and each must carry this release's change; every script passes `bash -n` |
| `cluster/earlier_run_copy.sge`, `cluster/earlier_run_submit.sh` | README "A run made before this version" on a copy of run 20250829_1136, which the version before 0497565 made: the copy, the first block, the regeneration; then the second block on a submit host |
| `cluster/snapshot.sge` | test instrumentation, not part of the README's steps: a listing of the copy (sha256 of every file up to 50 MB) and copies of the CheckM2 report and the GTDB-Tk summaries, taken right before s17b and right after it (`qalter` adds the snapshot job to the hold list of s17b and of s18) |
| `cluster/e2e_compare.py`, `cluster/e2e_compare.sge` | the claims checked on the copy after the second block, each with the bound set in the script before the comparison, and `check_report.py` on the copy's report |
| `cluster/bin_reads_check.py` | the reads s17b took as the bin's, by their primary alignment in s15's `depth.bam` (the same reads on the whole meta-assembly) |
| `results/` | what these produced (below) |

The cluster scripts use the paths of the test folders on the cluster (`BC=...` at their top); `<user>` stands for
the colleague's account in the paths of the colleague's run, which the tests only read.

```
python3 bin_consensus_validation/checks/test_bin_consensus.py --tree .
qsub bin_consensus_validation/cluster/tests_release.sge
qsub bin_consensus_validation/cluster/earlier_run_copy.sge
bash bin_consensus_validation/cluster/earlier_run_submit.sh          # on a submit host; then, in $BC/e2e:
J1=$(qsub -terse -N bce2e_snap1 -o $BC/logs/snap_before_s17b.log -v LABEL=before_s17b -hold_jid s16_classify,s17_checkm2 $BC/tree/bin_consensus_validation/cluster/snapshot.sge)
J2=$(qsub -terse -N bce2e_snap2 -o $BC/logs/snap_after_s17b.log -v LABEL=after_s17b -hold_jid s17b_bin_consensus $BC/tree/bin_consensus_validation/cluster/snapshot.sge)
qalter -hold_jid s16_classify,s17_checkm2,$J1 <s17b job>; qalter -hold_jid s16_classify,s17b_bin_consensus,$J2 <s18 job>
# after the first s21_mijamp (see "MIJAMP in the copy"), in $X/submit_scripts:
sed "s#$X/bams#<run>/bams#g" s21_mijamp.sh > s21_mijamp_bams.sh; qsub s21_mijamp_bams.sh; qsub -hold_jid s21_mijamp s20_report.sh
qsub -o $BC/logs/e2e_compare.log bin_consensus_validation/cluster/e2e_compare.sge    # after the last s20_report
qsub -b y -cwd -j y -o $BC/logs/bin_reads_check.log python3 bin_consensus_validation/cluster/bin_reads_check.py --run $X --sample G0385_i1 --bin G0385_i1_bin.1 --samtools <samtools>
```

## Tests (`results/test_bin_consensus.log`, 46 checks, all pass)

Part 1 runs the selection on fixture runs: the one bin of the samplesheet's species with at least 90 % completeness
and at most 2 % contamination is promoted (as G0385_i1's), and exactly 90 % and exactly 2 % qualify; 89.99 % and
2.01 % do not, and the reason says so; another species of the genus does not qualify when the samplesheet names a
species, a bin of the genus does when it names none, another genus does not; GTDB suffixes such as `_A` are
ignored; two qualifying bins give "ambiguous" with both named and none promoted; no bins, a bin without a GTDB-Tk or
a CheckM2 row, an unclassified bin and a samplesheet without a genus give "none"; a sample with a consensus is left
alone. It also checks the draft headers, the read selection, the CheckM2 and GTDB-Tk rows (added once, other rows
byte-identical, a row GTDB-Tk wrote itself kept), the records and the polishing row. Part 2 checks the generated
scripts. Part 3 runs the generated s17b script with stubs: the sample with a consensus is left alone, the one
whose bin is 80 % complete gets none (`SKIP` with the reason), the one with two qualifying bins none (`WARN` naming
both), and the one whose bin qualifies is not installed while dorado is missing (`WARN`); every decision is recorded,
no file of the samples changes, a second run changes nothing, and in a run where every sample has a consensus the
stage changes nothing and creates files only in `bin_consensus/` and the logs.

## Regression (`results/tests_release.log`)

On the final tree (`generate_pipeline.py` 21c2a909348d8763), with f9fc63b as the earlier tree: these tests (46 of
46), the no-consensus stub tests with their control 6ca41c3 (21 of 21), cutoff tier (34 checks), Flye fallback (35),
min_search (29), report unit (45 of 45), polish passes (13 of 13), polish generation (17 of 17), the s07 fixtures
against 34de4bb (31 PASS, 0 FAIL) and the GTDB-Tk resume cases (6) pass. Generation with copies of the colleague's
config and with the test config (`results/gen_jkgen_pipeline_config.log`, `results/gen_recluster_cfg_runC.log`):
the tree under test writes 243 files, f9fc63b 241; the 2 new ones are `s17b_bin_consensus.sh` and
`_bin_consensus.py`, and the 7 that differ are `submit_all.sh`, `s12b_polish.sh`, `s18_annotate.sh`,
`s19_aggregate.sh`, `_report.py`, `_report_smallvar.py` and `_resolve_annotation_plan.py`; with `bin_consensus:
false` the same 241 files are written and only the 6 besides `submit_all.sh` differ. Every script passes `bash -n`.
The logs of SGE jobs begin with two lines from the test account's login profile (a missing `brew`), not from the
tests.

## Real data: a copy of run 20250829_1136

### The copy and the README's steps (`results/earlier_run_copy.log`, `results/earlier_run_submit.log`, `results/stage_times.txt`)

The copy (16 December, 12:18 to 12:21 UTC) has the run's 6,966 folders, 21,855 of its 22,036 files and its 268 links.
The other 181 files are larger than 50 MB and lie in folders that s14 to s21 only read (`autocycler`, `bams`,
`basecalled`, `fastq`, `fastq_filtered`, `fastq_raw`); they are links to the run's files. Larger files in the other
folders were copied, as the run's files are group-writable. The config is the run's with two values for the test
account: `conda_env_prokka` (the path of an env of that name) and `gtdbtk_data_path` (GTDB r232, the reference data
of the test account's GTDB-Tk 2.7.2). The README's first block selected G0385_i1 for both of its lists and moved
`bins/G0385_i1`, `checkm2`, `meta_flye/G0385_i1` and `sv` aside. The regeneration was repeated with the final
generator (`generate_pipeline.py` 21c2a909348d8763), after the copy job had used the version before a change of the
README section name in comments and log messages. The second block submitted s14 to s21 and s20 again.

| stage | time | what it did for G0385_i1 |
|---|---|---|
| s14_meta_assemble | 6 min | Flye `--meta` on its 231,723 filtered reads: 49 contigs |
| s15_bin | 17 s | 2 bins |
| s16_classify, s17_checkm2 | 32 min, 3 min | GTDB-Tk and CheckM2 for 39 genomes; s16's `WARN` that G0385_i1 has no consensus is expected here, before s17b |
| s17b_bin_consensus | 8.6 min | installed `G0385_i1_bin.1` (below) |
| s18_annotate | 9 min | Prokka for G0385_i1 (25 s), Bakta for the *E. coli* bin; `SKIP` for `G0385_i1_bin.1` |
| s18b_sv | 32 min | all samples genotyped again; 7 events for G0385_i1 |
| s18c_snv | 6 min | `self__G0385_i1`: 31 calls (31 SNPs, 19 change a protein); the 25 earlier comparisons skipped |
| s18d_minor | 1.7 min | 687 called and 19 linked minority sites in 5 groups, 1,985,439 bp at median depth 115 |
| s18e_phava | 3 min | 2,456 candidate invertons, 0 called, at 157.3x |
| s19_aggregate, s20_report | 4 min, 5 s | |
| s21_mijamp | 27 min | 14 samples (see "MIJAMP in the copy") |

**Bins.** s14 and s15 gave other bins than on the earlier copy (`no_consensus_validation/`): 2 instead of 4. The
*M. intestini* genome is `G0385_i1_bin.1` (contig_25, contig_26, contig_28; 2,063,602 bp), where the earlier copy
had `G0385_i1_bin.2` with the same contigs: two identical, one 1 base different and in the other orientation. The
38 *E. coli* contigs are in one bin. Flye numbers its contigs differently from run to run, and s15 runs MetaBAT2
without `--seed`, so its seed is random. s17b chooses by classification and quality, not by number. (After this
release s15 gives MetaBAT2 a fixed seed; `bin_followup_validation/` has what it changes for these two copies.)

**Test instrumentation.** Two snapshot jobs (`cluster/snapshot.sge`, `results/snapshot_before_s17b.log`,
`results/snapshot_after_s17b.log`) recorded the copy right before s17b (13:03:28 to 13:04:08) and right after it
(13:13:27 to 13:13:45). They were added with `qalter` to the holds of s17b and s18, which they delayed by about a
minute each.

**MIJAMP in the copy.** The copy's demux BAMs are links, and s21 looks for them with `find -type f`, which does not
follow links. The README's s21 therefore found no BAM for the 14 samples it had to process (a `WARN` each,
`results/G0385_i1_log_lines.txt`) and ended at once. As in the earlier release's tests, a copy of the s21 script
with only its 22 BAM-search paths pointed at the run's own `bams/` (read only) was submitted, then s20 again. A run
with its own BAM files does not need this. (After this release s21 follows linked BAM files itself:
`bin_followup_validation/`.)

### s17b (`results/s17b_log_lines.txt`)

s17b ran from 13:04:27 to 13:13:06 UTC. It found G0385_i1 without a consensus and `G0385_i1_bin.1` the only bin of
*Methanocatella intestini* with at least 90 % completeness and at most 2 % contamination (99.78 % and 0.21 %). It
polished the bin in 2 passes (191 and 117 changes; 308 in all: 275 SNPs, 17 MNPs, 7 deletions, 5 insertions, 4
complex; 2,063,602 to 2,063,597 bp) from 159,616 reads at 100.08x, in 445 s. It installed the genome as
`consensus/G0385_i1.fasta`, mapped the reads as s13 does (211,901 of 254,758 records mapped), carried the bin's
GTDB-Tk row over (*s__Methanocatella intestini*, ANI only), and added the CheckM2 row of the installed genome
(99.78 % complete, 0.21 % contamination). It recorded "installed" for G0385_i1 and "has_consensus" for the 21
others.

### Claims (`results/e2e_compare.txt`, `results/e2e_compare.tsv`; 45 of 46 hold)

The bounds were set in `cluster/e2e_compare.py` before the comparison. Two checks of the script were corrected after
its first runs and before the final one. The comparison of the mapping commands compared thread counts, which the
gate does not ask for (s13 runs with 20, s17b with 16; the 7 command lines are otherwise identical). The bins-table
test looked for the bin's full name, while the table names bins by their short form in the sample's row; it now
requires the mark on that entry in that row of the bins section.

- **Installed (B5, 6 of 7):** exactly the *M. intestini* bin of G0385_i1 is installed, nothing else; 2 passes,
  method `bin`, length change 0.0002 %, depth 100.08x of 100x. **Not met:** the reads s17b took as the bin's
  (188,861) were to lie within 1 % of an independent count, the reads whose primary alignment in s15's `depth.bam`
  (all reads mapped to the whole meta-assembly) is on the bin's contigs (186,871); they are 1.06 % more.
  `cluster/bin_reads_check.py` (`results/bin_reads_check.log`) shows that all 186,871 are among them, and that the
  1,990 others are 1,958 reads whose best placement is one of three short unbinned contigs of the same genome, and
  32 reads that s15 placed on *E. coli* contigs. contig_24 (13,097 bp, circular, depth 431 against 92 to 112 for
  the bin's contigs in MetaBAT2's `depth.txt`) shares a 1,605 bp segment, 100 % identical, with 8 places in the bin. contig_29 (9,259 bp) and contig_30
  (14,833 bp, a repeat by Flye) bridge the ends of the bin's linear contigs. The 32 reads align to the bin only in
  part (median 232 bp, at most 39 % of a read). The selection was kept as designed (decision of 16 December).
- **The installed genome (B6, 11 of 11):** `consensus/G0385_i1.fasta` is the polished genome (sha256 = installed
  and polished sha256 of `polish/G0385_i1/info.json`). `mapping/G0385_i1` has all of s13's files, the BAM's
  references are the genome's contigs, and s17b's mapping commands are s13's. The CheckM2 report and the GTDB-Tk
  summaries each gained exactly one row, the sample's, and every other row is unchanged.
- **Later stages (B7, 8 of 8):** Prokka annotated G0385_i1 as Archaea with proteins made from the samplesheet's
  `Mintestini.faa` (1,794 proteins; the copy's name carries the hash of that file's path, size and time), and did
  not annotate the bin (`SKIP`; listed in `bakta/bins_installed_as_consensus.tsv`). s18b, s18c, s18d, s18e and s21
  have results for G0385_i1, none of s18 to s21 logged a `WARN` or `FAIL` about its consensus or mapping, and
  MIJAMP has `data.bed` for all 22 samples.
- **The other 21 samples (B8, 12 of 12):** their consensus FASTA, s13 flagstat, annotation (every file of the 37
  genomes), minority-variant and PhaVa results, the MIJAMP folders of the 8 samples the run had finished, the 98 SV
  events and the SV sample summary equal the run's. Their GTDB-Tk classifications (37 genomes) equal the earlier
  copy's, and their CheckM2 values differ nowhere (LL_i39, which varies between runs on identical input, gave the
  same values). The 25 SNV comparisons done before were skipped and kept unchanged, and `self__G0385_i1` is new.
  For the 13 samples MIJAMP processed here and in the earlier copy, the genome and the `mapped.bam` records are
  the same; `data.bed` differs by at most 55 lines on each side (of at least 2,860,325; the bound was 0.01 %).
- **No-op (B10, 2 of 2):** between the snapshots s17b changed or created 63 entries, all of G0385_i1, its records
  (`bin_consensus/`), the three shared tables and the logs. The other samples' rows of `polish/summary.tsv` equal
  the run's, and G0385_i1's reads `bin`, 2 passes, `polished`.
- **Provenance (B9, 6 of 6):** `reports/metrics.tsv` gives G0385_i1 `assembly_method` `bin` and `source_bin`
  `G0385_i1_bin.1` (no other row has a source bin); `report_assembly.tsv` the same. The report shows "bin (s17b)"
  in the assembly table, marks `bin.1` in G0385_i1's row of the bins table as installed as the consensus, and marks
  the classification as the bin's before polishing.

### The report (`results/check_report.txt`)

`report_validation/check_report.py` passes all 378 checks on the last report, including the provenance checks of
this release. A local `import json` in its `main()`, from before this release, made the new assembly check fail on
the first real report; it was removed. Run on the first report (14:02) while s21 was running, the warnings check
counted 13 more events than the report, all from s21 events written after the report; cut at the report's time,
the log gives the report's 95.
