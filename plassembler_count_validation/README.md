# Validation of the Plassembler cluster count in the report (s19_aggregate)

The report splits a consensus into chromosome and plasmids only for a sample with a QC-passing
cluster built from Plassembler contigs. `s19_aggregate` counted those clusters from
`stdout/s09_cluster.log`: a sample whose clustering output was no longer in that log got no count
(the log of run no_sample_id holds only skip lines of later resubmissions), and a sample clustered
twice was counted twice. It now counts them from the cluster GFAs: every path of
`autocycler/<sample>/clustering/qc_pass/cluster_*/1_untrimmed.gfa` names its source assembly in an
`FN:Z:` tag. A sample whose clustering folder is gone falls back to its last section of the log.

## Tests

- `count_test.py <candidate s19_aggregate.sh> <HEAD s19_aggregate.sh> <workdir> <out.json> <run>...`:
  the parsers of both generators (taken from the scripts they generate) on five finished runs, and
  the candidate again with the log removed, with the clustering folders removed, and with every log
  section duplicated.
- `s19_run.sh`: generates a pipeline with the candidate, links the sample folders and consensus files
  of a finished run, and runs the generated `s19_aggregate.sh`.

Results: `results/plasmid_counts.json`, `results/s19_metrics.tsv`.

## Results

| check | result |
|---|---|
| counts | 11 samples of 4 runs whose log holds one clustering section each (5 with a Plassembler cluster): candidate = HEAD for all; candidate = an independent count of the GFA paths for all 19 clustered samples |
| without the log | all 19 clustered samples keep their count; the 8 samples of run no_sample_id, whose log lost the clustering output, are counted (M_millerae_c1: 1) where HEAD had none |
| without clustering folders | the 11 samples get their last log section's count |
| log duplicated | the candidate keeps each count; HEAD doubled the 5 non-zero ones |
| report | the generated s19 stage ran (exit 0) on B4_no3 and BW29427_SC_ara_C03 and reported 0 and 1 Plassembler clusters |
