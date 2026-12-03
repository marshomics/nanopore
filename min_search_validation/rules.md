# Rule Q (quality-based choice of --min_assemblies), fixed 2026-12-03 ~17:45 UTC before the keep3 CheckM2 results

Inputs per isolate: the default consensus (Autocycler's automatic minimum) and every candidate minimum m = 2 .. auto-1
(cluster, trim, resolve, combine on a copy), each with CheckM2 1.1.0 completeness C and contamination X.

Trigger (two versions, both evaluated):
- T1: default consensus < 0.5 x genome_length (the size check the pipeline already has).
- T2: default consensus CheckM2 completeness < 90 % (does not use genome_length).

Accept candidate m when all hold:
1. X <= 1.0 %
2. C >= 90 %
3. C >= C(default) + 10

Choose among accepted: highest C - 5 X; within 0.5 of the best, fewest contigs; then the higher m.
No accepted candidate: keep the default (and WARN).

Comparison: the size rule A (0.8-1.25 x genome_length, no pair of contigs sharing >= 5 kb). Rule A was written after
the sweep array was submitted and before its results were read, but after earlier sweeps of G0032_i2, G0065_i2,
G0361_i1, LL_i39, G0174_i2 and V356_i4.
Post hoc variants (chosen after seeing keep/keep2 results; reported as such): A with a 20 kb shared cutoff.

Known when rule Q was written (added afterwards, for the record): CheckM2 values of 13 of the 64 keep3 candidates,
namely the 8 of keep/keep2 (G0317_i1 m3, Helper_aerob m4 and m5, G0354_i4 m4, G0393_i1 m4, G0416_i3 m3, G0391_i2 m3,
G0075_i4 m3) and, from earlier tests, G0032_i2 m3, G0065_i2 m3, G0361_i1 m5, LL_i39 m3 and LL_i39 m2. Rule Q is
therefore not a blind test for those candidates. Changed after all keep3 results were seen: the tie tolerance
(0.5 -> 1.0, contiguity first; rule Q_tol1), because of G0065_i2.
