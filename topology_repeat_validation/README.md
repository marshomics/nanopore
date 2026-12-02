# Validation of contig topology and repeat masks (snv_tools, minor_variants, sv_genotype, phava_tools)

Two faults, fixed together:

1. `snv_tools.py` and `minor_variants.py` called a contig without a topology field circular when it was
   longer than 1 Mb. Autocycler writes `circular=true topology=circular` for a circular contig and no
   topology field for a linear one, so an unresolved chromosome-scale contig (BW29427_SC_ara_C03 has
   two, of 3.28 and 1.26 Mb) was circular to the SNV and minority-variant code and linear to
   `sv_genotype.py` and `phava_tools.py`. All four now use one rule: an explicit `circular=` value
   decides (true/yes/y/1 or false/no/n/0), otherwise `topology=circular`; anything else is linear.
2. For a circular contig the repeat search (`self_repeats`, the same code in `snv_tools.py`,
   `minor_variants.py` and `sv_genotype.py`) appended the first 2 kb to the end to find repeats across
   the origin, and then counted the alignment of the contig's start to that copy as a repeat: the
   first 2,000 bp of every circular contig were masked (`in_repeat` of s18c_snv, positions s18d_minor
   does not assess, flank masks of s18b_sv). An alignment of a position to its own appended copy is no
   longer a repeat, and intervals that run past the end continue at the start.

## Tests

- `topology_test.py <candidate tree> <HEAD tree> <out.json>`: the four readers on 19 headers
  (Autocycler consensus headers with and without `depth=`, polished headers, the two linear >1 Mb
  BW29427 contigs, NCBI-style and tagged external references, explicit linear tags, case variants).
- `repeat_test.py <candidate tree> <HEAD tree> <out.json> <fasta>...`: repeat masks of the candidate
  (all three modules) and of HEAD on seeded synthetic sequences (circular, no repeats; circular with
  one repeat copy across the origin, each also rotated by 10 kb so that the copy is internal; linear
  with two internal copies of 400 bp to 3 kb) and on the 280 contigs of eight genomes (the four
  consensus genomes and two references of run 20261012, B4_no3 and BW29427_SC_ara_C03).

Results: `results/topology.json`, `results/repeats.json` (second run), `results/repeats_run1.json` (first run; see below).

## Results

| check | result |
|---|---|
| topology | all four readers give the rule's answer for all 19 headers; HEAD's `snv_tools` reader called the two linear >1 Mb headers circular |
| origin artifact | 6 circular sequences without repeats: no candidate mask in the first 2,000 bp; HEAD masked at least 1,900 of them in each |
| repeats across the origin | the 4 repeats of 6 and 8 kb: at least 90 % of both copies masked, on both sides of the origin; all 8 repeats (600 bp to 8 kb): the copy across the origin masked as much as the same copy made internal |
| real genomes | 271 contigs linear: masks identical to HEAD's linear search; 9 circular: differences only within 2,000 bp of an end; 2 contigs changed topology (the BW29427 pair) |
| modules | the three modules give identical masks on all 334 sequences |

The repeat search itself is unchanged: it maps 1 kb windows, 500 bp apart, back to the genome, and
minimap2 reports another placement of a window only when it scores at least 80 % of the window's
self-match. Fraction of the bases of each copy masked, two internal copies, 4 random offsets of the
window grid per length (`size_curve` in `results/repeats.json`):

| repeat | 400 bp | 600 bp | 800 bp | 1 kb | 1.2 kb | 1.5 kb | 2 kb | 3 kb |
|---|---|---|---|---|---|---|---|---|
| mean | 0.00 | 0.00 | 0.25 | 0.88 | 0.85 | 0.85 | 0.89 | 0.98 |
| min | 0.00 | 0.00 | 0.00 | 0.81 | 0.77 | 0.67 | 0.75 | 0.98 |

Where the first run fell short: as first written, the origin test asked for 90 % of both copies of
four repeats of 600 bp to 3 kb, and the real-genome test compared each contig with HEAD's own mask.
The 600, 800 and 1,200 bp repeats were masked below 90 % (as the table shows, this happens away from
the origin too), and BW29427 contig 239, linear now and circular to HEAD, differed from HEAD by 1 bp at
192,398, because HEAD's index held an appended copy of the contig's first 2 kb. The tests were then
changed as described above; the first run's output is `results/repeats_run1.json`.
