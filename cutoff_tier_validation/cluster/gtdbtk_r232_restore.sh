#!/bin/bash
# After a submission of s16_classify that was deleted at its start (to change the wording of its WARN) had already
# moved the killed run's output aside: its new, unfinished output set aside, the killed run's output moved back,
# s18_annotate run on it, and the next s16_classify (8 slots of 100G, held meanwhile) released.
set -u
REL=/ebio/abt3_scratch/jmarsh/software/science/recluster/release
C=$REL/runC
mkdir -p $REL/aborted_gtdbtk_1104 && mv $C/gtdbtk/output $REL/aborted_gtdbtk_1104/output && mv $C/gtdbtk/output_incomplete_20261205120442 $C/gtdbtk/output
ls $C/gtdbtk/ $C/gtdbtk/output | tr '\n' ' '; echo
find $C/bakta -type f -printf '%P\t%s\t%T@\n' | LC_ALL=C sort > $REL/evidence_r232/bakta_before_s18.tsv
before=$(wc -l < $C/pipeline.log)
bash $C/submit_scripts/s18_annotate.sh > $REL/evidence_r232/s18_partial.out 2>&1; echo "s18 on the unfinished output: rc=$?"
tail -n +$((before + 1)) $C/pipeline.log | cut -c1-330
find $C/bakta -type f -printf '%P\t%s\t%T@\n' | LC_ALL=C sort | cmp -s - $REL/evidence_r232/bakta_before_s18.tsv && echo "bakta/ unchanged by s18 (path, size, mtime)"
qrls 6617728
