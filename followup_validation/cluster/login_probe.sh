#!/bin/bash
# usage: login_probe.sh <tree>: the model probe of <tree> on the login node (internet) with dorado 2.2.0 and an
# empty writable models folder: the probe must not download into it
AF2=/ebio/abt3_scratch/jmarsh/software/science/followup_fix; PY=/tmp/global2/jmarsh/code/conda_envs/snv/bin/python
PT=$AF2/trees/$1/polish_tools.py; BM=dna_r10.4.1_e8.2_400bps_sup@v5.2.0
D22=/ebio/abt3_scratch/<user>/software/dorado-2.2.0-linux-x64/bin/dorado
M=$AF2/login_empty_$1; rm -rf $M; mkdir -p $M
getent hosts cdn.oxfordnanoportal.com > /dev/null && dns=resolves || dns=none
a=$(date +%s.%N); $PY $PT model --dorado $D22 --basecall-model $BM --models-dir $M > $M.out 2>&1; rc=$?; b=$(date +%s.%N)
printf 'LOGIN host=%s rc=%s secs=%.2f entries_after=%s dns=%s :: %s\n' "$(hostname -s)" $rc $(echo "$b - $a" | bc) \
    "$(ls -A $M | wc -l)" $dns "$(tail -n 1 $M.out)"
