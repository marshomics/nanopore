#!/bin/bash
# the README "Resume" force re-run command as tested
rm -rf <output-dir>/autocycler/Mmobile/input_assemblies.gfa \
       <output-dir>/autocycler/Mmobile/input_assemblies.yaml \
       <output-dir>/autocycler/Mmobile/clustering \
       <output-dir>/autocycler/Mmobile/consensus_assembly.* \
       <output-dir>/min_search/Mmobile \
       <output-dir>/consensus/Mmobile.fasta \
       <output-dir>/mapping/Mmobile <output-dir>/meta_flye/Mmobile <output-dir>/bins/Mmobile \
       <output-dir>/bakta/Mmobile <output-dir>/bakta/Mmobile_bin.*
