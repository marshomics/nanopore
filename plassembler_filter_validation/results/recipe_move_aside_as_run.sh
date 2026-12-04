R=<output-dir>; SAMPLES="G0361_i1 G0393_i1 G0411_i1"
cd $R && A=before_plassembler_filter_$(date +%Y%m%d%H%M%S)
for S in $SAMPLES; do
  for d in autocycler/$S/input_assemblies.gfa autocycler/$S/input_assemblies.yaml autocycler/$S/clustering autocycler/$S/consensus_assembly.* min_search/$S consensus/$S.fasta polish/$S mapping/$S meta_flye/$S bins/$S bakta/$S bakta/${S}_bin.* minor/$S phava/$S mijamp/$S; do
    [ -e "$d" ] && mkdir -p "$A/${d%/*}" && mv "$d" "$A/${d%/*}/"
  done
done
for d in gtdbtk checkm2 sv snv; do [ -e "$d" ] && mv "$d" "$A/"; done
