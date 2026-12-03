#!/bin/bash
# usage: step.sh <step>; generates a test run with a given commit and config, records it, submits one stage
set -u
AF2=/ebio/abt3_scratch/jmarsh/software/science/followup_fix
NPY=/tmp/global2/jmarsh/code/conda_envs/nanopore/bin/python
POD5=/ebio/abt3_scratch/jmarsh/software/science/annot_fix/mini/pod5_stub
LOG=$AF2/evidence/steps.log
gen() {  # step tree cfg run samplesheet
    local st=$1 tree=$2 cfg=$3 run=$4 ss=$5
    $NPY $AF2/trees/$tree/generate_pipeline.py --pod5-dir $POD5 --samplesheet $AF2/$ss --output-dir $AF2/runs/$run \
        --config $AF2/cfg/$cfg > $AF2/logs/gen_$st.log 2>&1
    echo "STEP $st gen tree=$tree cfg=$cfg run=$run ss=$ss rc=$? blob=$(git hash-object $AF2/trees/$tree/generate_pipeline.py)" >> $LOG
}
submit() {  # step run stage
    local st=$1 run=$2 stage=$3 f=$AF2/runs/$2/submit_scripts/$3.sh
    cp $f $AF2/evidence/${run}__${stage}__$st.sh
    echo "STEP $st qsub run=$run $stage sha=$(sha256sum < $f | cut -c1-64) $(cd $AF2/runs/$run/submit_scripts && qsub $stage.sh)" >> $LOG
}
case "$1" in
  SA) gen SA 9c08bb4 cfg_S0.yaml snv_head ss.tsv && submit SA snv_head s18c_snv ;;
  SB) gen SB ff04049 cfg_S0.yaml snv_cand ss.tsv && submit SB snv_cand s18c_snv ;;
  SC) gen SC ff04049 cfg_S1.yaml snv_cand ss.tsv && submit SC snv_cand s18c_snv ;;
  PA) gen PA 9c08bb4 cfg_P0.yaml pol_head ss.tsv && submit PA pol_head s12b_polish ;;
  PB) gen PB ff04049 cfg_P0.yaml pol_cand ss.tsv && submit PB pol_cand s12b_polish ;;
  PC) gen PC ff04049 cfg_P1.yaml pol_cand ss.tsv && submit PC pol_cand s12b_polish ;;
  TA) gen TA 9c08bb4 cfg_S0.yaml ts_head ss.tsv && submit TA ts_head s18_annotate ;;
  TB) gen TB ff04049 cfg_S0.yaml ts_cand ss.tsv && submit TB ts_cand s18_annotate ;;
  TC) gen TC ff04049 cfg_S0.yaml ts_cand ss_noref.tsv && submit TC ts_cand s18_annotate ;;
  MB) gen MB ff04049 cfg_S0.yaml minor_cand ss.tsv && submit MB minor_cand s18d_minor ;;
  TB2) gen TB2 7eb6945 cfg_S0.yaml ts_tip ss.tsv && submit TB2 ts_tip s18_annotate ;;
  TC2) gen TC2 7eb6945 cfg_S0.yaml ts_tip ss_noref.tsv && submit TC2 ts_tip s18_annotate ;;
  SB2) gen SB2 7eb6945 cfg_S0.yaml snv_tip ss.tsv && submit SB2 snv_tip s18c_snv ;;
  SC2) gen SC2 7eb6945 cfg_S1.yaml snv_tip ss.tsv && submit SC2 snv_tip s18c_snv ;;
  PB2) gen PB2 7eb6945 cfg_P0.yaml pol_tip ss.tsv && submit PB2 pol_tip s12b_polish ;;
  PC2) gen PC2 7eb6945 cfg_P1.yaml pol_tip ss.tsv && submit PC2 pol_tip s12b_polish ;;
  MB2) gen MB2 7eb6945 cfg_S0.yaml minor_tip ss.tsv && submit MB2 minor_tip s18d_minor ;;
  SD) gen SD 7eb6945 cfg_D21.yaml snv_d21 ss.tsv && submit SD snv_d21 s18c_snv ;;
  PD) gen PD 7eb6945 cfg_P21.yaml pol_d21 ss.tsv && submit PD pol_d21 s12b_polish ;;
  TB3) gen TB3 2bb89f4 cfg_S0.yaml ts_t3 ss.tsv && submit TB3 ts_t3 s18_annotate ;;
  TC3) gen TC3 2bb89f4 cfg_S0.yaml ts_t3 ss_noref.tsv && submit TC3 ts_t3 s18_annotate ;;
  SB3) gen SB3 2bb89f4 cfg_S0.yaml snv_t3 ss.tsv && submit SB3 snv_t3 s18c_snv ;;
  SC3) gen SC3 2bb89f4 cfg_S1.yaml snv_t3 ss.tsv && submit SC3 snv_t3 s18c_snv ;;
  PB3) gen PB3 2bb89f4 cfg_P0.yaml pol_t3 ss.tsv && submit PB3 pol_t3 s12b_polish ;;
  PC3) gen PC3 2bb89f4 cfg_P1.yaml pol_t3 ss.tsv && submit PC3 pol_t3 s12b_polish ;;
  MB3) gen MB3 2bb89f4 cfg_S0.yaml minor_t3 ss.tsv && submit MB3 minor_t3 s18d_minor ;;
  SD3) gen SD3 2bb89f4 cfg_D21.yaml snv_d21_t3 ss.tsv && submit SD3 snv_d21_t3 s18c_snv ;;
  PD3) gen PD3 2bb89f4 cfg_P21.yaml pol_d21_t3 ss.tsv && submit PD3 pol_d21_t3 s12b_polish ;;
  *) echo "unknown step $1"; exit 2 ;;
esac
tail -n 2 $LOG
