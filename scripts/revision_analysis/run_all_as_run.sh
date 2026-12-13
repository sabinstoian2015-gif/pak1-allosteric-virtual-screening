#!/bin/bash
cd <HOME>/rev/scripts
: > <HOME>/rev/work/runlogs/_summary.txt
for s in a1_reproduce_v3 b1_variants_baselines b2_components b3_24_compounds b4_six_binders b5_pose_metric b5b_pose_metric_effect b6_scaffolds b7_charge b8_flags_logp b9_docking_regression b10_table1 b11_docking_config b12_table_b1 b13_reference_similarity b14_gln413 b15_top200_table b16_flow_diagram b17_figure5 b19_fig6_caption_check b18_request_status b20_fix_log b22_workbook b21_assemble b23_readme; do
  t0=$(date +%s); python3 -I $s.py > <HOME>/rev/work/runlogs/$s.log 2>&1; rc=$?; t1=$(date +%s)
  echo "$s rc=$rc $((t1-t0))s $(grep -o '\[b\?[a0-9]*b\?\] [0-9]* checks, FAIL=[0-9]*' <HOME>/rev/work/runlogs/$s.log | tail -1)" >> <HOME>/rev/work/runlogs/_summary.txt
done
echo DONE >> <HOME>/rev/work/runlogs/_summary.txt
