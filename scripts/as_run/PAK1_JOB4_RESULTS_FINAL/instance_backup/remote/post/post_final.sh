#!/usr/bin/env bash
# waits for the main post-docking chain, then builds the final deliverables (SDFs, Novartis tables, Job 3 overlap) and bundles them
source /root/molgpka/venv39/bin/activate; W=/root/molgpka; LOG=$W/final_build_log.txt; exec > >(tee -a $LOG) 2>&1
echo "##### final build waiting $(date -Is)"
until [ -f $W/full_out_POSTPROCESSING_DONE ] || [ -f $W/full_out_POSTPROCESSING_STOPPED ]; do sleep 60; done
[ -f $W/full_out_POSTPROCESSING_STOPPED ] && { echo "##### post-docking chain STOPPED - final build not run"; touch $W/FINAL_BUILD_SKIPPED; exit 1; }
cd $W; python -W ignore remote/post/build_final.py $W/RESULTS/final --prefix full || { echo "##### FINAL BUILD BLOCKED"; touch $W/FINAL_BUILD_FAILED; exit 1; }
cp $W/work_dw/assay_flags.csv $W/RESULTS/final/ASSAY_FLAGS_all_compounds.csv
tar -czf $W/RESULTS/final_deliverables.tar.gz -C $W/RESULTS final && ls -la $W/RESULTS/final
echo "##### final build done $(date -Is)"; touch $W/FINAL_BUILD_DONE
