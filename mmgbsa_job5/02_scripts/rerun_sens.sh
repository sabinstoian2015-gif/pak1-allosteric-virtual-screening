#!/bin/bash
cd /root/work; export PATH=/root/venv/bin:$PATH
run() { tag=$1; shift; xargs -P 22 -L1 -a $1 bash -c "python scripts/run_complex.py \$0 \$1 /root/work --tag $tag ${*:2} > /dev/null 2>&1"; }
run sens_igb5 sens/sens_list.txt --igb 5
run sens_wt1 sens/sens_list.txt --stage2-wt 1.0
run sens_wt10 sens/sens_list.txt --stage2-wt 10.0
for t in sens_igb5 sens_wt1 sens_wt10; do python scripts/07_collect.py /root/work $t /root/work/results_$t | head -2; done
echo RERUN_SENS_DONE
