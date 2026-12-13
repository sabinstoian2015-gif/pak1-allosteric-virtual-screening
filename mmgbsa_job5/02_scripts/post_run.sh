#!/bin/bash
# Unattended post-processing: waits for the main run, then retry -> collect -> checks -> controls -> sensitivity/repeat -> manifest.
W=/root/work; C=/root/work_ctrl; export PATH=/root/venv/bin:$PATH; cd $W
P=$W/post_run.log; exec >> $P 2>&1
echo "[$(date +%T)] post_run waiting for ALL_DONE"
until grep -q ALL_DONE $W/run_all.log; do sleep 30; done
echo "[$(date +%T)] main run finished; disk: $(df -h / | tail -1)"
# retry pass: anything without an ok result.json is run once more (guards against transient GPU/IO errors; real gate failures fail again identically)
for l in $(ls ligands); do [ -f ligands/$l/${l}_4zjjA.mol2 ] && for r in 4zloA 4zjiA 4zjiD 4zjjA; do { [ -f complexes/main/$l/$r/result.json ] && grep -q '"ok": true' complexes/main/$l/$r/result.json; } || echo "$l $r"; done; done > retry.txt
echo "[$(date +%T)] retry list: $(wc -l < retry.txt)"
[ -s retry.txt ] && xargs -P 22 -L1 -a retry.txt bash -c 'python scripts/run_complex.py $0 $1 /root/work --tag main > /dev/null 2>&1; echo "RETRY $0 $1 rc=$?" >> complex_progress.log'
python scripts/07_collect.py $W main $W/results_main > /dev/null; cat $W/results_main/collect_report_main.txt
cp cohort_manifest.csv results_main/ 2>/dev/null || cp inputs/cohort_manifest.csv results_main/
python scripts/10_final_checks.py $W/results_main $W/inputs/cohort_manifest.csv $W/results_main/FINAL_GATES_main.txt | tail -12
echo "[$(date +%T)] MAIN_COLLECTED"
# ---- positive controls (six Novartis binders, V2 states), GB and PB
cd $C; ls ligands | xargs -P 6 -I{} ./scripts/02_param_ligand.sh {} $C > param_all.log 2>&1; echo "control param: $(grep -c '^OK' param_all.log) ok"; grep '^FAIL' param_all.log
for l in $(ls ligands); do for r in 4zloA 4zjiA 4zjiD 4zjjA; do echo "$l $r"; done; done | xargs -P 12 -L1 bash -c 'python scripts/run_complex.py $0 $1 /root/work_ctrl --tag main --pb > /dev/null 2>&1; echo "CTRL $0 $1 rc=$?"' > ctrl_progress.log
python scripts/07_collect.py $C main $C/results_main > /dev/null; cat $C/results_main/collect_report_main.txt
echo "[$(date +%T)] CONTROLS_DONE"
# ---- sensitivity (200 complexes) and determinism (100 complexes) on the main set
cd $W; python scripts/09_select_sensitivity.py results_main/all_complexes_main.csv sens
run() { tag=$1; shift; xargs -P 22 -L1 -a $1 bash -c "python scripts/run_complex.py \$0 \$1 /root/work --tag $tag ${*:2} > /dev/null 2>&1"; }
run sens_igb5 sens/sens_list.txt --igb 5
run sens_wt1 sens/sens_list.txt --stage2-wt 1.0
run sens_wt10 sens/sens_list.txt --stage2-wt 10.0
run sens_pb sens/sens_list.txt --pb
run repeat sens/repeat_list.txt
for t in sens_igb5 sens_wt1 sens_wt10 sens_pb repeat; do python scripts/07_collect.py $W $t $W/results_$t > /dev/null; head -2 $W/results_$t/collect_report_$t.txt; done
echo "[$(date +%T)] SENSITIVITY_DONE"
# ---- manifest + archive
cd $W; mkdir -p ARCHIVE; cp -r results_* sens scripts inputs/SHA256SUMS.txt prep_all.log param_all.log run_all.log post_run.log complex_progress.log ARCHIVE/ 2>/dev/null
cp -r $C/results_main ARCHIVE/results_controls; cp $C/prep_all.log ARCHIVE/prep_controls.log
(cd ARCHIVE && find . -type f | sort | xargs sha256sum > MANIFEST.sha256)
tar czf /root/PAK1_MMGBSA_tables.tar.gz -C $W ARCHIVE
tar czf /root/PAK1_MMGBSA_complexes_main.tar.gz -C $W complexes/main
tar czf /root/PAK1_MMGBSA_complexes_other.tar.gz -C $W complexes --exclude=complexes/main --exclude=complexes/dbg
tar czf /root/PAK1_MMGBSA_ligands.tar.gz -C $W ligands receptors
tar czf /root/PAK1_MMGBSA_controls.tar.gz -C $C complexes ligands
ls -la /root/PAK1_MMGBSA_*.tar.gz; sha256sum /root/PAK1_MMGBSA_*.tar.gz > /root/PAK1_MMGBSA_tarballs.sha256
echo "[$(date +%T)] POST_ALL_DONE"
