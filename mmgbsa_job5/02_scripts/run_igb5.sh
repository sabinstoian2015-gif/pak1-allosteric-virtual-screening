#!/bin/bash
# Full igb=5 (GB-OBC2) run: relaxation AND scoring in igb=5, same gates, same inputs as the igb=2 main run. Resumable.
W=/root/work; C=/root/work_ctrl; export PATH=/root/venv/bin:$PATH; cd $W
exec >> $W/run_igb5.log 2>&1
echo "[$(date +%T)] igb5 start"
for l in $(ls ligands); do for r in 4zloA 4zjiA 4zjiD 4zjjA; do [ -f complexes/main_igb5/$l/$r/result.json ] && grep -q '"ok": true' complexes/main_igb5/$l/$r/result.json || echo "$l $r"; done; done > todo_igb5.txt
echo "todo: $(wc -l < todo_igb5.txt)"
xargs -P 22 -L1 -a todo_igb5.txt bash -c 'python scripts/run_complex.py $0 $1 /root/work --tag main_igb5 --igb 5 > /dev/null 2>&1; echo "$0 $1 rc=$?" >> igb5_progress.log'
echo "[$(date +%T)] igb5 main pass done"
for l in $(ls ligands); do for r in 4zloA 4zjiA 4zjiD 4zjjA; do [ -f complexes/main_igb5/$l/$r/result.json ] && grep -q '"ok": true' complexes/main_igb5/$l/$r/result.json || echo "$l $r"; done; done > retry_igb5.txt
echo "retry list: $(wc -l < retry_igb5.txt)"
[ -s retry_igb5.txt ] && xargs -P 22 -L1 -a retry_igb5.txt bash -c 'python scripts/run_complex.py $0 $1 /root/work --tag main_igb5 --igb 5 > /dev/null 2>&1; echo "RETRY $0 $1 rc=$?" >> igb5_progress.log'
python scripts/07_collect.py $W main_igb5 $W/results_main_igb5 | head -4
mkdir -p fc_igb5 && cp results_main_igb5/all_complexes_main_igb5.csv fc_igb5/all_complexes_main.csv
python scripts/10_final_checks.py fc_igb5 $W/cohort_manifest.csv $W/results_main_igb5/FINAL_GATES_main_igb5.txt | tail -8
echo "[$(date +%T)] IGB5_MAIN_COLLECTED"
cd $C; for l in $(ls ligands); do for r in 4zloA 4zjiA 4zjiD 4zjjA; do echo "$l $r"; done; done | xargs -P 12 -L1 bash -c 'python scripts/run_complex.py $0 $1 /root/work_ctrl --tag main_igb5 --igb 5 > /dev/null 2>&1; echo "CTRL $0 $1 rc=$?"' > ctrl_igb5_progress.log
python scripts/07_collect.py $C main_igb5 $C/results_main_igb5 | head -3
cd $W; tar czf /root/PAK1_MMGBSA_igb5_tables.tar.gz results_main_igb5 $C/results_main_igb5 2>/dev/null
tar czf /root/PAK1_MMGBSA_igb5_complexes.tar.gz -C $W complexes/main_igb5
sha256sum /root/PAK1_MMGBSA_igb5_*.tar.gz > /root/PAK1_MMGBSA_igb5_tarballs.sha256
echo "[$(date +%T)] IGB5_ALL_DONE"
