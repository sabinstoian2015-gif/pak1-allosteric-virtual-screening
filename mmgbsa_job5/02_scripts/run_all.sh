#!/bin/bash
# Full run (resumable). usage: run_all.sh <workdir>
W=${1:-/root/work}; cd $W; export PATH=/root/venv/bin:$PATH
echo "[$(date +%T)] step1 ligand prep"; python scripts/01_prep_ligands.py inputs $W > prep_all.log 2>&1 || { echo "STEP1_FAIL"; exit 1; }
tail -1 prep_all.log
echo "[$(date +%T)] step2 AM1-BCC / GAFF2 (1024 ligands)"
ls ligands | while read l; do [ -f ligands/$l/${l}_4zjjA.mol2 ] || echo $l; done | xargs -P 22 -I{} ./scripts/02_param_ligand.sh {} $W > param_all.log 2>&1
grep -c "^OK" param_all.log; grep "^FAIL" param_all.log > param_failures.txt; echo "param failures: $(wc -l < param_failures.txt)"
echo "[$(date +%T)] step3 complexes (GB)"
for l in $(ls ligands); do [ -f ligands/$l/${l}_4zjjA.mol2 ] && for r in 4zloA 4zjiA 4zjiD 4zjjA; do [ -f complexes/main/$l/$r/result.json ] && grep -q '"ok": true' complexes/main/$l/$r/result.json || echo "$l $r"; done; done > todo.txt
wc -l < todo.txt
xargs -P 22 -L1 -a todo.txt bash -c 'python scripts/run_complex.py $0 $1 /root/work --tag main > /dev/null 2>&1; echo "$0 $1 rc=$?" >> complex_progress.log'
echo "[$(date +%T)] DONE"; echo ALL_DONE
