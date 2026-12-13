#!/bin/bash
# MM-GBSA stage for one work directory. Safe to restart: finished ligands and complexes are skipped.
#
#   bash run_all.sh WORKDIR
#
# WORKDIR/inputs must hold subset_poses.sdf and cohort_manifest.csv (export_poses.py), receptor_to_4zloA_transform.json
# (05_pose_agreement.py) and the four dock-prep receptor PDBs. AMBER_TOOLS and PMEMD_HOME must be set.
# JOBS = number of parallel jobs (default 22).
set -u
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
W=$(cd "${1:?usage: bash run_all.sh WORKDIR}" && pwd); cd "$W"
JOBS=${JOBS:-22}

echo "[$(date +%T)] receptor topologies"
bash "$HERE/prepare_receptors.sh" "$W" > prep_receptors.log 2>&1 || { echo "receptor preparation failed, see prep_receptors.log"; exit 1; }

echo "[$(date +%T)] ligand preparation"
python "$HERE/prepare_ligands.py" inputs "$W" > prep_ligands.log 2>&1 || { echo "ligand preparation failed, see prep_ligands.log"; exit 1; }
tail -1 prep_ligands.log

echo "[$(date +%T)] GAFF2 types and AM1-BCC charges"
ls ligands | while read l; do [ -f ligands/$l/${l}_4zjjA.mol2 ] || echo $l; done | xargs -P "$JOBS" -I{} bash "$HERE/parametrize_ligand.sh" {} "$W" > param.log 2>&1
grep -c "^OK" param.log; grep "^FAIL" param.log > param_failures.txt; echo "parametrization failures: $(wc -l < param_failures.txt)"

echo "[$(date +%T)] relaxation and single-point MM-GBSA"
for l in $(ls ligands); do
  [ -f ligands/$l/${l}_4zjjA.mol2 ] || continue
  for r in 4zloA 4zjiA 4zjiD 4zjjA; do
    grep -qs '"ok": true' complexes/main/$l/$r/result.json || echo "$l $r"
  done
done > todo.txt
wc -l < todo.txt
xargs -P "$JOBS" -L1 -a todo.txt bash -c 'python "'"$HERE"'/run_complex.py" $0 $1 "'"$W"'" --tag main > /dev/null 2>&1; echo "$0 $1 rc=$?" >> complex_progress.log'

echo "[$(date +%T)] collecting"
python "$HERE/collect.py" "$W" main results
echo "[$(date +%T)] done"
