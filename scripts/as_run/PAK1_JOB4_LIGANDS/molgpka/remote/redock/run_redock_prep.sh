#!/usr/bin/env bash
# Condition A: the SAME stages and checks as the library (protonation -> 3D -> PDBQT). Stops at the first FAIL.
set -euo pipefail
source /root/molgpka/venv39/bin/activate
R=/root/molgpka/remote; W=/root/molgpka/redock; mkdir -p $W; cd $W
python -W ignore $R/redock/prep_redock.py
python -W ignore $R/run_library.py parents.csv states.csv
python -W ignore $R/lig/check2_protonation.py parents.csv states.csv
python -W ignore $R/lig/stage3_3d.py states.csv ligands_3d.sdf
python -W ignore $R/lig/check3_3d.py states.csv ligands_3d.sdf
python -W ignore $R/lig/stage4_pdbqt.py ligands_3d.sdf ligand_pdbqt manifest.csv
python -W ignore $R/lig/check4_pdbqt.py ligands_3d.sdf manifest.csv
echo "REDOCK LIGAND PREP CLEARED"
python -W ignore - <<PY
import csv, json
for r in csv.DictReader(open("states.csv")): print(r["ligand_id"], "| MolGpKa state:", r["final_smiles"], "| charge", r["net_charge"], "| sites", [(a[1],a[2],a[3]) for a in json.loads(r["sites_json"]) if (a[2]=="B" and a[3]>4) or (a[2]=="A" and a[3]<11)], "| vetoes", r["vetoes_json"], "| overrides", r["overrides_json"])
PY
