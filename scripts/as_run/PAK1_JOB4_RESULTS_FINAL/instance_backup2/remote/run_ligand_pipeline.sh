#!/usr/bin/env bash
# Runs ON the instance. Every stage is followed by its check; the pipeline STOPS at the first FAIL. usage: run_ligand_pipeline.sh [LIMIT]
set -euo pipefail
source /root/molgpka/venv39/bin/activate
W=/root/molgpka/work; R=/root/molgpka/remote; LIM="${1:-}"
cd $W; exec > >(tee -a $W/PIPELINE_LOG.txt) 2>&1
echo "##### pipeline start $(date -Is) limit=${LIM:-none}"
python $R/lig/stage1_parent.py $W/source_6996.sdf $W/parents_full.csv
[ -n "$LIM" ] && head -n $((LIM+1)) $W/parents_full.csv > $W/parents.csv || cp $W/parents_full.csv $W/parents.csv
if [ -z "$LIM" ]; then python $R/lig/check1_parent.py $W/parents.csv; else echo "(stage-1 check skipped in pilot mode: it expects 6996 rows)"; fi
python $R/run_library.py $W/parents.csv $W/molgpka_states.csv
python $R/lig/check2_protonation.py $W/parents.csv $W/molgpka_states.csv
python $R/lig/stage3_3d.py $W/molgpka_states.csv $W/ligands_3d.sdf
python $R/lig/check3_3d.py $W/molgpka_states.csv $W/ligands_3d.sdf
python $R/lig/stage4_pdbqt.py $W/ligands_3d.sdf $W/ligand_pdbqt $W/manifest.csv
python $R/lig/check4_pdbqt.py $W/ligands_3d.sdf $W/manifest.csv
echo "##### pipeline end $(date -Is): ALL STAGES CLEARED"
