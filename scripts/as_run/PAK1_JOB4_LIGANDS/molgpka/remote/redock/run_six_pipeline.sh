#!/usr/bin/env bash
# Same stages as run_ligand_pipeline_dw.sh (parent -> MolGpKa single state -> state applied on the given 3D geometry -> PDBQT), for the 6-compound Novartis series. Stops at the first FAIL.
set -euo pipefail
source /root/molgpka/venv39/bin/activate
R=/root/molgpka/remote; W=/root/molgpka/work_six; cd $W; exec > >(tee -a $W/PIPELINE_LOG.txt) 2>&1
echo "##### six-compound pipeline start $(date -Is)"
python -W ignore $R/lig/stage1_parent.py source_6.sdf parents.csv
EXPECT_N=6 EXPECT_ID=compound_11 python -W ignore $R/lig/check1_parent.py parents.csv
python -W ignore $R/run_library.py parents.csv molgpka_states.csv
python -W ignore $R/lig/check2_protonation.py parents.csv molgpka_states.csv
python -W ignore $R/lig/stage3dw_coords.py source_6.sdf molgpka_states.csv ligands_3d.sdf
python -W ignore $R/lig/check3_3d.py molgpka_states.csv ligands_3d.sdf source_6.sdf
python -W ignore $R/lig/stage4_pdbqt.py ligands_3d.sdf ligand_pdbqt manifest.csv
python -W ignore $R/lig/check4_pdbqt.py ligands_3d.sdf manifest.csv
echo "##### six-compound pipeline end $(date -Is): ALL STAGES CLEARED"
