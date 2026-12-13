#!/usr/bin/env bash
# DataWarrior-coordinate pipeline for the FULL library: parents -> MolGpKa state -> state applied on the DataWarrior geometry -> PDBQT. Stops at the first FAIL.
set -euo pipefail
source /root/molgpka/venv39/bin/activate
R=/root/molgpka/remote; W=/root/molgpka/work_dw; mkdir -p $W; cd $W; exec > >(tee -a $W/PIPELINE_LOG.txt) 2>&1
echo "##### DW pipeline start $(date -Is)"
cp /root/molgpka/work/source_6996.sdf $W/source_6996.sdf
python -W ignore $R/lig/stage1_parent.py source_6996.sdf parents.csv
python -W ignore $R/lig/check1_parent.py parents.csv
python -W ignore $R/run_library.py parents.csv molgpka_states.csv
python -W ignore $R/lig/check2_protonation.py parents.csv molgpka_states.csv
python -W ignore $R/lig/stage3dw_coords.py source_6996.sdf molgpka_states.csv ligands_3d.sdf
python -W ignore $R/lig/check3_3d.py molgpka_states.csv ligands_3d.sdf source_6996.sdf
python -W ignore $R/lig/stage4_pdbqt.py ligands_3d.sdf ligand_pdbqt manifest.csv
python -W ignore $R/lig/check4_pdbqt.py ligands_3d.sdf manifest.csv
echo "##### DW pipeline end $(date -Is): ALL STAGES CLEARED"
