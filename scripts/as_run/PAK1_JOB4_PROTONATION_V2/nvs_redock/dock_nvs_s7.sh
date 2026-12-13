#!/usr/bin/env bash
# Job 4 settings: Uni-Dock v1.1.0, --scoring vina --exhaustiveness 16 --num_modes 9 --seed 7, 25 A boxes (full_docking.py), four prepared receptors
set -u; V=$1; GPU=$2; U=/root/molgpka/bin/unidock; RC=/root/molgpka/receptors; LP=/root/molgpka/nvs/$V/ligand_pdbqt; OUT=/root/molgpka/nvs/$V/dock_s7; mkdir -p $OUT/logs
declare -A REC=( [4zloA]=$RC/4zloA_receptor_H.pdbqt [4zjiA]=$RC/4zjiA_receptor_H.pdbqt [4zjiD]=$RC/4zjiD_Gln413Ala_receptor_H.pdbqt [4zjjA]=$RC/4zjjA_receptor_H.pdbqt )
declare -A CEN=( [4zloA]="42.569 4.944 -16.727" [4zjiA]="-31.938 47.232 14.324" [4zjiD]="21.239 9.624 39.401" [4zjjA]="12.890 45.403 43.635" )
echo "start $(date -Is) set=$V gpu=$GPU $($U --version 2>&1 | head -1)"
for r in 4zloA 4zjiA 4zjiD 4zjjA; do read cx cy cz <<< "${CEN[$r]}"; mkdir -p $OUT/$r
  CUDA_VISIBLE_DEVICES=$GPU $U --receptor ${REC[$r]} --gpu_batch $(ls $LP/*.pdbqt | tr "\n" " ") --center_x $cx --center_y $cy --center_z $cz --size_x 25 --size_y 25 --size_z 25 \
     --scoring vina --exhaustiveness 16 --num_modes 9 --seed 7 --dir $OUT/$r --verbosity 1 > $OUT/logs/$r.log 2>&1; echo "$r exit $?"
done; echo "end $(date -Is)"
