#!/usr/bin/env bash
# usage: redock_variants.sh   -> runs V1 (neutral conformer), V4 (crystal conformer + protonation) at exhaustiveness 32, and V5 (= condition A) at exhaustiveness 128. seed 42 throughout.
set -u
U=/root/molgpka/bin/unidock; RC=/root/molgpka/receptors; W=/root/molgpka/redock
dock() {  # gpu tag exh receptor ligand cx cy cz
  mkdir -p $W/out_var/$2; CUDA_VISIBLE_DEVICES=$1 $U --receptor $4 --gpu_batch $5 --center_x $6 --center_y $7 --center_z $8 --size_x 25 --size_y 25 --size_z 25 \
     --scoring vina --exhaustiveness $3 --num_modes 9 --seed 42 --dir $W/out_var/$2 --verbosity 1 > $W/out_var/$2.log 2>&1; echo "$2 exit $?"; }
declare -A REC=( [4zloA]=$RC/4zloA_receptor_H.pdbqt [4zjiA]=$RC/4zjiA_receptor_H.pdbqt [4zjiD]=$RC/4zjiD_Gln413Ala_receptor_H.pdbqt [4zjjA]=$RC/4zjjA_receptor_H.pdbqt )
declare -A CEN=( [4zloA]="42.569 4.944 -16.727" [4zjiA]="-31.938 47.232 14.324" [4zjiD]="21.239 9.624 39.401" [4zjjA]="12.890 45.403 43.635" )
declare -A LIG=( [4zloA]=NVS1_4PV [4zjiA]=NVS11_4OQ [4zjiD]=NVS11_4OQ [4zjjA]=NVS2_4OR )
declare -A RES=( [4zloA]=4PV [4zjiA]=4OQ [4zjiD]=4OQ [4zjjA]=4OR )
s=$(date +%s); g=0
for batch in V1 V4; do
 for r in 4zloA 4zjiA 4zjiD 4zjjA; do
  if [ $batch = V1 ]; then L=$W/neutral/ligand_pdbqt/${LIG[$r]}.pdbqt; else n=${LIG[$r]}; [ $r = 4zjiD ] && n=NVS11_4OQ_D; L=$W/crystprot/$n.pdbqt; fi
  dock $((g%8)) ${batch}_${r}_${RES[$r]} 32 ${REC[$r]} $L ${CEN[$r]} & g=$((g+1))
 done
done; wait
for r in 4zloA 4zjiA 4zjiD 4zjjA; do dock $((g%8)) V5_${r}_${RES[$r]} 128 ${REC[$r]} $W/ligand_pdbqt/${LIG[$r]}.pdbqt ${CEN[$r]} & g=$((g+1)); done; wait
echo "variants finished in $(( $(date +%s) - s )) s"
