#!/usr/bin/env bash
# usage: dock_run.sh <ligand_id_list> <outroot> <shards_per_receptor>
# Uni-Dock v1.1.0 --scoring vina --exhaustiveness 32 --num_modes 9 --seed 42, 25x25x25 A boxes (job2_shared_config.py centres), receptors = the four verified PDBQTs.
set -u
LIST=$1; OUT=$2; SH=${3:-2}; U=/root/molgpka/bin/unidock; RC=/root/molgpka/receptors; LP=/root/molgpka/work_dw/ligand_pdbqt
mkdir -p $OUT/lists; declare -A REC=( [4zloA]=$RC/4zloA_receptor_H.pdbqt [4zjiA]=$RC/4zjiA_receptor_H.pdbqt [4zjiD]=$RC/4zjiD_Gln413Ala_receptor_H.pdbqt [4zjjA]=$RC/4zjjA_receptor_H.pdbqt )
declare -A CEN=( [4zloA]="42.569 4.944 -16.727" [4zjiA]="-31.938 47.232 14.324" [4zjiD]="21.239 9.624 39.401" [4zjjA]="12.890 45.403 43.635" )
N=$(wc -l < $LIST); s0=$(date +%s); g=0
echo "start $(date -Is) ligands=$N shards/receptor=$SH"; echo "unidock: $($U --version 2>&1 | head -1)"
for r in 4zloA 4zjiA 4zjiD 4zjjA; do
  split -n l/$SH -d $LIST $OUT/lists/${r}_part_
  for part in $OUT/lists/${r}_part_*; do
    mkdir -p $OUT/${r}; read cx cy cz <<< "${CEN[$r]}"
    ( files=$(sed "s#^#$LP/#; s#\$#.pdbqt#" $part | tr '\n' ' ')
      CUDA_VISIBLE_DEVICES=$((g % 8)) $U --receptor ${REC[$r]} --gpu_batch $files --center_x $cx --center_y $cy --center_z $cz --size_x 25 --size_y 25 --size_z 25 \
         --scoring vina --exhaustiveness 32 --num_modes 9 --seed 42 --dir $OUT/$r --verbosity 1 > $OUT/${r}_$(basename $part).log 2>&1
      echo "$r $(basename $part) exit $? at +$(( $(date +%s) - s0 )) s" ) &
    g=$((g+1))
  done
done
wait; echo "end $(date -Is) total wall $(( $(date +%s) - s0 )) s"
