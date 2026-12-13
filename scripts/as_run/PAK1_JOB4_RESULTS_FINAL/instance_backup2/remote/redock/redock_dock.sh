#!/usr/bin/env bash
# Uni-Dock v1.1.0, --scoring vina --exhaustiveness 32 --num_modes 9 --seed 42, box 25x25x25 centred as in job2_shared_config.py. One docking per GPU, all in parallel.
set -u
U=/root/molgpka/bin/unidock; RC=/root/molgpka/receptors; W=/root/molgpka/redock; mkdir -p $W/out
dock() {  # gpu tag receptor ligand_pdbqt cx cy cz
  CUDA_VISIBLE_DEVICES=$1 $U --receptor $3 --gpu_batch $4 --center_x $5 --center_y $6 --center_z $7 --size_x 25 --size_y 25 --size_z 25 \
     --scoring vina --exhaustiveness 32 --num_modes 9 --seed 42 --dir $W/out/$2 --verbosity 1 > $W/out/$2.log 2>&1
  echo "$2 finished exit $?"
}
mkdir -p $W/out/A_4zloA_4PV $W/out/A_4zjiA_4OQ $W/out/A_4zjiD_4OQ $W/out/A_4zjjA_4OR $W/out/B_4zloA_4PV $W/out/B_4zjiA_4OQ $W/out/B_4zjiD_4OQ $W/out/B_4zjjA_4OR
LP=$W/ligand_pdbqt; NP=$W/native
s=$(date +%s)
dock 0 A_4zloA_4PV  $RC/4zloA_receptor_H.pdbqt            $LP/NVS1_4PV.pdbqt     42.569 4.944 -16.727 &
dock 1 A_4zjiA_4OQ  $RC/4zjiA_receptor_H.pdbqt            $LP/NVS11_4OQ.pdbqt   -31.938 47.232 14.324 &
dock 2 A_4zjiD_4OQ  $RC/4zjiD_Gln413Ala_receptor_H.pdbqt  $LP/NVS11_4OQ.pdbqt    21.239 9.624 39.401 &
dock 3 A_4zjjA_4OR  $RC/4zjjA_receptor_H.pdbqt            $LP/NVS2_4OR.pdbqt     12.890 45.403 43.635 &
dock 4 B_4zloA_4PV  $RC/4zloA_receptor_H.pdbqt            $NP/NVS1_4PV.pdbqt     42.569 4.944 -16.727 &
dock 5 B_4zjiA_4OQ  $RC/4zjiA_receptor_H.pdbqt            $NP/NVS11_4OQ.pdbqt   -31.938 47.232 14.324 &
dock 6 B_4zjiD_4OQ  $RC/4zjiD_Gln413Ala_receptor_H.pdbqt  $NP/NVS11_4OQ_D.pdbqt  21.239 9.624 39.401 &
dock 7 B_4zjjA_4OR  $RC/4zjjA_receptor_H.pdbqt            $NP/NVS2_4OR.pdbqt     12.890 45.403 43.635 &
sleep 4; echo "--- GPU activity mid-run (isolation check)"; nvidia-smi --query-gpu=index,utilization.gpu,memory.used --format=csv,noheader
wait; echo "all dockings finished in $(( $(date +%s) - s )) s"
