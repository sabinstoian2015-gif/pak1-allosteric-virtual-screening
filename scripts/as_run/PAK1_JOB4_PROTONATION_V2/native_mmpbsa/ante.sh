#!/usr/bin/env bash
# usage: ante.sh <sdf> <netcharge> <outdir>   AM1-BCC single point (maxcyc=0): charges only, geometry untouched
set -euo pipefail; export PATH=/venv/amber/bin:$PATH
mkdir -p $3; cd $3; cp $1 lig.sdf
antechamber -i lig.sdf -fi sdf -o lig.mol2 -fo mol2 -c bcc -nc $2 -at gaff2 -rn LIG -s 2 -pf y \
  -ek "qm_theory='AM1', grms_tol=0.0005, scfconv=1.d-10, ndiis_attempts=700, maxcyc=0,"
parmchk2 -i lig.mol2 -f mol2 -o lig.frcmod -s gaff2
