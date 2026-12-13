#!/bin/bash
# usage: prepare_receptors.sh <workdir>   (the four dock-prep PDBs are in <workdir>/inputs)
# Receptor topologies (ff14SB, mbondi2 radii). The dockprep PDBs already carry the hydrogens used in docking
# (ChimeraX Dock Prep); the only change is HIS -> HIE, which was checked: all 3 His of every model are HE2-only.
set -e
W=$1; source "${AMBER_TOOLS:?set AMBER_TOOLS}/amber.sh"
mkdir -p $W/receptors; cd $W/receptors
declare -A F=( [4zloA]=4zloAdockprep.pdb [4zjiA]=4zjiAdockprep.pdb [4zjiD]=4zjiDdockprepglnchangedtoala.pdb [4zjjA]=4zjjAdockprep.pdb )
for r in 4zloA 4zjiA 4zjiD 4zjjA; do
  grep -E "^ATOM" $W/inputs/${F[$r]} | sed -e 's/^\(.\{17\}\)HIS/\1HIE/' > $r.pdb; echo TER >> $r.pdb; echo END >> $r.pdb
  cat > tleap_$r.in <<T
source leaprc.protein.ff14SB
set default PBRadii mbondi2
REC = loadpdb $r.pdb
check REC
charge REC
saveamberparm REC $r.prmtop $r.rst7
quit
T
  tleap -f tleap_$r.in > tleap_$r.log 2>&1
  echo "== $r: atoms in pdb $(grep -c '^ATOM' $r.pdb)"; grep -E "Total unperturbed charge|Total perturbed|Added missing|Warning|WARNING|ERROR|Error|FATAL|unknown|Unknown|Could not|close contact|not found" tleap_$r.log | sort | uniq -c | head
done
