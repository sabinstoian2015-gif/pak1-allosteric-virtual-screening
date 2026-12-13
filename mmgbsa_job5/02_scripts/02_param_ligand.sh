#!/bin/bash
# Step 2: one ligand -> GAFF2 atom types + AM1-BCC charges (antechamber/sqm) + frcmod, then pose mol2 for each receptor.
# usage: 02_param_ligand.sh <ligand_id> <workdir>
LID=$1; W=$2; L=$W/ligands/$LID
source /root/amber/ambertools26/amber.sh
NC=$(/root/venv/bin/python -c "import json;print(json.load(open('$L/info.json'))['net_charge'])")
mkdir -p $L/ac && cd $L/ac
# charges are computed once, on the 4zloA pose; the same charges/types are applied to all four poses
antechamber -i ../${LID}_4zloA.sdf -fi mdl -o ${LID}.mol2 -fo mol2 -c bcc -nc $NC -at gaff2 -rn LIG -pf y -s 2 > antechamber.log 2>&1
RC=$?
if [ $RC -ne 0 ] || [ ! -s ${LID}.mol2 ]; then echo "FAIL $LID antechamber rc=$RC" ; exit 1; fi
grep -q "Calculation Completed" sqm.out 2>/dev/null || { echo "FAIL $LID sqm not completed"; exit 1; }
parmchk2 -i ${LID}.mol2 -f mol2 -o ${LID}.frcmod -s gaff2 > parmchk2.log 2>&1 || { echo "FAIL $LID parmchk2"; exit 1; }
# charge check (sum of AM1-BCC charges must equal the net charge) and per-pose mol2 with the same atoms/charges
/root/venv/bin/python - <<PY || exit 1
import re,sys
from rdkit import Chem
lid="$LID"; nc=$NC
txt=open(f"{lid}.mol2").read()
pre,rest=txt.split("@<TRIPOS>ATOM\n"); atoms,post=rest.split("@<TRIPOS>BOND\n")
al=[l for l in atoms.strip("\n").split("\n")]
q=sum(float(l.split()[8]) for l in al)
resid=nc-q
if abs(resid)>0.02: print(f"FAIL {lid} charge sum {q:.4f} != {nc}"); sys.exit(1)
open("charge_residual.txt","w").write(f"{resid:.6f}\n")
shift=resid/len(al); al2=[]
for l in al:
    f=l.split(); f[8]="%.6f"%(float(f[8])+shift); al2.append(" ".join(f))
al=al2
for rc in ["4zloA","4zjiA","4zjiD","4zjjA"]:
    m=Chem.SDMolSupplier(f"../{lid}_{rc}.sdf",removeHs=False)[0]
    pos=m.GetConformer().GetPositions()
    if len(pos)!=len(al): print(f"FAIL {lid} atom count {len(pos)} vs {len(al)}"); sys.exit(1)
    out=[]
    for i,l in enumerate(al):
        f=l.split()
        if f[5][0:1]!=m.GetAtomWithIdx(i).GetSymbol()[0:1] and not (f[5].upper().startswith(m.GetAtomWithIdx(i).GetSymbol().upper())): print(f"FAIL {lid} element order mismatch atom {i+1}"); sys.exit(1)
        out.append("%7d %-8s %9.4f %9.4f %9.4f %-6s %4s %-6s %10.6f"%(int(f[0]),f[1],pos[i][0],pos[i][1],pos[i][2],f[5],f[6],f[7],float(f[8])))
    open(f"../{lid}_{rc}.mol2","w").write(pre+"@<TRIPOS>ATOM\n"+"\n".join(out)+"\n@<TRIPOS>BOND\n"+post)
print(f"OK {lid} q_raw={q:.4f} residual_redistributed={resid:.4f}")
PY
