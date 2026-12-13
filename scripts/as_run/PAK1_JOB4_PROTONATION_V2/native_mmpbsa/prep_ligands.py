"""Native co-crystal ligands: v2 protonation state on the CRYSTAL heavy-atom coordinates; H added, MMFF relaxed with heavy atoms fixed."""
import sys, numpy as np, pandas as pd
from rdkit import Chem, RDLogger; RDLogger.DisableLog('rdApp.*')
from rdkit.Chem import AllChem, rdDetermineBonds
P="<PROJECT_ROOT>/"
RAW=P+"PAK1_JOB4_POTENCY_EXTRA/vinaxb_six_raw/raw_crystal/"
st=pd.read_csv("../six_remote_v2.csv").set_index("ligand_id")
SYS={"4zloA":("compound_1","4PV"),"4zjiA":("compound_11","4OQ(B)"),"4zjiD":("compound_11","4OQ(D)"),"4zjjA":("compound_2","4OR")}
def skel(m):
    r=Chem.RWMol(Chem.RemoveHs(m))
    for b in r.GetBonds(): b.SetBondType(Chem.BondType.SINGLE); b.SetIsAromatic(False)
    for a in r.GetAtoms(): a.SetIsAromatic(False); a.SetFormalCharge(0); a.SetNumExplicitHs(0); a.SetNoImplicit(False)
    m2=r.GetMol(); m2.UpdatePropertyCache(strict=False); Chem.GetSymmSSSR(m2); return m2
ok=True
def gate(name,cond,detail=""):
    global ok; print(("PASS " if cond else "FAIL ")+name+(f"  [{detail}]" if detail else "")); ok&=bool(cond)
for rec,(cid,lab) in SYS.items():
    print(f"=== {rec} {lab} -> {cid}")
    smi=st.loc[cid,"final_smiles"]; q=int(st.loc[cid,"net_charge"]); tmpl=Chem.MolFromSmiles(smi)
    pdb=Chem.MolFromPDBFile(RAW+f"{rec}_ligand_crystal.pdb",removeHs=False,sanitize=False,proximityBonding=False)
    gate("crystal file parsed, heavy atoms only",pdb is not None and all(a.GetAtomicNum()>1 for a in pdb.GetAtoms()),f"{pdb.GetNumAtoms()} atoms")
    cx=pdb.GetConformer().GetPositions()
    gate("heavy-atom count equals template",pdb.GetNumAtoms()==tmpl.GetNumHeavyAtoms(),f"{pdb.GetNumAtoms()} vs {tmpl.GetNumHeavyAtoms()}")
    rdDetermineBonds.DetermineConnectivity(pdb)
    mp=skel(pdb); mt=skel(tmpl)
    match=mt.GetSubstructMatch(mp)       # pdb atom i -> template atom? we need template atom k -> pdb atom
    m2=mp.GetSubstructMatch(mt)           # template atom k -> pdb atom m2[k]
    gate("skeleton (connectivity) match crystal<->template, all atoms",len(m2)==tmpl.GetNumHeavyAtoms(),f"{len(m2)} mapped")
    gate("elements agree for every mapped atom",all(pdb.GetAtomWithIdx(m2[k]).GetSymbol()==tmpl.GetAtomWithIdx(k).GetSymbol() for k in range(len(m2))))
    new=Chem.RWMol(tmpl); new.RemoveAllConformers(); cf=Chem.Conformer(tmpl.GetNumAtoms())
    for k,j in enumerate(m2): cf.SetAtomPosition(k,cx[j].tolist())
    cf.Set3D(True); new.AddConformer(cf,assignId=True)
    Chem.AssignStereochemistryFrom3D(new,replaceExistingTags=False)
    gate("stereo from crystal coordinates equals template stereo (isomeric SMILES)",Chem.MolToSmiles(Chem.RemoveHs(new))==Chem.MolToSmiles(tmpl),Chem.MolToSmiles(Chem.RemoveHs(new)))
    mh=Chem.AddHs(new,addCoords=True); heavy=[a.GetIdx() for a in mh.GetAtoms() if a.GetAtomicNum()>1]; before=mh.GetConformer().GetPositions()[heavy].copy()
    props=AllChem.MMFFGetMoleculeProperties(mh); gate("MMFF parameters available",props is not None)
    ff=AllChem.MMFFGetMoleculeForceField(mh,props)
    for i in heavy: ff.AddFixedPoint(i)
    conv=ff.Minimize(maxIts=5000); after=mh.GetConformer().GetPositions()
    gate("H relaxation converged",conv==0); gate("no heavy atom moved (max shift < 1e-4 A)",np.abs(after[heavy]-before).max()<1e-4,f"{np.abs(after[heavy]-before).max():.2e}")
    gate("heavy-atom coordinates equal crystal (max dev < 1e-3 A)",max(np.abs(after[k]-cx[m2[k]]).max() for k in range(len(m2)))<1e-3)
    gate("formal charge equals v2 net charge",Chem.GetFormalCharge(mh)==q,f"{Chem.GetFormalCharge(mh)} vs {q}")
    D=Chem.GetDistanceMatrix(mh); X=after; dm=np.linalg.norm(X[:,None]-X[None],axis=-1); iu=np.triu_indices(len(X),1); far=D[iu]>3
    gate("no non-bonded atom pair < 1.2 A",(dm[iu][far]>=1.2).all(),f"min {dm[iu][far].min():.2f}")
    mh.SetProp("_Name",f"{rec}_{cid}"); w=Chem.SDWriter(f"lig/{rec}.sdf"); w.write(mh); w.close()
    print(f"   wrote lig/{rec}.sdf  charge {q:+d}  atoms {mh.GetNumAtoms()}  {Chem.MolToSmiles(Chem.RemoveHs(mh))}")
print("\nALL LIGAND GATES PASSED" if ok else "\nLIGAND GATE FAILURE"); sys.exit(0 if ok else 1)
