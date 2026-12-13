import numpy as np, csv
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
B="<PROJECT_ROOT>/"; O=B+"PAK1_TOP15_V3_poses_and_receptors/"
RECS=['4zloA','4zjiA','4zjiD','4zjjA']
# expected bond-length windows (A) by element pair/order class: generous sanity bounds
def okbond(a,b,d,o):
    s=tuple(sorted((a,b)))
    lo,hi={('C','C'):(1.17,1.60),('C','N'):(1.10,1.55),('C','O'):(1.15,1.50),('C','S'):(1.55,1.90),('C','F'):(1.25,1.45),('C','Cl'):(1.65,1.85),('C','Br'):(1.80,2.05),('N','N'):(1.10,1.50),('N','O'):(1.15,1.50),('N','S'):(1.55,1.80),('O','S'):(1.35,1.60),('O','O'):(1.2,1.5)}.get(s,(1.0,2.2))
    return lo<=d<=hi
nbad=0;tot=0;ring_bad=0;nr=0
ref=None
for rec in RECS:
    sup=Chem.SDMolSupplier(O+f"top15_V3_{rec}_poses.sdf",removeHs=False,sanitize=True)
    mols=[m for m in sup]; assert len(mols)==15 and all(m is not None for m in mols),(rec,[m is None for m in mols])
    for m in mols:
        tot+=1; name=m.GetProp('ligand_id')
        smi=m.GetProp('smiles_docked_state'); ref=Chem.MolFromSmiles(smi)
        # formula (heavy atoms), formal charge, graph identity incl. bond orders, vs the SMILES of the docked state
        a=Chem.RemoveHs(m)
        same=(rdMolDescriptors.CalcMolFormula(a)==rdMolDescriptors.CalcMolFormula(Chem.RemoveHs(ref)) and a.HasSubstructMatch(Chem.RemoveHs(ref)) and Chem.RemoveHs(ref).HasSubstructMatch(a)
              and Chem.GetFormalCharge(a)==int(m.GetProp('net_charge_docked_state')))
        # chirality / double-bond stereo recovered from 3D must equal SMILES stereo where the SMILES specifies it
        b=Chem.Mol(a); Chem.AssignStereochemistryFrom3D(b)
        ss=Chem.MolToSmiles(Chem.RemoveHs(ref)); s3=Chem.MolToSmiles(b)
        stereo_ok = (ss==s3) or ('@' not in ss and '/' not in ss)
        conf=a.GetConformer()
        for bd in a.GetBonds():
            i,j=bd.GetBeginAtomIdx(),bd.GetEndAtomIdx(); d=np.linalg.norm(np.array(conf.GetAtomPosition(i))-np.array(conf.GetAtomPosition(j)))
            if not okbond(a.GetAtomWithIdx(i).GetSymbol(),a.GetAtomWithIdx(j).GetSymbol(),d,bd.GetBondTypeAsDouble()): nbad+=1; print("odd bond",name,rec,a.GetAtomWithIdx(i).GetSymbol(),a.GetAtomWithIdx(j).GetSymbol(),round(d,2))
        # aromatic rings planar
        ri=a.GetRingInfo()
        for r in ri.AtomRings():
            if all(a.GetAtomWithIdx(x).GetIsAromatic() for x in r):
                P=np.array([list(conf.GetAtomPosition(x)) for x in r]); c=P-P.mean(0); sv=np.linalg.svd(c)[1][-1]/np.sqrt(len(r)); nr+=1
                if sv>0.08: ring_bad+=1; print("nonplanar ring",name,rec,round(sv,3))
        # no intra-ligand clash between non-bonded heavy atoms separated by >3 bonds
        D=Chem.GetDistanceMatrix(a); X=np.array([list(conf.GetAtomPosition(x)) for x in range(a.GetNumAtoms())])
        dd=np.linalg.norm(X[:,None]-X[None],axis=2); mask=D>3; mn=dd[mask].min() if mask.any() else 9
        if not same or not stereo_ok or mn<2.6: print("PROBLEM",name,rec,"graph/formula/charge ok:",same,"stereo ok:",stereo_ok,"min nonbonded",round(mn,2))
print(f"60 poses parsed+sanitised by RDKit: {tot}; unusual bond lengths: {nbad}; aromatic rings checked {nr}, non-planar {ring_bad}")
