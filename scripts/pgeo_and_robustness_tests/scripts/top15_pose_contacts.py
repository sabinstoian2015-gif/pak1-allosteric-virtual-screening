import numpy as np, pandas as pd, collections
from rdkit import Chem
B="<PROJECT_ROOT>/PAK1_TOP15_V3_poses_and_receptors/figure_ready/"
RECS=["4zloA","4zjiA","4zjiD","4zjjA"]
REF={299:'Lys299',315:'Glu315',319:'Met319',328:'Val328',344:'Met344',406:'Thr406',407:'Asp407',408:'Phe408'}
def rec_atoms(r):
    A=[]
    for l in open(f"{B}{r}_receptor_4zloAframe_realnumbering.pdb"):
        if l.startswith("ATOM"):
            el=(l[76:78].strip() or l[12:16].strip()[0])
            if el=='H': continue
            A.append((int(l[22:26]),l[17:20].strip(),l[12:16].strip(),np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])))
    return A
t=pd.read_csv("top15_profile.csv")
ids=list(t.ligand_id)
res={}
for r in RECS:
    A=rec_atoms(r)
    xyz=np.array([a[3] for a in A]); rn=np.array([a[0] for a in A]); an=np.array([a[2] for a in A])
    sup=Chem.SDMolSupplier(f"{B}top15_V3_{r}_poses_4zloAframe.sdf",removeHs=False)
    mols=[m for m in sup]; assert len(mols)==15
    for lid,m in zip(ids,mols):
        conf=m.GetConformer(); P=np.array([list(conf.GetAtomPosition(i)) for i in range(m.GetNumAtoms())])
        D=np.linalg.norm(P[:,None]-xyz[None],axis=2)
        def contacts(atom_idx,cut=4.0):
            out=set()
            for ai in atom_idx:
                for j in np.where(D[ai]<cut)[0]:
                    if rn[j] in REF: out.add(int(rn[j]))
            return out
        heavy=[a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum()>1]
        allc=contacts(heavy)
        # halogenated aromatic ring(s): ring atoms of rings bearing F/Cl/Br + the halogen
        ri=m.GetRingInfo(); hal=[a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() in('F','Cl','Br','I')]
        ringatoms=set(hal)
        for h in hal:
            nb=m.GetAtomWithIdx(h).GetNeighbors()[0].GetIdx()
            for ring in ri.AtomRings():
                if nb in ring: ringatoms|=set(ring)
        halc=contacts(sorted(ringatoms)) if hal else set()
        # donors: N/O with at least one H (explicit H in SDF? check) -> use implicit count via heavy-atom degree fallback
        donors=[a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() in('N','O') and a.GetTotalNumHs()>0]
        glu_O=[j for j in range(len(an)) if rn[j]==315 and an[j] in('OE1','OE2')]
        lys_N=[j for j in range(len(an)) if rn[j]==299 and an[j]=='NZ']
        dglu=min((D[d,glu_O].min() for d in donors),default=np.nan) if donors and glu_O else np.nan
        dlys=min((D[d,lys_N].min() for d in donors),default=np.nan) if donors and lys_N else np.nan
        res[(lid,r)]=dict(all=allc,hal=halc,dglu=dglu,dlys=dlys,nhal=len(hal))
print("sanity: ligand H atoms present in SDF?", Chem.SDMolSupplier(f"{B}top15_V3_4zloA_poses_4zloAframe.sdf",removeHs=False)[0].GetNumAtoms(), "atoms; total Hs on atom0 record:", sum(a.GetTotalNumHs() for a in Chem.SDMolSupplier(f"{B}top15_V3_4zloA_poses_4zloAframe.sdf",removeHs=False)[0].GetAtoms()))
print("\nHALOGENATED RING contacts (<=4.0 A) with the 8 reference residues, per compound over the 4 receptors (n of 4 poses):")
halids=[l for l in ids if res[(l,'4zloA')]['nhal']>0]
tot=collections.Counter(); 
for l in halids:
    c=collections.Counter()
    for r in RECS:
        for x in res[(l,r)]['hal']: c[REF[x]]+=1
    print(f"  {l:10s} "+", ".join(f"{k} {v}" for k,v in sorted(c.items(), key=lambda kv:-kv[1])))
    for k,v in c.items(): tot[k]+= (1 if v>0 else 0)
print("  compounds (of 9 halogenated) whose halogenated ring contacts the residue in >=1 of 4 poses:",{k:tot.get(k,0) for k in REF.values()})
print("\nResidues contacted (<=4.0 A, any ligand atom) in >=1 of the 4 receptor poses, n compounds of 15:")
cc=collections.Counter()
for l in ids:
    s=set().union(*[res[(l,r)]['all'] for r in RECS])
    for x in s: cc[REF[x]]+=1
print({k:cc.get(k,0) for k in REF.values()})
print("\nDonor (N/O with H) distance to Glu315 carboxylate O / Lys299 NZ, min over the 4 poses (A) [H counted on the SDF molecule]:")
for l in ids:
    dg=min(res[(l,r)]['dglu'] for r in RECS); dl=min(res[(l,r)]['dlys'] for r in RECS)
    ng=sum(res[(l,r)]['dglu']<=3.6 for r in RECS); nl=sum(res[(l,r)]['dlys']<=4.0 for r in RECS)
    print(f"  {l:10s} Glu315 min {dg:4.1f} ({ng}/4 poses <=3.6)   Lys299 NZ min {dl:4.1f} ({nl}/4 poses <=4.0)")
