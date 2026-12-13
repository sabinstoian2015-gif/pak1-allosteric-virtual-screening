import numpy as np, sys
J = {"4zloA":("4loA_receptor_clean.pdbqt","4zloAdockprep.pdb"),"4zjiA":("4ziA_receptor_clean.pdbqt","4zjiAdockprep.pdb"),"4zjiD":("4ziD_receptor_clean.pdbqt","4zjiDdockprepglnchangedtoala.pdb"),"4zjjA":("4zjA_receptor_clean.pdbqt","4zjjAdockprep.pdb")}
def rd(p):
    d={}
    for l in open(p):
        if l.startswith("ATOM") and not l[12:16].strip().startswith("H"): d[(l[21],int(l[22:26]),l[12:16].strip())]=(l[17:20],np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])]))
    return d
for r,(a,b) in J.items():
    A=rd(f"/root/molgpka/noH_exh125/receptors_noH/{a}"); B=rd(f"/root/molgpka/receptors_pdb/{b}")
    common=set(A)&set(B); dev=[np.linalg.norm(A[k][1]-B[k][1]) for k in common]; resdiff=sum(1 for k in common if A[k][0]!=B[k][0])
    onlyA=len(set(A)-set(B)); onlyB=len(set(B)-set(A))
    print(f"{r}: noH heavy atoms {len(A)}, H-set heavy atoms {len(B)}, common {len(common)}, only-in-noH {onlyA}, only-in-H {onlyB}, resname mismatches {resdiff}, coordinate deviation max {max(dev):.3f} A mean {np.mean(dev):.4f} A")
