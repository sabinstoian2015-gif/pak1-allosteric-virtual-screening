import numpy as np, sys
O="<PROJECT_ROOT>/PAK1_TOP15_V3_poses_and_receptors/"
RECS=['4zloA','4zjiA','4zjiD','4zjjA']
exp={299:'LYS',315:'GLU',319:'MET',328:'VAL',344:'MET',406:'THR',407:'ASP',408:'PHE'}
def pdb(p):
    d=[]
    for l in open(p):
        if l.startswith('ATOM'): d.append((l[12:16].strip(),l[17:20],int(l[22:26]),l[21],np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])]),l[76:78].strip()))
    return d
def sdf(p):
    out=[];cur=[]
    for l in open(p):
        cur.append(l.rstrip('\n'))
        if l.startswith('$$$$'):
            n=int(cur[3][:3]); out.append((cur[0],np.array([[float(cur[4+i][0:10]),float(cur[4+i][10:20]),float(cur[4+i][20:30])] for i in range(n)]),cur[4+n:]))
            cur=[]
    return out
ok=True
ref={ (a[2]):a[4] for a in pdb(O+"figure_ready/4zloA_receptor_4zloAframe_realnumbering.pdb") if a[0]=='CA'}
for rec in RECS:
    new=pdb(O+f"figure_ready/{rec}_receptor_4zloAframe_realnumbering.pdb")
    nat=pdb(O+"receptors/"+{'4zloA':'4zloAdockprep.pdb','4zjiA':'4zjiAdockprep.pdb','4zjiD':'4zjiDdockprepglnchangedtoala.pdb','4zjjA':'4zjjAdockprep.pdb'}[rec])
    assert len(new)==len(nat)
    off={'4zloA':248}.get(rec,246)
    assert all(a[2]==b[2]+off and a[0]==b[0] and a[1]==b[1] and a[3]==b[3] for a,b in zip(new,nat))
    # internal geometry preserved (rigid): pairwise distances of a subset
    idx=np.arange(0,len(new),37); A=np.array([new[i][4] for i in idx]);Bn=np.array([nat[i][4] for i in idx])
    dd=np.abs(np.linalg.norm(A[:,None]-A[None],axis=2)-np.linalg.norm(Bn[:,None]-Bn[None],axis=2)).max()
    res={}
    for a in new:
        res[a[2]]=a[1]
    miss=[(k,v,res.get(k)) for k,v in exp.items() if res.get(k)!=v]
    ca={a[2]:a[4] for a in new if a[0]=='CA'}
    com=sorted(set(ca)&set(ref)); d=np.array([np.linalg.norm(ca[k]-ref[k]) for k in com])
    core=np.sort(d)[:int(0.75*len(d))]
    print(f"{rec}: rigid dev {dd:.4f}  key-residue mismatches {miss}  chain {set(a[3] for a in new)}  res {min(res)}-{max(res)}  CA common {len(com)} RMSD all {np.sqrt((d**2).mean()):.2f}  best-75% {np.sqrt((core**2).mean()):.2f}")
    if dd>1e-2 or miss: ok=False
    # poses
    fr=sdf(O+f"figure_ready/top15_V3_{rec}_poses_4zloAframe.sdf"); nt=sdf(O+f"top15_V3_{rec}_poses.sdf")
    P=np.array([a[4] for a in new if a[5]!='H'])
    key=np.array([a[4] for a in new if a[2] in exp and a[5]!='H'])
    mins=[];kc=[]
    for (n1,x1,r1),(n2,x2,r2) in zip(fr,nt):
        assert n1==n2 and r1[:r1.index("M  END")+1]==r2[:r2.index("M  END")+1] and x1.shape==x2.shape
        d=np.linalg.norm(x1[:,None]-P[None],axis=2); mins.append(d.min())
        kc.append(int((np.linalg.norm(x1[:,None]-key[None],axis=2).min(axis=0)<4.0).sum()))
        # intra-ligand geometry identical
        i,j=np.triu_indices(len(x1),1)
        assert np.abs(np.linalg.norm(x1[i]-x1[j],axis=1)-np.linalg.norm(x2[i]-x2[j],axis=1)).max()<2e-3
    print(f"   poses: 15, min lig-rec dist {min(mins):.2f} A, key-residue heavy atoms within 4 A (per pose) min {min(kc)} median {int(np.median(kc))}")
    if min(mins)<2.2 or min(kc)<3: ok=False
print("FIGURE SET OK" if ok else "FIGURE SET PROBLEM")
