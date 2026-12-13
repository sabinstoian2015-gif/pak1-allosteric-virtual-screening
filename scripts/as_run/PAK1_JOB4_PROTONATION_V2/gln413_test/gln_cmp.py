import glob, os, numpy as np, pandas as pd
from scipy.stats import spearmanr
P="<PROJECT_ROOT>/"
def models(p):
    M=[];c=None
    for l in open(p):
        if l.startswith("MODEL"): c=dict(s=None,a=[])
        elif l.startswith("REMARK VINA RESULT"): c["s"]=float(l.split()[3])
        elif l.startswith(("ATOM","HETATM")): c["a"].append((l[77:79].strip(),np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])))
        elif l.startswith("ENDMDL"): M.append(c)
    return M
def load(t):
    d={}
    for f in glob.glob(f"out_{t}/*_out.pdbqt"): d[os.path.basename(f)[:-10]]=models(f)
    return d
R,U=load("repaired"),load("unrepaired"); sel=pd.read_csv("selection.csv").set_index("ligand_id")
ids=sorted(set(R)&set(U)); print("ligands docked in both:",len(ids),"| repaired",len(R),"unrepaired",len(U))
heavy=lambda m:np.array([x for t,x in m["a"] if t!="HD"])
rows=[]
for i in ids:
    a,b=heavy(R[i][0]),heavy(U[i][0]); rows.append(dict(id=i,sr=R[i][0]["s"],su=U[i][0]["s"],rmsd=float(np.sqrt(((a-b)**2).sum(1).mean())),grp=sel.grp.get(i,"NVS")))
D=pd.DataFrame(rows); D["d"]=D.su-D.sr
# sanity: repaired redock vs Job 4 recorded
rec=sel.vina_4zjiD; m=D[D.grp!="NVS"].set_index("id"); dd=(m.sr-rec.reindex(m.index)).abs()
print("\n[1] sanity: repaired redock vs Job 4 recorded 4zjiD score: n=%d  max|diff| %.3f  mean|diff| %.4f  identical(<5e-4): %d"%(len(dd),dd.max(),dd.mean(),int((dd<5e-4).sum())))
L=D[D.grp!="NVS"]
print("\n[2] unrepaired - repaired top score (kcal/mol), 300 library compounds:  mean %.3f  median %.3f  sd %.3f  min %.2f  max %.2f"%(L.d.mean(),L.d.median(),L.d.std(),L.d.min(),L.d.max()))
print("    |diff|>0.5: %d   |diff|>1.0: %d   unrepaired better (more negative): %d   worse: %d"%((L.d.abs()>0.5).sum(),(L.d.abs()>1).sum(),(L.d<-0.05).sum(),(L.d>0.05).sum()))
for g,x in L.groupby("grp"): print("    %-9s mean diff %+.3f  mean|diff| %.3f"%(g,x.d.mean(),x.d.abs().mean()))
print("    Spearman rho repaired vs unrepaired scores: %.3f"%spearmanr(L.sr,L.su)[0])
top=lambda col,n:set(L.nsmallest(n,col).id); 
for n in (50,100,150): print("    top-%d overlap (of the 300): %d"%(n,len(top('sr',n)&top('su',n))))
print("\n[3] top-pose RMSD repaired vs unrepaired (heavy atoms, identical input): median %.2f A; >2 A: %d of %d (%.0f%%); >5 A: %d"%(L.rmsd.median(),(L.rmsd>2).sum(),len(L),100*(L.rmsd>2).mean(),(L.rmsd>5).sum()))
# Gln413 side chain atoms in the unrepaired receptor
q=[(l[12:16].strip(),np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])) for l in open("<PROJECT_ROOT>/PAK1_JOB4_RERUN_PACKAGE/02_receptors_dockprep/4zjiD_UNREPAIRED_gln413_clash.pdbqt") if l.startswith("ATOM") and l[17:20]=="GLN" and int(l[22:26])==167 and l[12:16].strip() in("CG","CD","OE1","NE2","CB")]
print("\n[4] unrepaired Gln413 side-chain atoms found:",[n for n,_ in q])
side=[x for n,x in q if n in("CG","CD","OE1","NE2")]
dmin=[]; 
for i in L.id: 
    h=heavy(R[i][0]); hu=heavy(U[i][0])
    dmin.append((min(np.linalg.norm(hu[:,None]-np.array(side)[None],axis=-1).min(),99), min(np.linalg.norm(h[:,None]-np.array(side)[None],axis=-1).min(),99)))
dm=np.array(dmin); L=L.assign(dmin_un=dm[:,0],dmin_rep_pose=dm[:,1])
print("    unrepaired-receptor top poses: min distance to the invented Gln413 side-chain atoms: <2.5 A (clash) %d | 2.5-3.5 A (contact) %d | >3.5 A %d"%((L.dmin_un<2.5).sum(),((L.dmin_un>=2.5)&(L.dmin_un<3.5)).sum(),(L.dmin_un>=3.5).sum()))
print("    repaired-receptor top poses placed where the side chain WOULD be: <2.5 A %d | <3.5 A %d (of 300)"%((L.dmin_rep_pose<2.5).sum(),(L.dmin_rep_pose<3.5).sum()))
print("\n[5] six Novartis compounds, 4zjiD:"); print(D[D.grp=="NVS"][["id","sr","su","d","rmsd"]].round(2).rename(columns={"sr":"repaired","su":"unrepaired","d":"unrep-rep","rmsd":"pose RMSD A"}).to_string(index=False))
D.to_csv("gln_compare.csv",index=False)
