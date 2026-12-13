import glob, os, numpy as np, pandas as pd
exec(open("gln_cmp.py").read().split("R,U=load")[0])
sel=pd.read_csv("selection.csv").set_index("ligand_id"); R=load("repaired")
rows=[]
for i in sel.index:
    f=f"job4x/full_out/4zjiD/{i}_out.pdbqt"
    if not os.path.exists(f): continue
    m4=models(f); a=heavy_(m4[0]) if False else np.array([x for t,x in m4[0]["a"] if t!="HD"]); b=np.array([x for t,x in R[i][0]["a"] if t!="HD"])
    rows.append(dict(id=i,grp=sel.grp[i],job4=m4[0]["s"],redock=R[i][0]["s"],rmsd=float(np.sqrt(((a-b)**2).sum(1).mean()))))
N=pd.DataFrame(rows); N["d"]=N.redock-N.job4
print("compared with the original Job 4 poses:",len(N))
print("SAME receptor, same settings, different batch/search (noise floor):")
print("   score redock - Job4: mean %.3f, mean|d| %.3f, 95th pct |d| %.2f, max %.2f"%(N.d.mean(),N.d.abs().mean(),N.d.abs().quantile(.95),N.d.abs().max()))
for g,x in N.groupby("grp"): print("   %-9s mean(redock-Job4) %+.3f  (selection on the Job 4 score inflates top150)"%(g,x.d.mean()))
print("   pose RMSD redock vs Job 4: median %.2f A; >2 A: %d of %d (%.0f%%); >5 A: %d"%(N.rmsd.median(),(N.rmsd>2).sum(),len(N),100*(N.rmsd>2).mean(),(N.rmsd>5).sum()))
N.to_csv("gln_noise.csv",index=False)
