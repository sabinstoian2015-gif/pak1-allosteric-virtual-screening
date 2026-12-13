import glob, os, sys, numpy as np, pandas as pd
from scipy.stats import spearmanr
sys.argv=[sys.argv[0],"nvs_res"]
exec(open("nvs_analyze.py").read().split("rows=[];poses={}")[0])
IC={"compound_3":5.2,"compound_2":18,"compound_13":190,"compound_11":323,"compound_5":900,"compound_1":12000}
rec=["4zloA","4zjiA","4zjiD","4zjjA"]
def top(v,d):
    o={}
    for r in rec:
        for f in glob.glob(f"nvs_res/{v}/{d}/{r}/*_out.pdbqt"): o[(r,os.path.basename(f)[:-10])]=pdbqt_models(f)
    return o
own={("compound_1","4zloA"):"4zloA",("compound_11","4zjiA"):"4zjiA",("compound_11","4zjiD"):"4zjiD",("compound_2","4zjjA"):"4zjjA"}
print("own-receptor top-pose RMSD to crystal ligand (A), element-wise matching:")
print("   %-12s %-6s %8s %8s %8s %8s"%("ligand","rec","base s42","v2 s42","base s7","v2 s7"))
T={(v,s):top(v,d) for v in("base","v2") for s,d in((42,"dock"),(7,"dock_s7"))}
for (l,r),k in own.items():
    cr=crystal(P+f"PAK1_JOB4_POTENCY_EXTRA/vinaxb_six_raw/raw_crystal/{k}_ligand_crystal.pdb")
    print("   %-12s %-6s "%(l,r)+" ".join("%8.2f"%hung(heavy(T[(v,s)][(r,l)][0]["atoms"]),cr) for v,s in(("base",42),("v2",42),("base",7),("v2",7))))
print("\nSpearman rho of docking score vs potency (n=6; +1 = perfect; NOT significant at n=6):")
p=pd.Series({k:-np.log10(v) for k,v in IC.items()})
for (v,s) in (("base",42),("v2",42),("base",7),("v2",7)):
    sc=pd.DataFrame({(l,r):T[(v,s)][(r,l)][0]["score"] for (r,l) in T[(v,s)]},index=[0]).T.reset_index(); sc.columns=["ligand","receptor","score"]
    pv=sc.pivot(index="ligand",columns="receptor",values="score")
    mean=pv.mean(axis=1); best=pv.min(axis=1)
    f=lambda x: spearmanr(-x[p.index],p)[0]
    print(f"   {v:4s} seed {s:2d}: ensemble mean {f(mean):+.2f} | best receptor {f(best):+.2f} | "+" ".join(f"{r} {f(pv[r]):+.2f}" for r in rec))
