import glob, os, numpy as np, pandas as pd, sys
sys.argv=[sys.argv[0],"nvs_res"]
exec(open("nvs_analyze.py").read().split("rows=[];poses={}")[0])   # reuse parsers
RECS=["4zloA","4zjiA","4zjiD","4zjjA"]
def load(v,d):
    out={}
    for r in RECS:
        for f in glob.glob(f"nvs_res/{v}/{d}/{r}/*_out.pdbqt"):
            out[(r,os.path.basename(f)[:-10])]=pdbqt_models(f)
    return out
inp={}
for v in ("base","v2"):
    for f in glob.glob(f"nvs_res/{v}/ligand_pdbqt/*.pdbqt"):
        inp[(v,os.path.basename(f)[:-6])]=[(l[77:79].strip(),np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])) for l in open(f) if l.startswith(("ATOM","HETATM"))]
def keys(v,l): return [tuple(np.round(x,3)) for t,x in inp[(v,l)] if t!="HD"]
def rms(va,ma,vb,mb,l):
    xa=np.array([x for _,x in heavy(ma["atoms"])]); xb=np.array([x for _,x in heavy(mb["atoms"])])
    ib={k:i for i,k in enumerate(keys(vb,l))}; p=[ib[k] for k in keys(va,l)]
    return float(np.sqrt(((xa-xb[p])**2).sum(1).mean()))
P={(v,s):load(v,d) for v in ("base","v2") for s,d in ((42,"dock"),(7,"dock_s7"))}
rows=[]
for (r,l) in P[("base",42)]:
    g=lambda v,s:P[(v,s)][(r,l)][0]
    rows.append(dict(ligand=l,receptor=r,
      seed_noise_base_dscore=g("base",7)["score"]-g("base",42)["score"], seed_noise_base_rmsd=rms("base",g("base",42),"base",g("base",7),l),
      seed_noise_v2_dscore=g("v2",7)["score"]-g("v2",42)["score"],       seed_noise_v2_rmsd=rms("v2",g("v2",42),"v2",g("v2",7),l),
      v2_vs_base_s7_dscore=g("v2",7)["score"]-g("base",7)["score"],      v2_vs_base_s7_rmsd=rms("base",g("base",7),"v2",g("v2",7),l),
      v2_vs_base_s42_dscore=g("v2",42)["score"]-g("base",42)["score"],   v2_vs_base_s42_rmsd=rms("base",g("base",42),"v2",g("v2",42),l)))
D=pd.DataFrame(rows); D.to_csv("nvs_res/nvs_noise_floor.csv",index=False)
pd.set_option("display.width",220)
ch=D[D.ligand.isin(["compound_1","compound_5","compound_11"])]; un=D[D.ligand.isin(["compound_13","compound_2","compound_3"])]
print("SAME-INPUT seed noise (seed 7 vs 42, identical ligand files) over all 48 runs:")
for c in ("seed_noise_base_dscore","seed_noise_v2_dscore"): print(f"   {c}: mean |d| {D[c].abs().mean():.3f}, max |d| {D[c].abs().max():.3f}")
for c in ("seed_noise_base_rmsd","seed_noise_v2_rmsd"): print(f"   {c}: median {D[c].median():.2f} A, runs with pose moved > 2 A: {(D[c]>2).sum()} of {len(D)}")
print("\nv2 vs base, protonation-changed compounds (c1,c5,c11), per seed:")
print(ch[["ligand","receptor","v2_vs_base_s42_dscore","v2_vs_base_s42_rmsd","v2_vs_base_s7_dscore","v2_vs_base_s7_rmsd","seed_noise_base_dscore","seed_noise_base_rmsd"]].round(2).to_string(index=False))
print("\nv2 vs base for unchanged inputs c13,c2,c3 (must be zero): max |dscore| %.4f, max rmsd %.4f"%(un.v2_vs_base_s42_dscore.abs().max(),un.v2_vs_base_s42_rmsd.max()))
