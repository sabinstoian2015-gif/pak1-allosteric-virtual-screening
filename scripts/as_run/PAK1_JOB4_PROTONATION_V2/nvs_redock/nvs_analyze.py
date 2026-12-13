import re, glob, os, sys, numpy as np, pandas as pd
from scipy.optimize import linear_sum_assignment
P="<PROJECT_ROOT>/"
R=sys.argv[1]   # local copy of nvs results
RECS=["4zloA","4zjiA","4zjiD","4zjjA"]
BOX={"4zloA":(42.569,4.944,-16.727),"4zjiA":(-31.938,47.232,14.324),"4zjiD":(21.239,9.624,39.401),"4zjjA":(12.890,45.403,43.635)}
def pdbqt_models(p):
    models=[];cur=None
    for l in open(p):
        if l.startswith("MODEL"): cur=dict(score=None,atoms=[])
        elif l.startswith("REMARK VINA RESULT"): cur["score"]=float(l.split()[3])
        elif l.startswith(("ATOM","HETATM")): cur["atoms"].append((l[77:79].strip(),np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])))
        elif l.startswith("ENDMDL"): models.append(cur)
    return models
def heavy(a): return [(t,x) for t,x in a if t!="HD"]
def elem(t): return {"A":"C","NA":"N","OA":"O","SA":"S","HD":"H"}.get(t,t)
def hung(A,B):  # element-wise optimal matching RMSD (optimistic for symmetric groups)
    ea=[elem(t) for t,_ in A]; eb=[elem(t) for t,_ in B]
    if sorted(ea)!=sorted(eb): return np.nan
    XA=np.array([x for _,x in A]); XB=np.array([x for _,x in B]); tot=0
    for e in set(ea):
        ia=[i for i,v in enumerate(ea) if v==e]; ib=[i for i,v in enumerate(eb) if v==e]
        D=((XA[ia][:,None,:]-XB[ib][None,:,:])**2).sum(-1); r,c=linear_sum_assignment(D); tot+=D[r,c].sum()
    return float(np.sqrt(tot/len(A)))
def crystal(path):
    out=[]
    for l in open(path):
        if l.startswith(("ATOM","HETATM")):
            e=(l[76:78].strip() or l[12:16].strip()[0]).upper(); e={"CL":"Cl","BR":"Br"}.get(e,e)
            if e!="H": out.append((e,np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])))
    return out
rows=[];poses={}
for v in ("base","v2"):
    for r in RECS:
        for f in sorted(glob.glob(f"{R}/{v}/dock/{r}/*_out.pdbqt")):
            lig=os.path.basename(f).replace("_out.pdbqt",""); m=pdbqt_models(f)
            poses[(v,r,lig)]=m
            top=m[0]; hx=np.array([x for _,x in heavy(top["atoms"])]); cen=hx.mean(0); b=np.array(BOX[r])
            rows.append(dict(set=v,receptor=r,ligand=lig,n_modes=len(m),top_score=top["score"],scores_monotonic=all(m[i]["score"]<=m[i+1]["score"]+1e-9 for i in range(len(m)-1)),
                             centroid_to_boxcentre=float(np.linalg.norm(cen-b)),inside_box=bool(np.all(np.abs(hx-b)<=12.5))))
D=pd.DataFrame(rows); D.to_csv(f"{R}/nvs_dock_scores.csv",index=False)
print("pairs per set:",D.groupby("set").size().to_dict(),"| expected 24 each")
print("all scores negative:",bool((D.top_score<0).all()),"| all atoms inside box:",bool(D.inside_box.all()),"| scores sorted in every file:",bool(D.scores_monotonic.all()))
print("score range %.2f .. %.2f ; centroid-to-box-centre max %.1f A"%(D.top_score.min(),D.top_score.max(),D.centroid_to_boxcentre.max()))
# 1. reproducibility vs earlier Job-4 six-compound run (unidock, rec_set H, exh16, seed 42)
old=pd.read_csv(P+"PAK1_JOB4_POTENCY_EXTRA/vinaxb_six_raw/vinaxb_work/six_dock_results.csv")
old=old[(old.engine=="unidock")&(old.rec_set=="H")&(old.ligand.str.match(r"^c\d+$"))].copy()
old["ligand"]="compound_"+old.ligand.str[1:]
m=D[D.set=="base"].merge(old[["ligand","receptor","top_score"]],on=["ligand","receptor"],suffixes=("","_earlier"))
m["diff"]=m.top_score-m.top_score_earlier
print("\n[1] baseline rerun vs earlier six_dock_results (same states): n=%d, max |diff| = %.3f, mean diff = %.4f, identical to 3 d.p.: %d"%(len(m),m["diff"].abs().max(),m["diff"].mean(),int((m["diff"].abs()<5e-4).sum())))
print(m.sort_values("diff",key=abs,ascending=False).head(4)[["ligand","receptor","top_score","top_score_earlier","diff"]].to_string(index=False))
# 2. v2 vs base
w=D.pivot_table(index=["ligand","receptor"],columns="set",values="top_score").reset_index(); w["d_v2_minus_base"]=w.v2-w.base
print("\n[2] v2 - baseline top score (kcal/mol):"); print(w.pivot(index="ligand",columns="receptor",values="d_v2_minus_base").round(3).to_string())
# 3. pose agreement v2 vs base (same input heavy atoms; map by input coordinates)
def inp(v,l):
    return [(("N" if False else t),x) for t,x in [(x[0],x[1]) for x in pdbqt_models.__globals__["_inp"][(v,l)]]]
_inp={}
for v in ("base","v2"):
    for f in glob.glob(f"{R}/{v}/ligand_pdbqt/*.pdbqt"):
        _inp[(v,os.path.basename(f)[:-6])]=[(l[77:79].strip(),np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])) for l in open(f) if l.startswith(("ATOM","HETATM"))]
def hmap(v,l):  # heavy atom index in output (heavy order) -> key by input coordinates
    heavy_in=[x for t,x in _inp[(v,l)] if t!="HD"]; return [tuple(np.round(x,3)) for x in heavy_in]
out=[]
for (v,r,l),mm in poses.items():
    if v!="base": continue
    mb=mm[0]; mv=poses[("v2",r,l)][0]
    kb=hmap("base",l); kv=hmap("v2",l)
    xb=np.array([x for _,x in heavy(mb["atoms"])]); xv=np.array([x for _,x in heavy(mv["atoms"])])
    idx={k:i for i,k in enumerate(kv)}; perm=[idx[k] for k in kb]
    out.append(dict(ligand=l,receptor=r,rmsd_v2_vs_base_heavy=float(np.sqrt(((xb-xv[perm])**2).sum(1).mean()))))
O=pd.DataFrame(out); print("\n[3] RMSD of top pose, v2 vs baseline (heavy atoms, exact atom mapping), A:"); print(O.pivot(index="ligand",columns="receptor",values="rmsd_v2_vs_base_heavy").round(2).to_string())
# 4. own-receptor RMSD to the crystal ligand
own={("compound_1","4zloA"):"4zloA",("compound_11","4zjiA"):"4zjiA",("compound_11","4zjiD"):"4zjiD",("compound_2","4zjjA"):"4zjjA"}
print("\n[4] top-pose RMSD to the crystal ligand in its own receptor (element-wise optimal matching, optimistic for symmetric groups), A:")
for (l,r),k in own.items():
    cr=crystal(P+f"PAK1_JOB4_POTENCY_EXTRA/vinaxb_six_raw/raw_crystal/{k}_ligand_crystal.pdb")
    for v in ("base","v2"):
        pos=poses[(v,r,l)]; best=min(hung(heavy(p["atoms"]),cr) for p in pos); top=hung(heavy(pos[0]["atoms"]),cr)
        print(f"   {l:12s} {r}  {v:4s} top pose {top:.2f}  best of {len(pos)} modes {best:.2f}  (crystal heavy atoms {len(cr)})")
