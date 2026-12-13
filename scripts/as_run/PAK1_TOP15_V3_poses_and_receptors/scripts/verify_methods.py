import numpy as np, subprocess, re, os, csv, sys, tempfile
from scipy.optimize import linear_sum_assignment
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
S=sys.argv[1]; B="<PROJECT_ROOT>/"
O=B+"PAK1_TOP15_V3_poses_and_receptors/"; VINA=S+"/cenv/bin/vina"
RECS=['4zloA','4zjiA','4zjiD','4zjjA']
PQT={r:O+"receptors/"+f for r,f in {'4zloA':'4zloA_receptor_H.pdbqt','4zjiA':'4zjiA_receptor_H.pdbqt','4zjiD':'4zjiD_Gln413Ala_receptor_H.pdbqt','4zjjA':'4zjjA_receptor_H.pdbqt'}.items()}
EL={'A':'C','C':'C','N':'N','NA':'N','OA':'O','SA':'S','S':'S','F':'F','Cl':'Cl','Br':'Br','I':'I','P':'P','HD':'H','H':'H','NS':'N','OS':'O'}
tab={x['ligand_id']:x for x in csv.DictReader(open(B+"job4alternate ranking consensus V3 mmgbsa/ranking_consensus.csv"))}
def pqt_model1(p):
    atoms=[];score=None;inm=False
    for l in open(p):
        if l.startswith('MODEL'):
            if inm: break
            inm=True
        if l.startswith('REMARK VINA RESULT') and score is None: score=float(l.split()[3])
        if l.startswith(('ATOM','HETATM')):
            t=l[77:79].strip() if len(l)>77 else l.split()[-1]
            atoms.append((EL[t],np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])]),l.rstrip('\n')))
        if l.startswith('ENDMDL'): break
    return atoms,score
def sdf(p):
    out=[];cur=[]
    for l in open(p):
        cur.append(l.rstrip('\n'))
        if l.startswith('$$$$'):
            n=int(cur[3][:3])
            out.append(('\n'.join(cur),cur[0],n,[(cur[4+i][31:34].strip(),np.array([float(cur[4+i][0:10]),float(cur[4+i][10:20]),float(cur[4+i][20:30])])) for i in range(n)]))
            cur=[]
    return out
def vscore(rec,lig):
    xyz=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in open(lig) if l.startswith(('ATOM','HETATM'))]); c=xyz.mean(0)
    r=subprocess.run([VINA,"--receptor",PQT[rec],"--ligand",lig,"--score_only","--center_x","%.3f"%c[0],"--center_y","%.3f"%c[1],"--center_z","%.3f"%c[2],"--size_x","40","--size_y","40","--size_z","40"],capture_output=True,text=True)
    m=re.search(r"Estimated Free Energy of Binding\s*:\s*(-?[\d.]+)",r.stdout); 
    return float(m.group(1)) if m else None
ok=True; maxA=0; perm=0; dsc=[]; dtool=[]; tmp=tempfile.mkdtemp(dir=S)
for rec in RECS:
    for blk,name,n,atoms in sdf(O+f"top15_V3_{rec}_poses.sdf"):
        f=f"{S}/vp/full_out/{rec}/{name}_out.pdbqt"
        pa,sc=pqt_model1(f)
        heavy=[a for a in pa if a[0]!='H']
        # METHOD A: coordinates vs raw docking output (element-wise optimal assignment)
        assert len(heavy)==n,(name,rec,len(heavy),n)
        D=np.linalg.norm(np.array([a[1] for a in heavy])[:,None]-np.array([a[1] for a in atoms])[None],axis=2)
        mask=np.array([[h[0]!=s[0] for s in atoms] for h in heavy]); D2=np.where(mask,1e6,D)
        ri,ci=linear_sum_assignment(D2); dev=D2[ri,ci].max(); maxA=max(maxA,dev)
        if not (ci==np.arange(n)).all(): perm+=1
        if dev>2e-3: ok=False; print("FAIL A",name,rec,dev)
        # METHOD B1: Vina on the original pdbqt reproduces its own REMARK score (checks receptor file + tool)
        m1=f"{tmp}/{name}_{rec}_m1.pdbqt"; txt=open(f).read(); txt=txt[:txt.index('ENDMDL')]; txt='\n'.join(l for l in txt.split('\n') if not l.startswith('MODEL'))+'\n'; open(m1,'w').write(txt)
        s0=vscore(rec,m1); dtool.append(abs(s0-sc))
        # METHOD B2: SDF -> obabel (adds polar H, types atoms itself) -> vina score_only on the native receptor
        sd=f"{tmp}/{name}_{rec}.sdf"; open(sd,"w").write(blk+"\n")
        pq=f"{tmp}/{name}_{rec}.pdbqt"
        subprocess.run(["obabel",sd,"-O",pq,"-h"],capture_output=True)
        s1=vscore(rec,pq)
        tabsc=float(tab[name]['vina_'+rec]); dsc.append((s1-tabsc,name,rec))
        if s1 is None: ok=False; print("no score",name,rec)
print(f"METHOD A  all 60 poses: max coordinate deviation vs raw Uni-Dock pdbqt model 1 (matched by element) = {maxA:.4f} A; atom order differs from pdbqt in {perm} of 60 (matching handles it)")
print(f"METHOD B1 vina --score_only on the raw pdbqt vs its REMARK score: max |diff| = {max(dtool):.3f} kcal/mol")
d=np.array([x[0] for x in dsc]); print(f"METHOD B2 vina --score_only on my SDF poses (obabel H + typing) minus table score: mean {d.mean():+.2f}, sd {d.std():.2f}, max |diff| {np.abs(d).max():.2f}")
w=sorted(dsc,key=lambda x:-abs(x[0]))[:3]; print("   largest:",[(round(a,2),b,c) for a,b,c in w])
print("RESULT",ok)
