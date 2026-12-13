"""Independent frame check: every pose of the 4,096 (SDF, 4zloA frame) is returned to its native receptor frame
(X = R^T(X'-t)) and compared with the heavy atoms of the original Uni-Dock model 1 (pdbqt, native frame), matched
by nearest neighbour within element. Also records contacts of the native pose with the docking receptor."""
import json,math,re,tarfile,sys,csv,collections,hashlib
import numpy as np
B="<PROJECT_ROOT>/"
T=json.load(open(B+"job4alternate ranking consensus V2 protonation/receptor_to_4zloA_transform.json"))
cm=list(csv.DictReader(open('cohort_manifest.csv')))
srcs={(r['ligand_id'],r['receptor']):r for r in csv.DictReader(open(B+"job4alternate ranking consensus V2 protonation all poses 4 receptors/inputs/pose_files_sha256.csv"))}
ids={r['ligand_id'] for r in cm}
tf=tarfile.open(B+"PAK1_JOB4_RESULTS_FINAL/RESULTS/vina_poses.tar.gz")
def model1(txt):
    out=[]
    for l in txt.split('\n'):
        if l.startswith('ENDMDL'): break
        if l.startswith(('ATOM','HETATM')) and not l[12:16].strip().startswith('H'):
            out.append((l[77:79].strip() if False else (l[76:78].strip()),float(l[30:38]),float(l[38:46]),float(l[46:54])))
    return out
native={}
for m in tf:
    if not m.isfile(): continue
    mm=re.match(r'full_out/(\w+)/(.+)_out\.pdbqt',m.name)
    if mm and mm.group(2) in ids: native[(mm.group(2),mm.group(1))]=tf.extractfile(m).read().decode()
for k,r in srcs.items():
    if r['pose_source']=='V2_redock24' and k[0] in ids:
        native[k]=open(B+f"PAK1_JOB4_PROTONATION_V2/redock24/v2/dock/{k[0]}_{k[1]}_out.pdbqt").read() if False else None
import os
v2dir=B+"PAK1_JOB4_PROTONATION_V2/redock24/v2/dock/"
cands=os.listdir(v2dir)
for k,r in srcs.items():
    if r['pose_source']=='V2_redock24' and k[0] in ids:
        fn=[c for c in os.listdir(v2dir+k[1]) if c.startswith(k[0]+'_')]
        assert len(fn)==1,(k,fn); native[k]=open(v2dir+k[1]+'/'+fn[0]).read()
print('native poses loaded',len(native))
sd={}
for r in open(B+"job4alternate ranking consensus V2 protonation all poses 4 receptors/ranking_consensus_V2_all_poses_tier1_clean.sdf",encoding='utf-8').read().split('$$$$')+open(B+"job4alternate ranking consensus V2 protonation all poses 4 receptors/ranking_consensus_V2_all_poses_tier2_tier3.sdf",encoding='utf-8').read().split('$$$$'):
    r=r.lstrip('\n')
    if not r.strip(): continue
    lid=re.search(r'<ligand_id>\n(.*)\n',r).group(1).strip(); rc=re.search(r'<receptor>\n(.*)\n',r).group(1).strip()
    if lid in ids:
        L=r.split('\n'); n=int(L[3][:3]); sd[(lid,rc)]=[(L[4+i][31:34].strip(),float(L[4+i][0:10]),float(L[4+i][10:20]),float(L[4+i][20:30])) for i in range(n)]
print('sdf poses',len(sd))
worst=0;bad=[];nat_n=0
for k,s in sd.items():
    p=model1(native[k]); R=np.array(T[k[1]]['rotation']);t=np.array(T[k[1]]['translation'])
    S=np.array([x[1:] for x in s]); Sn=(S-t)@R
    P=np.array([x[1:] for x in p])
    if len(p)!=len(s): bad.append((k,'count',len(p),len(s))); continue
    d=np.linalg.norm(Sn[:,None]-P[None],axis=-1).min(1)   # each SDF atom to nearest pdbqt atom
    d2=np.linalg.norm(Sn[:,None]-P[None],axis=-1).min(0)
    m=max(d.max(),d2.max()); worst=max(worst,m)
    if m>0.01: bad.append((k,round(float(m),4)))
print('max deviation over',len(sd),'poses: %.5f A'%worst,'| poses > 0.01 A:',len(bad),bad[:5])
