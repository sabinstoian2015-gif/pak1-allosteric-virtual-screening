import re,glob,os,pandas as pd,numpy as np
B="PAK1_JOB4_PROTONATION_V2/redock24"
ids=open(f"{B}/ids24.txt").read().split()
R=['4zloA','4zjiA','4zjiD','4zjjA']
cen={'4zloA':(42.569,4.944,-16.727),'4zjiA':(-31.938,47.232,14.324),'4zjiD':(21.239,9.624,39.401),'4zjjA':(12.890,45.403,43.635)}
rows=[];prob=[]
for S in ['base','v2']:
  for r in R:
    for i in ids:
      f=f"{B}/{S}/dock/{r}/{i}_out.pdbqt"
      if not os.path.exists(f): prob.append(('missing',S,r,i));continue
      txt=open(f).read(); sc=[float(m) for m in re.findall(r"REMARK VINA RESULT:\s+(-?\d+\.\d+)",txt)]
      if not sc: prob.append(('noscore',S,r,i));continue
      first=txt.split('ENDMDL')[0]
      xyz=np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in first.splitlines() if l.startswith(('ATOM','HETATM'))])
      inbox=bool((np.abs(xyz-np.array(cen[r]))<=12.5+1e-3).all())
      if sc!=sorted(sc): prob.append(('unsorted',S,r,i))
      if not inbox: prob.append(('outbox',S,r,i))
      rows.append((S,r,i,sc[0],len(sc),inbox,xyz))
print('problems:',prob, 'files',len(rows),'of',2*4*24)
df=pd.DataFrame([r[:6] for r in rows],columns=['set','rec','id','score','nmodes','inbox'])
print('score range',df.score.min(),df.score.max(),'all neg',(df.score<0).all(),'modes',df.nmodes.value_counts().to_dict())
# recorded library scores
fp=pd.read_csv("PAK1_JOB4_RESULTS_FINAL/RESULTS/final/FINAL_properties.csv").set_index('ligand_id')
vc={r:[c for c in fp.columns if c.startswith('vina') and r in c] for r in R}; print(vc)
rec=pd.DataFrame({r:fp.loc[ids,vc[r][0]] for r in R})
p=df.pivot_table(index='id',columns=['set','rec'],values='score')
base=p['base'][R].loc[ids];v2=p['v2'][R].loc[ids]
d=(base-rec); print('\nbaseline vs recorded Job4 library score: mean %.4f  max|d| %.4f  identical(<=0.001) %d/96'%(d.values.mean(),np.abs(d.values).max(),(np.abs(d.values)<=0.001).sum()))
print('baseline vs recorded |d|>0.1:',int((np.abs(d.values)>0.1).sum()))
dv=v2-base; print('\nv2 minus base: mean %.3f  mean|d| %.3f  max|d| %.3f ; |d|>0.2: %d/96 ; >0.5: %d'%(dv.values.mean(),np.abs(dv.values).mean(),np.abs(dv.values).max(),(np.abs(dv.values)>0.2).sum(),(np.abs(dv.values)>0.5).sum()))
print(dv.round(2).to_string())
bb=pd.DataFrame({'base_best':base.min(axis=1),'v2_best':v2.min(axis=1),'rec_best':rec.min(axis=1)});bb['d']=bb.v2_best-bb.base_best
print(bb.round(2).to_string())
# pose shift between sets: heavy-atom RMSD of top poses (same atom order? differs) -> use centroid shift
def top(S,r,i):
  for x in rows:
    if x[:3]==(S,r,i): return x[6].mean(0)
cs=[np.linalg.norm(top('base',r,i)-top('v2',r,i)) for r in R for i in ids]
print('\ntop-pose centroid shift base->v2: median %.2f  max %.2f  >2A: %d/96'%(np.median(cs),max(cs),sum(c>2 for c in cs)))
df.to_csv(f"{B}/redock24_scores_long.csv",index=False)
