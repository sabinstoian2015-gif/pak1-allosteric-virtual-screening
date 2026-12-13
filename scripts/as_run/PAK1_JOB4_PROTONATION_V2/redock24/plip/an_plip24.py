import pandas as pd,numpy as np,re,os
R=['4zloA','4zjiA','4zjiD','4zjjA']; KEY=[299,315,319,328,344,406,407,408]
ids=open('ids24.txt').read().split()
rec=pd.read_csv(os.path.join(os.environ.get('SCRATCH_DIR','scratch'),'rec','full_plip_vina_interactions.csv'))
rec=rec[rec.ligand_id.isin(ids)]
def load(n): return pd.read_csv(f'plip/plip_{n}_interactions.csv'), pd.read_csv(f'plip/plip_{n}_status.csv')
sets={n:load(n) for n in ['orig','base','v2']}
sets['recorded']=(rec,None)
def keyset(df):
    d=df[df.resnr_real.isin(KEY)]
    return {(l,r):set(g.resnr_real.astype(int)) for (l,r),g in d.groupby(['ligand_id','receptor'])}
def glu(df):
    d=df[df.resnr_real==315]
    return {(l,r):'+'.join(sorted(set(g.interaction_type))) for (l,r),g in d.groupby(['ligand_id','receptor'])}
K={n:keyset(s[0]) for n,s in sets.items()}; G={n:glu(s[0]) for n,s in sets.items()}
pairs=[(l,r) for l in ids for r in R]
def cmp(a,b):
    same=sum(K[a].get(p,set())==K[b].get(p,set()) for p in pairs)
    ja=[len(K[a].get(p,set()))for p in pairs]; jb=[len(K[b].get(p,set()))for p in pairs]
    sg=sum(G[a].get(p,'')==G[b].get(p,'') for p in pairs)
    # full interaction (type,res) set equality
    def full(df): 
        return {p:set(zip(g.interaction_type,g.resnr_real)) for p,g in df.groupby(['ligand_id','receptor'])}
    return same,sg,np.mean(np.abs(np.array(ja)-np.array(jb)))
F={n:{p:set(zip(g.interaction_type,g.resnr_real)) for p,g in s[0].groupby(['ligand_id','receptor'])} for n,s in sets.items()}
def fullsame(a,b): return sum(F[a].get(p,set())==F[b].get(p,set()) for p in pairs)
out=[]
out.append('CHECKS')
for n in ['orig','base','v2']:
    st=sets[n][1]; out.append(f'{n}: complexes {len(st)}, status OK {(st.status=="OK").sum()}, sites>0 {(st.n_sites>0).sum()}, n_atoms min/max {st.n_atoms.min()}/{st.n_atoms.max()}')
# atom count vs pdbqt
def pdbqt_atoms(path): 
    c=0
    for l in open(path):
        if l.startswith('ENDMDL'):break
        if l.startswith(('ATOM','HETATM')):c+=1
    return c
bad=0
for n in ['base','v2']:
    st=sets[n][1]
    for _,x in st.iterrows():
        if pdbqt_atoms(f'{n}/dock/{x.receptor}/{x.ligand_id}_out.pdbqt')!=x.n_atoms: bad+=1
out.append(f'ligand atom count in complex == top-pose PDBQT atoms (heavy+polar H) for base+v2: mismatches {bad} of 192')
# manifest check: heavy+polarH from pdbqt equals atom count in ligand pdbqt input
import csv
for n in ['base','v2']:
    m=pd.read_csv(f'{n}/manifest.csv'); out.append(f'{n} manifest cols {list(m.columns)[:6]}')
out.append('\nREPRODUCTION (96 pairs = 24 ligands x 4 receptors; "key set" = which of the 8 reference residues PLIP reports; "full" = exact (type,residue) interaction set)')
out.append(f'A. PLIP rerun on the ORIGINAL Job 4 poses vs recorded Job 4 table: interactions {len(sets["orig"][0])} vs {len(rec)}; key set identical {cmp("orig","recorded")[0]}/96; full interaction set identical {fullsame("orig","recorded")}/96; Glu315 type identical {cmp("orig","recorded")[1]}/96')
out.append(f'B. PLIP on the REDOCKED base poses vs recorded Job 4 table: key set identical {cmp("base","recorded")[0]}/96; full identical {fullsame("base","recorded")}/96; Glu315 type identical {cmp("base","recorded")[1]}/96; mean |delta n key residues| {cmp("base","recorded")[2]:.2f}')
out.append(f'C. v2 vs base (redocked): key set identical {cmp("v2","base")[0]}/96; full identical {fullsame("v2","base")}/96; Glu315 type identical {cmp("v2","base")[1]}/96; mean |delta n key residues| {cmp("v2","base")[2]:.2f}')
rows=[]
for n in ['base','v2']:
    for l in ids:
        for r in R:
            ks=sorted(K[n].get((l,r),set())); rows.append(dict(set=n,ligand_id=l,receptor=r,n_key_residues=len(ks),key_residues=' '.join(map(str,ks)),glu315_interaction_types=G[n].get((l,r),''),n_interactions=len(F[n].get((l,r),set()))))
t=pd.DataFrame(rows); t.to_csv('plip/redock24_plip_per_pair.csv',index=False)
b=t[t.set=='base'].set_index(['ligand_id','receptor']); v=t[t.set=='v2'].set_index(['ligand_id','receptor'])
cp=b[['n_key_residues','key_residues','glu315_interaction_types']].join(v[['n_key_residues','key_residues','glu315_interaction_types']],lsuffix='_base',rsuffix='_v2')
cp['changed_key']=cp.key_residues_base!=cp.key_residues_v2; cp['changed_glu']=cp.glu315_interaction_types_base!=cp.glu315_interaction_types_v2
cp.to_csv('plip/redock24_plip_base_vs_v2.csv')
out.append(f'\nRESULTS: mean n key residues per pair base {b.n_key_residues.mean():.2f}, v2 {v.n_key_residues.mean():.2f}; Glu315 contacted: base {(b.glu315_interaction_types!="").sum()}/96, v2 {(v.glu315_interaction_types!="").sum()}/96')
out.append(f'pairs where key set changed {cp.changed_key.sum()}/96; Glu315 interaction type changed {cp.changed_glu.sum()}/96')
pl=pd.DataFrame({'base':b.groupby('ligand_id').n_key_residues.mean(),'v2':v.groupby('ligand_id').n_key_residues.mean()}); pl['d']=pl.v2-pl.base
out.append('\nPer ligand mean n key residues over 4 receptors (v2 - base):\n'+pl.round(2).to_string())
out.append('\nPairs with Glu315 type change (base -> v2):\n'+cp[cp.changed_glu][['glu315_interaction_types_base','glu315_interaction_types_v2']].to_string())
# noise reference: orig vs base (same states, different search)
open('plip/_summary.txt','w').write('\n'.join(out)); print('\n'.join(out))
