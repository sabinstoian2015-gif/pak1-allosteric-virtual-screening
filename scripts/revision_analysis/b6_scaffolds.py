"""B6. T08 - scaffold diversity: recompute every scaffold statistic of Sections 2.7/3.1/3.5 from the shipped SMILES; random Tier-1 subsets; size-matched control; fingerprint similarity."""
import sys, time
sys.path.insert(0, '<HOME>/rev/scripts')
import numpy as np, pandas as pd
from collections import Counter
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Chem import rdFingerprintGenerator
RDLogger.DisableLog('rdApp.*')
from common import *
from chk import Log
L = Log('b6'); TB = f'{OUT}/tables'
df = load_v3(); t1 = tier1(df).reset_index(drop=True)
top = df[(df.tier.astype(str).str[0]=='1') & (df.rank_consensus_clean_V3<=200)].sort_values('rank_consensus_clean_V3').reset_index(drop=True)
assert len(top)==200 and t1.shape[0]==5011

def scaf(smi, iso=False):
    m = Chem.MolFromSmiles(smi)
    if m is None: return None
    s = MurckoScaffold.GetScaffoldForMol(m)
    return '' if s.GetNumAtoms()==0 else Chem.MolToSmiles(s, isomericSmiles=iso)
t0=time.time()
for col in ('smiles_parent','smiles_docked_state'):
    for iso in (False, True):
        df[f'scaf_{col}_{"iso" if iso else "noniso"}'] = [scaf(s, iso) for s in df[col]]
print('scaffolds computed', f'{time.time()-t0:.0f}s')
def stats(series):
    s = series[series!='']; c = Counter(s); fam = sorted(c.values(), reverse=True)
    return dict(n_compounds=len(series), n_acyclic=int((series=='').sum()), n_scaffolds=len(c), n_singleton_scaffolds=int(sum(1 for v in fam if v==1)),
                n_multi=int(sum(1 for v in fam if v>1)), largest=fam[0], second=fam[1] if len(fam)>1 else 0, compounds_in_multi=int(sum(v for v in fam if v>1)))
print('Which SMILES/stereo convention reproduces the manuscript (library 4,276/3,386/67; top-200 171/158/13/8,7)?')
conv = {}
for key in ('scaf_smiles_parent_noniso','scaf_smiles_parent_iso','scaf_smiles_docked_state_noniso','scaf_smiles_docked_state_iso'):
    lib = stats(df[key]); tp = stats(top[key] if key in top else df.loc[df.ligand_id.isin(top.ligand_id), key])
    conv[key]=(lib,tp); print(key, 'library', lib['n_scaffolds'], lib['n_singleton_scaffolds'], lib['largest'], '| top200', tp['n_scaffolds'], tp['n_singleton_scaffolds'], tp['n_multi'], tp['largest'], tp['second'])
KEY = 'scaf_smiles_parent_noniso'
df['scaffold'] = df[KEY]
top = df.set_index('ligand_id').loc[top.ligand_id].reset_index().merge(top[['ligand_id']], on='ligand_id')  # keep order
top = top.sort_values('rank_consensus_clean_V3').reset_index(drop=True)
t1 = tier1(df).reset_index(drop=True)
lib = stats(df.scaffold); t1s = stats(t1.scaffold); tops = stats(top.scaffold)
# --- manuscript checks (v13)
L.ref('T08','library: distinct ring-containing frameworks (6,996 compounds)', lib['n_scaffolds'], 4276, 'manuscript v13 Section 3.1', 'RDKit MurckoScaffold on smiles_parent, non-isomeric', tol=0)
L.ref('T08','library: frameworks represented by one compound', lib['n_singleton_scaffolds'], 3386, 'manuscript v13', 'same', tol=0)
L.ref('T08','library: singleton frameworks as % of frameworks', round(100*lib['n_singleton_scaffolds']/lib['n_scaffolds'],1), 79.2, 'manuscript v13', 'ratio', tol=0.05)
L.ref('T08','library: singleton frameworks as % of compounds', round(100*lib['n_singleton_scaffolds']/lib['n_compounds'],1), 48.4, 'manuscript v13', 'ratio', tol=0.05)
L.ref('T08','library: largest framework family', lib['largest'], 67, 'manuscript v13', 'count', tol=0)
L.ref('T08','library: acyclic compounds without a ring framework', lib['n_acyclic'], 1, 'manuscript v13 ("one acyclic molecule")', 'count of empty scaffold', tol=0)
L.ref('T08','top 200: distinct frameworks', tops['n_scaffolds'], 171, 'manuscript v13 abstract/Section 3.5', 'same method', tol=0)
L.ref('T08','top 200: single-compound frameworks', tops['n_singleton_scaffolds'], 158, 'manuscript v13', 'count', tol=0)
L.ref('T08','top 200: frameworks shared by two or more compounds', tops['n_multi'], 13, 'manuscript v13', 'count', tol=0)
L.ref('T08','top 200: largest framework family', tops['largest'], 8, 'manuscript v13', 'count', tol=0)
L.ref('T08','top 200: second largest framework family', tops['second'], 7, 'manuscript v13', 'count', tol=0)
L.add('T08','top 200: distinct frameworks, second route (a different SMILES: docked protonation state, non-isomeric)', stats(df.set_index('ligand_id').loc[top.ligand_id,'scaf_smiles_docked_state_noniso'].reset_index(drop=True))['n_scaffolds'], tops['n_scaffolds'], 'recomputation', 'charged SMILES instead of neutral parent', tol=0)
# --- 200 prioritised vs references
refs = pd.read_csv(f'{TB}/T07a_six_reference_inhibitors.csv')
ref_scaf = {r.compound: scaf(r.parent_smiles) for r in refs.itertuples()}
shared_top = [k for k,v in ref_scaf.items() if v in set(top.scaffold)]
shared_t1 = [k for k,v in ref_scaf.items() if v in set(t1.scaffold)]
L.add('T08','top-200 frameworks identical to any of the six reference frameworks', len(shared_top), 0, 'manuscript v13: none shared', 'string comparison of non-isomeric canonical framework SMILES', tol=0)
print('reference frameworks', ref_scaf, '| in Tier 1:', shared_t1)

# --- random Tier-1 subsets (10,000)
codes_all = pd.factorize(t1.scaffold.where(t1.scaffold!='', None))[0]   # -1 for acyclic
rng = np.random.default_rng(20261205)
def subset_stats(idx):
    c = codes_all[idx]; c = c[c>=0]
    if c.size==0: return (0,0,0)
    _, cnt = np.unique(c, return_counts=True)
    return (len(cnt), int((cnt==1).sum()), int(cnt.max()))
N=10000; res = np.empty((N,3), int)
for i in range(N):
    res[i] = subset_stats(rng.choice(len(t1), 200, replace=False))
obs = (tops['n_scaffolds'], tops['n_singleton_scaffolds'], tops['largest'])
def rowdesc(name, arr, obs_vals):
    out = {'control': name, 'n_subsets': len(arr)}
    for j,lab in enumerate(('distinct_frameworks','single_compound_frameworks','largest_family')):
        a = arr[:,j]; o = obs_vals[j]
        out.update({f'{lab}_mean': round(float(a.mean()),2), f'{lab}_sd': round(float(a.std(ddof=1)),2), f'{lab}_p2.5': float(np.percentile(a,2.5)), f'{lab}_p97.5': float(np.percentile(a,97.5)), f'{lab}_min': int(a.min()), f'{lab}_max': int(a.max()), f'{lab}_observed_top200': o,
                    f'{lab}_share_of_random_subsets_at_or_below_observed': round(float((a<=o).mean()),4), f'{lab}_share_at_or_above_observed': round(float((a>=o).mean()),4)})
    return out
rows = [rowdesc('random Tier-1 subsets of 200 (as in the manuscript)', res, obs)]
L.ref('T08','random Tier-1 subsets: mean number of frameworks (10,000 subsets of 200; seed 20261205)', round(float(res[:,0].mean()),1), 183.8, 'manuscript v13', 'independent draw (own seed); Monte-Carlo SE of the mean 0.04', tol=0.2)
L.ref('T08','random Tier-1 subsets: SD of the number of frameworks', round(float(res[:,0].std(ddof=1)),1), 4.1, 'manuscript v13', 'independent draw', tol=0.15)
z = (obs[0]-res[:,0].mean())/res[:,0].std(ddof=1); print('observed', obs, 'z =', round(z,2), 'share <= 171:', (res[:,0]<=171).mean())
# --- exact (analytic) cross-check of the expected number of frameworks: E[#distinct] = sum_f 1 - C(N-n_f,200)/C(N,200)
from scipy.special import gammaln
cnt_t1 = Counter(t1.scaffold[t1.scaffold!='']); Nn=len(t1)
def logC(n,k): return gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)
exp_distinct = 0.0
for f,nf in cnt_t1.items():
    p_absent = np.exp(logC(Nn-nf,200)-logC(Nn,200)) if Nn-nf>=200 else 0.0
    exp_distinct += 1-p_absent
L.add('T08','expected number of frameworks in a random 200-subset, exact hypergeometric formula vs the simulation mean', round(float(res[:,0].mean()),2), round(exp_distinct,2), 'analytic expectation', 'sum over frameworks of 1 - C(N-n_f,200)/C(N,200)', tol=0.12)
print('analytic E[#frameworks] =', exp_distinct)

# --- size-matched control: same heavy-atom histogram as the top 200
ha_top = top.n_heavy_atoms.astype(int).to_numpy(); ha_t1 = t1.n_heavy_atoms.astype(int).to_numpy()
bins = {}
for h in np.unique(ha_top):
    lo, hi = h, h
    while ((ha_t1>=lo)&(ha_t1<=hi)).sum() < 2*(ha_top==h).sum() + 4:
        lo -= 1; hi += 1
    bins[h] = (np.where((ha_t1>=lo)&(ha_t1<=hi))[0], int((ha_top==h).sum()), (lo,hi))
widened = {h:v[2] for h,v in bins.items() if v[2]!=(h,h)}
print('heavy-atom bins widened:', widened)
rng2 = np.random.default_rng(20261206); res2 = np.empty((N,3), int)
for i in range(N):
    idx = np.concatenate([rng2.choice(pool, k, replace=False) for pool,k,_ in bins.values()])
    res2[i] = subset_stats(idx)
rows.append(rowdesc('size-matched random Tier-1 subsets (same heavy-atom histogram as the top 200; bins widened by +-1 where thin)', res2, obs))
print('size-matched: mean', res2[:,0].mean(), 'sd', res2[:,0].std(ddof=1), 'share <=171', (res2[:,0]<=171).mean())
pd.DataFrame(rows).T.to_csv(f'{TB}/T08b_frameworks_top200_vs_random_Tier1_subsets.csv', header=False)
print(pd.DataFrame(rows).T.to_string())
# --- reference to the whole table of statistics (long form)
long=[]
for pop, st in (('library (6,996)', lib), ('Tier 1 (5,011)', t1s), ('final top 200', tops)):
    for k,v in st.items(): long.append(dict(population=pop, quantity=k, value=v))
pd.DataFrame(long).to_csv(f'{TB}/T08a_framework_statistics.csv', index=False)
# --- the multi-compound families of the top 200
fam = top.groupby('scaffold').agg(n_compounds=('ligand_id','size'), best_final_rank=('rank_consensus_clean_V3','min'), members=('ligand_id', lambda s: ';'.join(s)), ranks=('rank_consensus_clean_V3', lambda s: ';'.join(str(int(x)) for x in s))).reset_index()
fam = fam[(fam.scaffold!='')].sort_values(['n_compounds','best_final_rank'], ascending=[False,True])
fam[fam.n_compounds>1].to_csv(f'{TB}/T08d_top200_frameworks_shared_by_two_or_more_compounds.csv', index=False)
L.add('T08','compounds in multi-compound families of the top 200 (200 - 158 singletons - acyclic)', int(fam[fam.n_compounds>1].n_compounds.sum()), 200-158-int((top.scaffold=='').sum()), 'recomputation', 'sum of family sizes', tol=0)
print(fam[fam.n_compounds>1][['scaffold','n_compounds','best_final_rank']].head(13).to_string(index=False))

# --- fingerprint similarity (Morgan r2, 2048 bits) with an exact matrix route and an RDKit BulkTanimoto cross-check
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
def fps(smiles): return [gen.GetFingerprint(Chem.MolFromSmiles(s)) for s in smiles]
def bitmat(fl):
    X = np.zeros((len(fl), 2048), np.float32)
    for i,f in enumerate(fl): X[i, list(f.GetOnBits())] = 1
    return X
def tani(X):
    inter = X @ X.T; n = X.sum(1); return inter / (n[:,None] + n[None,:] - inter)
def sim_stats(S):
    n = S.shape[0]; iu = np.triu_indices(n,1); np.fill_diagonal(S, -1)
    return float(np.median(S[iu])), float(np.median(S.max(axis=1)))
res_sim = {}
for label, col in (('smiles_parent','smiles_parent'), ('smiles_docked_state','smiles_docked_state')):
    ft1 = fps(t1[col]); Xt1 = bitmat(ft1)
    pos = {l:i for i,l in enumerate(t1.ligand_id)}; tid = np.array([pos[l] for l in top.ligand_id])
    S = tani(Xt1[tid]); m_pair, m_nn = sim_stats(S.copy())
    # RDKit cross-check on the top 200
    Sr = np.array([DataStructs.BulkTanimotoSimilarity(ft1[i], [ft1[j] for j in tid]) for i in tid]); 
    L.add('T08',f'Tanimoto matrix of the top 200 ({label}): numpy matrix route vs RDKit BulkTanimoto, max abs diff', float(np.abs(S-Sr)[~np.eye(200,dtype=bool)].max()), 0.0, 'RDKit', 'two routes', tol=1e-6)
    rng3 = np.random.default_rng(20261207); medp=[]; medn=[]
    full = tani(Xt1)
    for i in range(300):
        idx = rng3.choice(len(t1), 200, replace=False); sub = full[np.ix_(idx,idx)].copy(); a,b = sim_stats(sub); medp.append(a); medn.append(b)
    res_sim[label] = (m_pair, m_nn, float(np.mean(medp)), float(np.std(medp,ddof=1)), float(np.mean(medn)), float(np.std(medn,ddof=1)))
    print(label, 'top200 median pairwise %.3f NN %.3f | random(300) mean of medians pairwise %.3f (SD %.3f) NN %.3f (SD %.3f)' % (res_sim[label][0], res_sim[label][1], res_sim[label][2], res_sim[label][3], res_sim[label][4], res_sim[label][5]))
mp, mn, rp, rps, rn, rns = res_sim['smiles_parent']
L.ref('T08','top 200: median pairwise Tanimoto (Morgan r2, 2048 bits, parent SMILES)', round(mp,3), 0.154, 'manuscript v13', 'matrix route', tol=0.0006)
L.ref('T08','top 200: median nearest-neighbor Tanimoto', round(mn,3), 0.428, 'manuscript v13', 'matrix route', tol=0.0006)
L.ref('T08','300 random Tier-1 subsets: mean of the median pairwise Tanimoto', round(rp,3), 0.142, 'manuscript v13', 'independent draw', tol=0.002)
L.ref('T08','300 random Tier-1 subsets: mean of the median nearest-neighbor Tanimoto', round(rn,3), 0.380, 'manuscript v13', 'independent draw', tol=0.004)
simtab = pd.DataFrame([dict(population='final top 200', median_pairwise_tanimoto=round(mp,3), median_nearest_neighbor_tanimoto=round(mn,3)),
                       dict(population='300 random Tier-1 subsets of 200 (mean of the subset medians)', median_pairwise_tanimoto=round(rp,3), median_nearest_neighbor_tanimoto=round(rn,3)),
                       dict(population='300 random Tier-1 subsets of 200 (SD of the subset medians)', median_pairwise_tanimoto=round(rps,4), median_nearest_neighbor_tanimoto=round(rns,4))])
simtab.to_csv(f'{TB}/T08c_fingerprint_similarity_top200_vs_random.csv', index=False)
# --- similarity of every Tier-1 compound to the six references (feeds T15)
fref = fps(refs.parent_smiles); Xref = bitmat(fref); ft1 = fps(t1.smiles_parent); Xt1 = bitmat(ft1)
inter = Xt1 @ Xref.T; nn_ = Xt1.sum(1)[:,None] + Xref.sum(1)[None,:] - inter; Sref = inter/nn_
t1['max_sim_six_refs_recomputed'] = Sref.max(axis=1)
topmax = t1.set_index('ligand_id').loc[top.ligand_id,'max_sim_six_refs_recomputed']
L.ref('T08','top 200: maximum Tanimoto similarity to any of the six references (not exceeding 0.286)', round(float(topmax.max()),3), 0.286, 'manuscript v13', 'Morgan r2 2048, parent SMILES', tol=0.0006)
t1[['ligand_id','max_sim_six_refs_recomputed']].to_csv('<HOME>/rev/work/t1_refsim.csv', index=False)
df[['ligand_id','scaffold']].to_csv('<HOME>/rev/work/scaffolds.csv', index=False)
L.save()
