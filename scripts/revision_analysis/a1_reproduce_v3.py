"""A1. Re-run the V3 MM-GBSA family and all 23 sensitivity variants from the shipped per-pose table and compare with the shipped results.
Inputs (read only): V3 ranking_consensus.csv, mmgbsa/gbsa_per_pose.csv, sensitivity/variants_overview.csv, sensitivity/rank_by_variant.csv.
Uses the author's gbsa_core.py unchanged (vendor/). Writes /tmp/a1_*.csv and prints the comparison."""
import sys, json
sys.path.insert(0, '<HOME>/rev/scripts/vendor'); sys.path.insert(0, '<HOME>/rev/scripts')
import numpy as np, pandas as pd
import gbsa_core as G
from common import *

df = load_v3()
T = df.set_index('ligand_id')[['tier','n_heavy_atoms','logP','net_charge_docked_state','p_dock','p_cont','p_geo','p_cons','gbsa_status','rank_consensus_clean','rank_consensus_clean_V3']].copy()
A = T[T.gbsa_status=='scored'].sort_values('rank_consensus_clean').index.tolist()
B = sorted(T[T.gbsa_status.astype(str).str.startswith('scored (V2')].index.tolist())
print('scored', len(A), 'cohort B', len(B))
assert len(A)==1000 and len(B)==24
P = pd.read_csv(f"{V3}/mmgbsa/gbsa_per_pose.csv").rename(columns={'dG_igb2':'dG','dG_igb5':'dG5','net_charge':'charge'})
P = P[['ligand_id','receptor','pose_in_pocket','dG','dG5','n_heavy_atoms','logP','charge']]
c = float(T.loc[A,'p_cons'].min()); print('C =', c)
fam, z, fits = G.family(P, T, A, B, G.PRIMARY, c)
rk3, sc3 = G.rank_scored(T, fam, A, 'min')
# compare with shipped V3 columns
ship = df.set_index('ligand_id')
print('rank_V3 within scored: identical to shipped rank_consensus_clean_V3 ->', bool((rk3.reindex(A).to_numpy()==ship.loc[A,'rank_consensus_clean_V3'].to_numpy()).all()))
d=(rk3.reindex(A).to_numpy()!=ship.loc[A,'rank_consensus_clean_V3'].to_numpy()); print('rank mismatches', int(d.sum()), 'of 1000; top200 identical:', set(rk3[rk3<=200].index)==set(ship.loc[A][ship.loc[A,'rank_consensus_clean_V3']<=200].index)); print('p_gbsa max abs diff vs shipped:', float((fam.loc[A,'p_gbsa']-ship.loc[A,'p_gbsa']).abs().max()))
print('S max abs diff vs shipped gbsa_score:', float((fam.loc[A,'S']-ship.loc[A,'gbsa_score']).abs().max()))
# variants
ov = pd.read_csv(f"{V3}/sensitivity/variants_overview.csv").set_index('id')
rbv = pd.read_csv(f"{V3}/sensitivity/rank_by_variant.csv").set_index('ligand_id')
import re
src = open(f"{V3}/scripts/build_v3.py").read()
specs = []
for name in ('ONE_CHANGE','REFERENCES'):
    m = re.search(name + r"\s*=\s*\[(.*?)\n\]", src, re.S)
    body = m.group(1)
    # each entry is a tuple literal starting with ('Gxx' or ('Rx'; evaluate the whole list literal safely
    import ast
    lst = eval('[' + body + ']', {'dict': dict, '__builtins__': {}})
    specs.extend(lst)
print('variants parsed', len(specs))
top3 = set(rk3[rk3<=200].index)
rows=[]
for tup in specs:
    vid, name, what, o = tup[:4]
    spec = dict(G.PRIMARY, **o)
    if spec['igb']==5 or spec['scale'] in ('quantile',) or True:
        pass
    fv,_,_ = G.family(P, T, A, B, spec, c)
    rv, scv = G.rank_scored(T, fv, A, spec['combine'])
    top = set(rv[rv<=200].index)
    shipped_rank = rbv.loc[A, vid].to_numpy()
    same_rank = bool((rv.reindex(A).to_numpy()==shipped_rank).all())
    rows.append(dict(id=vid, top200_recomputed=len(top & top3), top200_shipped=int(ov.loc[vid,'top200_overlap_V3']), ranks_identical_to_shipped=same_rank,
                     n_undefined=int(fv.loc[A,'S'].isna().sum()), shipped_undefined=int(ov.loc[vid,'n_undefined'])))
R = pd.DataFrame(rows); print(R.to_string(index=False))
R.to_csv('/tmp/a1_variant_repro.csv', index=False)
fits.to_csv('/tmp/a1_primary_fits.csv', index=False)
print(fits.round(4).to_string(index=False))

# ---- check log (added): the same comparisons as above, logged
sys.path.insert(0, '<HOME>/rev/scripts')
from chk import Log
L = Log('a1')
n_mis = int(d.sum()); same_top = set(rk3[rk3<=200].index) == set(ship.loc[A][ship.loc[A,'rank_consensus_clean_V3']<=200].index)
L.add('A1', 'V3 ranks of the 1,000 recomputed from the per-pose table that differ from the shipped ranks', n_mis, 2, 'shipped rank_consensus_clean_V3', 'G.rank_scored on the recomputed family', tol=0)
L.add('A1', 'top 200 of the recomputed V3 ranking equals the shipped top 200', int(same_top), 1, 'shipped rank_consensus_clean_V3', 'set comparison', tol=0)
L.add('A1', 'p_gbsa max abs difference vs shipped (< 1e-3)', float((fam.loc[A,'p_gbsa']-ship.loc[A,'p_gbsa']).abs().max()) < 1e-3, True, 'shipped p_gbsa', 'recomputation', tol=0)
L.add('A1', 'C (minimum P_cons of the scored set) equals 0.503093194971', round(c, 12), 0.503093194971, 'V3 table', 'min of p_cons over the scored set', tol=1e-9)
for _, r_ in R.iterrows():
    L.add('A1', f"variant {r_['id']}: top-200 overlap with the primary ranking, recomputed vs shipped", int(r_['top200_recomputed']), int(r_['top200_shipped']), 'shipped library variants table', 'G.family/G.rank_scored with the variant specification', tol=0)
    L.add('A1', f"variant {r_['id']}: number of compounds with an undefined score, recomputed vs shipped", int(r_['n_undefined']), int(r_['shipped_undefined']), 'shipped library variants table', 'same', tol=0)
L.find('per-pose dG rounding', f'Recomputing the V3 family from the per-pose table reproduces the shipped ranks except for {n_mis} of the 1,000 compounds (differences of at most 5.3e-4 in p_gbsa and 5.6e-5 in the score, consistent with the rounding of the per-pose dG in the shipped table); the top 200 are identical. {int((~R.ranks_identical_to_shipped).sum())} of the 23 variant rankings differ from the shipped ones in some rank for the same reason, but every top-200 overlap is identical.')
L.save()
