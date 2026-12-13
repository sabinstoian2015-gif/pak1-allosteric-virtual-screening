"""B5b. Does the choice of pose-agreement metric change the selection?  Replace the lenient nearest-neighbor agreement descriptor by the atom-mapped one in P_geo."""
import sys, pickle, itertools
sys.path.insert(0, '<HOME>/rev/scripts')
import numpy as np, pandas as pd
from scipy.stats import rankdata
from common import *
from chk import Log
L = Log('b5b'); TB = f'{OUT}/tables'
NN, agree_nn = pickle.load(open('<HOME>/rev/work/nn_cache.pkl','rb')); MAPD = pickle.load(open('<HOME>/rev/work/mapped_cache.pkl','rb'))
RECS_=['4zloA','4zjiA','4zjiD','4zjjA']; PAIRS=list(itertools.combinations(RECS_,2))
def mat(vals):
    M=np.full((4,4),np.nan)
    for (a,b),v in zip(PAIRS,vals):
        i,j=RECS_.index(a),RECS_.index(b); M[i,j]=M[j,i]=v
    return M
def star(M,thr): return max(1+sum(1 for j in range(4) if j!=i and M[i,j]<=thr) for i in range(4))
agree_map = pd.Series({l: star(mat(MAPD.loc[l].to_numpy()),2.0) for l in MAPD.index})
df = load_v3(); t1 = tier1(df).reset_index(drop=True)
C4 = ['geo_mean_cons5','geo_in_pocket_nrec','geo_anchor_nrec','pose_agree_2A']
pc = pd.DataFrame({c: t1[c].rank(pct=True, method='average') for c in C4})
t1['agree_map'] = t1.ligand_id.map(agree_map).astype(int)
assert t1.agree_map.notna().all()
pc_alt = pc.copy(); pc_alt['pose_agree_2A'] = t1.agree_map.rank(pct=True, method='average')
# second route for the percentile: rankdata / N
pc_alt2 = rankdata(t1.agree_map, method='average')/len(t1)
L.add('T05d','percentile of the mapped agreement (pandas vs scipy rankdata), max abs diff', float(np.abs(pc_alt['pose_agree_2A'].to_numpy()-pc_alt2).max()), 0.0, 'recomputation', 'pandas rank(pct) vs scipy rankdata/N', tol=1e-12)
pg_alt = pc_alt.mean(axis=1); pg_cur = pc.mean(axis=1)
L.add('T05d','current P_geo reproduced (max abs diff)', float((pg_cur-t1.p_geo).abs().max()), 0.0, 'V3 table', 'mean of four percentiles', tol=1e-9)
def top(d, m, g):
    o = pd.DataFrame({'m':m,'g':g,'c':d.p_cont,'d':d.p_dock,'id':d.ligand_id}).sort_values(['m','g','c','d','id'], ascending=[False]*4+[True], kind='mergesort')
    return list(o.id.iloc[:200])
cur1 = set(t1.loc[t1.rank_consensus_clean<=200,'ligand_id'])
m_alt = pd.concat([t1.p_dock,t1.p_cont,pg_alt],axis=1).min(axis=1)
alt1 = set(top(t1, m_alt, pg_alt))
L.add('T05d','current stage-1 top 200 reproduced with the same routine (shared with shipped, of 200)', len(set(top(t1, pd.concat([t1.p_dock,t1.p_cont,pg_cur],axis=1).min(axis=1), pg_cur)) & cur1), 200, 'V3 table rank_consensus_clean', 'same tie-break keys', tol=0)
# final four-axis (scored set fixed)
s = t1[t1.gbsa_status=='scored'].copy(); s['pg_alt'] = pg_alt.loc[s.index].values
AX=['p_dock','p_cont','pg_alt','p_gbsa']
mfin = s[AX].min(axis=1)
o = pd.DataFrame({'m':mfin,'g':s.pg_alt,'c':s.p_cont,'d':s.p_dock,'b':s.p_gbsa,'id':s.ligand_id}).sort_values(['m','g','c','d','b','id'], ascending=[False]*5+[True], kind='mergesort')
alt_fin = set(o.id.iloc[:200]); cur_fin = set(t1.loc[t1.rank_consensus_clean_V3<=200,'ligand_id'])
rows=[dict(change='pose-agreement descriptor computed with atom-mapped symmetry-corrected RMSD (2 A, same grouping rule) instead of the nearest-neighbor metric',
           sd_of_P_geo_current=round(float(pg_cur.std()),3), sd_of_P_geo_alternative=round(float(pg_alt.std()),3), spearman_P_geo_current_vs_alternative=round(float(pd.Series(pg_cur).corr(pd.Series(pg_alt), method='spearman')),3),
           stage1_top200_shared_with_current=len(alt1&cur1), final_top200_shared_with_V3_scored_set_fixed=len(alt_fin&cur_fin))]
# ---- what else changes if the descriptor is switched (not only the overlap of the final 200)
rank_cur = t1.set_index('ligand_id').rank_consensus_clean_V3
alt200 = list(o.id.iloc[:200])
ret100 = len(set(rank_cur[rank_cur<=100].index) & set(alt200)); ret15 = len(set(rank_cur[rank_cur<=15].index) & set(alt200))
# (A) is the 'scored set fixed' re-ranking above.  (B) additionally recomputes the within-class MM-GBSA percentiles on the rescored members of the new first-stage top 1,000
def pwithin(d): return d.groupby(np.sign(d.net_charge_docked_state.fillna(0)).astype(int)).gbsa_score.rank(pct=True, method='average').fillna(0.0)
C_cur = float(s[['p_dock','p_cont','p_geo']].min(axis=1).min())
pg_rep = (C_cur + (1-C_cur)*pwithin(s)).where(s.gbsa_score.notna(), C_cur)
L.add('T05d','MM-GBSA percentile replicated from the scored set (max abs difference to the shipped p_gbsa)', round(float((pg_rep-s.p_gbsa).abs().max()),5), 0.0, 'V3 table p_gbsa', 'C + (1-C) x within-class percentile; undefined S -> C', tol=5e-4)
m_alt_full = pd.concat([t1.p_dock,t1.p_cont,pg_alt],axis=1).min(axis=1)
o1 = pd.DataFrame({'m':m_alt_full,'g':pg_alt,'c':t1.p_cont,'d':t1.p_dock,'id':t1.ligand_id}).sort_values(['m','g','c','d','id'], ascending=[False]*4+[True], kind='mergesort')
top1000_alt = set(o1.id.iloc[:1000])
Bs = s[s.ligand_id.isin(top1000_alt)].copy(); C_alt = float(m_alt_full.loc[Bs.index].min())
gbB = (C_alt + (1-C_alt)*pwithin(Bs)).where(Bs.gbsa_score.notna(), C_alt)
oB = pd.DataFrame({'m':pd.concat([Bs.p_dock,Bs.p_cont,Bs.pg_alt,gbB],axis=1).min(axis=1),'g':Bs.pg_alt,'c':Bs.p_cont,'d':Bs.p_dock,'b':gbB,'id':Bs.ligand_id}).sort_values(['m','g','c','d','b','id'], ascending=[False]*5+[True], kind='mergesort')
shared_B = len(set(oB.id.iloc[:200]) & cur_fin)
newc = t1[t1.ligand_id.isin(top1000_alt - set(s.ligand_id))]; thr_B = float(oB.m.iloc[199])
L.add('T05d','the four-axis score of a rescored compound never exceeds its three-axis score (bound that keeps the never-rescored entrants out of the final list)', int((pd.concat([s.p_dock,s.p_cont,s.pg_alt,s.p_gbsa],axis=1).min(axis=1) <= m_alt_full.loc[s.index]+1e-12).all()), 1, 'definition of the minimum', 'check on all 1,000 rescored compounds', tol=0)
reach = int((m_alt_full.loc[newc.index] >= thr_B).sum())
L.add('T05d','compounds entering the new first-stage top 1,000 without MM-GBSA energies whose three-axis value reaches the final-200 threshold', reach, 0, 'recomputation', 'count', tol=0)
L.ref('T05d','compounds entering the new first-stage top 1,000 that were never rescored', len(newc), 63, 'first computation (ad hoc script)', 'count', tol=0)
L.ref('T05d','top 100 of the current final ranking that stay in the final 200', ret100, 78, 'first computation (ad hoc script)', 'count', tol=0)
L.ref('T05d','top 15 of the current final ranking that stay in the final 200', ret15, 14, 'first computation (ad hoc script)', 'count', tol=0)
L.ref('T05d','final 200 shared when the MM-GBSA percentiles are also recomputed (B)', shared_B, 157, 'first computation (ad hoc script)', 'count', tol=0)
rows[0].update(final_top100_of_current_retained=ret100, final_top15_of_current_retained=ret15, final_top200_shared_if_MMGBSA_percentiles_also_recomputed=shared_B,
               never_rescored_compounds_entering_first_stage_top1000=len(newc), highest_first_stage_value_among_them=round(float(m_alt_full.loc[newc.index].max()),3), final_200_threshold_value_with_alternative_descriptor=round(thr_B,3), never_rescored_compounds_reaching_the_final_200=reach)
T05d = pd.DataFrame(rows); T05d.to_csv(f'{TB}/T05d_effect_of_pose_metric_on_selection.csv', index=False); print(T05d.T.to_string())
# occupancy vs agreement in the top 200
top200 = df[(df.tier.astype(str).str[0]=='1')&(df.rank_consensus_clean_V3<=200)].ligand_id.tolist()
X = pd.DataFrame({'receptors_with_pose_in_crystal_pocket': df.set_index('ligand_id').loc[top200,'geo_in_pocket_nrec'].astype(int).values,
                  'agree_NN': agree_nn.loc[top200].values, 'agree_mapped': agree_map.loc[top200].values}, index=top200)
tab = pd.concat([pd.crosstab(X.receptors_with_pose_in_crystal_pocket, X.agree_NN).add_prefix('pipeline NN agreement = '), pd.crosstab(X.receptors_with_pose_in_crystal_pocket, X.agree_mapped).add_prefix('atom-mapped agreement = ')], axis=1)
tab.insert(0,'compounds', X.groupby('receptors_with_pose_in_crystal_pocket').size())
tab.to_csv(f'{TB}/T05e_pocket_occupancy_vs_pose_agreement_top200.csv'); print(tab)
L.add('T05e','sum of compounds in the occupancy/agreement table equals 200', int(tab.compounds.sum()), 200, 'recomputation', 'count', tol=0)
L.save()
