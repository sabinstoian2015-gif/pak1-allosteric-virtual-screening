"""B2. T03 (component distributions and correlations), T04 (re-percentiled geometric score and descriptor overlap), at stage 1 and in the final four-axis ranking."""
import sys
sys.path.insert(0, '<HOME>/rev/scripts')
import numpy as np, pandas as pd
from scipy.stats import spearmanr, rankdata
from common import *
from chk import Log
L = Log('b2'); TB = f'{OUT}/tables'
df = load_v3(); t1 = tier1(df).reset_index(drop=True)
s = df[df.gbsa_status=='scored'].reset_index(drop=True)
top200_final = set(df.loc[(df.tier.astype(str).str[0]=='1') & (df.rank_consensus_clean_V3<=200),'ligand_id'])
AX = ['p_dock','p_cont','p_geo','p_gbsa']
C4 = ['geo_mean_cons5','geo_in_pocket_nrec','geo_anchor_nrec','pose_agree_2A']

# ---------------- T03a distributions
def dist(d, col, label):
    x = d[col].astype(float)
    return dict(population=label, axis=col, n=int(x.notna().sum()), mean=round(x.mean(),3), sd=round(x.std(ddof=1),3), min=round(x.min(),3), q25=round(x.quantile(.25),3), median=round(x.median(),3), q75=round(x.quantile(.75),3), max=round(x.max(),3), distinct_values=int(x.nunique()))
rows = [dist(t1,a,'Tier 1 (n=5,011)') for a in ['p_dock','p_cont','p_geo']] + [dist(s,a,'MM-GBSA-scored set (n=1,000)') for a in AX]
T03a = pd.DataFrame(rows); T03a.to_csv(f'{TB}/T03a_axis_distributions.csv', index=False)
ref = pd.read_csv(f'{PG}/results_stats/stats_A_axis_geometry.csv')
for _, r in ref.iterrows():
    pop = 'Tier 1 (n=5,011)' if r['set'].startswith('tier1') else 'MM-GBSA-scored set (n=1,000)'
    m = T03a[(T03a.population==pop)&(T03a.axis==r['axis'])].iloc[0]
    L.add('T03a', f"{pop} {r['axis']} mean", m['mean'], r['mean'], 'PGEO_TEST stats_A_axis_geometry.csv', 'recomputed from V3 table', tol=1e-3)
    L.add('T03a', f"{pop} {r['axis']} sd", m['sd'], r['sd'], 'PGEO_TEST stats_A_axis_geometry.csv', 'recomputed (ddof=1) from V3 table', tol=1e-3)
    L.add('T03a', f"{pop} {r['axis']} distinct", m['distinct_values'], r['distinct'], 'PGEO_TEST stats_A_axis_geometry.csv', 'nunique', tol=0)

# ---------------- T03b raw descriptor distributions
rows=[]
for c in C4 + ['plip_contacts_mean8','plip_cons5_mean']:
    x = t1[c].astype(float)
    rows.append(dict(descriptor=c, population='Tier 1 (n=5,011)', n_distinct_values=int(x.nunique()), mean=round(x.mean(),3), sd=round(x.std(ddof=1),3), min=x.min(), median=x.median(), max=x.max(),
                     most_common_value=x.value_counts().index[0], share_at_most_common_value=round(x.value_counts(normalize=True).iloc[0],3)))
pd.DataFrame(rows).to_csv(f'{TB}/T03b_raw_descriptor_distributions.csv', index=False)

# ---------------- T03c correlations (Spearman)
def corr(d, cols, label):
    M = d[cols].astype(float).corr(method='spearman')
    out = M.copy(); out.insert(0,'population',label); out.index.name='variable'; return out.reset_index()
c1 = corr(t1, ['p_dock','p_cont','p_geo'], 'Tier 1 (n=5,011)')
c2 = corr(s, AX, 'MM-GBSA-scored set (n=1,000)')
c3 = corr(t1.assign(pc_cov=t1.geo_mean_cons5.rank(pct=True), pc_pocket=t1.geo_in_pocket_nrec.rank(pct=True), pc_anchor=t1.geo_anchor_nrec.rank(pct=True), pc_agree=t1.pose_agree_2A.rank(pct=True)),
          ['p_dock','p_cont','p_geo','pc_cov','pc_pocket','pc_anchor','pc_agree'], 'Tier 1 (n=5,011), geometric sub-descriptors as percentiles')
pd.concat([c1,c2,c3], ignore_index=True).to_csv(f'{TB}/T03c_axis_correlations_spearman.csv', index=False)
# checks: component overlap file of PGEO_TEST
co = pd.read_csv(f'{PG}/results/component_overlap.csv')
for _, r in co.iterrows():
    L.add('T03c', f"rho({r.component}, P_geo)", round(spearmanr(t1[r.component], t1.p_geo)[0],3), r.rho_with_Pgeo, 'PGEO_TEST component_overlap.csv', 'scipy spearmanr on V3 table', tol=1e-3)
    L.add('T03c', f"rho({r.component}, P_contact)", round(spearmanr(t1[r.component], t1.p_cont)[0],3), r.rho_with_Pcontact, 'PGEO_TEST component_overlap.csv', 'same', tol=1e-3)
    # second route: Pearson on ranks
    a = rankdata(t1[r.component]); b = rankdata(t1.p_cont)
    L.add('T03c', f"rho({r.component}, P_contact) second route", round(float(np.corrcoef(a,b)[0,1]),3), r.rho_with_Pcontact, 'PGEO_TEST component_overlap.csv', 'Pearson of average ranks (numpy)', tol=1e-3)

# ---------------- reproduce P_geo from its four descriptors
pc = pd.DataFrame({c: t1[c].rank(pct=True, method='average') for c in C4})
pg_repro = pc.mean(axis=1)
L.add('T04', 'P_geo reproduced from the four descriptor percentiles (max |diff|)', float((pg_repro - t1.p_geo).abs().max()), 0.0, 'V3 table p_geo', 'mean of four average-rank percentiles / N', tol=1e-9)

# ---------------- T04 stage-1 variants of P_geo
def order_ids(d, m, g, c, dk, n=200):
    o = pd.DataFrame({'m':m,'g':g,'c':c,'d':dk,'id':d.ligand_id})
    o = o.sort_values(['m','g','c','d','id'], ascending=[False,False,False,False,True], kind='mergesort')
    return list(o.id.iloc[:n]), o
cur_ids = set(t1.loc[t1.rank_consensus_clean<=200,'ligand_id'])
pct = lambda x: x.rank(pct=True, method='average')
VAR = {
 'current P_geo (mean of four percentiles)': pg_repro,
 'P_geo re-percentiled (uniform, "balanced")': pct(pg_repro),
 'without the Glu315-anchor descriptor (three terms)': pc[['geo_mean_cons5','geo_in_pocket_nrec','pose_agree_2A']].mean(axis=1),
 'without the core-residue-coverage descriptor (three terms)': pc[['geo_in_pocket_nrec','geo_anchor_nrec','pose_agree_2A']].mean(axis=1),
 'without the pocket-occupancy descriptor (three terms)': pc[['geo_mean_cons5','geo_anchor_nrec','pose_agree_2A']].mean(axis=1),
 'without the cross-receptor agreement descriptor (three terms)': pc[['geo_mean_cons5','geo_in_pocket_nrec','geo_anchor_nrec']].mean(axis=1),
 'occupancy + agreement only (two terms)': pc[['geo_in_pocket_nrec','pose_agree_2A']].mean(axis=1),
 'occupancy + agreement only, re-percentiled': pct(pc[['geo_in_pocket_nrec','pose_agree_2A']].mean(axis=1)),
 'cross-receptor agreement only': pc['pose_agree_2A'],
}
rows=[]
for name,g in VAR.items():
    m3 = pd.concat([t1.p_dock,t1.p_cont,g],axis=1).min(axis=1)
    ids,o = order_ids(t1, m3, g, t1.p_cont, t1.p_dock)
    top = t1.loc[t1.ligand_id.isin(ids)].set_index('ligand_id').loc[ids]
    gg = pd.Series(g.values, index=t1.ligand_id).loc[ids]
    lim = pd.DataFrame({'dock':top.p_dock.values,'contacts':top.p_cont.values,'geo':gg.values}).idxmin(axis=1).value_counts()
    if name.startswith('P_geo re-percentiled'): ids_bal_stage1 = ids
    rows.append(dict(variant=name, sd_of_geometric_axis=round(float(g.std(ddof=1)),3), stage1_top200_shared_with_current=len(set(ids)&cur_ids),
                     limiting_axis_in_top200_docking=int(lim.get('dock',0)), limiting_contacts=int(lim.get('contacts',0)), limiting_geometry=int(lim.get('geo',0)),
                     spearman_with_current_P_geo=round(spearmanr(g, t1.p_geo)[0],3)))
T04a = pd.DataFrame(rows); T04a.to_csv(f'{TB}/T04a_stage1_geometric_score_variants.csv', index=False)
print(T04a.to_string(index=False))
lv = pd.read_csv(f'{PG}/results/library_variants_stage1_top200.csv').set_index('variant')
mapping = {'current P_geo (mean of four percentiles)':'current_4terms','without the Glu315-anchor descriptor (three terms)':'no_anchor_3terms','occupancy + agreement only (two terms)':'lean_pocket+agree','occupancy + agreement only, re-percentiled':'lean_pocket+agree_reranked','cross-receptor agreement only':'agreement_only'}
for r in rows:
    if r['variant'] in mapping:
        k = mapping[r['variant']]
        L.add('T04a', f"{r['variant']}: shared top200 (reported {lv.loc[k,'top200_shared_with_current']})", r['stage1_top200_shared_with_current'], int(lv.loc[k,'top200_shared_with_current']), 'PGEO_TEST library_variants_stage1_top200.csv', 'independent re-implementation with explicit tie-break keys (+ligand_id)', tol=0)
        L.add('T04a', f"{r['variant']}: limiting geometry count", r['limiting_geometry'], int(lv.loc[k,'limit_geo']), 'PGEO_TEST library_variants_stage1_top200.csv', 'idxmin of the three axes', tol=0)
        L.add('T04a', f"{r['variant']}: SD of axis", r['sd_of_geometric_axis'], float(lv.loc[k,'sd_of_axis']), 'PGEO_TEST library_variants_stage1_top200.csv', 'std ddof=1', tol=1e-3)
# the pre-declared "balanced" ranking is a shipped column of the V2/V3 tables: compare against it directly
bal_ids = set(t1.loc[t1.rank_consensus_balanced_clean<=200,'ligand_id'])
bal_row = T04a[T04a.variant.str.startswith('P_geo re-percentiled')].iloc[0]
L.add('T04a','balanced variant: top 200 identical to the shipped rank_consensus_balanced_clean top 200', len(bal_ids & set(ids_bal_stage1)), 200, 'V3 table rank_consensus_balanced_clean', 'independent re-implementation vs shipped column', tol=0)
L.add('T04a','balanced variant: shared with the stage-1 top 200 (manuscript/AUDIT 159)', int(bal_row.stage1_top200_shared_with_current), 159, 'PGEO_TEST AUDIT_manuscript_v5.md', 'reported number', tol=0)
L.find('PGEO_TEST library_variants_stage1_top200.csv, row current_reranked', 'That row (limiting counts 52 docking / 71 contacts / 77 geometry, SD 0.288) re-percentiles the mean of the RAW descriptors, not the pre-declared balanced variant (percentile of P_geo, shipped as rank_consensus_balanced_clean). Both keep 159 of 200, but the limiting counts of the balanced variant are 59 / 71 / 70 and its SD is 0.289. Use 59/71/70 if limiting counts are quoted for the balanced variant at stage 1.')
L.ref('T04a','current P_geo variant equals the shipped V2 top 200 (shared = 200)', int(T04a.iloc[0].stage1_top200_shared_with_current), 200, 'V3 table rank_consensus_clean', 'reproduction of the shipped stage-1 ranking')
L.ref('T04a','balanced variant, stage 1 (manuscript/AUDIT: 159)', int(T04a.iloc[1].stage1_top200_shared_with_current), 159, 'PAK1_PGEO_TEST/AUDIT_manuscript_v5.md', 'reported number')

# ---------------- T04b the same test in the final four-axis ranking (scored set)
pg_bal_pool = pg_repro.rank(pct=True, method='average')
bal = pd.Series(pg_bal_pool.values, index=t1.ligand_id)
s2 = s.copy(); s2['p_geo_bal'] = s2.ligand_id.map(bal)
assert s2.p_geo_bal.notna().all()
def final_top(d, geo_col):
    m = d[['p_dock','p_cont',geo_col,'p_gbsa']].min(axis=1)
    o = pd.DataFrame({'m':m,'g':d[geo_col],'c':d.p_cont,'d':d.p_dock,'b':d.p_gbsa,'id':d.ligand_id}).sort_values(['m','g','c','d','b','id'], ascending=[False]*5+[True], kind='mergesort')
    ids = list(o.id.iloc[:200]); top = d.set_index('ligand_id').loc[ids]
    lim = top[['p_dock','p_cont',geo_col,'p_gbsa']].idxmin(axis=1).replace({geo_col:'p_geo'}).value_counts().to_dict()
    return ids, lim, int((m.round(12)==m.sort_values(ascending=False).round(12).iloc[199]).sum())
ids_cur, lim_cur, tie_cur = final_top(s2, 'p_geo')
ids_bal, lim_bal, tie_bal = final_top(s2, 'p_geo_bal')
L.add('T04b','V3 top 200 reproduced from min of four axes', len(set(ids_cur)&top200_final), 200, 'V3 table rank_consensus_clean_V3', 'min4 + pipeline tie-break', tol=0)
res = [dict(ranking='primary (P_geo as in the manuscript)', shared_with_V3_top200=200, limiting_P_geo=lim_cur.get('p_geo',0), limiting_P_contact=lim_cur.get('p_cont',0), limiting_P_dock=lim_cur.get('p_dock',0), limiting_P_gbsa=lim_cur.get('p_gbsa',0), compounds_tied_at_200th_value=tie_cur),
       dict(ranking='P_geo re-percentiled over Tier 1 before the minimum (MM-GBSA set and C unchanged)', shared_with_V3_top200=len(set(ids_bal)&set(ids_cur)), limiting_P_geo=lim_bal.get('p_geo',0), limiting_P_contact=lim_bal.get('p_cont',0), limiting_P_dock=lim_bal.get('p_dock',0), limiting_P_gbsa=lim_bal.get('p_gbsa',0), compounds_tied_at_200th_value=tie_bal)]
T04b = pd.DataFrame(res); T04b.to_csv(f'{TB}/T04b_final_ranking_balanced_Pgeo.csv', index=False); print(T04b.to_string(index=False))
L.ref('T04b','balanced final: shared with V3 top 200 (2 Nov report: 144)', res[1]['shared_with_V3_top200'], 144, 'PGEO_TEST REPORT_stats_and_plan.md / stats_B', 'independent re-implementation')
L.ref('T04b','limiting counts primary: P_geo 120', res[0]['limiting_P_geo'], 120, 'manuscript v13 Section 3.4', 'idxmin in AX order')
L.ref('T04b','limiting counts primary: P_contact 34', res[0]['limiting_P_contact'], 34, 'manuscript v13', 'idxmin')
L.ref('T04b','limiting counts primary: P_dock 23', res[0]['limiting_P_dock'], 23, 'manuscript v13', 'idxmin')
L.ref('T04b','limiting counts primary: P_gbsa 23', res[0]['limiting_P_gbsa'], 23, 'manuscript v13', 'idxmin')
L.ref('T04b','balanced limiting: P_gbsa 67', res[1]['limiting_P_gbsa'], 67, 'PGEO_TEST stats_run_log.txt', 'idxmin')
L.ref('T04b','balanced limiting: P_dock 53', res[1]['limiting_P_dock'], 53, 'PGEO_TEST stats_run_log.txt', 'idxmin')
L.ref('T04b','balanced limiting: P_geo 46', res[1]['limiting_P_geo'], 46, 'PGEO_TEST stats_run_log.txt', 'idxmin')
L.ref('T04b','balanced limiting: P_cont 34', res[1]['limiting_P_contact'], 34, 'PGEO_TEST stats_run_log.txt', 'idxmin')
# shipped weakest_axis_V3 for the V3 top 200 (ties joined with '+')
wa = df[(df.tier.astype(str).str[0]=='1')&(df.rank_consensus_clean_V3<=200)].weakest_axis_V3.value_counts().to_dict()
print('weakest_axis_V3 in top 200:', wa)

# ---------------- T04c contact counts vs geometric residue coverage (information overlap)
t1['contacts_3_nonconserved'] = t1.plip_contacts_mean8 - t1.plip_cons5_mean
rows=[]
pairs = [('geo_mean_cons5','plip_contacts_mean8','core-residue coverage (4 A heavy-atom proximity, 5 residues) vs PLIP contact count (8 residues)'),
         ('geo_mean_cons5','plip_cons5_mean','core-residue coverage vs PLIP contacts restricted to the same 5 residues'),
         ('geo_mean_cons5','contacts_3_nonconserved','core-residue coverage vs PLIP contacts to the 3 residues outside the core set (Lys299, Met344, Phe408)'),
         ('plip_contacts_mean8','plip_cons5_mean','PLIP contact count (8) vs PLIP contacts restricted to the 5 core residues'),
         ('p_cont','p_geo','P_contact vs P_geo'),('p_cont','p_dock','P_contact vs P_dock'),('p_geo','p_dock','P_geo vs P_dock')]
for a,b,desc in pairs:
    r = spearmanr(t1[a], t1[b])[0]
    r2 = float(np.corrcoef(rankdata(t1[a]), rankdata(t1[b]))[0,1])
    rows.append(dict(variable_1=a, variable_2=b, comparison=desc, spearman_rho_tier1=round(r,3), second_route_pearson_of_ranks=round(r2,3), n=len(t1)))
    L.add('T04c', f'rho({a},{b})', round(r,3), round(r2,3), 'V3 table (Tier 1)', 'scipy spearmanr vs numpy Pearson of average ranks', tol=1e-3)
pd.DataFrame(rows).to_csv(f'{TB}/T04c_contact_vs_geometric_coverage_overlap.csv', index=False)
print(pd.DataFrame(rows)[['variable_1','variable_2','spearman_rho_tier1']].to_string(index=False))
L.save()
