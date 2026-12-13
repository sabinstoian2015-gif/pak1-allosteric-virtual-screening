"""B1. T01 (sensitivity variants), T02 (baselines vs final top 200), T02b (property profile of the compared top-200 sets).
Everything is recomputed from the shipped V3 table and the shipped per-pose table; the author's variants_overview.csv is used only as a reference to compare against."""
import sys, re
sys.path.insert(0, '<HOME>/rev/scripts/vendor'); sys.path.insert(0, '<HOME>/rev/scripts')
import numpy as np, pandas as pd
from scipy.stats import hypergeom, spearmanr
import gbsa_core as G
from common import *
from chk import Log
L = Log('b1')
TB = f'{OUT}/tables'

df = load_v3(); ship = df.set_index('ligand_id'); t1 = tier1(df)
A = ship[ship.gbsa_status=='scored'].sort_values('rank_consensus_clean').index.tolist()
Bc = sorted(ship[ship.gbsa_status.astype(str).str.startswith('scored (V2')].index.tolist())
top200 = set(t1.loc[t1.rank_consensus_clean_V3<=200,'ligand_id'])
assert len(top200)==200

# ------------------------------------------------------------------ T01 sensitivity variants
P = pd.read_csv(f"{V3}/mmgbsa/gbsa_per_pose.csv").rename(columns={'dG_igb2':'dG','dG_igb5':'dG5','net_charge':'charge'})[['ligand_id','receptor','pose_in_pocket','dG','dG5','n_heavy_atoms','logP','charge']]
T = ship[['tier','n_heavy_atoms','logP','net_charge_docked_state','p_dock','p_cont','p_geo','p_cons']].copy()
c = float(ship.loc[A,'p_cons'].min())
src = open(f"{V3}/scripts/build_v3.py").read()
specs = []
for name in ('ONE_CHANGE','REFERENCES'):
    body = re.search(name + r"\s*=\s*\[(.*?)\n\]", src, re.S).group(1)
    specs += eval('[' + body + ']', {'dict': dict, '__builtins__': {}})
assert len(specs)==23
ov = pd.read_csv(f"{V3}/sensitivity/variants_overview.csv").set_index('id')
fam0,_,_ = G.family(P, T, A, Bc, G.PRIMARY, c)
rk0, _ = G.rank_scored(T, fam0, A, 'min')
prim_top = {k: set(rk0[rk0<=k].index) for k in (50,100,200,500)}
# V2 top-200 (stage-1 three-axis) for the second overlap column
v2top = set(t1.loc[t1.rank_consensus_clean<=200,'ligand_id'])

def describe(o):
    """what changes, and what is refitted / recomputed, derived from the specification dict of the build script (not typed by hand)"""
    d = dict(primary_choice='', alternative='', regression_refitted='No (primary per-receptor fits reused)', fit_set='3,591 in-pocket complexes of the 1,000-compound cohort (4 receptor-specific fits)',
             within_class_percentile_recomputed='Yes (from the variant score S)', C_and_other_axes='C = 0.5031 and the p_dock, p_cont and p_geo percentiles (Tier-1 reference) unchanged')
    k = set(o)
    if 'pocket' in k:
        d.update(primary_choice='only poses inside the crystal pocket enter the fit and the score', alternative='all poses enter, wherever the ligand sits',
                 regression_refitted='Yes (refitted on all 4,000 complexes)', fit_set='all 4,000 complexes of the 1,000-compound cohort')
    if 'min_receptors' in k:
        d.update(primary_choice='S defined if >= 2 receptors have an in-pocket pose', alternative=f"S defined if >= {o['min_receptors']} receptor(s) have an in-pocket pose")
    if 'terms' in k:
        tm = o['terms']
        d.update(primary_choice='dG ~ heavy atoms + logP + charge class (per receptor)')
        if tm == 'per_heavy_atom':
            d.update(alternative='dG divided by heavy atoms; mean and SD of dG/HA refitted per receptor (no regression)', regression_refitted='Yes (replaced by per-heavy-atom normalization, refitted per receptor)')
        elif tm == ():
            d.update(alternative='no correction: z-score of raw dG per receptor (intercept only)', regression_refitted='Yes (intercept-only model, refitted per receptor)')
        else:
            d.update(alternative='dG ~ ' + ' + '.join({'HA':'heavy atoms','logP':'logP','HA2':'(heavy atoms)^2','charge':'charge class'}[x] for x in tm), regression_refitted='Yes (refitted per receptor)')
    if 'igb' in k:
        d.update(primary_choice='GB-OBC1 (igb = 2) energies', alternative='GB-OBC2 (igb = 5) energies, same minimized structures', regression_refitted='Yes (refitted on the igb = 5 energies)')
    if 'receptors' in k:
        d.update(primary_choice='mean over the four receptors', alternative='mean over ' + ', '.join(o['receptors']).replace('4zloA','4ZLO-A').replace('4zjiA','4ZJI-B').replace('4zjiD','4ZJI-D').replace('4zjjA','4ZJJ-A') + ' only (one receptor left out of the MM-GBSA mean only; docking, contact and geometry axes still use all four)',
                 regression_refitted='No (per-receptor fits are independent of which receptors are averaged)')
    if 'agg' in k:
        d.update(primary_choice='mean of the receptor z-scores', alternative={'median':'median of the receptor z-scores','best':'most favorable receptor z-score','second_best':'second most favorable receptor z-score'}[o['agg']])
    if 'class_rank' in k:
        d.update(primary_choice='percentile inside each charge class', alternative='one percentile over all scored compounds (charge classes pooled)')
    if 'scale' in k:
        d.update(primary_choice='p_gbsa = C + (1 - C) x within-class percentile (linear map onto [C, 1])')
        if o['scale']=='quantile':
            d.update(alternative='p_gbsa matched to the pooled distribution of p_dock, p_cont, p_geo inside the scored set (quantile map)', C_and_other_axes='C not used; other axes unchanged')
        else:
            d.update(alternative='p_gbsa = within-class percentile on [0, 1], no map onto [C, 1]', C_and_other_axes='C not used; other axes unchanged')
    if 'combine' in k:
        d.update(primary_choice='p_cons = minimum of the four percentiles', regression_refitted='No (primary fits and primary p_gbsa reused)', within_class_percentile_recomputed='No (primary p_gbsa reused)')
        d.update(alternative={'mean':'arithmetic mean of the four percentiles','gmean':'geometric mean of the four percentiles','tiebreak':'three-axis (V2) score kept; p_gbsa only orders compounds that tie on it','gbsa_only':'ranking by p_gbsa alone'}[o['combine']])
    return d

rows, rankcols = [], {}
for tup in specs:
    vid, name, what, o = tup[:4]
    spec = dict(G.PRIMARY, **o)
    fv,_,_ = G.family(P, T, A, Bc, spec, c)
    rv, scv = G.rank_scored(T, fv, A, spec['combine'])
    rankcols[vid] = rv
    tops = {k: set(rv[rv<=k].index) for k in (50,100,200,500)}
    rho = spearmanr(rv.reindex(A), rk0.reindex(A))[0]
    # share of the 1,000 for which MM-GBSA is the limiting family (variant)
    wa = G.weakest_axis(T, fv, A)
    share = float((wa=='mmgbsa').mean() + 0) if False else float(wa.str.contains('mmgbsa').mean())
    d = describe(o)
    row = dict(id=vid, kind=('one-change variant' if vid.startswith('G') else 'reference ranking (not a one-change neighbor)'), short_name=name, what_changes_vs_primary=what, **d,
               in_20_ranking_stability_index=('Yes' if vid.startswith('G') else 'No'),
               shared_with_V3_top50=len(tops[50]&prim_top[50]), shared_with_V3_top100=len(tops[100]&prim_top[100]), shared_with_V3_top200=len(tops[200]&prim_top[200]), shared_with_V3_top500=len(tops[500]&prim_top[500]),
               shared_with_V2_three_axis_top200=len(tops[200]&v2top), spearman_with_V3_over_1000=round(rho,4), share_of_1000_limited_by_MMGBSA=round(share,3), n_compounds_with_undefined_S=int(fv.loc[A,'S'].isna().sum()))
    rows.append(row)
    # --- checks against the author's shipped overview
    for k_, col in ((50,'top50_overlap_V3'),(100,'top100_overlap_V3'),(200,'top200_overlap_V3'),(500,'top500_overlap_V3')):
        L.add('T01', f'{vid} shared with V3 top{k_}', len(tops[k_]&prim_top[k_]), int(ov.loc[vid,col]), 'V3/sensitivity/variants_overview.csv', 're-run of gbsa_core.family/rank_scored on the shipped per-pose table vs shipped overview')
    L.add('T01', f'{vid} shared with V2 top200', len(tops[200]&v2top), int(ov.loc[vid,'top200_overlap_V2']), 'V3/sensitivity/variants_overview.csv', 'same')
    L.add('T01', f'{vid} undefined S', row['n_compounds_with_undefined_S'], int(ov.loc[vid,'n_undefined']), 'V3/sensitivity/variants_overview.csv', 'same')
    L.add('T01', f'{vid} Spearman with V3', row['spearman_with_V3_over_1000'], float(ov.loc[vid,'spearman_with_V3']), 'V3/sensitivity/variants_overview.csv', 'Spearman of rank vectors; tolerance 3e-3 (shipped per-pose dG rounded to 4 decimals)', tol=3e-3)
    L.add('T01', f'{vid} share limited by MM-GBSA', row['share_of_1000_limited_by_MMGBSA'], float(ov.loc[vid,'gbsa_limiting_share']), 'V3/sensitivity/variants_overview.csv', 'weakest_axis contains mmgbsa; tolerance 2e-3', tol=2e-3)
T01 = pd.DataFrame(rows)
# stability index: number of the 20 rankings (primary + G01..G19) placing a compound in the top 200
cnt = pd.Series(0, index=A)
cnt += (rk0.reindex(A)<=200).astype(int)
for vid in [r['id'] for r in rows if r['id'].startswith('G')]:
    cnt += (rankcols[vid].reindex(A)<=200).astype(int)
idx178 = int(((cnt>=16) & (rk0.reindex(A)<=200)).sum())
L.ref('T01','stability index: V3 top-200 members in >= 16 of 20 rankings', idx178, 178, 'manuscript v13 Section 3.4 / V3 README Section 5', 'recomputed from the 20 rank vectors')
L.ref('T01','compounds with n_gbsa_variants_top200 >= 16 among V3 top 200 (shipped column)', int(((ship.loc[A,'n_gbsa_variants_top200']>=16)&(rk0.reindex(A)<=200)).sum()), 178, 'V3 ranking_consensus.csv n_gbsa_variants_top200', 'column count')
T01.to_csv(f'{TB}/T01_sensitivity_variants_G01-G19_R1-R4.csv', index=False)
pd.DataFrame({'ligand_id':A, 'primary_rank': rk0.reindex(A).to_numpy(), 'n_of_20_rankings_in_top200': cnt.to_numpy(), **{v: rankcols[v].reindex(A).to_numpy() for v in rankcols}}).to_csv(f'{TB}/T01b_rank_of_each_compound_under_each_variant.csv', index=False)
print('T01 done', T01.shape)

# ------------------------------------------------------------------ T02 baselines vs final top 200
def topset(d, col, ascending, n=200):
    s = d.sort_values([col,'ligand_id'], ascending=[ascending, True], kind='mergesort')
    return set(s.ligand_id.iloc[:n]), s
def tie_range(d, col, ascending, final, n=200):
    """overlap range over all possible tie orders at the cut-off"""
    s = d.sort_values(col, ascending=ascending, kind='mergesort')
    cut = s[col].iloc[n-1]
    better = s[(s[col] < cut) if ascending else (s[col] > cut)]
    tied = s[s[col]==cut]
    lo_n = len(better); need = n - lo_n
    fin_b = len(set(better.ligand_id)&final); fin_t = len(set(tied.ligand_id)&final)
    lo = fin_b + max(0, need-(len(tied)-fin_t)); hi = fin_b + min(need, fin_t)
    return len(tied), lo, hi
t1 = t1.copy()
t1['min_dock_cont'] = t1[['p_dock','p_cont']].min(axis=1)
t1['min3'] = t1[['p_dock','p_cont','p_geo']].min(axis=1)
BASE = [
 ('Raw Vina score (most favorable of the four receptors)', 'best_raw_vina', True, 'docking alone, no correction'),
 ('Best per-receptor Z-score (no size/logP correction)', 'bestZ', True, 'docking alone, receptor-standardized'),
 ('Size- and logP-corrected docking score (P_dock axis)', 'bestZ_sizecorrected', True, 'docking alone, corrected (the docking axis of the workflow)'),
 ('Interaction contacts alone (P_contact axis)', 'p_cont', False, 'PLIP contacts alone'),
 ('Geometric pose score alone (P_geo axis)', 'p_geo', False, 'pose descriptors alone'),
 ('Two axes: min(P_dock, P_contact)', 'min_dock_cont', False, 'docking + contacts'),
 ('Three-axis first-stage consensus: min(P_dock, P_contact, P_geo)', 'min3', False, 'first-stage ranking before MM-GBSA (V2 score); membership taken from the pipeline rank (tie-break P_geo, P_contact, P_dock)'),
]
PIPELINE_ORDER = {'min3': 'rank_consensus_clean'}   # columns whose top 200 is defined by the pipeline's own rank (tie-break keys)
rows=[]
for name,col,asc,desc in BASE:
    ntie, lo, hi = tie_range(t1, col, asc, top200)
    if col in PIPELINE_ORDER:
        ids, s = topset(t1, PIPELINE_ORDER[col], True)
        ids2 = set(t1.loc[t1[PIPELINE_ORDER[col]]<=200,'ligand_id'])          # second route: boolean mask on the shipped rank column
    else:
        ids, s = topset(t1, col, asc)
        order = np.lexsort((t1.ligand_id.to_numpy(), t1[col].to_numpy() * (1 if asc else -1)))     # second route: numpy lexsort
        ids2 = set(t1.ligand_id.to_numpy()[order[:200]])
    inter = len(ids & top200)
    L.add('T02', f'overlap with final top200: {name}', inter, len(ids2 & top200), 'V3 ranking_consensus.csv (Tier 1, n=5,011)', 'pandas stable sort vs numpy lexsort')
    exp = 200*200/len(t1); pval = float(hypergeom.sf(inter-1, len(t1), 200, 200))
    ids500,_ = topset(t1, PIPELINE_ORDER.get(col, col), True if col in PIPELINE_ORDER else asc, 500)
    rows.append(dict(ranking=name, definition=desc, shared_with_final_top200=inter, percent_of_final_top200=round(100*inter/200,1), expected_by_chance=round(exp,1),
                     hypergeometric_p_ge_observed=f'{pval:.2e}', compounds_tied_at_200th_value=ntie, overlap_range_over_tie_orders=f'{lo}-{hi}',
                     final_top200_inside_baseline_top500=len(top200&ids500)))
for nm, ids in (('Final four-axis ranking (reference)', top200),):
    rows.append(dict(ranking=nm, definition='min(P_dock, P_contact, P_geo, P_gbsa) over the 1,000 MM-GBSA-scored compounds', shared_with_final_top200=200, percent_of_final_top200=100.0, expected_by_chance=round(200*200/len(t1),1), hypergeometric_p_ge_observed='', compounds_tied_at_200th_value=0, overlap_range_over_tie_orders='200-200', final_top200_inside_baseline_top500=200))
T02 = pd.DataFrame(rows)
# manuscript-reported values for the checks
L.ref('T02','overlap raw Vina (reported in V3/PGEO audit, 28)', int(T02.iloc[0].shared_with_final_top200), 28, 'PAK1_PGEO_TEST/AUDIT_manuscript_v5.md + earlier verification', 'earlier analysis')
L.ref('T02','overlap size-corrected Z (29)', int(T02.iloc[2].shared_with_final_top200), 29, 'same', 'earlier analysis')
L.ref('T02','overlap min(Pdock,Pcont) (63)', int(T02.iloc[5].shared_with_final_top200), 63, 'same', 'earlier analysis')
L.ref('T02','overlap three-axis stage 1 (153; manuscript v13 Section 3.4)', int(T02.iloc[6].shared_with_final_top200), 153, 'manuscript v13', 'text statement')
T02.to_csv(f'{TB}/T02_baselines_vs_final_top200.csv', index=False)
print(T02.to_string(index=False))

# ------------------------------------------------------------------ T02b property profile of the compared top-200 sets
def prof(ids, label):
    s = t1[t1.ligand_id.isin(ids)]
    return dict(set=label, n=len(s), mean_heavy_atoms=round(s.n_heavy_atoms.mean(),2), mean_MW=round(s.mw.mean(),1), mean_logP_WildmanCrippen=round(s.logP.mean(),2),
                pct_aggregator_risk_flag=round(100*(s.aggregator_risk=='Yes').mean(),1),
                pct_CAUTION=round(100*(s.adpglo_verdict=='CAUTION').mean(),1), pct_CLEAN=round(100*(s.adpglo_verdict=='CLEAN').mean(),1))
rows=[prof(set(t1.ligand_id),'Tier 1 background (n=5,011)')]
for name,col,asc,_ in BASE:
    ids,_s = topset(t1,col,asc); rows.append(prof(ids, 'top 200: ' + name))
rows.append(prof(top200,'final four-axis top 200'))
T02b = pd.DataFrame(rows); T02b.to_csv(f'{TB}/T02b_property_profile_of_top200_sets.csv', index=False)
print(T02b.to_string(index=False))
L.save()
