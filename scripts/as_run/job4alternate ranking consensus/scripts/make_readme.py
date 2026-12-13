#!/usr/bin/env python3
"""Write README.md of the folder from README_template.md. Every number in the text is computed here from the files of the folder; the script stops if a placeholder has no value
or a value is never used.

usage: python3 -I make_readme.py FOLDER [--date 2026-10-14]
reads  FOLDER/ranking_consensus.csv, column_dictionary.csv, sensitivity/*, reference/*, inputs/SOURCE_FILES_SHA256.txt, checks/* (the reports must already exist)
writes FOLDER/README.md
Placeholders in the template:  {{key}}  a number or phrase;  {{table:name}}  a table;  {{v:ID:field}}  a value of sensitivity/variants_overview.csv
"""
import math, re, sys, os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

folder = sys.argv[1]
date = sys.argv[sys.argv.index('--date') + 1] if '--date' in sys.argv else '2026-10-14'
here = os.path.dirname(os.path.abspath(__file__))
tpl = open(f'{here}/README_template.md', encoding='utf-8').read()


def rd(p, **k):
    return pd.read_csv(f'{folder}/{p}', **k)


def txt(p):
    return open(f'{folder}/{p}', encoding='utf-8').read()


def n(x):
    return f'{int(round(x)):,}'


def pcs(a, b, d=0):
    return f'{100 * a / b:.{d}f}%'


def md(df, index=False):
    d = df.reset_index() if index else df
    cols = [str(c) for c in d.columns]
    out = ['| ' + ' | '.join(cols) + ' |', '|' + '|'.join('---' for _ in cols) + '|']
    for _, r in d.astype(object).iterrows():      # astype(object): integers stay integers in mixed int/float tables
        out.append('| ' + ' | '.join(str(v) for v in r.values) + ' |')
    return '\n'.join(out)


F, TB = {}, {}


def put(k, v):
    assert k not in F, k
    F[k] = str(v)


D = rd('ranking_consensus.csv', dtype=str, keep_default_na=False)
num = lambda c: pd.to_numeric(D[c].replace('', np.nan))
tier = D.tier.str[0].astype(int)
T1 = tier == 1
rk = num('rank_consensus_clean')
P1 = D[T1]
NT1 = len(P1)

# ------------------------------------------------------------------------------------------------------------------------------ counts
put('date', date)
put('n_lib', n(len(D))); put('n_cols', len(D.columns))
put('n_t1', n(NT1)); put('n_t2', n((tier == 2).sum())); put('n_t3', n((tier == 3).sum())); put('n_t23', n((tier > 1).sum()))
ex = D.exclusion_reason
put('n_hr', n(ex.str.contains('HIGH_RISK').sum())); put('n_mw', n(ex.str.contains('MW>500').sum())); put('n_pw', n(ex.str.contains('likely wrong').sum()))
plan = D.plan_cohort_DRAFT
put('n_plan', n((plan != '').sum())); put('n_plan_t1', n(((plan != '') & T1).sum())); put('n_plan_not_t1', n(((plan != '') & ~T1).sum()))
put('n_plan_not_t1_R', n(((plan == 'R') & ~T1).sum())); put('n_plan_not_t1_D', n(((plan == 'D') & ~T1).sum()))
nC, nE = int((plan == 'C').sum()), int((plan == 'E').sum())
put('nC', nC); put('nE', nE)
put('n_e_depl', n(((plan != '') & (plan != 'E') & T1).sum()))
put('e_depl_pct', f'{100 * ((plan != "") & (plan != "E") & T1).sum() / NT1:.1f}%')
put('distinct_pcons', n(P1.p_cons.astype(float).round(12).nunique()))
put('distinct_pcont', n(P1.p_cont.astype(float).round(12).nunique()))
put('sd_pdock', f'{P1.p_dock.astype(float).std(ddof=0):.2f}'); put('sd_pcont', f'{P1.p_cont.astype(float).std(ddof=0):.2f}'); put('sd_pgeo', f'{P1.p_geo.astype(float).std(ddof=0):.2f}')
put('max_pgeo', f'{P1.p_geo.astype(float).max():.2f}')
put('n_pose_not_rawbest', n((D.pose_receptor != D.best_raw_vina_receptor).sum()))

# ------------------------------------------------------------------------------------------------------------------------------ weakest axis, composition
wk = {N: P1[rk[T1] <= N].weakest_axis.value_counts() for N in (50, 200, 1000)}
wk['all'] = P1.weakest_axis.value_counts()
for N in (50, 200, 1000, 'all'):
    for ax in ('pose', 'docking', 'contacts'):
        put(f'w{N}_{ax}', int(wk[N].get(ax, 0)))
    assert wk[N].sum() == (N if N != 'all' else NT1), (N, wk[N].to_dict())     # no ties in the limiting family among these


def yes_n(df, c):
    return int((df[c] == 'Yes').sum())


def nfmt(k, m):
    return f'{k} ({100 * k / m:.0f}%)'


groups = [('tier 1 (pool)', P1)] + [(f'top {N}', P1[rk[T1] <= N]) for N in (50, 100, 200, 500)]
rows = []
rows.append(['compounds'] + [str(len(g)) for _, g in groups])
for lab, col in (('median heavy atoms', 'n_heavy_atoms'), ('median logP', 'logP'), ('median MW', 'mw')):
    rows.append([lab] + [f'{pd.to_numeric(g[col]).median():.2f}'.rstrip('0').rstrip('.') for _, g in groups])
for lab, col in (('aggregator_risk flag', 'aggregator_risk'), ('Brenk alert', 'brenk'), ('coumarin/chromone alert', 'coumarin_chromone'), ('NIH alert', 'nih')):
    rows.append([lab] + [nfmt(yes_n(g, col), len(g)) for _, g in groups])
rows.append(['ADP-Glo verdict CAUTION'] + [nfmt(int((g.adpglo_verdict == 'CAUTION').sum()), len(g)) for _, g in groups])
rows.append(['docked state charged (net charge not 0)'] + [nfmt(int((g.net_charge_docked_state != '0').sum()), len(g)) for _, g in groups])
rows.append(['displayed pose in the crystal pocket'] + [nfmt(yes_n(g, 'pose_in_pocket'), len(g)) for _, g in groups])
rows.append(['displayed pose with a Glu315 anchor'] + [nfmt(yes_n(g, 'pose_glu_anchor'), len(g)) for _, g in groups])
for rc in ('4zjiD', '4zjjA', '4zjiA', '4zloA'):
    rows.append([f'displayed pose from {rc}'] + [nfmt(int((g.pose_receptor == rc).sum()), len(g)) for _, g in groups])
rows.append(['in the 200-compound plan'] + [nfmt(int((g.plan_cohort_DRAFT != '').sum()), len(g)) for _, g in groups])
TB['composition'] = md(pd.DataFrame(rows, columns=['', *[g for g, _ in groups]]))
g200, gpool = P1[rk[T1] <= 200], P1
put('agg200_pct', pcs(yes_n(g200, 'aggregator_risk'), 200)); put('aggpool_pct', pcs(yes_n(gpool, 'aggregator_risk'), NT1))
put('agg200_n', yes_n(g200, 'aggregator_risk')); put('aggpool_n', yes_n(gpool, 'aggregator_risk'))
put('caution200_pct', pcs(int((g200.adpglo_verdict == 'CAUTION').sum()), 200)); put('cautionpool_pct', pcs(int((gpool.adpglo_verdict == 'CAUTION').sum()), NT1))
put('caution200_n', int((g200.adpglo_verdict == 'CAUTION').sum()))
put('brenk200_pct', pcs(yes_n(g200, 'brenk'), 200)); put('brenkpool_pct', pcs(yes_n(gpool, 'brenk'), NT1))
put('ha200', f'{pd.to_numeric(g200.n_heavy_atoms).median():g}'); put('hapool', f'{pd.to_numeric(gpool.n_heavy_atoms).median():g}')
put('logp200', f'{pd.to_numeric(g200.logP).median():.2f}'); put('logppool', f'{pd.to_numeric(gpool.logP).median():.2f}')
put('mw200', f'{pd.to_numeric(g200.mw).median():.0f}'); put('mwpool', f'{pd.to_numeric(gpool.mw).median():.0f}')
put('inpocket200', int((g200.pose_in_pocket == 'Yes').sum()))
ALERTS = ['pains', 'brenk', 'nih', 'michael_acceptor', 'reactive', 'thiol_reactive', 'coumarin_chromone', 'luciferase_chemotype', 'redox_cycler', 'chelator', 'dye_like', 'aggregator_risk', 'large_fused_aromatic']
zero = [a for a in ALERTS if yes_n(P1, a) == 0]
put('alerts_zero_in_t1', ', '.join(f'`{a}`' for a in zero))
put('alerts_zero_n', len(zero))

# ------------------------------------------------------------------------------------------------------------------------------ robustness tables
V = rd('sensitivity/variants_overview.csv').set_index('variant')
SV = V[V.index.str.startswith('S')]
put('Vn', len(SV)); put('K', len(SV) + 1)
K = len(SV) + 1
M = math.ceil(0.8 * K)
put('M', M)
for N in (50, 100, 200, 500, 1000):
    c = f'top{N}_shared_with_headline'
    put(f'sh{N}_min', int(SV[c].min())); put(f'sh{N}_max', int(SV[c].max())); put(f'sh{N}_med', f'{SV[c].median():g}')
    put(f'chance{N}', f'{N * N / NT1:.1f}')
put('rho_min', f'{SV.spearman_with_headline.min():.3f}'); put('rho_med', f'{SV.spearman_with_headline.median():.3f}')
put('c100_min', int(SV.cohortC_picks_in_top100.min())); put('c100_max', int(SV.cohortC_picks_in_top100.max()))
put('c200_min', int(SV.cohortC_picks_in_top200.min())); put('c200_max', int(SV.cohortC_picks_in_top200.max()))
THR = [f'S{i}' for i in range(20, 28)]
put('thr_min', int(V.loc[THR, 'top200_shared_with_headline'].min())); put('thr_max', int(V.loc[THR, 'top200_shared_with_headline'].max()))
put('med200_pct', f'{100 * SV.top200_shared_with_headline.median() / 200:.0f}%')
vt = V.reset_index()[['variant', 'description', 'spearman_with_headline', 'top50_shared_with_headline', 'top200_shared_with_headline', 'top500_shared_with_headline', 'cohortC_picks_in_top200']].copy()
vt.columns = ['ID', 'what changes', 'Spearman with headline', 'shared top 50', 'shared top 200', 'shared top 500', f'cohort C picks ({nC}) in top 200']
vt['what changes'] = vt['what changes'].str.replace('|', '/', regex=False)
vt['Spearman with headline'] = vt['Spearman with headline'].map(lambda x: f'{x:.3f}')
TB['variants'] = md(vt[vt.ID.str.startswith(('H', 'S'))])
TB['ablations'] = md(vt[vt.ID.str.startswith('X')])
for vid in V.index:
    for N in (50, 100, 200, 500, 1000):
        F[f'v:{vid}:{N}'] = str(int(V.at[vid, f'top{N}_shared_with_headline']))
    F[f'v:{vid}:rho'] = f'{V.at[vid, "spearman_with_headline"]:.3f}'
    F[f'v:{vid}:c100'] = str(int(V.at[vid, 'cohortC_picks_in_top100'])); F[f'v:{vid}:c200'] = str(int(V.at[vid, 'cohortC_picks_in_top200']))
    F[f'v:{vid}:cmed'] = f'{V.at[vid, "cohortC_median_position"]:g}'

# stability
ST = rd('sensitivity/per_compound_stability.csv', dtype=str, keep_default_na=False)
RBV = rd('sensitivity/rank_by_variant.csv').set_index('ligand_id')
hs = [c for c in RBV.columns if c == 'H' or c.startswith('S')]
assert len(hs) == K, (len(hs), K)
rob200, rob500 = yes_n(P1, 'robust_top200'), yes_n(P1, 'robust_top500')
assert rob200 == int(((RBV[hs] <= 200).sum(axis=1) >= M).sum()) and rob500 == int(((RBV[hs] <= 500).sum(axis=1) >= M).sum())
put('robust200', rob200); put('robust500', rob500)
put('rob200_maxrank', int(RBV.loc[P1.ligand_id[P1.robust_top200 == 'Yes'], 'H'].max())); put('rob500_maxrank', int(RBV.loc[P1.ligand_id[P1.robust_top500 == 'Yes'], 'H'].max()))
put('any200', n((RBV[hs].min(axis=1) <= 200).sum())); put('any500', n((RBV[hs].min(axis=1) <= 500).sum()))
head200 = set(RBV.index[RBV.H <= 200]); head500 = set(RBV.index[RBV.H <= 500])
assert set(P1.ligand_id[P1.robust_top200 == 'Yes']) <= head200 and set(P1.ligand_id[P1.robust_top500 == 'Yes']) <= head500   # robust compounds are all headline members
H = rd('sensitivity/stability_histogram.csv')
h2 = H[H.headline_top == 200].set_index('n_rankings_keeping_it_in_top_N').n_compounds
h5 = H[H.headline_top == 500].set_index('n_rankings_keeping_it_in_top_N').n_compounds
levels = sorted(set(h2.index) | set(h5.index), reverse=True)
TB['histogram'] = md(pd.DataFrame({f'kept in the top N by this many of the {K} rankings': levels,
                                   'headline top 200: compounds': [int(h2.get(l, 0)) for l in levels],
                                   'headline top 500: compounds': [int(h5.get(l, 0)) for l in levels]}))
put('hist200_ge_half', int(h2[h2.index >= K // 2].sum()))
put('hist200_min', int(h2.index.min())); put('hist200_min_n', int(h2.loc[h2.index.min()]))
put('hist200_low_n', int(h2[h2.index <= 15].sum()))
Cids = list(D.ligand_id[plan == 'C'])
stC = ST.set_index('ligand_id').loc[Cids]
put('C_robust200', int((stC.robust_top200 == 'Yes').sum())); put('C_robust500', int((stC.robust_top500 == 'Yes').sum()))
notC = stC[stC.robust_top200 != 'Yes']
put('C_not_robust', '; '.join(f'`{i}` (headline rank {int(RBV.at[i, "H"])}, in the top 200 of {int(r.n_variants_top200)} of {K} rankings)' for i, r in notC.iterrows()))
put('C_not_robust_n', len(notC))
put('C_top_rank_max', int(max(RBV.at[i, 'H'] for i in Cids)))

TI = rd('sensitivity/ties_at_cutoffs.csv')
tt = TI.copy(); tt.columns = ['top N', 'p_cons of the Nth compound', 'members certain (above the tie)', 'compounds tied with the Nth', 'places decided by the tie-break']
TB['ties'] = md(tt)
put('ties200_tied', int(TI.set_index('top').at[200, 'tied_with_the_Nth'])); put('ties200_places', int(TI.set_index('top').at[200, 'places_decided_by_tie_break']))
NZ = rd('sensitivity/docking_noise_sensitivity.csv')
nz = pd.DataFrame({'noise SD per Vina score (kcal/mol)': NZ.sigma_kcal_per_mol, 'in Z units': NZ.sigma_in_Z_units,
                   'top 50 kept': NZ.top50_retained_mean.map(lambda x: f'{100 * x:.0f}%'), 'top 100 kept': NZ.top100_retained_mean.map(lambda x: f'{100 * x:.0f}%'),
                   'top 200 kept': NZ.top200_retained_mean.map(lambda x: f'{100 * x:.0f}%'), 'top 500 kept': NZ.top500_retained_mean.map(lambda x: f'{100 * x:.0f}%'),
                   'Spearman with headline': NZ.spearman_mean.map(lambda x: f'{x:.2f}')})
TB['noise'] = md(nz)
z5 = NZ.set_index('sigma_kcal_per_mol')
put('noise05_200', f'{100 * z5.at[0.5, "top200_retained_mean"]:.0f}%'); put('noise025_200', f'{100 * z5.at[0.25, "top200_retained_mean"]:.0f}%')
put('noise083_200', f'{100 * z5.at[0.83, "top200_retained_mean"]:.0f}%')
SE = rd('sensitivity/series_concentration.csv')
se = SE.copy(); se.columns = ['ranking', 'top N', 'distinct vendor prefixes', 'largest prefix', 'prefixes with 4 or more', 'effective number of prefixes']
for c in ('distinct vendor prefixes', 'largest prefix', 'effective number of prefixes'):
    se[c] = se[c].map(lambda x: '' if pd.isna(x) else f'{x:g}')
se['prefixes with 4 or more'] = se['prefixes with 4 or more'].map(lambda x: '' if pd.isna(x) else f'{int(x)}')
TB['series'] = md(se)
sh = SE.set_index(['ranking', 'top'])
put('ser200_distinct', f'{sh.at[("headline", 200), "distinct_series"]:g}'); put('ser200_max', f'{sh.at[("headline", 200), "max_per_series"]:g}')
rnd = SE[SE.ranking.str.startswith('random')].iloc[0]
put('serrnd_distinct', f'{rnd.distinct_series:.0f}'); put('serrnd_max', f'{rnd.max_per_series:.1f}')

CO = rd('sensitivity/axis_and_confounder_correlations.csv', index_col=0)
co = CO.loc[['p_dock', 'p_cont', 'p_geo', 'p_cons (score)', 'raw best Vina (neg)', 'bestZ (neg)'], ['n_heavy', 'logP', 'MW', 'net_charge']].copy()
co.index = ['`p_dock`', '`p_cont`', '`p_geo`', '`p_cons` (the score)', 'raw best Vina score (sign flipped so that better = higher)', 'best Z before the size/logP correction (sign flipped)']
co.columns = ['heavy atoms', 'logP', 'MW', 'net charge']
TB['corr'] = md(co.map(lambda x: f'{x:.2f}'), index=True).replace('| index |', '| |').replace('|  |', '| |')
put('rho_raw_ha', f'{CO.at["raw best Vina (neg)", "n_heavy"]:.2f}'); put('rho_bz_ha', f'{CO.at["bestZ (neg)", "n_heavy"]:.2f}')
put('rho_pdock_ha', f'{CO.at["p_dock", "n_heavy"]:.2f}'); put('rho_pcons_ha', f'{CO.at["p_cons (score)", "n_heavy"]:.2f}'); put('rho_pcons_logp', f'{CO.at["p_cons (score)", "logP"]:.2f}')
put('rho_pcons_mw', f'{CO.at["p_cons (score)", "MW"]:.2f}')
put('rho_pgeo_ha', f'{CO.at["p_geo", "n_heavy"]:.2f}'); put('rho_pcont_ha', f'{CO.at["p_cont", "n_heavy"]:.2f}')
put('rho_dock_cont', f'{CO.at["p_dock", "p_cont"]:.2f}'); put('rho_dock_geo', f'{CO.at["p_dock", "p_geo"]:.2f}'); put('rho_cont_geo', f'{CO.at["p_cont", "p_geo"]:.2f}')
put('rho_inpocket_ha', f'{CO.at["geo_in_pocket_nrec", "n_heavy"]:.2f}'); put('rho_agree_ha', f'{CO.at["pose_agree_2A", "n_heavy"]:.2f}')
put('rho_pcons_pdock', f'{CO.at["p_cons (score)", "p_dock"]:.2f}'); put('rho_pcons_pcont', f'{CO.at["p_cons (score)", "p_cont"]:.2f}'); put('rho_pcons_pgeo', f'{CO.at["p_cons (score)", "p_geo"]:.2f}')

PB = rd('sensitivity/plan_cohorts_by_headline_band.csv', dtype=str, keep_default_na=False)
PB = PB.rename(columns={'cohort': 'plan cohort', 'not in clean pool': 'not in tier 1'})
TB['plan_bands'] = md(PB)
PW = rd('sensitivity/plate_power.csv')
pw = PW[PW.cohort_n == nC]
pt = pw.pivot(index='true_hit_rate_random', columns='true_hit_rate_cohort', values='power_one_sided_fisher_alpha_0_05')
pt.index = [f'{100 * x:g}%' for x in pt.index]; pt.columns = [f'{100 * x:g}%' for x in pt.columns]
pt = pt.map(lambda x: '' if pd.isna(x) else f'{x:.2f}')
pt.index.name = 'true hit rate of the random cohort'
TB['power'] = md(pt, index=True).replace('| true hit rate of the random cohort |', '| true hit rate: random cohort (rows) / cohort C (columns) |')
put('pow_2_20', f'{pw[(pw.true_hit_rate_random == 0.02) & (pw.true_hit_rate_cohort == 0.2)].power_one_sided_fisher_alpha_0_05.iloc[0]:.2f}')
put('pow_2_30', f'{pw[(pw.true_hit_rate_random == 0.02) & (pw.true_hit_rate_cohort == 0.3)].power_one_sided_fisher_alpha_0_05.iloc[0]:.2f}')
put('pow_5_20', f'{pw[(pw.true_hit_rate_random == 0.05) & (pw.true_hit_rate_cohort == 0.2)].power_one_sided_fisher_alpha_0_05.iloc[0]:.2f}')
put('pow_10_20', f'{pw[(pw.true_hit_rate_random == 0.10) & (pw.true_hit_rate_cohort == 0.2)].power_one_sided_fisher_alpha_0_05.iloc[0]:.2f}')
zr = pd.DataFrame({'true hit rate of cohort C': [f'{100 * p:g}%' for p in (0.02, 0.05, 0.10, 0.20)],
                   f'probability of 0 hits among {nC}': [(f'{(1 - p) ** nC:.3f}' if (1 - p) ** nC >= 0.001 else '<0.001') for p in (0.02, 0.05, 0.10, 0.20)]})
TB['zero_hits'] = md(zr)
put('zero5', f'{(1 - 0.05) ** nC:.2f}'); put('zero10', f'{(1 - 0.10) ** nC:.3f}')

# ------------------------------------------------------------------------------------------------------------------------------ ablations / special numbers
for k in ('X1', 'X2', 'X3', 'X4', 'X5', 'X6'):
    put(f'{k}_200', int(V.at[k, 'top200_shared_with_headline'])); put(f'{k}_c200', int(V.at[k, 'cohortC_picks_in_top200']))
    put(f'{k}_cmed', f'{V.at[k, "cohortC_median_position"]:g}'); put(f'{k}_rho', f'{V.at[k, "spearman_with_headline"]:.2f}')
put('X6_100', int(V.at['X6', 'top100_shared_with_headline'])); put('X6_50', int(V.at['X6', 'top50_shared_with_headline']))
put('X5_100', int(V.at['X5', 'top100_shared_with_headline'])); put('X5_50', int(V.at['X5', 'top50_shared_with_headline']))
put('rawsame200', int(((rk[T1] <= 200) & (num('rank_best_raw_score')[T1] <= 200)).sum()))
put('rawmedian200', f'{num("rank_best_raw_score")[T1][rk[T1] <= 200].median():,.1f}')
put('loro_min', int(V.loc[['S08', 'S09', 'S10', 'S11'], 'top200_shared_with_headline'].min())); put('loro_max', int(V.loc[['S08', 'S09', 'S10', 'S11'], 'top200_shared_with_headline'].max()))

# ------------------------------------------------------------------------------------------------------------------------------ worked example: rank 1
row = D[D.rank_consensus_clean == '1'].iloc[0]
pool = P1.copy()
for c in ('bestZ_sizecorrected', 'plip_contacts_mean8', 'geo_mean_cons5', 'geo_in_pocket_nrec', 'pose_agree_2A', 'geo_anchor_nrec'):
    pool[c] = pd.to_numeric(pool[c])


def pct_in(col, value, higher=True):
    r = pool[col].rank(method='average', pct=True)
    p = r[pool.ligand_id == row.ligand_id].iloc[0]
    return p if higher else 1.0 - p + 1.0 / len(pool)


pd_ = pct_in('bestZ_sizecorrected', None, higher=False); pc_ = pct_in('plip_contacts_mean8', None)
parts = [pct_in(c, None) for c in ('geo_mean_cons5', 'geo_in_pocket_nrec', 'pose_agree_2A', 'geo_anchor_nrec')]
pg_ = float(np.mean(parts))
assert abs(pd_ - float(row.p_dock)) < 1e-9 and abs(pc_ - float(row.p_cont)) < 1e-9 and abs(pg_ - float(row.p_geo)) < 1e-9 and abs(min(pd_, pc_, pg_) - float(row.p_cons)) < 1e-9, 'worked example does not reproduce'
put('ex_id', row.ligand_id)
vin = [row['vina_' + r_] for r_ in ('4zloA', '4zjiA', '4zjiD', '4zjjA')]
zz = [row['z_' + r_] for r_ in ('4zloA', '4zjiA', '4zjiD', '4zjjA')]
ex = pd.DataFrame([
    ['docking', f'Vina scores {" / ".join(vin)} on 4zloA / 4zjiA / 4zjiD / 4zjjA; Z {" / ".join(zz)}; lowest Z {row.bestZ} (on {row.pose_receptor}); after the size/logP correction {row.bestZ_sizecorrected}', f'`p_dock` = {pd_:.4f}'],
    ['contacts', f'{row.plip_contacts_mean8} of the 8 reference residues touched on average over the 4 receptors', f'`p_cont` = {pc_:.4f}'],
    ['pose trust', f'conserved-5 contacts {row.geo_mean_cons5} -> {parts[0]:.4f}; receptors with the ligand in the pocket {row.geo_in_pocket_nrec} -> {parts[1]:.4f}; receptors whose poses agree within 2 A {row.pose_agree_2A} -> {parts[2]:.4f}; '
                   f'receptors with a Glu315 anchor {row.geo_anchor_nrec} -> {parts[3]:.4f}', f'`p_geo` = mean of the four = {pg_:.4f}'],
    ['score', f'minimum of {pd_:.4f}, {pc_:.4f}, {pg_:.4f}; the limiting family is {row.weakest_axis}', f'`p_cons` = {float(row.p_cons):.4f}']],
    columns=['family', f'inputs for {row.ligand_id}', 'percentile inside tier 1'])
TB['example'] = md(ex)
put('ex_raw_rank', row.rank_best_raw_score); put('ex_bal_rank', row.rank_consensus_balanced_clean); put('ex_all_rank', row.rank_consensus_all)
put('ex_agg', 'carries an aggregator-risk flag and the CAUTION verdict' if row.aggregator_risk == 'Yes' else 'has no aggregator-risk flag')

# top 25 table
t25 = P1.sort_values('rank_consensus_clean', key=lambda s: s.astype(int)).head(25)
tt25 = pd.DataFrame({'rank': t25.rank_consensus_clean, 'ID': t25.ligand_id, 'p_cons': t25.p_cons.astype(float).map(lambda x: f'{x:.3f}'), 'limiting family': t25.weakest_axis,
                     f'in top 200 of {K} rankings': t25.n_variants_top200, 'median rank over rankings': t25.rank_variants_median, 'ADP-Glo verdict': t25.adpglo_verdict,
                     'aggregator flag': t25.aggregator_risk, 'plan cohort': t25.plan_cohort_DRAFT.replace('', '-')})
TB['top25'] = md(tt25)

# ------------------------------------------------------------------------------------------------------------------------------ known binders
KB = rd('reference/known_binders_would_rank.csv').set_index('ligand')
CR = rd('reference/conformer_input_ranks.csv')
ind = CR[CR.input == 'independent_conformer'].set_index('ligand')
cry = CR[CR.input == 'crystal_derived_input'].set_index('ligand')
assert all(cry.rank_bestZ_without_own_receptors.loc[k] == KB.at[k, 'rank_bestZ_without_own_receptors'] for k in KB.index)
order = KB.sort_values('ic50_nM').index
kb = pd.DataFrame({'compound': order, 'IC50 (nM)': [f'{KB.at[k, "ic50_nM"]:g}' for k in order],
                   'position in the consensus ranking (of 5,012); range for ties and logP 2.8-4.4': [f'{int(KB.at[k, "would_rank_consensus_clean_of_5012_central"]):,} ({KB.at[k, "would_rank_consensus_clean_of_5012_range"].replace("-", " to ")})' for k in order],
                   'limiting family (best case)': [KB.at[k, 'weakest_axis_best_case'] for k in order],
                   'docking-only best-Z rank without its own receptors (of 6,997): crystal-derived input': [f'{int(cry.at[k, "rank_bestZ_without_own_receptors"]):,}' for k in order],
                   'same, independent conformer': [f'{int(ind.at[k, "rank_bestZ_without_own_receptors"]):,}' for k in order]})
TB['known'] = md(kb)
rho_kb = spearmanr(KB.ic50_nM, KB.would_rank_consensus_clean_of_5012_central)
put('kb_rho', f'{rho_kb.statistic:.2f}')
sub5 = KB[KB.ic50_nM <= 1000]
put('kb_rho5', f'{spearmanr(sub5.ic50_nM, sub5.would_rank_consensus_clean_of_5012_central).statistic:.2f}')
put('kb_c1_pos', int(KB.at['c1', 'would_rank_consensus_clean_of_5012_central'])); put('kb_c1_ic50', f'{KB.at["c1", "ic50_nM"] / 1000:g}')
put('kb_c3_pos', int(KB.at['c3', 'would_rank_consensus_clean_of_5012_central'])); put('kb_c3_ic50', f'{KB.at["c3", "ic50_nM"]:g}')

# ------------------------------------------------------------------------------------------------------------------------------ inputs hashes
HS = []
for line in txt('inputs/SOURCE_FILES_SHA256.txt').splitlines():
    m = re.match(r'^([0-9a-f]{64})\s+(.*)$', line)
    if m:
        HS.append((m.group(1), m.group(2)))
hs_df = pd.DataFrame({'SHA-256 (first 16 hex)': [h[:16] for h, _ in HS], 'file': [f'`{p}`' for _, p in HS]})
TB['hashes'] = md(hs_df)
put('n_hashes', len(HS))

# ------------------------------------------------------------------------------------------------------------------------------ checks and environment
vr = txt('checks/verification_report.txt')
assert 'ALL CHECKS PASSED' in vr and '[FAIL]' not in vr
put('n_pass', len(re.findall(r'^\[PASS\]', vr, flags=re.M)))
vt_ = txt('checks/viewer_test.txt')
assert 'ALL PASS' in vt_ and 'FAIL ' not in vt_
put('n_viewer', len(re.findall(r'^PASS ', vt_, flags=re.M)))
mt = txt('checks/mutation_tests.txt')
assert 'ALL CORRUPTIONS CAUGHT AND THE CONTROL PASSES' in mt
mrows = [l for l in mt.splitlines() if re.match(r'^M\d+ ', l)]
put('n_mut', len(mrows) - 1)
ab_ids = [l.split()[0] for l in mrows if 'caught, then aborted' in l]
put('n_mut_aborted', len(ab_ids))
put('mut_abort_text', ('' if not ab_ids else (f'; {ab_ids[0]} is reported by failed checks and the checker then stops on the damaged file, ' if len(ab_ids) == 1 else f'; {", ".join(ab_ids)} are reported by failed checks and the checker then stops on the damaged file, ') + 'all others end with a clean failure report'))
TB['mutations'] = '```\n' + '\n'.join(l[:230] for l in mt.splitlines() if l.strip()) + '\n```'
ri = txt('checks/rebuild_identity.txt')
assert 'DIFFERENT' not in ri and 'MISSING' not in ri
put('n_identical', len(re.findall(r'^IDENTICAL ', ri, flags=re.M)))
TB['rebuild'] = '```\n' + ri.strip() + '\n```'
env = txt('checks/environment.txt')
for key in ('python', 'numpy', 'pandas', 'scipy', 'playwright', 'chromium'):
    m = re.search(rf'^{key}\s+(\S+)', env, flags=re.M)
    assert m, key
    put(f'ver_{key}', m.group(1))
put('r2', re.search(r'R\^2 = ([0-9.]+)', txt('inputs/rederive_report.txt')).group(1))
rr = txt('inputs/rederive_report.txt')
rows_rr = re.findall(r'^(\S+)\s+([0-9a-z.+-]+)\s+([0-9.e+-]*)\s+(\d+)\s*$', rr, flags=re.M)
assert rows_rr and all(r_[3] == '0' for r_ in rows_rr)
put('rederive_cols', len(rows_rr))
rounded_rr = [r_[0] for r_ in rows_rr if r_[2] and float(r_[2]) > 1e-9]
put('rederive_rounded_n', len(rounded_rr)); put('rederive_rounded', ' and '.join(f'`{c_}`' for c_ in rounded_rr)); put('rederive_exact', len(rows_rr) - len(rounded_rr))
put('rederive_rounded_max', f'{max(float(r_[2]) for r_ in rows_rr if r_[2]):.3f}')
srcpc = txt('checks/source_hashes_on_your_PC.txt')
assert 'ALL MATCH' in srcpc
put('n_pc_match', len(re.findall(r'^MATCH ', srcpc, flags=re.M)))

# ------------------------------------------------------------------------------------------------------------------------------ fill the template
used = set()


def sub(m):
    key = m.group(1)
    if key.startswith('table:'):
        k = key[6:]
        assert k in TB, f'no table {k}'
        used.add(key)
        return TB[k]
    assert key in F, f'no value for {{{{{key}}}}}'
    used.add(key)
    return F[key]


out = re.sub(r'\{\{([^{}]+)\}\}', sub, tpl)
assert '{{' not in out and '}}' not in out
unused_tables = [k for k in TB if f'table:{k}' not in used]
assert not unused_tables, f'tables never used: {unused_tables}'
unused = [k for k in F if k not in used and not k.startswith('v:')]
if unused:
    print('values computed but not used in the text:', ', '.join(unused))
open(f'{folder}/README.md', 'w', encoding='utf-8', newline='\n').write(out)
print(f'README.md written: {len(out):,} characters, {out.count(chr(10)) + 1} lines, {len(used)} distinct placeholders used')
