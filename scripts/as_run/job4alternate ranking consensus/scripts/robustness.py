#!/usr/bin/env python3
"""Robustness, confounder and stability analysis of the consensus score. Reads only; writes tables into --out-dir (must not exist).

usage
  python3 -I robustness.py --inputs inputs_rederived.csv --final-properties FINAL_properties.csv --ensemble-csv full_library_ensemble_ranked.csv \
      --anchor anchor.csv --pairs pairs.csv --plan cohort_assignment_DRAFT.csv --out-dir sensitivity

Every alternative below changes ONE element of the specification (a "specification variant", S01-S27) or removes a part of it (an "ablation", X1-X6). All variants use
the same eligible pool (BASE_CLEAN, 5,011 compounds) and the same tie-breaking as the headline unless stated. Nothing is selected from them: all are reported.
"""
import argparse, itertools, os, sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, fisher_exact, binom

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import consensus_core as cc

RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
SEED = 20261014
TOPS = (50, 100, 200, 500, 1000)


def sizecorr(y, n, lp):
    X = np.c_[np.ones_like(n), n, lp, n ** 2, lp ** 2, n * lp]
    return np.asarray(y, float) - X @ np.linalg.lstsq(X, np.asarray(y, float), rcond=None)[0]


def sizecorr_lin(y, n):
    X = np.c_[np.ones_like(n), n]
    return np.asarray(y, float) - X @ np.linalg.lstsq(X, np.asarray(y, float), rcond=None)[0]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ('inputs', 'final-properties', 'ensemble-csv', 'anchor', 'pairs', 'plan', 'out-dir'):
        ap.add_argument('--' + k, required=True)
    a = ap.parse_args()
    if os.path.exists(a.out_dir):
        sys.exit(f'{a.out_dir} exists; give a new folder')
    os.makedirs(a.out_dir)
    log = []

    def say(s=''):
        log.append(s); print(s)

    T = pd.read_csv(a.inputs).set_index('ligand_id')
    ids = T.index
    F = pd.read_csv(a.final_properties).set_index('ligand_id').loc[ids]
    E = pd.read_csv(a.ensemble_csv).set_index('ligand_id').loc[ids]
    A = pd.read_csv(a.anchor)
    PR = pd.read_csv(a.pairs).set_index('ligand_id').loc[ids]
    plan = pd.read_csv(a.plan).set_index('ligand_id')
    R, clean, base = cc.official(T)
    nclean = int(clean.sum())
    n_ = T.n_heavy.values.astype(float)
    lp_ = T.logP.values.astype(float)

    # ------------------------------------------------------------------ per-receptor ingredients
    V = F[['vina_' + r for r in RECS]].astype(float).values
    Z5 = E[['z_' + r for r in RECS]].values
    plip_n = np.column_stack([F['plipVINA_novartis_res_' + r].fillna('').astype(str).map(lambda s: len({int(x) for x in s.split(',') if x})).values for r in RECS])
    A = A.copy()
    A['in_pocket'] = ((A.d_cent <= 3.5) & (A['cov'] >= 0.5)).astype(int)
    A['n_cons5'] = A[['res_Glu315', 'res_Met319', 'res_Val328', 'res_Thr406', 'res_Asp407']].sum(axis=1)
    piv = lambda col: np.column_stack([A[A.receptor == r].set_index('ligand_id').loc[ids, col].values for r in RECS])
    anchor_r, pocket_r, cons5_r = piv('glu_anchor'), piv('in_pocket'), piv('n_cons5')
    dcent_r, cov_r, gdon_r, gam_r = piv('d_cent'), piv('cov'), piv('glu_don_dmin'), piv('glu_amine_dmin')      # NaN distance = no such atom in the pose

    def anchor_cut(cut):
        return ((gdon_r <= cut) | (gam_r <= cut)).astype(int)
    assert (anchor_cut(3.6) == anchor_r).all(), 'anchor distances do not reproduce glu_anchor at 3.6 A'
    assert (((dcent_r <= 3.5) & (cov_r >= 0.5)).astype(int) == pocket_r).all()
    pair_cols = {(RECS[i], RECS[j]): f'rmsd_{RECS[i]}_{RECS[j]}' for i, j in itertools.combinations(range(4), 2)}

    def agree(kept, thr=2.0):
        """size of the largest 'star' of receptors whose top poses lie within thr of a centre receptor (definition of pose_agreement.py), restricted to kept receptors"""
        best = np.ones(len(ids), int)
        for i in kept:
            cnt = np.ones(len(ids), int)
            for j in kept:
                if j == i:
                    continue
                key = (RECS[i], RECS[j]) if i < j else (RECS[j], RECS[i])
                cnt += (PR[pair_cols[key]].values <= thr).astype(int)
            best = np.maximum(best, cnt)
        return best

    def axes(kept=(0, 1, 2, 3), dock_mode='best', rounding=4, size=True, geo=None):
        k = list(kept)
        g = dict(d_max=3.5, cov_min=0.5, a_cut=3.6, thr=2.0)
        g.update(geo or {})
        pocket = ((dcent_r <= g['d_max']) & (cov_r >= g['cov_min'])).astype(int)
        anchor = anchor_cut(g['a_cut'])
        z = Z5[:, k]
        if dock_mode == 'best':
            y = z.min(axis=1)
        elif dock_mode == 'mean':
            y = np.array([float('%.5f' % v) for v in (z.mean(axis=1))])
        elif dock_mode == 'best2':
            y = np.sort(z, axis=1)[:, :2].mean(axis=1)
        elif dock_mode == 'rawbest':
            y = V[:, k].min(axis=1)
        else:
            raise ValueError(dock_mode)
        if dock_mode == 'rawbest' or not size:
            d = y if dock_mode == 'rawbest' else np.round(y, 4)
        else:
            d = sizecorr(y, n_, lp_)
            d = np.round(d, rounding) if rounding is not None else d
        return dict(dock=pd.Series(d, index=ids), cont=pd.Series(plip_n[:, k].mean(axis=1), index=ids),
                    geo=[pd.Series(cons5_r[:, k].mean(axis=1), index=ids), pd.Series(pocket[:, k].sum(axis=1), index=ids),
                         pd.Series(agree(k, g['thr']), index=ids), pd.Series(anchor[:, k].sum(axis=1), index=ids)])

    # the four-receptor axes must reproduce the table of the plan exactly
    ax0 = axes()
    assert (ax0['dock'].values == T.bestZ_sizecorrected.values).all() and np.allclose(ax0['cont'].values, T.plip_contacts_mean8.values)
    for s_, c_ in zip(ax0['geo'], cc.GEO_PARTS):
        assert np.allclose(s_.values, T[c_].values), c_

    def rank_of(dock, cont, geo, agg='min', scale_geo=False, drop=(), ref='clean'):
        P = cc.axis_percentiles(T, clean, dock, cont, geo, ref=ref).round(12)
        sc, _, pg = cc.score(P, clean, agg, scale_geo=scale_geo, drop=drop)
        D = pd.DataFrame({'ligand_id': ids.values, 'score': sc.round(12).values, 'p_geo': (pg if scale_geo else P.p_geo).values,
                          'p_cont': P.p_cont.values, 'p_dock': P.p_dock.values}, index=ids)
        return cc.ordinal_rank(D, clean)

    head = R.rank_consensus_clean
    assert (rank_of(ax0['dock'], ax0['cont'], ax0['geo']).dropna() == head.dropna()).all(), 'headline not reproduced'

    # ------------------------------------------------------------------ size-neutral axes
    def resid(s):
        return pd.Series(sizecorr(s.values, n_, lp_), index=ids)
    sn_dock = ax0['dock']                                           # already a size/logP residual
    sn_cont = resid(ax0['cont'])
    sn_geo = [resid(s) for s in ax0['geo']]

    # ------------------------------------------------------------------ variants
    SPEC, ABL = [], []         # (id, description, rank series)
    SPEC.append(('S01', 'pose trust re-percentiled before the min (pre-declared "balanced" version)', R.rank_consensus_balanced_clean))
    SPEC.append(('S02', 'additive: mean of the three percentiles instead of the minimum', rank_of(ax0['dock'], ax0['cont'], ax0['geo'], agg='mean')))
    SPEC.append(('S03', 'geometric mean of the three percentiles instead of the minimum', rank_of(ax0['dock'], ax0['cont'], ax0['geo'], agg='gmean')))
    a_ = axes(size=False)
    SPEC.append(('S04', 'docking axis without the size/logP correction (best Z)', rank_of(a_['dock'], a_['cont'], a_['geo'])))
    a_ = axes(dock_mode='mean')
    SPEC.append(('S05', 'docking axis: mean Z over the receptors instead of the best (size/logP-corrected)', rank_of(a_['dock'], a_['cont'], a_['geo'])))
    a_ = axes(dock_mode='best2')
    SPEC.append(('S06', 'docking axis: mean of the two best receptor Z (size/logP-corrected)', rank_of(a_['dock'], a_['cont'], a_['geo'])))
    a_ = axes(rounding=None)
    SPEC.append(('S07', 'docking axis at full precision (plan: rounded to 4 decimals)', rank_of(a_['dock'], a_['cont'], a_['geo'])))
    for i, r in enumerate(RECS):
        kept = [j for j in range(4) if j != i]
        a_ = axes(kept=kept)
        SPEC.append((f'S{8 + i:02d}', f'leave-one-receptor-out: {r} removed from all three axes', rank_of(a_['dock'], a_['cont'], a_['geo'])))
    for i, c in enumerate(cc.GEO_PARTS):
        SPEC.append((f'S{12 + i:02d}', f'pose trust without {c}', rank_of(ax0['dock'], ax0['cont'], [s for k, s in enumerate(ax0['geo']) if k != i])))
    SPEC.append(('S16', 'contacts axis restricted to the five crystal-conserved residues (plip_cons5_mean)', rank_of(ax0['dock'], T.plip_cons5_mean, ax0['geo'])))
    SPEC.append(('S17', 'percentile reference = all 6,996 compounds (plan: the 5,011 clean ones)', rank_of(ax0['dock'], ax0['cont'], ax0['geo'], ref='all')))
    SPEC.append(('S18', 'size-neutral: contacts and all pose-trust parts also corrected for heavy atoms and logP', rank_of(sn_dock, sn_cont, sn_geo)))

    SPEC.append(('S19', 'size correction by a straight-line fit on heavy atoms only (plan: quadratic in heavy atoms and logP)',
                 rank_of(pd.Series(np.round(sizecorr_lin(Z5.min(axis=1), n_), 4), index=ids), ax0['cont'], ax0['geo'])))

    for vid, desc, g in [('S20', 'in-pocket test: centroid within 3.0 A of the crystal ligand (plan: 3.5)', dict(d_max=3.0)),
                         ('S21', 'in-pocket test: centroid within 4.0 A of the crystal ligand (plan: 3.5)', dict(d_max=4.0)),
                         ('S22', 'in-pocket test: crystal-ligand coverage >= 0.4 (plan: 0.5)', dict(cov_min=0.4)),
                         ('S23', 'in-pocket test: crystal-ligand coverage >= 0.6 (plan: 0.5)', dict(cov_min=0.6)),
                         ('S24', 'Glu315 anchor distance 3.3 A (plan: 3.6)', dict(a_cut=3.3)),
                         ('S25', 'Glu315 anchor distance 3.9 A (plan: 3.6)', dict(a_cut=3.9)),
                         ('S26', 'pose agreement tolerance 1.5 A (plan: 2.0)', dict(thr=1.5)),
                         ('S27', 'pose agreement tolerance 3.0 A (plan: 2.0)', dict(thr=3.0))]:
        a_ = axes(geo=g)
        SPEC.append((vid, desc, rank_of(a_['dock'], a_['cont'], a_['geo'])))

    ABL.append(('X1', 'ablation: docking axis removed (min of contacts and pose trust)', rank_of(ax0['dock'], ax0['cont'], ax0['geo'], drop=('p_dock',))))
    ABL.append(('X2', 'ablation: contacts axis removed (min of docking and pose trust)', rank_of(ax0['dock'], ax0['cont'], ax0['geo'], drop=('p_cont',))))
    ABL.append(('X3', 'ablation: pose-trust axis removed (min of docking and contacts)', rank_of(ax0['dock'], ax0['cont'], ax0['geo'], drop=('p_geo',))))
    a_ = axes(dock_mode='rawbest')
    ABL.append(('X4', 'docking axis = raw best Vina score of the four receptors (no Z, no size correction), other axes unchanged', rank_of(a_['dock'], a_['cont'], a_['geo'])))
    P0 = cc.axis_percentiles(T, clean, ax0['dock'], ax0['cont'], ax0['geo']).round(12)
    ABL.append(('X5', 'docking alone: size-corrected best Z only', pd.Series(P0.p_dock[clean].rank(ascending=False, method='first').astype(int)).reindex(ids)))
    raw_best = pd.Series(V.min(axis=1), index=ids)
    ABL.append(('X6', 'docking alone: raw best Vina score (the "best score only" folder)', pd.Series(raw_best[clean].rank(method='first').astype(int)).reindex(ids)))

    cC = [i for i in plan.index[plan.cohort == 'C'] if i in head.index and clean[i]]
    say(f'cohort C picks in the plan: {len(cC)}; headline positions {sorted(head[cC].astype(int).tolist())[:5]} ... {max(head[cC].astype(int))}')

    def overlap(r1, r2, N):
        s1 = set(r1.index[r1 <= N]); s2 = set(r2.index[r2 <= N])
        return len(s1 & s2)

    rows = []
    for vid, desc, rk in [('H', 'headline (the score that picked cohort C)', head)] + SPEC + ABL:
        c = clean.values
        rho = spearmanr(head[clean], rk[clean]).statistic
        row = dict(variant=vid, kind='headline' if vid == 'H' else ('specification' if vid.startswith('S') else 'ablation / reference'), description=desc,
                   spearman_with_headline=round(float(rho), 3))
        for N in TOPS:
            row[f'top{N}_shared_with_headline'] = overlap(head, rk, N)
        row['cohortC_picks_in_top100'] = int((rk[cC] <= 100).sum()); row['cohortC_picks_in_top200'] = int((rk[cC] <= 200).sum())
        row['cohortC_median_position'] = int(rk[cC].median())
        rows.append(row)
    OV = pd.DataFrame(rows)
    OV.to_csv(f'{a.out_dir}/variants_overview.csv', index=False)
    allrk = pd.DataFrame({vid: rk for vid, _, rk in [('H', '', head)] + SPEC + ABL})
    allrk[clean.values].astype('Int64').reset_index().to_csv(f'{a.out_dir}/rank_by_variant.csv', index=False)
    spec_ids = [v for v, _, _ in SPEC]
    sp = OV[OV.kind == 'specification']
    say('')
    say(f'SPECIFICATION VARIANTS (one change each; {len(SPEC)} variants), shared with the headline top-N, min-max across variants:')
    for N in TOPS:
        c_ = sp[f'top{N}_shared_with_headline']
        say(f'  top {N:4d}: {int(c_.min())}-{int(c_.max())} shared (median {int(c_.median())});  Spearman {sp.spearman_with_headline.min():.3f}-{sp.spearman_with_headline.max():.3f}')
    say('  overlap expected by chance for two unrelated rankings of the 5,011: ' + ', '.join(f'top {N}: {N * N / nclean:.1f}' for N in TOPS))
    say(f'  cohort C picks (35) inside the top 100 of each variant: {int(sp.cohortC_picks_in_top100.min())}-{int(sp.cohortC_picks_in_top100.max())}; top 200: {int(sp.cohortC_picks_in_top200.min())}-{int(sp.cohortC_picks_in_top200.max())}')

    # ------------------------------------------------------------------ per-compound stability over headline + specification variants
    K = ['H'] + spec_ids
    M = allrk.loc[clean.values, K].astype(float)
    S = pd.DataFrame(index=M.index)
    S['rank_headline'] = M['H'].astype(int)
    S['rank_variants_min'] = M.min(axis=1).astype(int)
    S['rank_variants_median'] = M.median(axis=1).round().astype(int)
    S['rank_variants_max'] = M.max(axis=1).astype(int)
    for N in (100, 200, 500):
        S[f'n_variants_top{N}'] = (M <= N).sum(axis=1).astype(int)
    S['n_rankings'] = len(K)
    S['robust_top200'] = np.where(S.n_variants_top200 >= int(np.ceil(0.8 * len(K))), 'Yes', 'No')
    S['robust_top500'] = np.where(S.n_variants_top500 >= int(np.ceil(0.8 * len(K))), 'Yes', 'No')
    S.reset_index().to_csv(f'{a.out_dir}/per_compound_stability.csv', index=False)
    say('')
    say(f'STABILITY over {len(K)} rankings (headline + {len(SPEC)} specification variants); "robust" = inside the top N in at least {int(np.ceil(0.8 * len(K)))} of them')
    for N in (200, 500):
        col = f'n_variants_top{N}'
        say(f'  headline top {N}: robust in {int(((S.rank_headline <= N) & (S[col] >= int(np.ceil(0.8 * len(K))))).sum())} of {N};  '
            f'compounds robust in top {N} that are not in the headline top {N}: {int(((S.rank_headline > N) & (S[col] >= int(np.ceil(0.8 * len(K))))).sum())};  '
            f'inside the top {N} of at least one ranking: {int((S[col] >= 1).sum())}')
    hist_rows = []
    for N in (200, 500):
        col = f'n_variants_top{N}'
        h = S.loc[S.rank_headline <= N, col].value_counts().sort_index(ascending=False)
        for k_, v_ in h.items():
            hist_rows.append(dict(headline_top=N, n_rankings_keeping_it_in_top_N=int(k_), of_rankings=len(K), n_compounds=int(v_)))
        say(f'  headline top {N} by the number of the {len(K)} rankings that keep each compound inside the top {N}: ' + ', '.join(f'{int(k_)}: {int(v_)}' for k_, v_ in h.items()))
    pd.DataFrame(hist_rows).to_csv(f'{a.out_dir}/stability_histogram.csv', index=False)
    say(f'  cohort C picks robust in top 200: {int((S.loc[cC, "robust_top200"] == "Yes").sum())} of {len(cC)}; robust in top 500: {int((S.loc[cC, "robust_top500"] == "Yes").sum())}')
    nr = S.loc[cC][S.loc[cC, 'robust_top200'] == 'No']
    say('  cohort C picks that are not robust in the top 200: ' + (', '.join(f'{i} (headline {int(r_.rank_headline)}, top-200 in {int(r_.n_variants_top200)} of {len(K)})' for i, r_ in nr.iterrows()) or 'none'))

    # ------------------------------------------------------------------ axis correlations (clean pool)
    C = clean.values
    cols = {'p_dock': R.p_dock, 'p_cont': R.p_cont, 'p_geo': R.p_geo, 'p_cons (score)': R.p_cons,
            'raw best Vina (neg)': -raw_best, 'bestZ (neg)': -T.bestZ, 'n_heavy': T.n_heavy, 'logP': T.logP, 'MW': T.mw, 'net_charge': T.net_charge}
    for c in cc.GEO_PARTS:
        cols[c] = T[c]
    names = list(cols)
    rho = np.array([[spearmanr(cols[x][C], cols[y][C]).statistic for y in names] for x in names])
    pd.DataFrame(rho, index=names, columns=names).round(3).to_csv(f'{a.out_dir}/axis_and_confounder_correlations.csv')
    say('')
    say('SPEARMAN (5,011 clean compounds) between the score / axes and size, logP, MW, charge')
    say(f'  {"":24s} ' + ' '.join(f'{n:>10s}' for n in ('n_heavy', 'logP', 'MW', 'net_charge')))
    for x in ['raw best Vina (neg)', 'bestZ (neg)', 'p_dock', 'p_cont', 'p_geo', 'p_cons (score)'] + cc.GEO_PARTS:
        say(f'  {x:24s} ' + ' '.join(f'{rho[names.index(x), names.index(y)]:10.2f}' for y in ('n_heavy', 'logP', 'MW', 'net_charge')))
    say('  between axes: dock-cont {:.2f}, dock-geo {:.2f}, cont-geo {:.2f}'.format(rho[names.index('p_dock'), names.index('p_cont')], rho[names.index('p_dock'), names.index('p_geo')], rho[names.index('p_cont'), names.index('p_geo')]))
    top200 = head.index[head <= 200]
    say(f'  top-200 medians vs the clean pool: heavy atoms {T.loc[top200, "n_heavy"].median():.0f} vs {T.loc[clean, "n_heavy"].median():.0f}; logP {T.loc[top200, "logP"].median():.2f} vs {T.loc[clean, "logP"].median():.2f}; '
        f'MW {T.loc[top200, "mw"].median():.0f} vs {T.loc[clean, "mw"].median():.0f}')

    # ------------------------------------------------------------------ weakest axis and ties
    say('')
    say('WEAKEST AXIS (which family sets the score)')
    for N in (50, 200, 1000, nclean):
        sel = head.index[head <= N]
        vc = R.loc[sel, 'weakest_axis'].value_counts()
        say(f'  top {N:5d}: ' + ', '.join(f'{k} {v}' for k, v in vc.items()))
    pcons = R.p_cons[clean]
    p200 = R.loc[head.index[head == 200][0], 'p_cons']
    say(f'  compounds tied with the 200th on p_cons: {int((pcons == p200).sum())} (tie-break keys: pose trust, contacts, docking, ID)')
    say(f'  distinct values: p_dock {R.p_dock[clean].nunique()}, p_cont {R.p_cont[clean].nunique()}, p_geo {R.p_geo[clean].nunique()}, p_cons {pcons.nunique()} of {nclean}')

    # ties at the cut-offs: how many places in a top-N are decided by the tie-break keys, not by the score
    pcs = np.sort(pcons.values)[::-1]
    rows = []
    for N in (50, 100, 200, 500, 1000):
        cutv = pcs[N - 1]
        n_above, n_tied = int((pcs > cutv).sum()), int((pcs == cutv).sum())
        rows.append(dict(top=N, p_cons_of_the_Nth=round(float(cutv), 6), certain_members=n_above, tied_with_the_Nth=n_tied, places_decided_by_tie_break=N - n_above))
    TB = pd.DataFrame(rows)
    TB.to_csv(f'{a.out_dir}/ties_at_cutoffs.csv', index=False)
    say('  places in the top N that are decided by the tie-break (p_geo, p_cont, p_dock, ID) rather than by the score p_cons:')
    say(TB.to_string(index=False))

    # ------------------------------------------------------------------ series concentration
    ser = ids.str.split('-').str[0]
    rng = np.random.default_rng(SEED)
    rows = []
    for nm, rk in (('headline', head), ('balanced', R.rank_consensus_balanced_clean)):
        for N in (100, 200, 500):
            sel = rk.index[rk <= N]
            vc = pd.Series(ser[ids.isin(sel)]).value_counts()
            p = vc / vc.sum()
            rows.append(dict(ranking=nm, top=N, distinct_series=len(vc), max_per_series=int(vc.max()), series_with_ge4=int((vc >= 4).sum()), effective_n_series=round(float(1 / (p ** 2).sum()), 1)))
    poolidx = np.where(C)[0]
    base_d, base_m, base_e = [], [], []
    for _ in range(1000):
        pick = rng.choice(poolidx, 200, replace=False)
        vc = pd.Series(ser[pick]).value_counts(); p = vc / vc.sum()
        base_d.append(len(vc)); base_m.append(int(vc.max())); base_e.append(float(1 / (p ** 2).sum()))
    rows.append(dict(ranking='random 200 from the clean pool (mean of 1000 draws)', top=200, distinct_series=round(float(np.mean(base_d)), 1), max_per_series=round(float(np.mean(base_m)), 1),
                     series_with_ge4='', effective_n_series=round(float(np.mean(base_e)), 1)))
    SC = pd.DataFrame(rows)
    SC.to_csv(f'{a.out_dir}/series_concentration.csv', index=False)
    say('')
    say('SERIES CONCENTRATION (vendor-ID prefix as a proxy for a chemical series)')
    say(SC.to_string(index=False))

    # ------------------------------------------------------------------ plan versus rank bands
    bands = pd.DataFrame({'headline_band': [cc.band_of(r) or 'not in clean pool' for r in head], 'balanced_band': [cc.band_of(r) or 'not in clean pool' for r in R.rank_consensus_balanced_clean]}, index=ids)
    pl = plan.join(bands)
    tab = pd.crosstab(pl.cohort, pl.headline_band)
    tab.to_csv(f'{a.out_dir}/plan_cohorts_by_headline_band.csv')
    say('')
    say('DRAFT PLAN (200 compounds) by headline rank band')
    say(tab.to_string())

    # ------------------------------------------------------------------ overlap with the raw best-score ranking
    say('')
    say('OVERLAP WITH THE RAW BEST-SCORE RANKING (clean pool)')
    for N in TOPS:
        say(f'  top {N:4d}: {overlap(head, ABL[5][2], N)} shared with raw best score; docking-only size-corrected: {overlap(head, ABL[4][2], N)}')

    # ------------------------------------------------------------------ docking-noise sensitivity (docking axis only)
    sd_kcal = V.std(axis=0, ddof=0)
    say('')
    say(f'DOCKING-NOISE SENSITIVITY. Library SD of the Vina score per receptor (kcal/mol): ' + ', '.join(f'{r} {s:.2f}' for r, s in zip(RECS, sd_kcal)))
    rows = []
    rng = np.random.default_rng(SEED)
    for sigma in (0.1, 0.25, 0.5, 0.83):
        res = {N: [] for N in (50, 100, 200, 500)}
        rho_l = []
        for _ in range(60):
            Vn = V + rng.normal(0, sigma, V.shape)
            Zn = (Vn - Vn.mean(axis=0)) / Vn.std(axis=0, ddof=0)
            d = pd.Series(sizecorr(Zn.min(axis=1), n_, lp_), index=ids)
            rk = rank_of(d, ax0['cont'], ax0['geo'])
            for N in res:
                res[N].append(overlap(head, rk, N) / N)
            rho_l.append(spearmanr(head[clean], rk[clean]).statistic)
        rows.append(dict(sigma_kcal_per_mol=sigma, sigma_in_Z_units=round(float(sigma / sd_kcal.mean()), 2), **{f'top{N}_retained_mean': round(float(np.mean(v)), 3) for N, v in res.items()},
                         **{f'top{N}_retained_sd': round(float(np.std(v)), 3) for N, v in res.items()}, spearman_mean=round(float(np.mean(rho_l)), 3)))
    NZ = pd.DataFrame(rows)
    NZ.to_csv(f'{a.out_dir}/docking_noise_sensitivity.csv', index=False)
    say(NZ[['sigma_kcal_per_mol', 'sigma_in_Z_units', 'top50_retained_mean', 'top100_retained_mean', 'top200_retained_mean', 'top500_retained_mean', 'spearman_mean']].to_string(index=False))
    say('  (independent Gaussian noise added to each of the 4 Vina scores of every compound, 60 draws per level; contacts and pose trust are NOT perturbed, so this understates total fragility)')

    # ------------------------------------------------------------------ power of the plate as a prospective test
    rows = []
    for n0 in (20,):
        for n1 in (25, 35, 55):
            for p0 in (0.02, 0.05, 0.10):
                for p1 in (0.10, 0.20, 0.30, 0.40):
                    if p1 <= p0:
                        continue
                    pw = 0.0
                    x0 = np.arange(n0 + 1); x1 = np.arange(n1 + 1)
                    for i in x0:
                        for j in x1:
                            if fisher_exact([[j, n1 - j], [i, n0 - i]], alternative='greater')[1] <= 0.05:
                                pw += binom.pmf(i, n0, p0) * binom.pmf(j, n1, p1)
                    rows.append(dict(random_baseline_n=n0, cohort_n=n1, true_hit_rate_random=p0, true_hit_rate_cohort=p1, power_one_sided_fisher_alpha_0_05=round(float(pw), 3)))
    PW = pd.DataFrame(rows)
    PW.to_csv(f'{a.out_dir}/plate_power.csv', index=False)
    say('')
    say('POWER of "cohort vs random baseline (n = 20)" with one-sided Fisher exact test, alpha 0.05 (selection)')
    say(PW[(PW.cohort_n == 35)].to_string(index=False))
    open(f'{a.out_dir}/robustness_summary.txt', 'w').write('\n'.join(log) + '\n')


if __name__ == '__main__':
    main()
