#!/usr/bin/env python3
"""Stage 2 of the ranking: add the MM-GBSA energies as a fourth family and re-rank.

    p_gbsa  = C + (1 - C) * p_within
    p_final = min(p_dock, p_cont, p_geo, p_gbsa)

Only the compounds that were scored with MM-GBSA (the 1,000 best tier-1 compounds of stage 1, plus the
re-docked ones) can move. All other tier-1 compounds keep their stage-1 rank below them.

How p_gbsa is built (the rule was fixed before the ranking was computed)
  1. dG        single-point GB energy of the relaxed complex, one value per compound and receptor.
  2. pocket     a (compound, receptor) pair is used only if the docked pose lies in the crystal pocket
                (centroid within 3.5 A of the crystal ligand, at least half of its heavy atoms covered within 2.0 A).
  3. correction per receptor, least squares of dG on [1, heavy atoms, logP, charge -1, charge +1] over the usable
                poses of the 1,000 scored compounds; z = residual / SD of the residuals.
  4. score      S = - mean(z) over the usable receptors; defined only if at least 2 receptors are usable.
  5. percentile p_within = percentile of S among scored compounds of the same net charge (0 if S is undefined).
  6. scale      C = lowest stage-1 score in the scored set. p_gbsa lives on [C, 1], the interval of the other
                three families in that set, so the new family can lower a score only down to C.

Inputs
  --consensus     06_consensus.py output
  --descriptors   04_pose_descriptors.py output (gives the pocket flag)
  --energies      CSV with ligand_id, receptor, GB_delta_TOTAL (07_mmgbsa/collect.py, all_complexes_*.csv)
  --manifest      CSV with ligand_id, cohort, net_charge_docked_state. Cohort starting with "A" = the 1,000 scored
                  tier-1 compounds, anything else = re-docked compounds that are scored but not part of the fit.
Output
  --out           one row per compound
"""
import argparse
import warnings

import numpy as np
import pandas as pd

RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
MIN_RECEPTORS = 2
POCKET_CENTROID_A, POCKET_COVERAGE = 3.5, 0.5
FAMILIES = ['p_dock', 'p_cont', 'p_geo', 'p_gbsa']
FAMILY_NAMES = ['docking', 'contacts', 'pose', 'mmgbsa']


def percentile(s):
    return s.rank(method='average', pct=True)


def percentile_against(ref, values):
    ref = np.sort(np.asarray(ref, float))
    return np.searchsorted(ref, np.asarray(values, float), side='right') / len(ref)


def design(df):
    q = df['charge'].to_numpy()
    return np.column_stack([np.ones(len(df)), df['n_heavy'].to_numpy(float), df['logP'].to_numpy(float), (q == -1).astype(float), (q == 1).astype(float)])


def receptor_z(P, fit_ids):
    """z-score of the size/logP/charge-corrected energy, per receptor; NaN where the pose is outside the pocket"""
    z = pd.Series(np.nan, index=P.index)
    fits = []
    for r in RECS:
        sub = P[P.receptor == r]
        fit = sub[sub.in_pocket & sub.ligand_id.isin(fit_ids)]
        y = fit.dG.to_numpy(float)
        beta = np.linalg.lstsq(design(fit), y, rcond=None)[0]
        resid = y - design(fit) @ beta
        sd = resid.std()
        zz = (sub.dG.to_numpy(float) - design(sub) @ beta) / sd
        z.loc[sub.index] = np.where(sub.in_pocket.to_numpy(), zz, np.nan)
        fits.append(dict(receptor=r, n_poses=len(fit), intercept=beta[0], per_heavy_atom=beta[1], per_logP=beta[2],
                         charge_minus1=beta[3], charge_plus1=beta[4], residual_sd=sd, r2=1 - resid.var() / y.var()))
    return z, pd.DataFrame(fits)


def compound_score(P, z):
    W = P.assign(z=z).pivot(index='ligand_id', columns='receptor', values='z')[RECS]
    n = W.notna().sum(axis=1)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)      # a compound with no usable receptor has no mean
        S = pd.Series(np.round(-np.nanmean(W.to_numpy(float), axis=1), 9), index=W.index)
    S[n < MIN_RECEPTORS] = np.nan
    return S, n, W


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ('consensus', 'descriptors', 'energies', 'manifest', 'out'):
        ap.add_argument('--' + k, required=True)
    ap.add_argument('--model-fit-out', help='optional CSV with the four per-receptor correction fits')
    a = ap.parse_args()

    T = pd.read_csv(a.consensus).set_index('ligand_id')
    man = pd.read_csv(a.manifest).set_index('ligand_id')
    scored = man.index[man.cohort.str.startswith('A')].tolist()           # fit set and reference distribution
    extra = man.index[~man.cohort.str.startswith('A')].tolist()           # scored, never part of the fit
    tier1 = T.tier.str.startswith('1')
    assert set(scored) == set(T.index[tier1 & (T.rank_consensus_clean <= len(scored))]), 'scored set is not the best tier-1 compounds'

    d = pd.read_csv(a.descriptors)
    d['in_pocket'] = (d.d_cent <= POCKET_CENTROID_A) & (d['cov'] >= POCKET_COVERAGE)
    P = pd.read_csv(a.energies)[['ligand_id', 'receptor', 'GB_delta_TOTAL']].rename(columns={'GB_delta_TOTAL': 'dG'})
    P = P.merge(d[['ligand_id', 'receptor', 'in_pocket']], on=['ligand_id', 'receptor'], how='left')
    assert P.in_pocket.notna().all() and set(P.ligand_id) == set(scored) | set(extra)
    P['in_pocket'] = P.in_pocket.astype(bool)
    P['n_heavy'] = T.n_heavy.reindex(P.ligand_id).to_numpy()
    P['logP'] = T.logP.reindex(P.ligand_id).to_numpy()
    P['charge'] = man.net_charge_docked_state.reindex(P.ligand_id).to_numpy()

    z, fits = receptor_z(P, set(scored))
    S, n_rec, W = compound_score(P, z)
    ids = scored + extra
    out = pd.DataFrame({'S': S.reindex(ids), 'n_receptors': n_rec.reindex(ids), 'charge': man.net_charge_docked_state.reindex(ids)}, index=ids)

    # percentile of S inside the scored compounds of the same net charge
    p_within = pd.Series(0.0, index=ids)
    for q in sorted(out.charge.unique()):
        in_class = out.charge == q
        ref = out.S[in_class & out.index.isin(scored) & out.S.notna()]
        if len(ref) == 0:
            continue
        p_within.loc[ref.index] = percentile(ref)
        other = in_class & ~out.index.isin(scored) & out.S.notna()
        if other.any():
            p_within.loc[out.index[other]] = percentile_against(ref.values, out.S[other].values)
    out['p_within'] = p_within.round(12)
    C = float(T.loc[scored, 'p_cons'].min())
    out['p_gbsa'] = (C + (1 - C) * out.p_within).where(out.S.notna(), C).round(12)

    # final score and order
    for f in FAMILIES[:3]:
        out[f] = T[f].reindex(ids)
    M = out[FAMILIES].to_numpy(float)
    out['p_final'] = np.round(M.min(axis=1), 12)
    out['limiting_family'] = ['+'.join(n for n, v in zip(FAMILY_NAMES, row) if v <= row.min() + 1e-12) for row in M]
    s = out.loc[scored].reset_index().rename(columns={'index': 'ligand_id'})
    keys = ['p_final', 'p_geo', 'p_cont', 'p_dock', 'p_gbsa']
    order = s.sort_values(keys + ['ligand_id'], ascending=[False] * 5 + [True], kind='mergesort').ligand_id
    rank = pd.Series(np.nan, index=T.index)
    rank.loc[order.values] = np.arange(1, len(order) + 1)
    rest = tier1 & ~T.index.isin(scored)                                   # not scored: keep the stage-1 rank
    rank.loc[rest] = T.loc[rest, 'rank_consensus_clean']

    R = T[['tier', 'rank_consensus_clean', 'p_dock', 'p_cont', 'p_geo', 'p_cons']].rename(columns={'rank_consensus_clean': 'rank_stage1', 'p_cons': 'p_stage1'})
    R['rank_final'] = rank
    R['p_gbsa'] = out.p_gbsa
    R['p_final'] = T.p_cons
    R.loc[ids, 'p_final'] = out.p_final
    R['limiting_family'] = T.weakest_axis
    R.loc[ids, 'limiting_family'] = out.limiting_family
    R['gbsa_score'] = out.S
    R['gbsa_n_receptors'] = out.n_receptors
    for r in RECS:
        R['gbsa_z_' + r] = W[r].reindex(R.index)
    R = R.sort_values('rank_final', na_position='last', kind='mergesort')
    R.reset_index().to_csv(a.out, index=False, float_format='%.12g')
    if a.model_fit_out:
        fits.to_csv(a.model_fit_out, index=False, float_format='%.6g')
    print(f'C = {C:.12f}; {len(scored)} scored + {len(extra)} re-docked; written {a.out}')


if __name__ == '__main__':
    main()
