"""The MM-GBSA family of the V3 consensus score, written once and used by the build, the sensitivity analysis and the checks.

DEFINITION (pre-specified; written down before the V3 ranking was computed)
  input      the 4,096 single-point GB energies of the Job 5 run (1,024 compounds x 4 receptors, GB-OBC1 igb=2, no entropy term): dG = "GB delta TOTAL", kcal/mol.
             "scored set" = the 1,000 tier-1 compounds of V2 ranks 1-1000 (cohort A). The 24 re-docked V2 compounds (cohort B, tiers 2/3) are scored too but are
             never part of a reference distribution or of the fit.
  eligible   a (compound, receptor) pair counts only if the pose is in the crystal pocket (pose_in_pocket = Yes, the V2 definition: centroid within 3.5 A of the
             crystal-ligand centroid and >= half of the crystal-ligand heavy atoms with a docked atom within 2.0 A). A pose outside the pocket says nothing about
             binding in the allosteric pocket.
  correction per receptor r: ordinary least squares of dG on [1, heavy atoms, logP, charge -1, charge +1] over the eligible poses of the scored set;
             z_r = residual / SD of the residuals (population SD).  Negative z = more favourable than a compound of that size, logP and charge class.
             Reason: dG is extensive (Spearman rho with heavy atoms -0.66 for the four-receptor mean), Born self-energy terms differ between charge classes, and the
             residual still correlates with logP (-0.14 to -0.22) after size and charge; the docking family is corrected for size and logP for the same reason.
  score      S = - mean of z_r over the eligible receptors; defined if at least 2 receptors are eligible ("score well on >= 2 receptors": Job 5 README), else undefined.
  percentile p_within = percentile of S inside the compounds of the same net-charge class of the scored set (average rank for ties, best = 1.0; "compare dG only
             within a class": Job 5 README). Undefined S gets 0.  Compounds outside the scored set are placed against the same class distribution (share of values <= S).
  family     p_gbsa = C + (1 - C) * p_within, C = the lowest p_cons inside the scored set (every other family is >= C for every scored compound, because p_cons is their
             minimum), so the new family lives on the same interval as the other three inside the scored set; undefined S gives C.
  score      p_cons_V3 = min(p_dock, p_cont, p_geo, p_gbsa)   (scored set and the 24 cohort-B compounds);  every other compound keeps its V2 p_cons.
  rank       scored set: descending (p_cons_V3, p_geo, p_cont, p_dock, p_gbsa), then ligand_id ascending -> V3 ranks 1-1000;  the other tier-1 compounds keep their V2
             ranks 1001-5011 (the funnel: only the 1,000 that were scored can be re-ordered, and all of them stay above the rest).
"""
import warnings

import numpy as np
import pandas as pd

RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
MIN_RECEPTORS = 2
NSCORED = 1000
KEYS_V3 = ['score', 'p_geo', 'p_cont', 'p_dock', 'p_gbsa']

# the primary specification; every sensitivity variant changes one of these
PRIMARY = dict(igb=2, pocket='in_pocket', min_receptors=2, terms=('HA', 'logP', 'charge'), receptors=tuple(RECS), agg='mean', class_rank=True,
               scale='map_c', combine='min')


def pct(s, higher_is_better=True):
    """V2's percentile: average rank inside s (best = 1.0 when higher_is_better)"""
    r = s.rank(method='average', pct=True)
    return r if higher_is_better else (1.0 - r + 1.0 / len(s))


def pct_vs(ref, val):
    """share of the reference values <= val (V2's rule for compounds outside the reference); higher is better"""
    ref = np.sort(np.asarray(ref, float))
    return np.searchsorted(ref, np.asarray(val, float), side='right') / len(ref)


def design(df, terms):
    cols = [np.ones(len(df))]
    if 'HA' in terms:
        cols.append(df['n_heavy_atoms'].to_numpy(float))
    if 'logP' in terms:
        cols.append(df['logP'].to_numpy(float))
    if 'HA2' in terms:
        cols.append(df['n_heavy_atoms'].to_numpy(float) ** 2)
    if 'charge' in terms:
        cols.append((df['charge'].to_numpy() == -1).astype(float))
        cols.append((df['charge'].to_numpy() == 1).astype(float))
    return np.column_stack(cols)


def per_receptor_z(P, ref_ids, terms, dgcol):
    """P: DataFrame, one row per (ligand_id, receptor) with columns ligand_id, receptor, eligible, dG columns, n_heavy_atoms, logP, charge.
    Fit on the eligible rows of ref_ids; returns (z Series aligned to P.index, fit table)."""
    z = pd.Series(np.nan, index=P.index)
    fits = []
    for r in RECS:
        sub = P[P.receptor == r]
        fit = sub[sub.eligible & sub.ligand_id.isin(ref_ids)]
        y = fit[dgcol].to_numpy(float)
        if terms == 'per_heavy_atom':
            yy = sub[dgcol].to_numpy(float) / sub['n_heavy_atoms'].to_numpy(float)
            yf = y / fit['n_heavy_atoms'].to_numpy(float)
            mu, sd = yf.mean(), yf.std()
            zz = (yy - mu) / sd
            fits.append(dict(receptor=r, n_fit=len(fit), model='dG / heavy atoms', resid_sd=sd, r2=np.nan))
        else:
            X = design(fit, terms)
            b, *_ = np.linalg.lstsq(X, y, rcond=None)
            e = y - X @ b
            sd = e.std()
            zz = (sub[dgcol].to_numpy(float) - design(sub, terms) @ b) / sd
            fits.append(dict(receptor=r, n_fit=len(fit), model='+'.join(['1'] + list(terms)), resid_sd=sd, r2=1 - e.var() / y.var(), **{f'b{i}': v for i, v in enumerate(b)}))
        z.loc[sub.index] = np.where(sub.eligible.to_numpy(), zz, np.nan)
    return z, pd.DataFrame(fits)


def compound_score(P, z, receptors, agg, min_receptors):
    """S per compound (higher = better) from the per-receptor z (NaN when not eligible)"""
    W = P.assign(z=z)[P.receptor.isin(receptors)].pivot(index='ligand_id', columns='receptor', values='z')
    n = W.notna().sum(axis=1)
    A = W.to_numpy(float)
    with np.errstate(all='ignore'), warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)       # all-NaN rows (no eligible receptor) give NaN on purpose
        if agg == 'mean':
            s = -np.nanmean(A, axis=1)
        elif agg == 'median':
            s = -np.nanmedian(A, axis=1)
        elif agg == 'best':
            s = -np.nanmin(A, axis=1)
        elif agg == 'second_best':
            srt = np.sort(np.where(np.isnan(A), np.inf, A), axis=1)
            s = np.where(n.to_numpy() >= 2, -srt[:, 1], np.nan)
        else:
            raise ValueError(agg)
    s = pd.Series(np.round(s, 9), index=W.index)
    s[n < min_receptors] = np.nan
    return s, n


def family(P, T, ref_ids, other_ids, spec, c):
    """P: per-pose table; T: V2 table indexed by ligand_id (columns n_heavy_atoms, logP, net_charge_docked_state, p_dock, p_cont, p_geo, p_cons).
    Returns a DataFrame indexed by the scored + cohort-B compounds with S, n_receptors, p_within, p_gbsa."""
    dg = 'dG5' if spec['igb'] == 5 else 'dG'
    P = P.copy()
    P['eligible'] = (P.pose_in_pocket == 'Yes') if spec['pocket'] == 'in_pocket' else True
    z, fits = per_receptor_z(P, set(ref_ids), spec['terms'], dg)
    S, n = compound_score(P, z, spec['receptors'], spec['agg'], spec['min_receptors'])
    ids = list(ref_ids) + list(other_ids)
    out = pd.DataFrame({'S': S.reindex(ids), 'n_receptors': n.reindex(ids)}, index=ids)
    out['charge'] = T.net_charge_docked_state.reindex(ids).to_numpy()
    pw = pd.Series(0.0, index=ids)
    classes = sorted(out.charge.unique()) if spec['class_rank'] else [None]
    for ch in classes:
        m_all = (out.charge == ch) if ch is not None else pd.Series(True, index=ids)
        refm = m_all & out.index.isin(ref_ids) & out.S.notna()
        ref_vals = out.S[refm]
        if len(ref_vals) == 0:
            continue
        pr = pct(ref_vals, True)
        pw.loc[pr.index] = pr
        oth = m_all & ~out.index.isin(ref_ids) & out.S.notna()
        if oth.any():
            pw.loc[out.index[oth]] = pct_vs(ref_vals.values, out.S[oth].values)
    out['p_within'] = pw.round(12)
    if spec['scale'] == 'map_c':
        out['p_gbsa'] = (c + (1 - c) * out.p_within).where(out.S.notna(), c).round(12)
    elif spec['scale'] == 'none':
        out['p_gbsa'] = out.p_within
    elif spec['scale'] == 'quantile':
        pooled = np.concatenate([T.loc[list(ref_ids), k].to_numpy(float) for k in ('p_dock', 'p_cont', 'p_geo')])
        q = np.quantile(pooled, out.p_within.to_numpy(float))
        out['p_gbsa'] = pd.Series(q, index=ids).where(out.S.notna(), c).round(12)
    else:
        raise ValueError(spec['scale'])
    out['z_mean'] = -out.S
    return out, z, fits


def combine_score(T, fam, ids, how):
    """score of the compounds ids from the four family percentiles"""
    M = np.column_stack([T.loc[ids, 'p_dock'], T.loc[ids, 'p_cont'], T.loc[ids, 'p_geo'], fam.loc[ids, 'p_gbsa']]).astype(float)
    if how == 'min':
        sc = M.min(axis=1)
    elif how == 'mean':
        sc = M.mean(axis=1)
    elif how == 'gmean':
        sc = np.exp(np.log(np.clip(M, 1e-12, None)).mean(axis=1))
    elif how == 'tiebreak':          # the V2 score; p_gbsa only orders compounds that tie on it
        sc = T.loc[ids, 'p_cons'].to_numpy(float)
    elif how == 'gbsa_only':
        sc = M[:, 3]
    else:
        raise ValueError(how)
    return pd.Series(np.round(sc, 12), index=ids)


def rank_scored(T, fam, ids, how='min'):
    """V3 order of the scored set ids -> Series of ranks 1..len(ids); also returns the score"""
    sc = combine_score(T, fam, ids, how)
    D = pd.DataFrame({'ligand_id': ids, 'score': sc.to_numpy(), 'p_geo': T.loc[ids, 'p_geo'].to_numpy(), 'p_cont': T.loc[ids, 'p_cont'].to_numpy(),
                      'p_dock': T.loc[ids, 'p_dock'].to_numpy(), 'p_gbsa': fam.loc[ids, 'p_gbsa'].to_numpy()}, index=ids)
    keys = ['score', 'p_geo', 'p_cont', 'p_dock', 'p_gbsa']
    if how == 'tiebreak':
        keys = ['score', 'p_gbsa', 'p_geo', 'p_cont', 'p_dock']
    if how == 'gbsa_only':
        keys = ['score', 'p_geo', 'p_cont', 'p_dock']
    order = D.sort_values(keys + ['ligand_id'], ascending=[False] * len(keys) + [True], kind='mergesort').index
    return pd.Series(np.arange(1, len(order) + 1), index=order).reindex(ids), sc


def weakest_axis(T, fam, ids):
    """names of the families at the minimum (tolerance 1e-12), joined by +"""
    names = ['docking', 'contacts', 'pose', 'mmgbsa']
    M = np.column_stack([T.loc[ids, 'p_dock'], T.loc[ids, 'p_cont'], T.loc[ids, 'p_geo'], fam.loc[ids, 'p_gbsa']]).astype(float)
    mn = M.min(axis=1)
    return pd.Series(['+'.join(n for n, v in zip(names, row) if v <= m + 1e-12) for row, m in zip(M, mn)], index=ids)
