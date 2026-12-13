"""The consensus score of the PAK1 library, written once and used by the build, the robustness analysis and the checks.

DEFINITION (pre-specified; identical to the recipe that picked cohort C of the 200-compound plan)
  eligibility   BASE        = ADP-Glo verdict not HIGH_RISK, MW <= 500, protonation not "likely wrong"
                BASE_CLEAN  = BASE and no protonation flag            (5,011 compounds; "tier 1")
                tier 2      = BASE but protonation-flagged            (635; re-dock alternative protomers before plating)
                tier 3      = everything else                         (1,350; reason recorded)
  three axes    p_dock = percentile of bestZ_sizecorrected  (lower is better)   best-over-receptors Z of the Vina score, minus a trend in heavy atoms and logP
                p_cont = percentile of plip_contacts_mean8                        mean over the 4 receptors of the number of the 8 reference residues PLIP finds
                p_geo  = mean of the percentiles of geo_mean_cons5, geo_in_pocket_nrec, pose_agree_2A, geo_anchor_nrec
                         (conserved-residue contacts, ligand in the crystal pocket, cross-receptor pose agreement, Glu315 anchor)
  score         p_cons = min(p_dock, p_cont, p_geo)   "a compound is only as good as its weakest family"
  rank          descending by (p_cons, p_geo, p_cont, p_dock), then ligand_id ascending; percentiles are rounded to 12 decimals before sorting
  percentiles   taken inside BASE_CLEAN (average rank for ties); every other compound is placed against that same distribution
                (share of BASE_CLEAN values <= its value)
Everything here is a function of the per-compound table produced by rederive_inputs.py.
"""
import numpy as np
import pandas as pd

MAX_MW = 500.0
AXES = ['docking', 'contacts', 'pose']
GEO_PARTS = ['geo_mean_cons5', 'geo_in_pocket_nrec', 'pose_agree_2A', 'geo_anchor_nrec']
KEYS = ['score', 'p_geo', 'p_cont', 'p_dock', 'ligand_id']
ASC = [False, False, False, False, True]
# rank bands of the headline rank inside BASE_CLEAN: rank_band says where a compound sits without implying that exact ranks inside a band mean anything
BANDS = [(1, 50, 'A 1-50'), (51, 200, 'B 51-200'), (201, 500, 'C 201-500'), (501, 1000, 'D 501-1000'), (1001, 2500, 'E 1001-2500'), (2501, 10 ** 6, 'F 2501+')]


def band_of(rank):
    """band label of a headline rank (1-based); '' for a compound without one"""
    if rank != rank or rank is None:
        return ''
    for lo, hi, nm in BANDS:
        if lo <= rank <= hi:
            return nm
    return ''


def pct(s, higher_is_better=True):
    """percentile of each value inside s (average rank for ties); higher_is_better=False flips so that the lowest value gets the highest percentile"""
    r = s.rank(method='average', pct=True)
    return r if higher_is_better else (1.0 - r + 1.0 / len(s))


def pct_vs(ref, val, higher=True):
    """percentile of outside values val against the reference distribution ref (share of ref values <= val)"""
    ref = np.sort(np.asarray(ref, float))
    r = np.searchsorted(ref, np.asarray(val, float), side='right') / len(ref)
    return r if higher else 1 - r


def tiers(T):
    base = (T.assay_verdict != 'HIGH_RISK') & (T.mw <= MAX_MW) & (T.prot_likely_wrong == 0)
    clean = base & (T.prot_any == 0)
    tier = np.where(clean, '1 clean', np.where(base, '2 protonation-flagged (re-dock before plating)', '3 excluded'))
    why = []
    for a, m, p in zip(T.assay_verdict, T.mw, T.prot_likely_wrong):
        w = []
        if a == 'HIGH_RISK': w.append('assay HIGH_RISK')
        if m > MAX_MW: w.append('MW>500')
        if p == 1: w.append('protonation likely wrong')
        why.append('; '.join(w))
    return base, clean, tier, why


def axis_percentiles(T, clean, dock, cont, geo_parts, ref='clean'):
    """percentiles of the three axes. dock: Series (lower is better); cont: Series or None; geo_parts: list of Series.
    ref='clean': reference distribution = BASE_CLEAN (official). ref='all': reference = all 6,996 compounds (sensitivity)."""
    idx = T.index
    refmask = clean if ref == 'clean' else pd.Series(True, index=idx)
    out = pd.DataFrame(index=idx, dtype=float)

    def one(series, higher):
        res = pd.Series(np.nan, index=idx)
        rp = series[refmask]
        res.loc[rp.index] = pct(rp, higher_is_better=higher)
        oth = series[~refmask]
        if len(oth):
            res.loc[oth.index] = pct_vs(rp.values, oth.values, higher=higher)
        return res

    out['p_dock'] = one(dock, False)
    out['p_cont'] = one(cont, True) if cont is not None else np.nan
    parts = [one(g, True) for g in geo_parts]
    out['p_geo'] = pd.concat(parts, axis=1).mean(axis=1) if parts else np.nan
    return out


def score(P, clean, agg='min', scale_geo=False, drop=()):
    """combine the axis percentiles P (columns p_dock, p_cont, p_geo) into a score. Returns (score, weakest_axis, p_geo_used)"""
    P = P.copy()
    pg = P['p_geo']
    if scale_geo:                                   # put pose trust on a uniform 0-1 scale inside the clean pool before combining
        pg = pd.Series(np.nan, index=P.index)
        pg.loc[clean[clean].index] = pct(P.loc[clean, 'p_geo'])
    cols = [('p_dock', P['p_dock']), ('p_cont', P['p_cont']), ('p_geo', pg)]
    cols = [(n, s) for n, s in cols if n not in drop and s.notna().any()]
    M = np.c_[[s.values for _, s in cols]].T
    if agg == 'min':
        sc = M.min(axis=1)
    elif agg == 'mean':
        sc = M.mean(axis=1)
    elif agg == 'gmean':
        sc = np.exp(np.log(np.clip(M, 1e-12, None)).mean(axis=1))
    else:
        raise ValueError(agg)
    names = [n for n, _ in cols]
    ax = {'p_dock': 'docking', 'p_cont': 'contacts', 'p_geo': 'pose'}
    weakest = ['+'.join(ax[n] for n, v in zip(names, row) if v <= row.min() + 1e-12) for row in M]
    return pd.Series(sc, index=P.index), pd.Series(weakest, index=P.index), pg


def ordinal_rank(df, mask):
    """1..n rank of the rows of df[mask] by KEYS (descending score, p_geo, p_cont, p_dock; ligand_id ascending). Inputs are not rounded here:
    the caller passes percentiles already rounded to 12 decimals where the plan did so."""
    d = df[mask].copy().rename_axis(None)
    order = d.sort_values(KEYS, ascending=ASC, kind='mergesort').index
    return pd.Series(np.arange(1, len(order) + 1), index=order).reindex(df.index)


def official(T):
    """the shipped definition. Returns a DataFrame with tier, exclusion_reason, p_dock, p_cont, p_geo, p_cons, weakest_axis, p_geo_scaled, p_cons_balanced,
    rank_consensus_clean, rank_consensus_all, rank_consensus_balanced_clean, top_pct_clean"""
    base, clean, tier, why = tiers(T)
    R = pd.DataFrame(index=T.index)
    R['tier'] = tier
    R['exclusion_reason'] = why
    P = axis_percentiles(T, clean, T.bestZ_sizecorrected, T.plip_contacts_mean8, [T[c] for c in GEO_PARTS])
    sc, weakest, _ = score(P, clean, 'min')                     # the weakest axis is read off the unrounded percentiles (tolerance 1e-12)
    Pr = P.round(12)                                           # everything downstream (ranks, balanced variant) uses percentiles rounded to 12 decimals
    R['p_dock'], R['p_cont'], R['p_geo'] = Pr.p_dock, Pr.p_cont, Pr.p_geo
    R['p_cons'] = sc.round(12)
    R['weakest_axis'] = weakest
    D = pd.DataFrame({'ligand_id': T.index, 'score': R.p_cons.values, 'p_geo': Pr.p_geo.values, 'p_cont': Pr.p_cont.values, 'p_dock': Pr.p_dock.values}, index=T.index)
    R['rank_consensus_all'] = ordinal_rank(D, pd.Series(True, index=T.index))
    R['rank_consensus_clean'] = ordinal_rank(D, clean)
    # pre-declared sensitivity analysis: pose trust (a mean of four percentiles, hence compressed) re-percentiled before the min
    scb, _, pgb = score(Pr, clean, 'min', scale_geo=True)
    R['p_geo_scaled'] = pgb
    R['p_cons_balanced'] = scb
    Db = pd.DataFrame({'ligand_id': T.index, 'score': scb.values, 'p_geo': pgb.values, 'p_cont': Pr.p_cont.values, 'p_dock': Pr.p_dock.values}, index=T.index)
    R['rank_consensus_balanced_clean'] = ordinal_rank(Db, clean)
    R['top_pct_clean'] = (100 * R.rank_consensus_clean / clean.sum()).round(2)
    return R, clean, base
