#!/usr/bin/env python3
"""Stage 1 of the ranking: the three-family consensus score (docking, contacts, pose).

    p_dock = percentile of the size/logP-corrected best Z-score of the Vina energy      (lower Z is better)
    p_cont = percentile of the mean number of the 8 reference residues that PLIP finds in contact
    p_geo  = mean of the percentiles of four pose-geometry measures
    p_cons = min(p_dock, p_cont, p_geo)

Percentiles are average-rank percentiles inside "tier 1" (the clean compounds). Compounds outside tier 1 are
placed against the same distribution (share of tier-1 values that are as good or worse).

Inputs (CSV)
  --descriptors   04_pose_descriptors.py output (one row per compound and receptor; has the Vina score of the top pose)
  --descriptors-ref  optional, the same table from the first docking run. The mean and SD of the Vina scores and the
                  size/logP fit are taken from it and applied to --descriptors. Use it when some compounds were
                  re-docked afterwards, so that nothing else moves (README, "Re-docked compounds").
  --agreement     05_pose_agreement.py output
  --plip          02_plip.py output, one row per interaction (ligand_id, receptor, resnr_real)
  --parents       ligand_id, mw (molecular weight of the neutral parent; the file 03_assay_flags.py reads)
  --assay-flags   03_assay_flags.py output (adpglo_verdict, logP)
  --protonation   ligand_id, prot_any, prot_likely_wrong (protonation audit, see README)
Output
  --out           one row per compound: inputs of the three families, p_dock, p_cont, p_geo, p_cons, tier, rank
"""
import argparse

import numpy as np
import pandas as pd

RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
REFERENCE_RESIDUES = {299, 315, 319, 328, 344, 406, 407, 408}   # Karpov et al. 2015, 4ZLO numbering
CONSERVED5 = ['res_Glu315', 'res_Met319', 'res_Val328', 'res_Thr406', 'res_Asp407']
POCKET_CENTROID_A = 3.5      # docked centroid to crystal-ligand centroid
POCKET_COVERAGE = 0.5        # fraction of crystal-ligand atoms with a docked atom within 2.0 A
MAX_MW = 500.0
GEO_PARTS = ['geo_mean_cons5', 'geo_in_pocket_nrec', 'pose_agree_2A', 'geo_anchor_nrec']
SORT_KEYS = ['p_cons', 'p_geo', 'p_cont', 'p_dock', 'ligand_id']
SORT_ASC = [False, False, False, False, True]


def percentile(s, higher_is_better=True):
    """average-rank percentile; the best value gets 1.0"""
    r = s.rank(method='average', pct=True)
    return r if higher_is_better else 1.0 - r + 1.0 / len(s)


def percentile_against(ref, values, higher_is_better=True):
    """percentile of values that are not part of the reference distribution"""
    ref = np.sort(np.asarray(ref, float))
    r = np.searchsorted(ref, np.asarray(values, float), side='right') / len(ref)
    return r if higher_is_better else 1 - r


def round5(x):
    return np.array([float('%.5f' % v) for v in np.ravel(x)]).reshape(np.shape(x))


def vina_scores(desc):
    """best Vina score per compound (rows) and receptor (columns)"""
    return desc.pivot(index='ligand_id', columns='receptor', values='vina_top')[RECS].astype(float)


def docking_axis(V, Vref, logp, n_heavy):
    """best Z over the four receptors, minus a quadratic fit on heavy atoms and logP, rounded to 4 decimals"""
    if Vref is None:
        Vref = V
    Vref = Vref.loc[V.index]
    mu, sd = Vref.mean(), Vref.std(ddof=0)
    best = round5(((V - mu) / sd).values).min(axis=1)
    best_ref = round5(((Vref - mu) / sd).values).min(axis=1)
    n, lp = n_heavy.loc[V.index].values.astype(float), logp.loc[V.index].values.astype(float)
    X = np.c_[np.ones_like(n), n, lp, n ** 2, lp ** 2, n * lp]
    beta = np.linalg.lstsq(X, best_ref, rcond=None)[0]
    return pd.Series(np.round(best - X @ beta, 4), index=V.index, name='bestZ_sizecorrected'), pd.Series(best, index=V.index, name='bestZ')


def contact_axis(plip, ids):
    """mean over the four receptors of the number of reference residues in contact with the top pose"""
    p = plip[plip.resnr_real.isin(REFERENCE_RESIDUES)]
    per = p.groupby(['ligand_id', 'receptor']).resnr_real.nunique().unstack(fill_value=0).reindex(index=ids, columns=RECS, fill_value=0)
    return per.mean(axis=1).rename('plip_contacts_mean8')


def geometry_axes(desc, agree, ids):
    d = desc.copy()
    d['in_pocket'] = ((d.d_cent <= POCKET_CENTROID_A) & (d['cov'] >= POCKET_COVERAGE)).astype(int)
    d['n_cons5'] = d[CONSERVED5].sum(axis=1)
    g = d.groupby('ligand_id')
    out = pd.DataFrame({'geo_mean_cons5': g.n_cons5.mean(), 'geo_in_pocket_nrec': g.in_pocket.sum(), 'geo_anchor_nrec': g.glu_anchor.sum()}).reindex(ids)
    out['pose_agree_2A'] = agree.set_index('ligand_id')['cluster2.0'].astype(int).reindex(ids)
    return out, g.n_heavy.first().reindex(ids)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ('descriptors', 'agreement', 'plip', 'parents', 'assay-flags', 'protonation', 'out'):
        ap.add_argument('--' + k, required=True)
    ap.add_argument('--descriptors-ref')
    a = ap.parse_args()

    desc = pd.read_csv(a.descriptors)
    V = vina_scores(desc)
    Vref = vina_scores(pd.read_csv(a.descriptors_ref)) if a.descriptors_ref else None
    ids = V.index
    parents = pd.read_csv(a.parents).set_index('ligand_id').loc[ids]
    flags = pd.read_csv(a.assay_flags).set_index('ligand_id').loc[ids]
    prot = pd.read_csv(a.protonation).set_index('ligand_id').loc[ids]

    geo, n_heavy = geometry_axes(desc, pd.read_csv(a.agreement), ids)
    T = pd.DataFrame(index=ids)
    T['mw'] = parents.mw.astype(float)
    T['logP'] = flags.logP.astype(float)
    T['n_heavy'] = n_heavy.astype(int)
    T['assay_verdict'] = flags.adpglo_verdict
    T['bestZ_sizecorrected'], T['bestZ'] = docking_axis(V, Vref, T.logP, T.n_heavy)
    T['plip_contacts_mean8'] = contact_axis(pd.read_csv(a.plip), ids)
    T = T.join(geo)

    # tiers: tier 1 is ranked; tier 2 needs the protonation re-checked; tier 3 is excluded
    base = (T.assay_verdict != 'HIGH_RISK') & (T.mw <= MAX_MW) & (prot.prot_likely_wrong == 0)
    clean = base & (prot.prot_any == 0)
    T['tier'] = np.where(clean, '1 clean', np.where(base, '2 protonation-flagged (re-dock before plating)', '3 excluded'))

    def axis(series, higher_is_better):
        out = pd.Series(np.nan, index=ids)
        out[clean] = percentile(series[clean], higher_is_better)
        out[~clean] = percentile_against(series[clean].values, series[~clean].values, higher_is_better)
        return out

    T['p_dock'] = axis(T.bestZ_sizecorrected, False)
    T['p_cont'] = axis(T.plip_contacts_mean8, True)
    T['p_geo'] = pd.concat([axis(T[c], True) for c in GEO_PARTS], axis=1).mean(axis=1)
    axes = T[['p_dock', 'p_cont', 'p_geo']]
    T['p_cons'] = axes.min(axis=1).round(12)
    names = {'p_dock': 'docking', 'p_cont': 'contacts', 'p_geo': 'pose'}
    T['weakest_axis'] = ['+'.join(names[c] for c in axes.columns if row[c] <= row.min() + 1e-12) for _, row in axes.iterrows()]
    T[['p_dock', 'p_cont', 'p_geo']] = axes.round(12)      # rounded after the minimum, as in the ranking that was frozen

    D = T.reset_index()[['ligand_id', 'p_cons', 'p_geo', 'p_cont', 'p_dock']]
    order = D[clean.values].sort_values(SORT_KEYS, ascending=SORT_ASC, kind='mergesort').ligand_id
    T['rank_consensus_clean'] = pd.Series(np.arange(1, len(order) + 1), index=order.values).reindex(ids)
    T.reset_index().to_csv(a.out, index=False, float_format='%.12g')
    print(f'{len(T)} compounds, {int(clean.sum())} in tier 1; written {a.out}')


if __name__ == '__main__':
    main()
