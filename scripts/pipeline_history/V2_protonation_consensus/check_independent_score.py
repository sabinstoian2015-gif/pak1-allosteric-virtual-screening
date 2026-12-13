#!/usr/bin/env python3
"""Second, independent implementation of the consensus score (numpy and plain Python only; shares no code with consensus_core.py), used to check a ranking table.

usage: python3 -I check_independent_score.py INPUTS_REDERIVED.csv TARGET.csv
  INPUTS_REDERIVED.csv  per-compound inputs written by rederive_inputs.py
  TARGET.csv            a table with ligand_id and any of: tier, p_dock, p_cont, p_geo, p_cons, weakest_axis, rank_consensus_clean, rank_consensus_all,
                        rank_consensus_balanced_clean (the shipped master ranking, or the CSV of the new folder)
Every column of TARGET.csv that this script can recompute is compared; exit status 1 if any differs.
"""
import sys
import numpy as np
import pandas as pd

inp, tgt = sys.argv[1:3]
T = pd.read_csv(inp).set_index('ligand_id')
D = pd.read_csv(tgt).set_index('ligand_id').loc[T.index]
ids = list(T.index)
n = len(ids)


def avg_rank_pct(x):
    """average-rank percentile (ties share the mean rank) without pandas"""
    x = np.asarray(x, float)
    order = np.argsort(x, kind='mergesort')
    xs = x[order]
    r = np.empty(len(x))
    i = 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and xs[j + 1] == xs[i]:
            j += 1
        r[order[i:j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return r / len(x)


# ------------------------------------------------------------ eligibility, written out as plain loops
tier, clean_idx = [], []
for k, i in enumerate(ids):
    row = T.loc[i]
    ok_base = (row.assay_verdict != 'HIGH_RISK') and (row.mw <= 500.0) and (row.prot_likely_wrong == 0)
    if ok_base and row.prot_any == 0:
        tier.append('1 clean'); clean_idx.append(k)
    elif ok_base:
        tier.append('2 protonation-flagged (re-dock before plating)')
    else:
        tier.append('3 excluded')
clean = np.zeros(n, bool); clean[clean_idx] = True
nc = int(clean.sum())


def percentile_in_pool(vals, higher_is_better):
    vals = np.asarray(vals, float)
    out = np.empty(n)
    pool = vals[clean]
    r = avg_rank_pct(pool)
    out[clean] = r if higher_is_better else (1.0 - r + 1.0 / nc)
    ref = np.sort(pool)
    for k in np.where(~clean)[0]:
        share = (ref <= vals[k]).sum() / nc            # share of the clean distribution that is <= this value
        out[k] = share if higher_is_better else 1.0 - share
    return out


pd_ = percentile_in_pool(T.bestZ_sizecorrected.values, False)
pc_ = percentile_in_pool(T.plip_contacts_mean8.values, True)
parts = [percentile_in_pool(T[c].values, True) for c in ('geo_mean_cons5', 'geo_in_pocket_nrec', 'pose_agree_2A', 'geo_anchor_nrec')]
pg_ = (parts[0] + parts[1] + parts[2] + parts[3]) / 4.0
cons = np.minimum(np.minimum(pd_, pc_), pg_)
weak = []
for a, b, c in zip(pd_, pc_, pg_):
    m = min(a, b, c)
    weak.append('+'.join(nm for nm, v in (('docking', a), ('contacts', b), ('pose', c)) if v <= m + 1e-12))
r12 = lambda v: float(np.round(v, 12))


def ordinal(score, g, c_, d_, mask):
    items = [(-r12(score[k]), -r12(g[k]), -r12(c_[k]), -r12(d_[k]), ids[k], k) for k in range(n) if mask[k]]
    items.sort()
    rk = np.full(n, np.nan)
    for pos, it in enumerate(items, start=1):
        rk[it[-1]] = pos
    return rk


rank_all = ordinal(cons, pg_, pc_, pd_, np.ones(n, bool))
rank_clean = ordinal(cons, pg_, pc_, pd_, clean)
# balanced variant: pose trust re-percentiled inside the clean pool (percentiles first rounded to 12 decimals, as in the plan), then the same min and sort
pg_r = np.array([r12(v) for v in pg_])
pgs = np.full(n, np.nan)
pgs[clean] = avg_rank_pct(pg_r[clean])
consb = np.full(n, np.nan)
consb[clean] = np.minimum(np.minimum(np.array([r12(v) for v in pd_])[clean], np.array([r12(v) for v in pc_])[clean]), pgs[clean])
itemsb = sorted((-consb[k], -pgs[k], -r12(pc_[k]), -r12(pd_[k]), ids[k], k) for k in range(n) if clean[k])
rank_bal = np.full(n, np.nan)
for pos, it in enumerate(itemsb, start=1):
    rank_bal[it[-1]] = pos

ok = True


def cmp(name, mine, theirs, tol=0.0):
    global ok
    if name not in D.columns:
        return
    a = np.asarray(mine, dtype=float if tol is not None and not isinstance(mine[0], str) else object)
    if isinstance(mine[0], str):
        nd = int(sum(str(x) != ('' if (isinstance(y, float) and np.isnan(y)) else str(y)) for x, y in zip(mine, theirs)))
        mx = ''
    else:
        t = np.asarray(theirs, float)
        both = ~(np.isnan(a) | np.isnan(t))
        nd = int((np.isnan(a) != np.isnan(t)).sum() + (np.abs(a[both] - t[both]) > tol).sum())
        mx = f'{np.abs(a[both] - t[both]).max():.2e}' if both.any() else ''
    ok &= nd == 0
    print(f'[{"PASS" if nd == 0 else "FAIL"}] {name:34s} differences: {nd:5d} {("max |diff| " + mx) if mx else ""}')


cmp('tier', tier, D.tier.values) if 'tier' in D.columns else None
cmp('p_dock', pd_, D.p_dock.values if 'p_dock' in D.columns else None, 1e-7) if 'p_dock' in D.columns else None
cmp('p_cont', pc_, D.p_cont.values, 1e-7) if 'p_cont' in D.columns else None
cmp('p_geo', pg_, D.p_geo.values, 1e-7) if 'p_geo' in D.columns else None
cmp('p_cons', cons, D.p_cons.values, 1e-7) if 'p_cons' in D.columns else None
cmp('weakest_axis', weak, D.weakest_axis.values) if 'weakest_axis' in D.columns else None
cmp('rank_consensus_all', rank_all, D.rank_consensus_all.values) if 'rank_consensus_all' in D.columns else None
cmp('rank_consensus_clean', rank_clean, D.rank_consensus_clean.values) if 'rank_consensus_clean' in D.columns else None
cmp('rank_consensus_balanced_clean', rank_bal, D.rank_consensus_balanced_clean.values) if 'rank_consensus_balanced_clean' in D.columns else None
print('\nINDEPENDENT RE-COMPUTATION MATCHES' if ok else '\nINDEPENDENT RE-COMPUTATION DIFFERS')
sys.exit(0 if ok else 1)
