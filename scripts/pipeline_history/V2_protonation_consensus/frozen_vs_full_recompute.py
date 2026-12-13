#!/usr/bin/env python3
"""Why the V2 table keeps the 11-Oct reference constants (per-receptor mean and SD of the Vina score, size/logP fit) instead of recomputing them with the 24 new scores.

usage: python3 -I frozen_vs_full_recompute.py inputs_rederived_V2.csv OUT.txt

The V2 inputs table (inputs_rederived.csv of this folder) holds the 24 re-docked compounds on the 11-Oct scale ("frozen"). Here the alternative is computed: Z-scores with the mean and SD of
the V2 Vina scores of all 6,996 compounds, a new quadratic fit, new bestZ_sizecorrected for every compound, and the headline ranking from them with the same code (consensus_core.py).
The two rankings are compared. Nothing is written except OUT.txt.
"""
import os, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import consensus_core as cc

RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
T = pd.read_csv(sys.argv[1]).set_index('ligand_id')
out = []


def say(s=''):
    out.append(s); print(s)


f5 = lambda x: np.array([float('%.5f' % v) for v in np.ravel(x)]).reshape(np.shape(x))
V = T[['vina_' + r for r in RECS]].astype(float)
Zu = (V - V.mean()) / V.std(ddof=0)
bz5 = f5(Zu.values).min(axis=1)
n, lp = T.n_heavy.values.astype(float), T.logP.values
X = np.c_[np.ones_like(n), n, lp, n ** 2, lp ** 2, n * lp]
beta = np.linalg.lstsq(X, bz5, rcond=None)[0]
full = np.round(bz5 - X @ beta, 4)
T_full = T.copy()
T_full['bestZ_sizecorrected'] = full

R0, clean, base = cc.official(T)             # frozen reference (the V2 table)
R1, _, _ = cc.official(T_full)               # everything recomputed with the 24 new scores
t1 = clean.values
d = np.abs(full - T.bestZ_sizecorrected.values)

say('Frozen reference (V2 table) against a full recomputation with the 24 new Vina scores')
say(f'  recomputed fit: R2 = {1 - ((bz5 - X @ beta) ** 2).sum() / ((bz5 - bz5.mean()) ** 2).sum():.4f}')
say(f'  bestZ_sizecorrected: {int((d > 0).sum()):,} of 6,996 compounds change in the 4th decimal ({int(((d > 0) & t1).sum()):,} of them in tier 1), largest change {d.max():.4f}')
r0, r1 = R0.rank_consensus_clean[t1].astype(int), R1.rank_consensus_clean[t1].astype(int)
ch = r0 != r1
say(f'  headline rank (tier 1): {int(ch.sum()):,} of {int(t1.sum()):,} compounds would change position; the best-ranked compound that changes sits at rank {int(r0[ch].min())} of the frozen ranking; largest shift {int((r0 - r1).abs().max())} places')
for N in (50, 100, 200, 373, 500, 1000):
    a0, a1 = set(r0.index[r0 <= N]), set(r1.index[r1 <= N])
    say(f'  top {N:4d}: {len(a0 & a1)} of {N} members shared (set identical: {a0 == a1})')
same_p = {c: bool((R0.loc[t1, c] == R1.loc[t1, c]).all()) for c in ('p_dock', 'p_cont', 'p_geo', 'p_cons')}
say(f'  p_cont and p_geo identical in tier 1: {same_p["p_cont"] and same_p["p_geo"]}; p_dock identical: {same_p["p_dock"]}; p_cons identical: {same_p["p_cons"]}')
say('')
say('Why the frozen reference: the selection plan, the robustness tables and every tier-1 rank were fixed on the 11-Oct scale. Re-scaling would move ranks of compounds whose own data did not change')
say('(and would make the 28-ranking stability analysis describe a table that no longer exists). With the constants fixed, only the 24 re-docked compounds move.')
open(sys.argv[2], 'w').write('\n'.join(out) + '\n')
