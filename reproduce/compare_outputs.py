#!/usr/bin/env python3
"""Compare the tables written by run_reproduction.sh with the shipped ones.

usage: python compare_outputs.py OUTPUT_DIR

Checks (exit status 1 if any fails)
  1. stage1.csv (06_consensus.py) against expected/stage1_frozen_V2_reduced.csv, the stage-1 ranking that was frozen
     before MM-GBSA was added: tier, rank_consensus_clean, weakest_axis (text equality), p_dock, p_cont, p_geo, p_cons,
     bestZ_sizecorrected, plip_contacts_mean8, geo_* , pose_agree_2A, logP, mw (|difference| <= 1e-9).
     bestZ is stored with 4 decimals in the frozen table and is compared after rounding to 4 decimals.
  2. mmgbsa_correction_fit.csv (08_final_ranking.py --model-fit-out) against
     ../pak1-consensus-scoring/results/mmgbsa_correction_fit.csv (|difference| <= 1e-9 in every numeric cell).
The comparison of final.csv with results/final_ranking.csv is done by ../pak1-consensus-scoring/tests/check_reference.py.
"""
import os
import sys

import numpy as np
import pandas as pd

here = os.path.dirname(os.path.abspath(__file__))
out = sys.argv[1]
failed = 0

new = pd.read_csv(f'{out}/stage1.csv').set_index('ligand_id')
ref = pd.read_csv(f'{here}/expected/stage1_frozen_V2_reduced.csv').set_index('ligand_id')
if set(new.index) != set(ref.index):
    sys.exit(f'stage 1: compound lists differ ({len(set(new.index) ^ set(ref.index))} ids in only one file)')
new = new.loc[ref.index]
print(f'stage 1: {len(ref)} compounds, {int(new.tier.str.startswith("1").sum())} in tier 1')
for c in ['tier', 'weakest_axis']:
    bad = int((new[c].fillna('') != ref[c].fillna('')).sum())
    failed += bad > 0
    print(f'  {c:22s} {bad} differences')
bad = int((new.rank_consensus_clean.fillna(-1) != ref.rank_consensus_clean.fillna(-1)).sum())
failed += bad > 0
print(f'  {"rank_consensus_clean":22s} {bad} differences')
for c in ['p_dock', 'p_cont', 'p_geo', 'p_cons', 'bestZ_sizecorrected', 'plip_contacts_mean8', 'geo_mean_cons5',
          'geo_in_pocket_nrec', 'geo_anchor_nrec', 'pose_agree_2A', 'logP', 'mw']:
    bad = int((~np.isclose(new[c].astype(float), ref[c].astype(float), rtol=0, atol=1e-9, equal_nan=True)).sum())
    failed += bad > 0
    print(f'  {c:22s} {bad} differences')
bad = int((~np.isclose(new.bestZ.astype(float).round(4), ref.bestZ.astype(float), rtol=0, atol=1e-9, equal_nan=True)).sum())
failed += bad > 0
print(f'  {"bestZ (4 decimals)":22s} {bad} differences')

fit_new = pd.read_csv(f'{out}/mmgbsa_correction_fit.csv')
fit_ref = pd.read_csv(f'{here}/../pak1-consensus-scoring/results/mmgbsa_correction_fit.csv')
assert list(fit_new.columns) == list(fit_ref.columns), 'fit table: columns differ'
assert (fit_new.receptor == fit_ref.receptor).all(), 'fit table: receptors differ'
num = [c for c in fit_ref.columns if c != 'receptor']
d = np.abs(fit_new[num].to_numpy(float) - fit_ref[num].to_numpy(float)).max()
failed += d > 1e-9
print(f'mmgbsa_correction_fit.csv: largest difference in any cell {d:.3g}')

print('OK' if not failed else 'DIFFERENT')
sys.exit(1 if failed else 0)
