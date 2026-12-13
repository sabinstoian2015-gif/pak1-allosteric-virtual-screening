#!/usr/bin/env python3
"""Compare a ranking produced by 08_final_ranking.py with the one shipped in results/final_ranking.csv.

usage: python tests/check_reference.py NEW_RANKING.csv [results/final_ranking.csv]
Exit status 0 if ranks, scores and limiting families are identical (scores within 1e-12).
"""
import sys

import numpy as np
import pandas as pd

new = pd.read_csv(sys.argv[1]).set_index('ligand_id')
ref = pd.read_csv(sys.argv[2] if len(sys.argv) > 2 else 'results/final_ranking.csv').set_index('ligand_id')
if set(new.index) != set(ref.index):
    sys.exit(f'compound lists differ: {len(set(new.index) ^ set(ref.index))} ids in only one file')
new = new.loc[ref.index]

failed = 0
for col in ['rank_stage1', 'rank_final']:
    bad = int((new[col].fillna(-1) != ref[col].fillna(-1)).sum())
    failed += bad > 0
    print(f'{col:16s} {bad} differences')
for col in ['p_dock', 'p_cont', 'p_geo', 'p_stage1', 'p_gbsa', 'p_final']:
    bad = int((~np.isclose(new[col], ref[col], rtol=0, atol=1e-12, equal_nan=True)).sum())
    failed += bad > 0
    print(f'{col:16s} {bad} differences')
bad = int((new.limiting_family.fillna('') != ref.limiting_family.fillna('')).sum())
failed += bad > 0
print(f'{"limiting_family":16s} {bad} differences')
print('OK' if not failed else 'DIFFERENT')
sys.exit(1 if failed else 0)
