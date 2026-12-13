#!/usr/bin/env python
"""Seeded random subsets of the passed main complexes for the sensitivity / reproducibility runs.
usage: 09_select_sensitivity.py <results_main/all_complexes_main.csv> <out_dir>
 sens_list.txt : 50 complexes per receptor (cohort A, 200 total) -> igb=5, restraint weight 1 and 10, PB
 repeat_list.txt: 100 complexes (25 per receptor) -> full re-run, determinism check"""
import csv, random, sys, os
rows = [r for r in csv.DictReader(open(sys.argv[1])) if r['ok'] == 'True']
rnd = random.Random(20261015)
out = sys.argv[2]; os.makedirs(out, exist_ok=True)
sel, rep = [], []
for rc in ['4zloA', '4zjiA', '4zjiD', '4zjjA']:
    pool = sorted((r['ligand_id'] for r in rows if r['receptor'] == rc and not r['ligand_id'].startswith('NVS_')))
    s = rnd.sample(pool, 50); sel += [(l, rc) for l in s]; rep += [(l, rc) for l in rnd.sample(s, 25)]
open(f'{out}/sens_list.txt', 'w').write(''.join(f'{l} {r}\n' for l, r in sel))
open(f'{out}/repeat_list.txt', 'w').write(''.join(f'{l} {r}\n' for l, r in rep))
print(len(sel), len(rep))
