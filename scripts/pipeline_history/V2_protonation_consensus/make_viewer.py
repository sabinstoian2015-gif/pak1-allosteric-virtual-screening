#!/usr/bin/env python3
"""Build the self-contained show/hide viewer (filter_viewer.html) from ranking_consensus.csv.
usage: python3 -I make_viewer.py ranking_consensus.csv per_compound_stability.csv OUT.html
Yes/No columns are stored as 1/0, empty values as null, numbers as numbers; no external files or network are needed to open the page.
Column types are detected from the data (all non-empty values parse as int -> number, as float -> number, Yes/No -> flag, else text).
"""
import csv, json, os, sys

src, stab, dst = sys.argv[1:4]
here = os.path.dirname(os.path.abspath(__file__))
rows = list(csv.DictReader(open(src, newline='')))
cols = list(rows[0])
n_rank = int(next(csv.DictReader(open(stab, newline='')))['n_rankings'])


def kind(c):
    vals = [r[c] for r in rows if r[c] != '']
    if vals and all(v in ('Yes', 'No') for v in vals):
        return 'yn'
    try:
        [int(v) for v in vals]
        return 'int' if vals else 'str'
    except ValueError:
        pass
    try:
        [float(v) for v in vals]
        return 'flt' if vals else 'str'
    except ValueError:
        return 'str'


kinds = {c: kind(c) for c in cols}
# columns that are small integers or floats by meaning even if every printed value happens to look like an integer
for c in ('plip_contacts_mean8', 'plip_cons5_mean', 'geo_mean_cons5'):
    if kinds[c] == 'int':
        kinds[c] = 'flt'
dec = {'top_pct_clean': 2, 'bestZ_sizecorrected': 4, 'bestZ': 4, 'meanZ': 4, 'best_raw_vina': 3, 'pose_vina_score': 3, 'geo_min_centroid_dist': 2, 'pose_min_pair_rmsd': 2, 'anchor_vina_gap': 3,
       'pose_centroid_dist_A': 2, 'pose_crystal_ligand_coverage': 2, 'mw': 2, 'logP': 2, 'plip_contacts_mean8': 2, 'plip_cons5_mean': 2, 'geo_mean_cons5': 2}
for r_ in ('4zloA', '4zjiA', '4zjiD', '4zjjA'):
    dec['vina_' + r_] = 3
    dec['z_' + r_] = 5


def conv(c, v):
    if v == '':
        return None
    k = kinds[c]
    if k == 'yn':
        return 1 if v == 'Yes' else 0
    if k == 'int':
        return int(v)
    if k == 'flt':
        return float(v)
    return v


data = {'cols': cols, 'yn': [c for c in cols if kinds[c] == 'yn'], 'dec': {c: d for c, d in dec.items() if c in cols and kinds[c] == 'flt'},
        'meta': {'n_rankings': n_rank}, 'rows': [[conv(c, r[c]) for c in cols] for r in rows]}
js = json.dumps(data, separators=(',', ':'), ensure_ascii=True).replace('</', '<\\/')
tpl = open(os.path.join(here, 'viewer_template.html'), encoding='utf-8').read()
assert tpl.count('/*DATA*/null') == 1
open(dst, 'w', encoding='utf-8', newline='\n').write(tpl.replace('/*DATA*/null', js))
print(f'{len(rows)} rows, {len(cols)} columns, {len(data["yn"])} yes/no columns, {n_rank} rankings -> {dst} ({os.path.getsize(dst) / 1e6:.1f} MB)')
