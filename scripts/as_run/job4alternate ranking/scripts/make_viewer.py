#!/usr/bin/env python3
"""Build the self-contained show/hide viewer (filter_viewer.html) from ranking_best_score.csv.
usage: python3 -I make_viewer.py ranking_best_score.csv OUT.html
Yes/No columns are stored as 1/0, numbers as numbers; no external files or network are needed to open the page.
"""
import csv, json, os, sys

src, dst = sys.argv[1:3]
here = os.path.dirname(os.path.abspath(__file__))
rows = list(csv.DictReader(open(src, newline='')))
cols = list(rows[0])
INT = {'rank', 'adpglo_risk_score', 'plip_n_key_residues_best_pose', 'n_heavy_atoms', 'net_charge_docked_state'}
FLT = {'best_score', 'plip_score_4receptor_mean', 'mw'}
yn = [c for c in cols if all(r[c] in ('Yes', 'No') for r in rows)]


def conv(c, v):
    if c in yn:
        return 1 if v == 'Yes' else 0
    if c in INT:
        return int(v)
    if c in FLT:
        return float(v)
    return v


data = {'cols': cols, 'yn': yn, 'rows': [[conv(c, r[c]) for c in cols] for r in rows]}
js = json.dumps(data, separators=(',', ':'), ensure_ascii=True).replace('</', '<\\/')
tpl = open(os.path.join(here, 'viewer_template.html'), encoding='utf-8').read()
assert tpl.count('/*DATA*/null') == 1
open(dst, 'w', encoding='utf-8', newline='\n').write(tpl.replace('/*DATA*/null', js))
print(f'{len(rows)} rows, {len(cols)} columns, {len(yn)} yes/no columns -> {dst} ({os.path.getsize(dst) / 1e6:.1f} MB)')
