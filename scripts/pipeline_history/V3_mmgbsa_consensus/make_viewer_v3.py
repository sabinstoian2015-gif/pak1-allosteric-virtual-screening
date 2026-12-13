#!/usr/bin/env python3
"""Build the self-contained show/hide viewer (filter_viewer.html) of the V3 folder from ranking_consensus.csv.

usage: python3 -I -B make_viewer_v3.py --folder "<V3 folder>" [--out filter_viewer.html]

Reads <folder>/ranking_consensus.csv, <folder>/stats.json (number of rankings K and M, the constant C) and <folder>/column_dictionary.csv (the number of V2 rankings),
and the template viewer_template_v3.html next to this script. The page holds all data in one JSON block: no external file and no network are needed to open it.
Yes/No columns are stored as 1/0, empty values as null, numbers as numbers. Column types are detected from the data (Yes/No -> flag; all values whole numbers -> int; all values
decimal numbers -> float; else text). So that "Download shown rows (CSV)" writes the numbers exactly as the CSV has them, each float column is either written with a fixed number
of decimals or the way Python's repr writes it (trailing zeros dropped, a whole number keeps one decimal); the build stops if a column fits neither. After building, every cell
is formatted again the way the page does it and compared with the text of the CSV.
"""
import argparse
import csv
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
INT_RE = re.compile(r'^-?\d+$')
FLT_RE = re.compile(r'^-?\d+\.\d+$')
FORCE_TEXT = ('ligand_id',)


def cell_text(col, v, yn, dec, rep):
    """The text the page writes for a stored value (the same rules as cellText in viewer_template_v3.html)."""
    if v is None:
        return ''
    if col in yn:
        return 'Yes' if v == 1 else 'No'
    if col in dec:
        return f'{v:.{dec[col]}f}'
    if col in rep:
        return f'{v:.1f}' if float(v).is_integer() else repr(v)
    return str(v)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--folder', required=True)
    ap.add_argument('--out')
    a = ap.parse_args()
    folder = a.folder
    dst = a.out or os.path.join(folder, 'filter_viewer.html')
    rows = list(csv.DictReader(open(os.path.join(folder, 'ranking_consensus.csv'), newline='', encoding='utf-8')))
    cols = list(rows[0])
    stats = json.load(open(os.path.join(folder, 'stats.json'), encoding='utf-8'))
    dic = {r['column']: r for r in csv.DictReader(open(os.path.join(folder, 'column_dictionary.csv'), newline='', encoding='utf-8'))}
    m = re.search(r'the (\d+) rankings of V2', dic['n_variants_top200']['meaning'])
    assert m, 'the number of V2 rankings is not in column_dictionary.csv'
    meta = {'k3': int(stats['variants']['K']), 'm3': int(stats['variants']['M']), 'k2': int(m.group(1)), 'C': float(stats['C'])}

    kinds, dec, rep = {}, {}, []
    for c in cols:
        vals = [r[c] for r in rows if r[c] != '']
        if not vals or c in FORCE_TEXT:
            kinds[c] = 'str'
        elif all(v in ('Yes', 'No') for v in vals):
            kinds[c] = 'yn'
        elif all(INT_RE.match(v) and str(int(v)) == v for v in vals):
            kinds[c] = 'int'
        elif all(FLT_RE.match(v) for v in vals):
            kinds[c] = 'flt'
            decs = {len(v.split('.')[1]) for v in vals}
            if len(decs) == 1:
                dec[c] = decs.pop()
                assert all(f'{float(v):.{dec[c]}f}' == v for v in vals), f'{c}: fixed decimals do not reproduce the text'
            else:
                assert all(repr(float(v)) == v and 1e-4 <= abs(float(v)) < 1e15 or float(v) == 0.0 for v in vals), f'{c}: neither fixed decimals nor repr reproduce the text'
                rep.append(c)
        else:
            kinds[c] = 'str'
    for c in ('plip_contacts_mean8', 'plip_cons5_mean', 'geo_mean_cons5'):
        assert kinds[c] == 'flt', c
    yn = [c for c in cols if kinds[c] == 'yn']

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

    data = {'cols': cols, 'yn': yn, 'dec': dec, 'repr': rep, 'meta': meta, 'rows': [[conv(c, r[c]) for c in cols] for r in rows]}
    js = json.dumps(data, separators=(',', ':'), ensure_ascii=True, allow_nan=False).replace('</', '<\\/')
    ynset = set(yn)
    bad = 0
    for r, row in zip(rows, data['rows']):
        for c, v in zip(cols, row):
            if cell_text(c, v, ynset, dec, set(rep)) != r[c]:
                bad += 1
    assert bad == 0, f'{bad} cells would be written differently from the CSV'
    tpl = open(os.path.join(HERE, 'viewer_template_v3.html'), encoding='utf-8').read()
    assert tpl.count('/*DATA*/null') == 1
    with open(dst, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(tpl.replace('/*DATA*/null', js))
    print(f'{len(rows)} rows, {len(cols)} columns, {len(yn)} yes/no columns, {len(dec)} fixed-decimal and {len(rep)} repr-formatted float columns, '
          f'K={meta["k3"]} M={meta["m3"]} K2={meta["k2"]} -> {dst} ({os.path.getsize(dst) / 1e6:.2f} MB)')


if __name__ == '__main__':
    sys.exit(main())
