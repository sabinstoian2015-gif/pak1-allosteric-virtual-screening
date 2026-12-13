#!/usr/bin/env python3
"""Headless-browser test of filter_viewer.html against ranking_consensus.csv (needs Playwright + Chromium; nothing here is needed to use the viewer).

usage: python3 -I -B test_viewer_v3.py FOLDER [SCREENSHOT.png]   (SCREENSHOT.png = the viewer as it opens, before any filter is touched)

What is compared with what (the selections are made in pandas on the CSV, with code that shares nothing with the page):
  * the figures in the page header and the numbers beside every check box with the counts in the CSV;
  * the number of rows shown after each filter, selector, cut-off, button, search and combination of them (the Yes/No selectors of the stability flags also with tiers 2 and 3 shown);
  * the order of the rows after sorting (ascending, descending, empty values last, ties by V3 rank) and after the reset;
  * the text of EVERY cell of the table (all 6,996 rows, all 61 columns, all column groups switched on) with the text expected from the CSV values, and the hover texts;
  * the CSV download: all rows = ranking_consensus.csv byte for byte; a filtered download = the same rows of the CSV, every cell as text; all 132 columns even with column groups hidden;
  * that the page asks for nothing from a network and raises no error.
"""
import datetime
import io
import json
import re
import sys
from decimal import Decimal, ROUND_HALF_UP

import numpy as np
import pandas as pd
from playwright.sync_api import sync_playwright

folder = sys.argv[1]
shot = sys.argv[2] if len(sys.argv) > 2 else None
CSVTXT = open(f'{folder}/ranking_consensus.csv', newline='', encoding='utf-8').read()
D = pd.read_csv(f'{folder}/ranking_consensus.csv', dtype=str, keep_default_na=False)
STATS = json.load(open(f'{folder}/stats.json', encoding='utf-8'))
DIC = pd.read_csv(f'{folder}/column_dictionary.csv', dtype=str, keep_default_na=False).set_index('column')
K3, M3 = STATS['variants']['K'], STATS['variants']['M']
K2 = int(re.search(r'the (\d+) rankings of V2', DIC.loc['n_variants_top200', 'meaning']).group(1))
N = len(D)
num = lambda c: pd.to_numeric(D[c].replace('', np.nan))
yes = lambda c: D[c] == 'Yes'
tier = D.tier.str[0].astype(int)
T1 = tier == 1
ST = D.gbsa_status
S_SC, S_V2, S_NO = 'scored', 'scored (V2 re-docked state; outside tier 1)', 'not scored'
RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
res, errors, requests = [], [], []
fmt = lambda n: f'{n:,}'


def count(pg):
    return int(re.search(r'Showing ([\d,]+) of', pg.inner_text('#count')).group(1).replace(',', ''))


def chk(name, got, exp):
    ok = got == exp
    res.append(ok)
    short = lambda x: (str(x)[:110] + ' ...') if len(str(x)) > 114 else str(x)
    print('PASS', name, short(got)) if ok else print('FAIL', name, '| got:', str(got)[:600], '| expected:', str(exp)[:600])


def ids_on_page(pg):
    return pg.evaluate("[...document.querySelectorAll('#t tbody tr')].map(tr => tr.children[1].innerText)")


def first_id(pg):
    ids = ids_on_page(pg)
    return ids[0] if ids else None                                                            # an empty page is a failed check, not a crash of the test


def order_ids(mask, col, desc, numeric=True, n=100):
    """the first n ligand ids of D[mask] sorted the way the page sorts: empty values last, ties by V3 rank (file position)"""
    sub = D[mask]
    if numeric:
        v = pd.to_numeric(sub[col].replace('', np.nan))
    else:
        v = sub[col]
    null = v.isna() if numeric else (sub[col] == '')
    key = pd.DataFrame({'null': null.astype(int).values, 'val': (-v if desc else v).fillna(0).values if numeric else None, 'rank': pd.to_numeric(sub.rank_V3).values}, index=sub.index)
    if not numeric:
        order = sorted(sub.index, key=lambda i: (key.loc[i, 'null'], _strkey(sub.loc[i, col], desc), key.loc[i, 'rank']))
        return [D.ligand_id[i] for i in order[:n]]
    key = key.sort_values(['null', 'val', 'rank'], kind='mergesort')
    return [D.ligand_id[i] for i in key.index[:n]]


class _Rev(str):
    def __lt__(self, o):
        return str.__gt__(self, o)

    def __gt__(self, o):
        return str.__lt__(self, o)


def _strkey(s, desc):
    return _Rev(s) if desc else s


def sort_series(col):
    """the values the page sorts a column by: Yes/No as 1/0, numbers as numbers (numeric=True), else the text; empty = NaN / ''"""
    txt = D[col]
    ne = txt[txt != '']
    if len(ne) and ne.isin(['Yes', 'No']).all():
        return txt.map({'Yes': 1.0, 'No': 0.0, '': np.nan}), True
    if len(ne) and ne.str.match(r'^-?\d+(\.\d+)?$').all():
        return pd.to_numeric(txt.replace('', np.nan)), True
    return txt, False


def order_ids_s(mask, v, numeric, desc, n=100):
    """first n ligand ids of D[mask] ordered by the series v the way the page sorts: empty values last, ties by V3 rank"""
    idx = list(D.index[mask])
    rk = pd.to_numeric(D.rank_V3)
    if numeric:
        df = pd.DataFrame({'null': v[idx].isna().astype(int), 'val': (-v[idx] if desc else v[idx]).fillna(0), 'rank': rk[idx]}).sort_values(['null', 'val', 'rank'], kind='mergesort')
        return [D.ligand_id[i] for i in df.index[:n]]
    order = sorted(idx, key=lambda i: (v[i] == '', _strkey(v[i], desc), rk[i]))
    return [D.ligand_id[i] for i in order[:n]]


def js_fixed(s, n):
    """what JavaScript's toFixed(n) writes for the double nearest to the decimal text s (the larger of two equally near numbers)"""
    if s == '':
        return ''
    x = float(s)
    q = Decimal(abs(x)).quantize(Decimal(1).scaleb(-n), rounding=ROUND_HALF_UP)
    return ('-' if x < 0 else '') + format(q, 'f')


SHORT = [('pains', 'PAINS'), ('brenk', 'Brenk'), ('nih', 'NIH'), ('michael_acceptor', 'Michael'), ('reactive', 'reactive'), ('thiol_reactive', 'thiol'), ('coumarin_chromone', 'coumarin'),
         ('luciferase_chemotype', 'luciferase'), ('redox_cycler', 'redox'), ('chelator', 'chelator'), ('dye_like', 'dye'), ('aggregator_risk', 'aggregator'), ('large_fused_aromatic', 'fused')]
POSE_CHIPS = ['pose_in_pocket', 'pose_glu_anchor', 'glu315_plip', 'glu315_hbond_or_saltbridge_plip', 'lys299_plip', 'thr406_plip', 'glu315_within_4A', 'lys299_within_4A', 'thr406_within_4A']
GROUP_KEYS = {
    'core': ['rank_V3', 'ligand_id', 'tier', 'rank_band_V3', 'p_cons_V3', 'weakest_axis_V3', 'p_dock', 'p_cont', 'p_geo', 'p_gbsa', 'n_gbsa_variants_top200', 'plan_cohort_DRAFT'],
    'v2': ['rank_consensus_clean', 'rank_change_V3_vs_V2', 'p_cons'],
    'v2stab': ['n_variants_top200', 'n_variants_top500', 'rank_variants_median', 'rank_consensus_balanced_clean', 'rank_best_raw_score'],
    'gbsa': ['gbsa_status', 'p_gbsa_within_class', 'gbsa_score', 'gbsa_n_receptors_used', 'gbsa_dG_mean4'],
    'gbsarec': ['gbsa_dG_' + r for r in RECS] + ['gbsa_z_' + r for r in RECS],
    'dock': ['bestZ_sizecorrected', 'best_raw_vina', 'best_raw_vina_receptor'],
    'pose': ['pose_receptor', 'pose_vina_score'] + POSE_CHIPS + ['plip_n_key_residues_pose'],
    'cont': ['plip_contacts_mean8', 'geo_mean_cons5', 'geo_in_pocket_nrec', 'pose_agree_2A', 'geo_anchor_nrec'],
    'flags': ['protonation_issue', 'alerts', 'adpglo_verdict'],
    'comp': ['mw', 'n_heavy_atoms', 'logP', 'net_charge_docked_state', 'smiles_docked_state'],
}
ORDER = ['core', 'v2', 'v2stab', 'gbsa', 'gbsarec', 'dock', 'pose', 'cont', 'flags', 'comp']     # order of the columns in the table
DEFAULT_ON = ['core', 'v2', 'gbsa', 'dock', 'pose', 'cont', 'flags', 'comp']
ALL_KEYS = [k for g in ORDER for k in GROUP_KEYS[g]]
DEFAULT_KEYS = [k for g in ORDER if g in DEFAULT_ON for k in GROUP_KEYS[g]]


def exp_cell(k, r):
    """text of the cell of column k for the CSV row r (a dict of CSV texts), without white space"""
    if k in ('rank_V3', 'ligand_id', 'rank_band_V3', 'weakest_axis_V3', 'plan_cohort_DRAFT', 'rank_consensus_clean', 'rank_consensus_balanced_clean', 'rank_best_raw_score', 'gbsa_n_receptors_used',
             'best_raw_vina_receptor', 'pose_receptor', 'geo_in_pocket_nrec', 'pose_agree_2A', 'geo_anchor_nrec', 'adpglo_verdict', 'n_heavy_atoms', 'net_charge_docked_state', 'smiles_docked_state'):
        t = r[k]
    elif k == 'tier':
        t = r['tier'][0]
    elif k in ('p_cons_V3', 'p_dock', 'p_cont', 'p_geo', 'p_gbsa', 'p_cons', 'p_gbsa_within_class', 'gbsa_score', 'bestZ_sizecorrected', 'best_raw_vina', 'pose_vina_score'):
        t = js_fixed(r[k], 3)
    elif k == 'n_gbsa_variants_top200':
        t = '' if r[k] == '' else f'{r[k]}/{K3}' + (' robust' if r['robust_top200_V3'] == 'Yes' else '')
    elif k == 'n_variants_top200':
        t = '' if r[k] == '' else f'{r[k]}/{K2}' + (' robust' if r['robust_top200'] == 'Yes' else '')
    elif k == 'n_variants_top500':
        t = '' if r[k] == '' else f'{r[k]}/{K2}' + (' robust' if r['robust_top500'] == 'Yes' else '')
    elif k == 'rank_variants_median':
        t = '' if r['rank_variants_min'] == '' else f"{r['rank_variants_min']} / {r['rank_variants_median']} / {r['rank_variants_max']}"
    elif k == 'rank_change_V3_vs_V2':
        v = r[k]
        t = '' if v == '' else (f'▲ {v}' if int(v) > 0 else (f'▼ {-int(v)}' if int(v) < 0 else '0'))
    elif k == 'gbsa_status':
        t = {S_SC: 'scored', S_NO: 'not scored', S_V2: 'scored, V2 state'}[r[k]]
    elif k == 'gbsa_dG_mean4' or k.startswith('gbsa_dG_'):
        t = js_fixed(r[k], 1)
    elif k.startswith('gbsa_z_'):
        t = js_fixed(r[k], 2)
    elif k in POSE_CHIPS:
        t = r[k]
    elif k == 'plip_n_key_residues_pose':
        t = r[k] + (' · ' + r['plip_key_residues_pose'] if r['plip_key_residues_pose'] else '')
    elif k == 'plip_contacts_mean8':
        t = js_fixed(r[k], 2) + (' ≥3.5' if r['plip_score_ge_3_5'] == 'Yes' else '')
    elif k == 'geo_mean_cons5':
        t = js_fixed(r[k], 2)
    elif k == 'protonation_issue':
        t = ('V2 ' if r['protonation_v2_update'] != '' else '')
        t += (('likely wrong' if r['protonation_likely_wrong'] == 'Yes' else 'flag') + ' ' + r['protonation_detail'].replace('_', ' ')) if r['protonation_issue'] == 'Yes' else 'No'
    elif k == 'alerts':
        t = ''.join(s for c, s in SHORT if r[c] == 'Yes') or 'none'
    elif k == 'mw':
        t = js_fixed(r[k], 1)
    elif k == 'logP':
        t = js_fixed(r[k], 2)
    else:
        raise KeyError(k)
    return re.sub(r'\s+', '', t)


def table_texts(pg):
    return pg.evaluate("[...document.querySelectorAll('#t tbody tr')].map(tr => [...tr.children].map(td => td.innerText))")


def header_keys(pg):
    return pg.evaluate("[...document.querySelectorAll('#t thead th')].map(th => th.dataset.k)")


with sync_playwright() as p:
    b = p.chromium.launch()
    print(f'# scripts/test_viewer_v3.py was run on {datetime.date.today().isoformat()} in headless Chromium {b.version} (Playwright for Python) on filter_viewer.html and ranking_consensus.csv of this folder.')
    print('# Each line: PASS/FAIL, what was compared, the value found in the page (shortened). A FAIL line also gives the value expected from the CSV. The selections are made in pandas with code that shares nothing with the page.')
    ctx = b.new_context(viewport={'width': 1700, 'height': 1000}, accept_downloads=True)
    ctx.grant_permissions(['clipboard-read', 'clipboard-write'])
    pg = ctx.new_page()
    pg.on('pageerror', lambda e: errors.append(str(e)))
    pg.on('console', lambda m: errors.append(m.text) if m.type in ('error', 'warning') else None)
    pg.on('request', lambda r: requests.append(r.url))
    pg.goto(f'file://{folder}/filter_viewer.html')

    # ---- the page as it opens
    chk('initial view = tier 1 only', count(pg), int(T1.sum()))
    chk('first row is the V3 rank-1 compound', first_id(pg), D.ligand_id[0])
    chk('100 rows rendered', pg.locator('#t tbody tr').count(), 100)
    chk('columns shown by default (core + 7 column groups)', header_keys(pg), DEFAULT_KEYS)
    chk('page title', pg.title(), 'PAK1 consensus ranking, V3 MM-GBSA')
    if shot:
        pg.screenshot(path=shot, full_page=False)
    n_v2 = int((D.protonation_v2_update != '').sum())
    hdr = {i: pg.text_content('#' + i) for i in ('hN', 'hT1', 'hC', 'hC2', 'hS', 'hS2', 'hS3', 'hS4', 'hU', 'hV2', 'hV2b', 'K3', 'K3b', 'M3', 'K2')}
    nsc = int((ST == S_SC).sum())
    chk('header figures: compounds, tier 1, scored, unscored tier 1, rank after the scored, V2 re-docked',
        (hdr['hN'], hdr['hT1'], hdr['hS'], hdr['hS2'], hdr['hS3'], hdr['hS4'], hdr['hU'], hdr['hV2'], hdr['hV2b']),
        (fmt(N), fmt(int(T1.sum())), fmt(nsc), fmt(nsc), fmt(nsc), fmt(nsc + 1), fmt(int((T1 & (ST == S_NO)).sum())), fmt(n_v2), fmt(n_v2)))
    chk('header figures: C (3 decimals, twice), rankings K, K-1, M, V2 rankings', (hdr['hC'], hdr['hC2'], hdr['K3'], hdr['K3b'], hdr['M3'], hdr['K2']),
        (f"{STATS['C']:.3f}", f"{STATS['C']:.3f}", str(K3), str(K3 - 1), f'{M3} of {K3}', str(K2)))
    chk('header figures agree with the CSV: scored = the 1,000, unscored tier 1 = 4,011, V2 re-docked = 24', (nsc, int((T1 & (ST == S_NO)).sum()), n_v2), (1000, 4011, 24))

    # ---- the numbers beside the check boxes
    def label_counts(sel_attr, container):
        return pg.evaluate("(a) => Object.fromEntries([...document.querySelectorAll('#' + a[0] + ' label')].map(l => [l.querySelector('input').dataset[a[1]], l.querySelector('.n').innerText]))", [container, sel_attr])
    chk('check-box counts: tier', label_counts('tier', 'tiers'), {str(t): fmt(int((tier == t).sum())) for t in (1, 2, 3)})
    chk('check-box counts: MM-GBSA status', label_counts('stat', 'stats'), {s: fmt(int((ST == s).sum())) for s in (S_SC, S_V2, S_NO)})
    bands = ['A 1-50', 'B 51-200', 'C 201-500', 'D 501-1000', 'E 1001-2500', 'F 2501+']
    exp_b = {x: fmt(int((D.rank_band_V3 == x).sum())) for x in bands}
    exp_b['—'] = fmt(int((D.rank_band_V3 == '').sum()))
    chk('check-box counts: bands (V3)', label_counts('band', 'bands'), exp_b)
    wk = D.weakest_axis_V3.value_counts()
    chk('check-box counts: weakest family (V3)', label_counts('weak', 'weaks'), {k: fmt(int(v)) for k, v in wk.items()})
    pl = {x: fmt(int((D.plan_cohort_DRAFT == x).sum())) for x in ['A1', 'A2', 'B', 'C', 'D', 'E', 'F', 'R']}
    pl['—'] = fmt(int((D.plan_cohort_DRAFT == '').sum()))
    chk('check-box counts: plan cohorts', label_counts('plan', 'plans'), pl)
    chk('check-box counts: verdicts', label_counts('verd', 'verdicts'), {v: fmt(int((D.adpglo_verdict == v).sum())) for v in ('CLEAN', 'CAUTION', 'HIGH_RISK')})
    chk('check-box counts: pose receptor', label_counts('rec', 'recs'), {r: fmt(int((D.pose_receptor == r).sum())) for r in RECS})
    chk('check-box counts: flags (every flag)', {k: v for k, v in label_counts('flag', 'flags').items()},
        {c: fmt(int(yes(c).sum())) for c in ['protonation_issue', 'protonation_likely_wrong', 'pains', 'brenk', 'nih', 'michael_acceptor', 'reactive', 'thiol_reactive', 'coumarin_chromone',
                                              'luciferase_chemotype', 'redox_cycler', 'chelator', 'dye_like', 'aggregator_risk', 'large_fused_aromatic', 'mw_gt_500']})
    chk('MM-GBSA status strings: the three values cover all rows', int(ST.isin([S_SC, S_V2, S_NO]).sum()), N)

    # ---- tiers
    pg.check('input[data-tier="2"]'); pg.check('input[data-tier="3"]'); chk('all tiers', count(pg), N)
    pg.uncheck('input[data-tier="2"]'); pg.uncheck('input[data-tier="3"]'); chk('tier 1 again', count(pg), int(T1.sum()))
    pg.check('input[data-tier="2"]'); chk('tiers 1+2', count(pg), int((tier <= 2).sum())); pg.uncheck('input[data-tier="2"]')

    # ---- MM-GBSA status
    SEL = lambda s: f'input[data-stat="{s}"]'
    pg.uncheck(SEL(S_NO)); chk('status: hide not scored (tier 1)', count(pg), int((T1 & (ST != S_NO)).sum()))
    chk('status: first row after hiding unscored', first_id(pg), D.ligand_id[0])
    pg.uncheck(SEL(S_SC)); chk('status: hide scored and not scored (tier 1: the 24 are outside tier 1)', count(pg), int((T1 & (ST == S_V2)).sum())); pg.check(SEL(S_SC))
    pg.check('input[data-tier="2"]'); pg.check('input[data-tier="3"]')
    pg.uncheck(SEL(S_SC)); chk('status: V2 re-docked state only (all tiers)', count(pg), int((ST == S_V2).sum()))
    pg.check(SEL(S_SC)); pg.check(SEL(S_NO)); chk('status: all three (all tiers)', count(pg), N)
    pg.uncheck(SEL(S_NO)); chk('status: scored + V2 state (all tiers)', count(pg), int((ST != S_NO).sum())); pg.check(SEL(S_NO))
    pg.uncheck('input[data-tier="2"]'); pg.uncheck('input[data-tier="3"]'); chk('back to tier 1', count(pg), int(T1.sum()))

    # ---- V2 re-docked (24 compounds)
    V2 = D.protonation_v2_update != ''
    chk('V2 compounds in the CSV', int(V2.sum()), 24)
    chk('V2 selector, tier 1 only: none of the 24 is in tier 1', int((V2 & T1).sum()), 0)
    pg.check('input[data-tier="2"]'); pg.check('input[data-tier="3"]')
    pg.select_option('#v2sel', 'yes'); chk('V2 re-docked = Yes (all tiers)', count(pg), 24)
    chk('V2 chips on the page = rows shown', pg.locator('#t tbody tr td span.chip.info', has_text=re.compile(r'^V2$')).count(), 24)
    chk('first V2 row (V3 file order)', first_id(pg), D[V2].ligand_id.iloc[0])
    chk('V2 chip hover text = protonation_v2_update of that row', pg.locator('#t tbody tr:first-child td span.chip.info', has_text=re.compile(r'^V2$')).first.get_attribute('title'), D[V2].protonation_v2_update.iloc[0])
    pg.select_option('#v2sel', 'no'); chk('V2 re-docked = No (all tiers)', count(pg), N - 24)
    pg.select_option('#v2sel', 'any'); chk('V2 selector back to Any (all tiers)', count(pg), N)
    pg.uncheck('input[data-tier="2"]'); pg.uncheck('input[data-tier="3"]'); chk('tier 1 again after the V2 checks', count(pg), int(T1.sum()))

    # ---- bands, rank cut-offs, buttons
    pg.uncheck('input[data-band="A 1-50"]'); chk('hide band A', count(pg), int((T1 & (D.rank_band_V3 != 'A 1-50')).sum())); pg.check('input[data-band="A 1-50"]')
    pg.uncheck('input[data-band="F 2501+"]'); pg.uncheck('input[data-band="E 1001-2500"]'); chk('hide bands E and F', count(pg), int((T1 & ~D.rank_band_V3.isin(['E 1001-2500', 'F 2501+'])).sum()))
    pg.check('input[data-band="F 2501+"]'); pg.check('input[data-band="E 1001-2500"]')
    pg.check('input[data-tier="3"]'); pg.uncheck('input[data-band="—"]'); chk('hide the band "—" (tiers 2 and 3) with tier 3 shown', count(pg), int((T1 | (tier == 3)).sum() - ((tier == 3)).sum()))
    pg.check('input[data-band="—"]'); pg.uncheck('input[data-tier="3"]')
    r3, r2 = num('rank_consensus_clean_V3'), num('rank_consensus_clean')
    pg.fill('#maxrank', '200'); chk('V3 rank <= 200', count(pg), 200)
    pg.select_option('#ps', '250'); chk('V3 rank <= 200: the 200 compounds are V3 ranks 1-200', sorted(ids_on_page(pg)), sorted(D.ligand_id[:200])); pg.select_option('#ps', '100')
    pg.click('button[data-top="50"]'); chk('Top 50 button', count(pg), 50)
    pg.click('button[data-top="500"]'); chk('Top 500 button', count(pg), 500)
    pg.click('button[data-top=""]'); chk('All button', count(pg), int(T1.sum()))
    pg.fill('#maxrank2', '200'); chk('V2 rank <= 200', count(pg), 200)
    pg.fill('#maxrank', '200'); chk('V3 rank <= 200 and V2 rank <= 200 (the overlap of the two top 200)', count(pg), int(((r3 <= 200) & (r2 <= 200)).sum()))
    chk('   ... equals the overlap in stats.json', count(pg), STATS['overlap']['200'])
    pg.fill('#maxrank2', ''); pg.click('button[data-top=""]')
    pg.fill('#minup', '10'); chk('moves up by >= 10', count(pg), int((T1 & (num('rank_change_V3_vs_V2') >= 10)).sum()))
    pg.fill('#minup', ''); pg.fill('#mindown', '10'); chk('moves down by >= 10', count(pg), int((T1 & (num('rank_change_V3_vs_V2') <= -10)).sum()))
    pg.fill('#minup', '1'); pg.fill('#mindown', '1'); chk('moves up and moves down at the same time = none', count(pg), 0)
    pg.fill('#minup', ''); pg.fill('#mindown', ''); chk('movement filters cleared', count(pg), int(T1.sum()))

    # ---- every check box, one by one: unchecked, the count compared with pandas, checked again
    def one_by_one(name, attr, values, expected_fn, all_tiers=False):
        bad = []
        if all_tiers:
            pg.check('input[data-tier="2"]'); pg.check('input[data-tier="3"]')
        for v in values:
            q = f'input[data-{attr}="{v}"]'
            pg.uncheck(q)
            got, exp = count(pg), expected_fn(v)
            if got != exp:
                bad.append((v, got, exp))
            pg.check(q)
        if all_tiers:
            pg.uncheck('input[data-tier="2"]'); pg.uncheck('input[data-tier="3"]')
        chk(f'check boxes, {name}: each of the {len(values)} boxes hides exactly its compounds', bad, [])
    flagcols_ = ['protonation_issue', 'protonation_likely_wrong', 'pains', 'brenk', 'nih', 'michael_acceptor', 'reactive', 'thiol_reactive', 'coumarin_chromone', 'luciferase_chemotype',
                 'redox_cycler', 'chelator', 'dye_like', 'aggregator_risk', 'large_fused_aromatic', 'mw_gt_500']
    one_by_one('flags (tier 1)', 'flag', flagcols_, lambda c: int((T1 & ~yes(c)).sum()))
    one_by_one('ADP-Glo verdicts (tier 1)', 'verd', ['CLEAN', 'CAUTION', 'HIGH_RISK'], lambda v: int((T1 & (D.adpglo_verdict != v)).sum()))
    one_by_one('pose receptors (tier 1)', 'rec', RECS, lambda r: int((T1 & (D.pose_receptor != r)).sum()))
    one_by_one('weakest family (tier 1)', 'weak', list(D.weakest_axis_V3.value_counts().index), lambda w: int((T1 & (D.weakest_axis_V3 != w)).sum()))
    one_by_one('rank bands (all tiers)', 'band', bands + ['—'], lambda b: N - int((D.rank_band_V3 == ('' if b == '—' else b)).sum()), True)
    one_by_one('plan cohorts (all tiers)', 'plan', ['A1', 'A2', 'B', 'C', 'D', 'E', 'F', 'R', '—'], lambda c: N - int((D.plan_cohort_DRAFT == ('' if c == '—' else c)).sum()), True)
    one_by_one('MM-GBSA status (all tiers)', 'stat', [S_SC, S_V2, S_NO], lambda x: N - int((ST == x).sum()), True)
    pg.check('input[data-tier="2"]'); pg.check('input[data-tier="3"]')
    bad = []
    for t in (1, 2, 3):
        pg.uncheck(f'input[data-tier="{t}"]')
        if count(pg) != N - int((tier == t).sum()):
            bad.append((t, count(pg)))
        pg.check(f'input[data-tier="{t}"]')
    chk('check boxes, tiers: each of the 3 boxes hides exactly its compounds', bad, [])
    pg.uncheck('input[data-tier="2"]'); pg.uncheck('input[data-tier="3"]')
    chk('check boxes: back to the opening state', count(pg), int(T1.sum()))
    pg.click('button[data-top="200"]'); chk('Top 200 button', count(pg), 200); pg.click('button[data-top=""]'); chk('All button after Top 200', count(pg), int(T1.sum()))

    # ---- score and family cut-offs
    pg.fill('#minpcons', '0.6'); chk('p_cons_V3 >= 0.6', count(pg), int((T1 & (num('p_cons_V3') >= 0.6)).sum())); pg.fill('#minpcons', '')
    pg.fill('#minpdock', '0.9'); pg.fill('#minpcont', '0.5'); chk('p_dock >= 0.9 and p_cont >= 0.5', count(pg), int((T1 & (num('p_dock') >= 0.9) & (num('p_cont') >= 0.5)).sum()))
    pg.fill('#minpdock', ''); pg.fill('#minpcont', '')
    pg.fill('#minpgeo', '0.7'); chk('p_geo >= 0.7', count(pg), int((T1 & (num('p_geo') >= 0.7)).sum())); pg.fill('#minpgeo', '')
    pg.fill('#minpgbsa', '0.8'); chk('p_gbsa >= 0.8 (hides the unscored)', count(pg), int((T1 & (num('p_gbsa') >= 0.8)).sum())); pg.fill('#minpgbsa', '')
    pg.fill('#minpgbsa', '0'); chk('p_gbsa >= 0 hides exactly the unscored tier-1 compounds', count(pg), int((T1 & (ST != S_NO)).sum())); pg.fill('#minpgbsa', '')

    # ---- MM-GBSA inputs
    pg.fill('#minS', '0.5'); chk('S >= 0.5', count(pg), int((T1 & (num('gbsa_score') >= 0.5)).sum())); pg.fill('#minS', '')
    pg.fill('#minS', '-100'); chk('S >= -100 hides the unscored and the undefined', count(pg), int((T1 & num('gbsa_score').notna()).sum())); pg.fill('#minS', '')
    pg.fill('#minnrec', '4'); chk('receptors used for S >= 4', count(pg), int((T1 & (num('gbsa_n_receptors_used') >= 4)).sum())); pg.fill('#minnrec', '')
    pg.fill('#minnrec', '0'); chk('receptors used >= 0 hides exactly the unscored', count(pg), int((T1 & (ST != S_NO)).sum())); pg.fill('#minnrec', '')
    pg.fill('#minpwithin', '0.9'); chk('pct in class >= 0.9', count(pg), int((T1 & (num('p_gbsa_within_class') >= 0.9)).sum())); pg.fill('#minpwithin', '')
    pg.fill('#maxdg', '-40'); chk('mean dG <= -40', count(pg), int((T1 & (num('gbsa_dG_mean4') <= -40)).sum())); pg.fill('#maxdg', '')
    pg.fill('#minS', '0.5'); pg.fill('#minnrec', '4'); pg.fill('#maxdg', '-40'); chk('S >= 0.5, 4 receptors, mean dG <= -40', count(pg),
                                                                                  int((T1 & (num('gbsa_score') >= 0.5) & (num('gbsa_n_receptors_used') >= 4) & (num('gbsa_dG_mean4') <= -40)).sum()))
    pg.fill('#minS', ''); pg.fill('#minnrec', ''); pg.fill('#maxdg', '')

    # ---- weakest family
    pg.uncheck('input[data-weak="mmgbsa"]'); chk('weakest family not mmgbsa', count(pg), int((T1 & (D.weakest_axis_V3 != 'mmgbsa')).sum())); pg.check('input[data-weak="mmgbsa"]')
    pg.uncheck('input[data-weak="pose"]'); pg.uncheck('input[data-weak="docking"]'); chk('weakest family contacts or mmgbsa only', count(pg), int((T1 & D.weakest_axis_V3.isin(['contacts', 'mmgbsa'])).sum()))
    pg.check('input[data-weak="pose"]'); pg.check('input[data-weak="docking"]')
    chk('CSV: mmgbsa limits the same number of the 1,000 scored compounds as stats.json', int((T1 & (ST == S_SC) & (D.weakest_axis_V3 == 'mmgbsa')).sum()), STATS['weakest_v3']['mmgbsa'])

    # ---- stability
    sel = lambda k, v: pg.select_option(f'select[data-pk={k}]', v)
    sel('robust_top200_V3', 'yes'); chk('robust in V3 top 200 = Yes', count(pg), int((T1 & yes('robust_top200_V3')).sum()))
    chk('   ... = 178 (stats.json)', count(pg), STATS['variants']['n_robust_top200'])
    sel('robust_top200_V3', 'no'); chk('robust in V3 top 200 = No', count(pg), int((T1 & (D.robust_top200_V3 == 'No')).sum())); sel('robust_top200_V3', 'any')
    sel('robust_top200', 'yes'); chk('V2 robust in top 200 = Yes', count(pg), int((T1 & yes('robust_top200')).sum()))
    sel('robust_top500', 'no'); chk('V2 robust top 200 Yes and top 500 No', count(pg), int((T1 & yes('robust_top200') & (D.robust_top500 == 'No')).sum()))
    sel('robust_top200', 'any'); sel('robust_top500', 'any')
    sel('robust_top200_V3', 'yes'); sel('robust_top200', 'no'); chk('V3 robust and V2 not robust', count(pg), int((T1 & yes('robust_top200_V3') & (D.robust_top200 == 'No')).sum()))
    sel('robust_top200_V3', 'any'); sel('robust_top200', 'any')
    # the same selectors with tiers 2 and 3 shown: the compounds that were not ranked have no value in these columns, and "Yes" as well as "No" must leave them out
    # (in tier 1 every compound has a value, so the checks above cannot tell)
    pg.check('input[data-tier="2"]'); pg.check('input[data-tier="3"]')
    chk('stability flags in the CSV: empty in exactly the compounds of tiers 2 and 3', [int(((D[k] == '') != (tier >= 2)).sum()) for k in ('robust_top200_V3', 'robust_top200', 'robust_top500')], [0, 0, 0])
    for k in ('robust_top200_V3', 'robust_top200', 'robust_top500'):
        sel(k, 'yes'); chk(f'{k} = Yes (all tiers: compounds without a value are left out)', count(pg), int(yes(k).sum()))
        sel(k, 'no'); chk(f'{k} = No (all tiers: compounds without a value are left out)', count(pg), int((D[k] == 'No').sum())); sel(k, 'any')
    chk('stability selectors back to Any (all tiers)', count(pg), N)
    pg.uncheck('input[data-tier="2"]'); pg.uncheck('input[data-tier="3"]')

    # ---- plan
    pg.click('#planonly'); chk('plan compounds only (tier 1)', count(pg), int((T1 & (D.plan_cohort_DRAFT != '')).sum()))
    pg.check('input[data-tier="2"]'); pg.check('input[data-tier="3"]'); chk('plan compounds only (all tiers) = 200', count(pg), 200); pg.uncheck('input[data-tier="2"]'); pg.uncheck('input[data-tier="3"]')
    pg.uncheck('input[data-plan="C"]'); chk('plan only without cohort C (tier 1)', count(pg), int((T1 & (D.plan_cohort_DRAFT != '') & (D.plan_cohort_DRAFT != 'C')).sum())); pg.click('#planall')
    chk('plan: any', count(pg), int(T1.sum()))
    pg.click('#planonly'); pg.uncheck('input[data-plan="A1"]'); pg.uncheck('input[data-plan="A2"]'); pg.uncheck('input[data-plan="B"]')
    chk('plan only, cohorts A1, A2 and B hidden (tier 1)', count(pg), int((T1 & D.plan_cohort_DRAFT.isin(['C', 'D', 'E', 'F'])).sum())); pg.click('#planall')

    # ---- flags and verdicts
    pg.uncheck('input[data-flag=aggregator_risk]'); chk('hide aggregator risk', count(pg), int((T1 & ~yes('aggregator_risk')).sum()))
    pg.uncheck('input[data-flag=pains]'); pg.uncheck('input[data-flag=brenk]'); chk('hide aggregator + PAINS + Brenk', count(pg), int((T1 & ~yes('aggregator_risk') & ~yes('pains') & ~yes('brenk')).sum()))
    pg.click('#allon'); chk('show everything (flags)', count(pg), int(T1.sum()))
    pg.click('#alloff'); flagcols = ['protonation_issue', 'protonation_likely_wrong', 'pains', 'brenk', 'nih', 'michael_acceptor', 'reactive', 'thiol_reactive', 'coumarin_chromone', 'luciferase_chemotype',
                                      'redox_cycler', 'chelator', 'dye_like', 'aggregator_risk', 'large_fused_aromatic', 'mw_gt_500']
    anyflag = np.zeros(N, dtype=bool)
    for c in flagcols:
        anyflag |= yes(c).values
    chk('hide every flagged compound', count(pg), int((T1 & ~anyflag).sum())); pg.click('#allon')
    pg.uncheck('input[data-verd=CAUTION]'); chk('hide CAUTION', count(pg), int((T1 & (D.adpglo_verdict != 'CAUTION')).sum())); pg.check('input[data-verd=CAUTION]')
    pg.uncheck('input[data-verd=CAUTION]'); pg.uncheck('input[data-flag=aggregator_risk]'); chk('hide CAUTION and aggregator risk', count(pg), int((T1 & (D.adpglo_verdict != 'CAUTION') & ~yes('aggregator_risk')).sum()))
    pg.click('#allon')

    # ---- pose checks (SDF pose) and the MM-GBSA pocket flags
    sel('pose_in_pocket', 'yes'); sel('glu315_hbond_or_saltbridge_plip', 'yes')
    chk('pose in pocket + Glu315 HB/SB', count(pg), int((T1 & yes('pose_in_pocket') & yes('glu315_hbond_or_saltbridge_plip')).sum()))
    sel('lys299_plip', 'no'); chk('+ Lys299 PLIP no', count(pg), int((T1 & yes('pose_in_pocket') & yes('glu315_hbond_or_saltbridge_plip') & ~yes('lys299_plip')).sum()))
    for k in ('pose_in_pocket', 'glu315_hbond_or_saltbridge_plip', 'lys299_plip'):
        sel(k, 'any')
    chk('selectors back to Any', count(pg), int(T1.sum()))
    for k in ('plip_score_ge_3_5', 'bestvina_pose_in_pocket', 'pose_glu_anchor', 'glu315_plip', 'thr406_plip', 'glu315_within_4A', 'lys299_within_4A', 'thr406_within_4A'):
        sel(k, 'yes'); chk(f'selector {k} = Yes', count(pg), int((T1 & yes(k)).sum())); sel(k, 'no'); chk(f'selector {k} = No', count(pg), int((T1 & (D[k] == 'No')).sum())); sel(k, 'any')
    for r in RECS:
        k = f'gbsa_pocket_{r}'
        sel(k, 'yes'); chk(f'MM-GBSA pose in pocket on {r} = Yes', count(pg), int((T1 & yes(k)).sum()))
        sel(k, 'no'); chk(f'MM-GBSA pose in pocket on {r} = No', count(pg), int((T1 & (D[k] == 'No')).sum())); sel(k, 'any')
    sel('gbsa_pocket_4zloA', 'yes'); sel('gbsa_pocket_4zjiD', 'no'); chk('MM-GBSA pocket 4zloA Yes and 4zjiD No', count(pg), int((T1 & yes('gbsa_pocket_4zloA') & (D.gbsa_pocket_4zjiD == 'No')).sum()))
    sel('gbsa_pocket_4zloA', 'any'); sel('gbsa_pocket_4zjiD', 'any')
    chk('all selectors back to Any', count(pg), int(T1.sum()))

    # ---- numeric inputs of the other families, size, pose receptor, search
    for id_, col, op, v, name in [('minpocket', 'geo_in_pocket_nrec', '>=', 4, 'receptors in pocket >= 4'), ('minanchor', 'geo_anchor_nrec', '>=', 2, 'receptors with Glu anchor >= 2'),
                                  ('minagree', 'pose_agree_2A', '>=', 3, 'receptors agreeing >= 3'), ('mincons5', 'geo_mean_cons5', '>=', 4.5, 'conserved-5 mean >= 4.5'),
                                  ('minplip', 'plip_contacts_mean8', '>=', 3.5, 'PLIP contacts >= 3.5'), ('maxbz', 'bestZ_sizecorrected', '<=', -1.5, 'best Z (size-corrected) <= -1.5'),
                                  ('maxraw', 'best_raw_vina', '<=', -10, 'best raw Vina <= -10'), ('maxmw', 'mw', '<=', 400, 'MW <= 400'), ('maxha', 'n_heavy_atoms', '<=', 25, 'heavy atoms <= 25')]:
        pg.fill('#' + id_, str(v))
        chk(name, count(pg), int((T1 & ((num(col) >= v) if op == '>=' else (num(col) <= v))).sum())); pg.fill('#' + id_, '')
    pg.uncheck('input[data-rec="4zjiD"]'); chk('hide pose receptor 4zjiD', count(pg), int((T1 & (D.pose_receptor != '4zjiD')).sum())); pg.check('input[data-rec="4zjiD"]')
    ids2 = [D.ligand_id[0], D.ligand_id[100]]
    pg.fill('#q', ' '.join(ids2)); chk('two-ID search', count(pg), 2); chk('two-ID search: the two compounds', sorted(ids_on_page(pg)), sorted(ids2))
    pg.fill('#q', D.ligand_id[0].lower()); chk('ID search is not case sensitive', ids_on_page(pg), [D.ligand_id[0]])
    pg.fill('#q', 'f383-'); chk('partial ID search', count(pg), int((T1 & D.ligand_id.str.lower().str.contains('f383-')).sum()))
    pg.fill('#q', '')
    pg.check('input[data-tier="2"]'); pg.check('input[data-tier="3"]'); pg.fill('#q', D.ligand_id[6000]); chk('ID search finds a tier 2 or 3 compound once the tier is shown', ids_on_page(pg), [D.ligand_id[6000]]); pg.fill('#q', '')
    pg.uncheck('input[data-tier="2"]'); pg.uncheck('input[data-tier="3"]')

    # ---- sorting
    clickk = lambda k, n=1: [pg.click(f'th[data-k={k}]') for _ in range(n)]
    clickk('p_dock', 2); chk('sort p_dock descending', ids_on_page(pg), order_ids(T1, 'p_dock', True))
    clickk('p_dock'); chk('sort p_dock ascending (third click)', ids_on_page(pg), order_ids(T1, 'p_dock', False))
    pg.click('#reset'); chk('reset rank order', ids_on_page(pg), list(D.ligand_id[:100]))
    clickk('rank_change_V3_vs_V2', 2); chk('sort Change descending (biggest riser first)', ids_on_page(pg), order_ids(T1, 'rank_change_V3_vs_V2', True))
    clickk('rank_change_V3_vs_V2'); chk('sort Change ascending (biggest faller first)', ids_on_page(pg), order_ids(T1, 'rank_change_V3_vs_V2', False))
    pg.click('#reset')
    clickk('p_gbsa', 2); chk('sort p_gbsa descending (unscored last)', ids_on_page(pg), order_ids(T1, 'p_gbsa', True))
    clickk('gbsa_score'); chk('sort S ascending (undefined and unscored last)', ids_on_page(pg), order_ids(T1, 'gbsa_score', False))
    clickk('gbsa_score'); chk('sort S descending', ids_on_page(pg), order_ids(T1, 'gbsa_score', True))
    pg.click('#reset')
    pg.check('input[data-tier="2"]'); pg.check('input[data-tier="3"]')
    clickk('gbsa_score'); chk('sort S ascending, all tiers (empty values last)', ids_on_page(pg), order_ids(tier > 0, 'gbsa_score', False))
    pg.select_option('#ps', '500')
    for _ in range(100):                                                                      # to the last page
        if pg.inner_text('#page').strip().split(' / ')[0] == pg.inner_text('#page').strip().split(' / ')[1]:
            break
        pg.click('#next')
    exp_all = order_ids(tier > 0, 'gbsa_score', False, n=N)
    chk('sort S ascending, all tiers: last page', ids_on_page(pg), exp_all[(N // 500) * 500:])
    chk('   ... and its last row has an empty S', D.set_index('ligand_id').gbsa_score[ids_on_page(pg)[-1]], '')
    pg.select_option('#ps', '100'); pg.click('#reset')
    pg.uncheck('input[data-tier="2"]'); pg.uncheck('input[data-tier="3"]')
    clickk('gbsa_status'); chk('sort MM-GBSA status ascending (text)', ids_on_page(pg), order_ids(T1, 'gbsa_status', False, numeric=False))
    clickk('gbsa_status'); chk('sort MM-GBSA status descending (text)', ids_on_page(pg), order_ids(T1, 'gbsa_status', True, numeric=False))
    pg.click('#reset')
    clickk('weakest_axis_V3'); chk('sort weakest family ascending (text)', ids_on_page(pg), order_ids(T1, 'weakest_axis_V3', False, numeric=False))
    pg.click('#reset')
    clickk('alerts', 2)
    cnt_alerts = sum(yes(c).astype(int) for c, _ in SHORT)
    keyd = pd.DataFrame({'a': -cnt_alerts[T1], 'r': pd.to_numeric(D.rank_V3[T1])}).sort_values(['a', 'r'], kind='mergesort')
    chk('sort Alerts descending (number of alerts)', ids_on_page(pg), list(D.ligand_id[keyd.index[:100]]))
    pg.click('#reset')
    clickk('rank_V3'); chk('sort Rank descending (tier 1): the last tier-1 compound first', ids_on_page(pg), list(D.ligand_id[:int(T1.sum())][::-1][:100]))
    pg.check('input[data-tier="2"]'); pg.check('input[data-tier="3"]')
    chk('sort Rank descending (all tiers): the last row of the file first', ids_on_page(pg), list(D.ligand_id[::-1][:100]))
    pg.click('#reset'); pg.uncheck('input[data-tier="2"]'); pg.uncheck('input[data-tier="3"]')

    # ---- column groups
    ths = lambda: pg.locator('#t thead th').count()
    chk('column groups: default columns', ths(), len(DEFAULT_KEYS))
    pg.uncheck('input[data-grp="comp"]'); chk('hide group "Compound"', header_keys(pg), [k for k in DEFAULT_KEYS if k not in GROUP_KEYS['comp']])
    pg.check('input[data-grp="gbsarec"]'); pg.check('input[data-grp="v2stab"]'); pg.check('input[data-grp="comp"]')
    chk('all groups on: all 61 columns in the order of the groups', header_keys(pg), ALL_KEYS)
    chk('   ... 61 columns', len(ALL_KEYS), 61)
    for g in ORDER[1:]:
        pg.uncheck(f'input[data-grp="{g}"]')
    chk('all groups off: only the always-shown columns', header_keys(pg), GROUP_KEYS['core'])
    chk('   ... each header carries its group', pg.evaluate("[...document.querySelectorAll('#t thead th')].every(th => th.dataset.g === 'core')"), True)
    chk('   ... rows still render', len(ids_on_page(pg)), 100)
    for g in ORDER[1:]:
        pg.check(f'input[data-grp="{g}"]')
    chk('all groups on again', header_keys(pg), ALL_KEYS)
    chk('sort key is kept when columns change (rank column marked sorted)', pg.evaluate("document.querySelector('#t thead th.sorted').dataset.k"), 'rank_V3')
    clickk('gbsa_dG_4zloA'); pg.uncheck('input[data-grp="gbsarec"]'); chk('sorting by a column that is then hidden still sorts the rows', ids_on_page(pg), order_ids(T1, 'gbsa_dG_4zloA', False))
    pg.check('input[data-grp="gbsarec"]'); pg.click('#reset')

    # ---- sort by every column of the table, ascending and descending (tier 1, all column groups shown): the first 100 rows against pandas
    bad_a, bad_d = [], []
    for k in ALL_KEYS:
        pg.click('#reset')
        if k == 'alerts':
            cnt_a = sum(yes(c).astype(int) for c, _ in SHORT)
            ser, numeric = cnt_a.astype(float), True
        else:
            ser, numeric = sort_series(k)
        first = 'desc' if k == 'rank_V3' else 'asc'                 # the page opens sorted by Rank ascending: the first click on that header reverses it
        pg.click(f'th[data-k={k}]')
        got1 = ids_on_page(pg)
        pg.click(f'th[data-k={k}]')
        got2 = ids_on_page(pg)
        exp_a, exp_d = order_ids_s(T1, ser, numeric, False), order_ids_s(T1, ser, numeric, True)
        if (got1 if first == 'asc' else got2) != exp_a:
            bad_a.append(k)
        if (got2 if first == 'asc' else got1) != exp_d:
            bad_d.append(k)
    pg.click('#reset')
    chk(f'sort every column ascending ({len(ALL_KEYS)} columns): the first 100 rows equal the pandas order (empty last, ties by V3 rank)', bad_a, [])
    chk(f'sort every column descending ({len(ALL_KEYS)} columns): the first 100 rows equal the pandas order (empty last, ties by V3 rank)', bad_d, [])

    # ---- every cell of the table, all columns shown, all tiers, 500 rows per page
    pg.check('input[data-tier="2"]'); pg.check('input[data-tier="3"]'); pg.select_option('#ps', '500')
    chk('full table: all 6,996 rows', count(pg), N)
    chk('full table: 14 pages of 500', pg.inner_text('#page').strip(), '1 / 14')
    cell_bad, title_bad, sem_bad, n_cells = [], [], [], 0
    recs_by_i = D.to_dict('records')
    for pgn in range(14):
        T = table_texts(pg)
        TT = pg.evaluate("[...document.querySelectorAll('#t tbody tr')].map(tr => [...tr.children].map(td => [...td.querySelectorAll('[title]')].map(e => e.title)))")
        BD = pg.evaluate("[...document.querySelectorAll('#t tbody tr')].map(tr => [...tr.children].map(td => [!!td.querySelector('b'), !!td.querySelector('.dim'), td.querySelector('.up') ? 'up' : (td.querySelector('.down') ? 'down' : '')]))")
        assert len(T) == (500 if pgn < 13 else N - 13 * 500), len(T)
        for j, (row_txt, row_tit, row_bd) in enumerate(zip(T, TT, BD)):
            r = recs_by_i[pgn * 500 + j]
            for k, got, tit, (bold, dim, ud) in zip(ALL_KEYS, row_txt, row_tit, row_bd):
                n_cells += 1
                axis = {'p_dock': 'docking', 'p_cont': 'contacts', 'p_geo': 'pose', 'p_gbsa': 'mmgbsa'}.get(k)
                if bold != (axis is not None and r[k] != '' and axis in r['weakest_axis_V3'].split('+')):
                    sem_bad.append((pgn * 500 + j, k, 'bold', bold))
                if k.startswith('gbsa_dG_') and k != 'gbsa_dG_mean4':
                    if dim != (r['gbsa_pocket_' + k[8:]] == 'No' and r[k] != ''):
                        sem_bad.append((pgn * 500 + j, k, 'dim', dim))
                elif k == 'rank_change_V3_vs_V2':
                    if dim != (r[k] != '' and int(r[k]) == 0):
                        sem_bad.append((pgn * 500 + j, k, 'dim (change 0)', dim))
                elif dim:
                    sem_bad.append((pgn * 500 + j, k, 'dim where not expected', dim))
                if k == 'rank_change_V3_vs_V2':
                    ev = '' if r[k] == '' else ('up' if int(r[k]) > 0 else ('down' if int(r[k]) < 0 else ''))
                    if ud != ev:
                        sem_bad.append((pgn * 500 + j, k, 'up/down', ud))
                elif ud:
                    sem_bad.append((pgn * 500 + j, k, 'up/down where not expected', ud))
                e = exp_cell(k, r)
                if re.sub(r'\s+', '', got) != e:
                    cell_bad.append((pgn * 500 + j, k, got, e))
                # hover texts
                if k == 'tier':
                    et = [r['tier'] + (': ' + r['exclusion_reason'] if r['exclusion_reason'] else '')]
                elif k == 'smiles_docked_state':
                    et = [r['smiles_docked_state']]
                elif k == 'gbsa_status':
                    et = [r['gbsa_status']] if r['gbsa_status'] == S_V2 else []
                elif k == 'protonation_issue':
                    et = ([r['protonation_v2_update']] if r['protonation_v2_update'] else []) + ([r['protonation_detail']] if r['protonation_issue'] == 'Yes' else [])
                elif k == 'alerts':
                    et = [r[c + '_match'] if (c + '_match') in r else '' for c, _ in SHORT if r[c] == 'Yes']
                else:
                    et = []
                if tit != et:
                    title_bad.append((pgn * 500 + j, k, tit, et))
        pg.click('#next') if pgn < 13 else None
    chk(f'full table: text of all {fmt(n_cells)} cells equals the text expected from the CSV', cell_bad[:3], [])
    chk('full table: hover texts (tier, V2 chip, status, protonation, alerts, SMILES) equal the CSV', title_bad[:3], [])
    chk('full table: bold = the family(ies) that set the score; grey dG = pose outside the pocket; up / down colours of Change', sem_bad[:3], [])
    chk('full table: number of cells compared', n_cells, N * 61)
    chk('Rank and ID columns stay in place when the table is scrolled sideways (sticky)', pg.evaluate("['th.s0','th.s1','td.s0','td.s1'].map(q => getComputedStyle(document.querySelector('#t ' + q)).position)"), ['sticky'] * 4)

    # ---- downloads
    def download(pg_):
        with pg_.expect_download() as dl:
            pg_.click('#csv')
        return open(dl.value.path(), newline='', encoding='utf-8').read()
    pg.select_option('#ps', '100')
    for g in ORDER[1:]:
        pg.uncheck(f'input[data-grp="{g}"]')                                                   # hidden columns are still exported
    t_all = download(pg)
    chk('CSV download of all rows (all tiers, columns hidden) = ranking_consensus.csv, byte for byte', t_all == CSVTXT, True)
    for g in ORDER[1:]:
        pg.check(f'input[data-grp="{g}"]')
    pg.uncheck('input[data-tier="2"]'); pg.uncheck('input[data-tier="3"]')
    pg.fill('#maxrank', '300'); pg.uncheck('input[data-flag=aggregator_risk]'); sel('robust_top200_V3', 'yes')
    t_f = download(pg)
    E = pd.read_csv(io.StringIO(t_f), dtype=str, keep_default_na=False)
    mm = T1 & (num('rank_consensus_clean_V3') <= 300) & ~yes('aggregator_risk') & yes('robust_top200_V3')
    X = D[mm].reset_index(drop=True)
    chk('filtered CSV download: row count, column names and order', (len(E), list(E.columns) == list(X.columns)), (len(X), True))
    chk('filtered CSV download: every cell equals the CSV text', bool(E.shape == X.shape and (E.values == X.values).all()), True)
    chk('filtered CSV download: rows in the order shown', list(E.ligand_id), list(X.ligand_id))
    pg.fill('#maxrank', ''); pg.click('#allon'); sel('robust_top200_V3', 'any')
    clickk('p_gbsa', 2); pg.fill('#maxrank', '100')
    t_s = download(pg)
    E2 = pd.read_csv(io.StringIO(t_s), dtype=str, keep_default_na=False)
    chk('CSV download follows the sort order', list(E2.ligand_id), order_ids(T1 & (num('rank_consensus_clean_V3') <= 100), 'p_gbsa', True, n=100))
    pg.fill('#maxrank', '1'); pg.fill('#minup', '99999')
    chk('CSV download of an empty selection = the header only', download(pg), ','.join(D.columns) + '\n')
    pg.fill('#minup', ''); pg.fill('#maxrank', ''); pg.click('#reset')

    # ---- paging, copy IDs
    pg.select_option('#ps', '50'); chk('rows per page 50: label', pg.inner_text('#page').strip(), f'1 / {-(-int(T1.sum()) // 50)}')
    pg.click('#next'); chk('page label after next', pg.inner_text('#page').strip(), f'2 / {-(-int(T1.sum()) // 50)}')
    chk('second page starts at V3 rank 51', first_id(pg), D.ligand_id[50])
    pg.click('#prev'); chk('previous returns to page 1', first_id(pg), D.ligand_id[0])
    pg.click('#prev'); chk('previous on page 1 stays', pg.inner_text('#page').strip(), f'1 / {-(-int(T1.sum()) // 50)}')
    pg.click('#next'); pg.click('#next'); pg.fill('#maxrank', '30')
    chk('on page 3, a filter that leaves fewer rows than the start of that page: back to page 1', (pg.inner_text('#page').strip(), count(pg), len(ids_on_page(pg))), ('1 / 1', 30, 30))
    pg.fill('#maxrank', '')
    last = -(-int(T1.sum()) // 50)
    for _ in range(last):
        pg.click('#next')
    chk('last page holds the remainder (5,011 = 100 x 50 + 11)', len(ids_on_page(pg)), int(T1.sum()) - (last - 1) * 50)
    pg.select_option('#ps', '100'); pg.fill('#maxrank', '200')
    pg.click('#next'); pg.click('#next'); pg.click('#next')
    chk('Next at the end: 200 rows at 100 per page stay on page 2 (the last page is full)', (pg.inner_text('#page').strip(), len(ids_on_page(pg)), first_id(pg)), ('2 / 2', 100, D.ligand_id[100]))
    pg.fill('#maxrank', '')
    pg.fill('#maxrank', '30'); pg.click('#ids')
    chk('Copy shown IDs: button says how many', pg.inner_text('#ids'), 'Copied 30')
    try:
        clip = pg.evaluate('navigator.clipboard.readText()')
    except Exception as ex:                                                                   # clipboard not readable in this browser: the label above is all that can be checked
        clip = None
        print('NOTE clipboard could not be read back:', str(ex)[:80])
    if clip is not None:
        chk('Copy shown IDs: clipboard = the 30 ids, one per line', clip.split('\n'), list(D.ligand_id[:30]))
    pg.select_option('#ps', '50'); pg.fill('#maxrank', '120'); pg.click('#ids')
    chk('Copy shown IDs: button says how many (120 rows on 3 pages)', pg.inner_text('#ids'), 'Copied 120')
    if clip is not None:
        chk('Copy shown IDs: clipboard = all 120 ids, not only the rows of the page shown', pg.evaluate('navigator.clipboard.readText()').split('\n'), list(D.ligand_id[:120]))
    pg.select_option('#ps', '100'); pg.fill('#maxrank', '')

    # ---- network and errors
    ext = [u for u in requests if not (u.startswith('file://') or u.startswith('data:') or u.startswith('blob:'))]
    chk('the page asks for nothing outside the file (no network request)', ext, [])
    b.close()
print('JS errors and warnings:', errors)
n_ok = sum(res)
print(f'{n_ok} of {len(res)} checks passed.', 'ALL PASS' if all(res) and not errors else 'SOMETHING FAILED')
sys.exit(0 if all(res) and not errors else 1)
