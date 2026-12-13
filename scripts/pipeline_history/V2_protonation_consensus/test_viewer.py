#!/usr/bin/env python3
"""Headless-browser test of filter_viewer.html against ranking_consensus.csv (needs Playwright + Chromium; nothing here is needed to use the viewer).
usage: python3 -I -B test_viewer.py FOLDER [SCREENSHOT.png]   (SCREENSHOT.png = the viewer as it opens, before any filter is touched)
Every filter is applied in the page and the number of rows shown (and the first row, the CSV export) is compared with the same selection made in pandas on the CSV.
"""
import re, sys
import numpy as np
import pandas as pd
from playwright.sync_api import sync_playwright

folder = sys.argv[1]
shot = sys.argv[2] if len(sys.argv) > 2 else None
D = pd.read_csv(f'{folder}/ranking_consensus.csv', dtype=str, keep_default_na=False)
num = lambda c: pd.to_numeric(D[c].replace('', np.nan))
yes = lambda c: D[c] == 'Yes'
tier = D.tier.str[0].astype(int)
T1 = tier == 1
res, errors = [], []


def count(page):
    return int(re.search(r'Showing ([\d,]+) of', page.inner_text('#count')).group(1).replace(',', ''))


def chk(name, got, exp):
    ok = got == exp
    res.append(ok)
    print(('PASS' if ok else 'FAIL'), name, got, exp)


def first_id(page):
    return page.inner_text('#t tbody tr:first-child td:nth-child(2)')


with sync_playwright() as p:
    b = p.chromium.launch()
    pg = b.new_page(viewport={'width': 1700, 'height': 1000}, accept_downloads=True)
    pg.on('pageerror', lambda e: errors.append(str(e)))
    pg.on('console', lambda m: errors.append(m.text) if m.type == 'error' else None)
    pg.goto(f'file://{folder}/filter_viewer.html')
    chk('initial view = tier 1 only', count(pg), int(T1.sum()))
    chk('first row is the rank-1 compound', first_id(pg), D.ligand_id[0])
    chk('100 rows rendered', pg.locator('#t tbody tr').count(), 100)
    if shot:                                                  # the viewer as it opens: tier 1 only, rank order
        pg.screenshot(path=shot, full_page=False)
    pg.check('input[data-tier="2"]'); pg.check('input[data-tier="3"]'); chk('all tiers', count(pg), 6996)
    pg.uncheck('input[data-tier="2"]'); pg.uncheck('input[data-tier="3"]'); chk('tier 1 again', count(pg), int(T1.sum()))
    # V2 update: the 24 re-docked compounds (column protonation_v2_update) carry a V2 chip and can be shown or hidden
    V2 = D.protonation_v2_update != ''
    chk('V2 compounds in the CSV', int(V2.sum()), 24)
    chk('V2 selector, tier 1 only: none of the 24 is in tier 1', int((V2 & T1).sum()), 0)
    pg.check('input[data-tier="2"]'); pg.check('input[data-tier="3"]')
    pg.select_option('#v2sel', 'yes'); chk('V2 re-docked = Yes (all tiers)', count(pg), 24)
    chk('V2 chips on the page = rows shown', pg.locator('#t tbody tr td span.chip.info', has_text='V2').count(), 24)
    chk('first V2 row is the best-placed V2 compound', first_id(pg), D[V2].ligand_id.iloc[0])
    chk('V2 chip hover text = protonation_v2_update of that row', pg.locator('#t tbody tr:first-child td span.chip.info', has_text='V2').first.get_attribute('title'), D[V2].protonation_v2_update.iloc[0])
    pg.select_option('#v2sel', 'no'); chk('V2 re-docked = No (all tiers)', count(pg), 6996 - 24)
    pg.select_option('#v2sel', 'any'); chk('V2 selector back to Any (all tiers)', count(pg), 6996)
    pg.uncheck('input[data-tier="2"]'); pg.uncheck('input[data-tier="3"]'); chk('tier 1 again after the V2 checks', count(pg), int(T1.sum()))
    pg.check('input[data-tier="2"]'); chk('tiers 1+2', count(pg), int((tier <= 2).sum())); pg.uncheck('input[data-tier="2"]')
    # rank bands
    pg.uncheck('input[data-band="A 1-50"]'); chk('hide band A', count(pg), int((T1 & (D.rank_band != 'A 1-50')).sum())); pg.check('input[data-band="A 1-50"]')
    # rank cut-off and buttons
    pg.fill('#maxrank', '200'); chk('headline rank <= 200', count(pg), 200)
    pg.click('button[data-top="50"]'); chk('Top 50 button', count(pg), 50)
    pg.click('button[data-top=""]'); chk('All button', count(pg), int(T1.sum()))
    # score and family cut-offs
    pg.fill('#minpcons', '0.6'); chk('p_cons >= 0.6', count(pg), int((T1 & (num('p_cons') >= 0.6)).sum())); pg.fill('#minpcons', '')
    pg.fill('#minpdock', '0.9'); pg.fill('#minpcont', '0.5'); chk('p_dock >= 0.9 and p_cont >= 0.5', count(pg), int((T1 & (num('p_dock') >= 0.9) & (num('p_cont') >= 0.5)).sum()))
    pg.fill('#minpdock', ''); pg.fill('#minpcont', '')
    pg.fill('#minpgeo', '0.7'); chk('p_geo >= 0.7', count(pg), int((T1 & (num('p_geo') >= 0.7)).sum())); pg.fill('#minpgeo', '')
    # weakest family
    pg.uncheck('input[data-weak="pose"]'); chk('weakest family not pose', count(pg), int((T1 & (D.weakest_axis != 'pose')).sum())); pg.check('input[data-weak="pose"]')
    # stability
    pg.select_option('select[data-pk=robust_top200]', 'yes'); chk('robust in top 200 = Yes', count(pg), int((T1 & yes('robust_top200')).sum()))
    pg.select_option('select[data-pk=robust_top500]', 'no'); chk('robust top 200 Yes and top 500 No', count(pg), int((T1 & yes('robust_top200') & (D.robust_top500 == 'No')).sum()))
    pg.select_option('select[data-pk=robust_top200]', 'any'); pg.select_option('select[data-pk=robust_top500]', 'any')
    # plan
    pg.click('#planonly'); chk('plan compounds only (tier 1)', count(pg), int((T1 & (D.plan_cohort_DRAFT != '')).sum()))
    pg.check('input[data-tier="2"]'); pg.check('input[data-tier="3"]'); chk('plan compounds only (all tiers) = 200', count(pg), 200); pg.uncheck('input[data-tier="2"]'); pg.uncheck('input[data-tier="3"]')
    pg.uncheck('input[data-plan="C"]'); chk('plan only without cohort C (tier 1)', count(pg), int((T1 & (D.plan_cohort_DRAFT != '') & (D.plan_cohort_DRAFT != 'C')).sum())); pg.click('#planall')
    # flags and verdicts
    pg.uncheck('input[data-flag=aggregator_risk]'); chk('hide aggregator risk', count(pg), int((T1 & ~yes('aggregator_risk')).sum()))
    pg.uncheck('input[data-flag=pains]'); pg.uncheck('input[data-flag=brenk]'); chk('hide aggregator + PAINS + Brenk', count(pg), int((T1 & ~yes('aggregator_risk') & ~yes('pains') & ~yes('brenk')).sum()))
    pg.click('#allon'); chk('show everything (flags)', count(pg), int(T1.sum()))
    pg.uncheck('input[data-verd=CAUTION]'); chk('hide CAUTION', count(pg), int((T1 & (D.adpglo_verdict != 'CAUTION')).sum())); pg.check('input[data-verd=CAUTION]')
    # pose checks
    pg.select_option('select[data-pk=pose_in_pocket]', 'yes'); pg.select_option('select[data-pk=glu315_hbond_or_saltbridge_plip]', 'yes')
    chk('pose in pocket + Glu315 HB/SB', count(pg), int((T1 & yes('pose_in_pocket') & yes('glu315_hbond_or_saltbridge_plip')).sum()))
    pg.select_option('select[data-pk=lys299_plip]', 'no'); chk('+ Lys299 PLIP no', count(pg), int((T1 & yes('pose_in_pocket') & yes('glu315_hbond_or_saltbridge_plip') & ~yes('lys299_plip')).sum()))
    for k in ('pose_in_pocket', 'glu315_hbond_or_saltbridge_plip', 'lys299_plip'):
        pg.select_option(f'select[data-pk={k}]', 'any')
    chk('selectors back to Any', count(pg), int(T1.sum()))
    # numeric inputs
    pg.fill('#minpocket', '4'); chk('receptors in pocket >= 4', count(pg), int((T1 & (num('geo_in_pocket_nrec') >= 4)).sum())); pg.fill('#minpocket', '')
    pg.fill('#minanchor', '2'); chk('receptors with Glu anchor >= 2', count(pg), int((T1 & (num('geo_anchor_nrec') >= 2)).sum())); pg.fill('#minanchor', '')
    pg.fill('#minagree', '3'); chk('receptors agreeing >= 3', count(pg), int((T1 & (num('pose_agree_2A') >= 3)).sum())); pg.fill('#minagree', '')
    pg.fill('#mincons5', '4.5'); chk('conserved-5 mean >= 4.5', count(pg), int((T1 & (num('geo_mean_cons5') >= 4.5)).sum())); pg.fill('#mincons5', '')
    pg.fill('#minplip', '3.5'); chk('PLIP contacts >= 3.5', count(pg), int((T1 & (num('plip_contacts_mean8') >= 3.5)).sum())); pg.fill('#minplip', '')
    pg.fill('#maxbz', '-1.5'); chk('best Z (size-corrected) <= -1.5', count(pg), int((T1 & (num('bestZ_sizecorrected') <= -1.5)).sum())); pg.fill('#maxbz', '')
    pg.fill('#maxraw', '-10'); chk('best raw Vina <= -10', count(pg), int((T1 & (num('best_raw_vina') <= -10)).sum())); pg.fill('#maxraw', '')
    pg.fill('#maxmw', '400'); chk('MW <= 400', count(pg), int((T1 & (num('mw') <= 400)).sum())); pg.fill('#maxmw', '')
    pg.fill('#maxha', '25'); chk('heavy atoms <= 25', count(pg), int((T1 & (num('n_heavy_atoms') <= 25)).sum())); pg.fill('#maxha', '')
    pg.uncheck('input[data-rec="4zjiD"]'); chk('hide pose receptor 4zjiD', count(pg), int((T1 & (D.pose_receptor != '4zjiD')).sum())); pg.check('input[data-rec="4zjiD"]')
    ids2 = [D.ligand_id[0], D.ligand_id[100]]
    pg.fill('#q', ' '.join(ids2)); chk('two-ID search', count(pg), 2); pg.fill('#q', '')
    # sorting: descending p_dock, then empty values last for a column that is empty outside tier 1
    pg.click('th[data-k=p_dock]'); pg.click('th[data-k=p_dock]')
    chk('sort p_dock descending: first row', first_id(pg), D[T1].sort_values('p_dock', key=lambda s: -s.astype(float), kind='mergesort').ligand_id.iloc[0])
    pg.click('#reset'); chk('reset rank order', first_id(pg), D.ligand_id[0])
    pg.check('input[data-tier="3"]'); pg.click('th[data-k=rank_consensus_balanced_clean]'); pg.click('th[data-k=rank_consensus_balanced_clean]')
    top = D[T1].sort_values('rank_consensus_balanced_clean', key=lambda s: -s.astype(float), kind='mergesort').ligand_id.iloc[0]
    chk('sort balanced rank descending: worst tier-1 compound first, empty values last', first_id(pg), top)
    pg.click('#reset'); pg.uncheck('input[data-tier="3"]')
    # export a filtered view and compare it with the CSV rows (numerically)
    pg.fill('#maxrank', '300'); pg.uncheck('input[data-flag=aggregator_risk]')
    with pg.expect_download() as dl:
        pg.click('#csv')
    E = pd.read_csv(dl.value.path(), dtype=str, keep_default_na=False)
    mm = T1 & (num('rank_consensus_clean') <= 300) & ~yes('aggregator_risk')
    X = D[mm].reset_index(drop=True)
    chk('CSV export: row count and column names', (len(E), list(E.columns) == list(X.columns)), (len(X), True))
    same = True
    for c in X.columns:
        a_, b_ = E[c], X[c]
        try:
            fa, fb = pd.to_numeric(a_.replace('', np.nan)), pd.to_numeric(b_.replace('', np.nan))
            ok = (((fa - fb).abs() < 1e-9) | (fa.isna() & fb.isna())).all() if (fb.notna().any() or fa.notna().any()) and not (b_.isin(['Yes', 'No']).all()) else (a_ == b_).all()
        except Exception:
            ok = (a_ == b_).all()
        if not ok:
            same = False; print('   export differs in', c)
    chk('CSV export equals the CSV rows (numeric columns to 1e-9)', same, True)
    pg.click('#next'); chk('page label after next', pg.inner_text('#page').strip(), '2 / 3')
    b.close()
print('JS errors:', errors)
print('ALL PASS' if all(res) and not errors else 'SOMETHING FAILED')
sys.exit(0 if all(res) and not errors else 1)
