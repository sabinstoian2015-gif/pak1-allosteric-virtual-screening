#!/usr/bin/env python3
"""Check the V3 folder against its sources with code that does not share the computation of build_v3.py / gbsa_core.py.

usage: python3 -I verify_v3.py --folder "<V3 folder>" --v2-folder "<V2 folder>" --job5 "<Job 5 folder>" [--out report.txt]

Everything the MM-GBSA family computes is recomputed here from the raw Job 5 table (plain loops and the normal equations), and compared with the files of the folder.
Exit status 1 if any check fails.
"""
import argparse
import csv
import hashlib
import json
import math
import os
import re
import sys
import traceback

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import v3_common as C       # noqa: E402

RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
RESULTS = []


def check(name, ok, detail=''):
    RESULTS.append((name, bool(ok), detail))
    return bool(ok)


class guard:
    """with guard(name): ... -- an exception raised by the checking code (for example because a damaged file lacks a column or a row) is recorded as a FAILED check
    and the run goes on, instead of stopping without a report"""

    def __init__(self, name):
        self.name = name

    def __enter__(self):
        return self

    def __exit__(self, et, ev, tb):
        if et is not None and issubclass(et, Exception):
            line = traceback.extract_tb(tb)[-1].lineno
            check(f'{self.name} (the checking code raised an exception: the input is missing, damaged or has an unexpected shape)', False, f'{et.__name__}: {str(ev)[:100]} (verify_v3.py line {line})')
            return True
        return False


def mn(it):
    it = list(it)
    return min(it) if it else float('nan')


def mx(it):
    it = list(it)
    return max(it) if it else float('nan')


def read_csv(path):
    with open(path, newline='', encoding='utf-8') as fh:
        rd = csv.DictReader(fh)
        rows = list(rd)
        return list(rd.fieldnames), rows


def fl(x):
    return float(x) if x != '' else float('nan')


# ------------------------------------------------------------------------------------------------ independent implementation of the family
def avg_rank_pct(vals):
    """average-rank percentile of each value among vals (best = 1.0 for higher = better), by counting"""
    n = len(vals)
    out = []
    for x in vals:
        less = sum(1 for v in vals if v < x)
        eq = sum(1 for v in vals if v == x)
        out.append((less + (eq + 1) / 2.0) / n)
    return out


def share_le(ref, x):
    return sum(1 for v in ref if v <= x) / len(ref)


def indep_family(M, V2, A, B, spec, c):
    """M: dict (lid, rec) -> dict(dG, dG5, pocket bool); V2: dict lid -> dict(ha, logp, chg, pd, pc, pg, pcons).  Returns dict lid -> (S, n, p_within, p_gbsa)."""
    key = 'dG5' if spec['igb'] == 5 else 'dG'
    el = {}
    for (lid, r), m in M.items():
        el[(lid, r)] = True if spec['pocket'] == 'all' else m['pocket']
    zz = {}
    for r in RECS:
        fit = [lid for lid in A if el[(lid, r)]]
        terms = spec['terms']
        if terms == 'per_heavy_atom':
            y = np.array([M[(l, r)][key] / V2[l]['ha'] for l in fit])
            mu, sd = y.mean(), y.std()
            for (lid, rr), m in M.items():
                if rr == r and el[(lid, r)]:
                    zz[(lid, r)] = (m[key] / V2[lid]['ha'] - mu) / sd
            continue

        def row(l):
            x = [1.0]
            if 'HA' in terms:
                x.append(V2[l]['ha'])
            if 'logP' in terms:
                x.append(V2[l]['logp'])
            if 'HA2' in terms:
                x.append(V2[l]['ha'] ** 2)
            if 'charge' in terms:
                x += [1.0 if V2[l]['chg'] == -1 else 0.0, 1.0 if V2[l]['chg'] == 1 else 0.0]
            return x
        X = np.array([row(l) for l in fit])
        y = np.array([M[(l, r)][key] for l in fit])
        b = np.linalg.solve(X.T @ X, X.T @ y)
        e = y - X @ b
        sd = math.sqrt(float((e ** 2).mean()))
        for (lid, rr), m in M.items():
            if rr == r and el[(lid, r)]:
                zz[(lid, r)] = (m[key] - float(np.array(row(lid)) @ b)) / sd
    out = {}
    for lid in A + B:
        zs = [zz[(lid, r)] for r in spec['receptors'] if (lid, r) in zz]
        n = len(zs)
        if n < spec['min_receptors'] or n == 0:
            S = float('nan')
        elif spec['agg'] == 'mean':
            S = -sum(zs) / n
        elif spec['agg'] == 'median':
            S = -float(np.median(zs))
        elif spec['agg'] == 'best':
            S = -min(zs)
        elif spec['agg'] == 'second_best':
            S = -sorted(zs)[1] if n >= 2 else float('nan')
        S = round(S, 9) if S == S else S
        out[lid] = [S, n, 0.0, c]
    classes = sorted(set(V2[l]['chg'] for l in A + B)) if spec['class_rank'] else [None]
    for ch in classes:
        ref_ids = [l for l in A if out[l][0] == out[l][0] and (ch is None or V2[l]['chg'] == ch)]
        ref = [out[l][0] for l in ref_ids]
        for l, p in zip(ref_ids, avg_rank_pct(ref)):
            out[l][2] = round(p, 12)
        for l in B:
            if out[l][0] == out[l][0] and (ch is None or V2[l]['chg'] == ch):
                out[l][2] = round(share_le(ref, out[l][0]), 12)
    pooled = np.array([V2[l][k] for l in A for k in ('pd', 'pc', 'pg')])
    for l in A + B:
        S, n, pw, _ = out[l]
        if spec['scale'] == 'none':
            out[l][3] = pw                      # the percentile itself; 0 when the score is undefined
        elif S != S:
            out[l][3] = c                       # an undefined score gets C (the lowest value of the other families inside the scored set)
        elif spec['scale'] == 'map_c':
            out[l][3] = round(c + (1 - c) * pw, 12)
        elif spec['scale'] == 'quantile':
            out[l][3] = round(float(np.quantile(pooled, pw)), 12)
    return out


def indep_rank(V2, fam, A, how):
    sc = {}
    for l in A:
        q = [V2[l]['pd'], V2[l]['pc'], V2[l]['pg'], fam[l][3]]
        if how == 'min':
            s = min(q)
        elif how == 'mean':
            s = sum(q) / 4
        elif how == 'gmean':
            s = math.exp(sum(math.log(max(x, 1e-12)) for x in q) / 4)
        elif how == 'tiebreak':
            s = V2[l]['pcons']
        elif how == 'gbsa_only':
            s = q[3]
        sc[l] = round(s, 12)
    if how == 'tiebreak':
        k = lambda l: (-sc[l], -fam[l][3], -V2[l]['pg'], -V2[l]['pc'], -V2[l]['pd'], l)       # noqa: E731
    elif how == 'gbsa_only':
        k = lambda l: (-sc[l], -V2[l]['pg'], -V2[l]['pc'], -V2[l]['pd'], l)                   # noqa: E731
    else:
        k = lambda l: (-sc[l], -V2[l]['pg'], -V2[l]['pc'], -V2[l]['pd'], -fam[l][3], l)       # noqa: E731
    order = sorted(A, key=k)
    return {l: i + 1 for i, l in enumerate(order)}, sc


def spearman(a, b):
    ra = np.argsort(np.argsort(a, kind='stable'), kind='stable').astype(float)
    rb = np.argsort(np.argsort(b, kind='stable'), kind='stable').astype(float)
    # average ranks for ties
    def avg(x):
        order = np.argsort(x, kind='stable')
        r = np.empty(len(x))
        i = 0
        xs = np.asarray(x, float)
        while i < len(x):
            j = i
            while j + 1 < len(x) and xs[order[j + 1]] == xs[order[i]]:
                j += 1
            r[order[i:j + 1]] = (i + j) / 2.0 + 1
            i = j + 1
        return r
    ra, rb = avg(a), avg(b)
    return float(np.corrcoef(ra, rb)[0, 1])


NAMES4 = ['docking', 'contacts', 'pose', 'mmgbsa']
LPS = ('2.8', '3.6', '4.4')
CTRL_ORDER = ['NVS_c3', 'NVS_c2', 'NVS_c13', 'NVS_c11', 'NVS_c5', 'NVS_c1']      # the potency order of the six known binders (Job 5 / V2)
TOPS = (25, 50, 100, 200, 300, 500)


def weak(q, names):
    """names of the families whose percentile is the minimum (ties give several), as in the weakest_axis columns"""
    m = min(q)
    return [n for n, v in zip(names, q) if v <= m + 1e-12]


def close(a, b, tol):
    """equality for strings, lists, booleans; |a - b| <= tol * max(1, |b|) for numbers (nan equals nan)"""
    if isinstance(a, (list, tuple)) or isinstance(b, (list, tuple)):
        a, b = list(a), list(b)
        return len(a) == len(b) and all(close(x, y, tol) for x, y in zip(a, b))
    if isinstance(a, (str, bool)) or isinstance(b, (str, bool)):
        return a == b
    a, b = float(a), float(b)
    if a != a or b != b:
        return a != a and b != b
    return abs(a - b) <= tol * max(1.0, abs(b))


def deep_close(a, b, tol, path=''):
    """list of the paths at which two nested structures differ"""
    if isinstance(b, dict):
        if not isinstance(a, dict) or set(a) != set(b):
            return [path + ' (keys)']
        out = []
        for k in b:
            out += deep_close(a[k], b[k], tol, path + '/' + str(k))
        return out
    if isinstance(b, list) and b and isinstance(b[0], (dict, list)):
        if not isinstance(a, list) or len(a) != len(b):
            return [path + ' (length)']
        out = []
        for i, (x, y) in enumerate(zip(a, b)):
            out += deep_close(x, y, tol, path + f'[{i}]')
        return out
    return [] if close(a, b, tol) else [path]


def expected_figures(X):
    """every figure of stats.json that is derived from the tables, recomputed from the arrays of the verifier (X); returns {key: value}"""
    A, B, V2, v2rk, rk3, fam = X['A'], X['B'], X['V2'], X['v2rk'], X['rk3'], X['fam']
    R3, rows3, tier1, M, fits, c = X['R3'], X['rows3'], X['tier1'], X['M'], X['fits'], X['c']
    A_set, B_set = set(A), set(B)

    def w3(l):
        return weak([V2[l]['pd'], V2[l]['pc'], V2[l]['pg'], fam[l][3]], NAMES4)

    def w2(l):
        return weak([V2[l]['pd'], V2[l]['pc'], V2[l]['pg']], NAMES4[:3])
    E = {}
    E['C'] = c
    E['n_rows'], E['n_cols'] = len(rows3), len(X['cols3'])
    E['n_tier1'], E['n_other'] = len(tier1), len(rows3) - len(tier1)
    E['n_scored'], E['n_unscored_tier1'], E['n_cohB'] = len(A), len(tier1) - len(A), len(B)
    Sd = [l for l in A if fam[l][0] == fam[l][0]]
    Su = [l for l in A if fam[l][0] != fam[l][0]]
    E['n_defined'], E['n_undef'] = len(Sd), len(Su)
    E['undef_rank_min'], E['undef_rank_max'] = mn(rk3[l] for l in Su), mx(rk3[l] for l in Su)
    E['undef_v2_rank_min'], E['undef_v2_rank_max'] = mn(v2rk[l] for l in Su), mx(v2rk[l] for l in Su)
    E['undef_n0'] = sum(1 for l in Su if fam[l][1] == 0)
    E['undef_n1'] = sum(1 for l in Su if fam[l][1] == 1)
    for k in (2, 3, 4):
        E[f'nrec_{k}'] = sum(1 for l in A if fam[l][1] == k)
    for ch, nm in ((-1, 'm1'), (0, 'z'), (1, 'p1')):
        E['cls_' + nm] = sum(1 for l in Sd if V2[l]['chg'] == ch)
        E['cls_all_' + nm] = sum(1 for l in A if V2[l]['chg'] == ch)
    S4 = [float(C.fx(fam[l][0], 4)) for l in Sd]                      # the table gives the score to four decimals
    for nm, key in (('S_HA', 'ha'), ('S_logP', 'logp'), ('S_pdock', 'pd'), ('S_pcont', 'pc'), ('S_pgeo', 'pg'), ('S_pcons', 'pcons')):
        E['rho_' + nm] = spearman(S4, [V2[l][key] for l in Sd])
    m4 = {l: float(C.fx(np.mean([M[(l, r)]['dG'] for r in RECS]), 3)) for l in A}     # the table gives the mean energy to three decimals
    E['rho_raw_HA'] = spearman([-m4[l] for l in A], [V2[l]['ha'] for l in A])
    E['rho_raw_logP'] = spearman([-m4[l] for l in A], [V2[l]['logp'] for l in A])
    E['rho_raw_S'] = spearman([-m4[l] for l in Sd], S4)
    for ch, nm in ((-1, 'm1'), (0, 'z'), (1, 'p1')):
        v = [m4[l] for l in A if V2[l]['chg'] == ch]
        E['dg_mean_' + nm] = sum(v) / len(v)
    E['dg_class_gap'] = abs(E['dg_mean_p1'] - E['dg_mean_m1'])
    E['neutral_share'] = E['cls_all_z'] / len(A)
    by2 = sorted(A, key=lambda l: v2rk[l])
    by3 = sorted(A, key=lambda l: rk3[l])
    for n in TOPS:
        E[f'ov_{n}'] = sum(1 for l in A if v2rk[l] <= n and rk3[l] <= n)
    top2, top3 = by2[:200], by3[:200]
    ent = [l for l in top3 if v2rk[l] > 200]
    lv = [l for l in top2 if rk3[l] > 200]
    E['n_enter'] = len(ent)
    E['enter_v2_min'], E['enter_v2_max'] = mn(v2rk[l] for l in ent), mx(v2rk[l] for l in ent)
    E['v3top200_v2_median'] = float(np.median([v2rk[l] for l in top3]))
    E['leave_v3_min'], E['leave_v3_max'] = mn(rk3[l] for l in lv), mx(rk3[l] for l in lv)
    E['leave_v3_median'] = float(np.median([rk3[l] for l in lv]))
    E['top200_pw_min'] = mn(fam[l][2] for l in top3)
    E['v2top200_pw_median'] = float(np.median([fam[l][2] for l in top2]))
    E['scored_pw_median'] = float(np.median([fam[l][2] for l in Sd]))
    E['leave_lim_mmgbsa'] = sum(1 for l in lv if 'mmgbsa' in w3(l))
    E['leave_pw_max'] = mx(fam[l][2] for l in lv)
    E['leave_pw_median'] = float(np.median([fam[l][2] for l in lv]))
    E['enter_pw_median'] = float(np.median([fam[l][2] for l in ent]))
    E['v2top50_leave200'] = sum(1 for l in by2[:50] if rk3[l] > 200)
    E['v2top12_leave200'] = sum(1 for l in by2[:12] if rk3[l] > 200)
    E['v2top50_leave500'] = sum(1 for l in by2[:50] if rk3[l] > 500)
    E['rho_v2_v3'] = E['spearman_v2_v3'] = spearman([v2rk[l] for l in A], [rk3[l] for l in A])
    E['distinct_v2'] = len({V2[l]['pcons'] for l in A})
    E['distinct_v3'] = len({X['scA'][l] for l in A})
    for lab, s2, s3 in (('t50', by2[:50], by3[:50]), ('t200', top2, top3), ('t1000', A, A)):
        for nm in NAMES4[:3]:
            E[f'lim2_{lab}_{nm}'] = sum(1 for l in s2 if nm in w2(l))
        for nm in NAMES4:
            E[f'lim3_{lab}_{nm}'] = sum(1 for l in s3 if nm in w3(l))
    E['lim3_share_1000'] = E['lim3_t1000_mmgbsa'] / len(A)
    cmin = min(V2[l]['pcons'] for l in A)
    E['tie_outside'] = sum(1 for r in tier1 if v2rk[r['ligand_id']] > 1000 and V2[r['ligand_id']]['pcons'] == cmin)
    E['tie_inside'] = sum(1 for l in A if V2[l]['pcons'] == cmin)
    for lab, sub in (('v2', top2), ('v3', top3), ('scored', A)):
        E['aggn_' + lab] = sum(1 for l in sub if R3[l]['aggregator_risk'] == 'Yes')
        E['agg_' + lab] = E['aggn_' + lab] / len(sub)
        E['cautn_' + lab] = sum(1 for l in sub if R3[l]['adpglo_verdict'] == 'CAUTION')
        E['caut_' + lab] = E['cautn_' + lab] / len(sub)
    E['agg_tier1'] = sum(1 for r in tier1 if r['aggregator_risk'] == 'Yes') / len(tier1)
    E['robust_in_top200'] = sum(1 for l in top3 if R3[l]['robust_top200_V3'] == 'Yes')
    E['robust_total'] = sum(1 for l in A if R3[l]['robust_top200_V3'] == 'Yes')
    E['robust_in_top50'] = sum(1 for l in by3[:50] if R3[l]['robust_top200_V3'] == 'Yes')
    if X['n200'] is not None:
        K = 1 + sum(1 for v in X['VR'] if v.startswith('G'))
        Mm = int(math.ceil(0.8 * K))
        E['K'], E['M'] = K, Mm
        E['n_robust'] = sum(1 for l in A if X['n200'][l] >= Mm)
    # model fit
    E['r2_min'], E['r2_max'] = min(f[2] for f in fits.values()), max(f[2] for f in fits.values())
    E['sd_min'], E['sd_max'] = min(f[1] for f in fits.values()), max(f[1] for f in fits.values())
    E['n_fit_total'] = sum(1 for l in A for r in RECS if M[(l, r)]['pocket'])
    E['n_pose_A'] = 4 * len(A)
    E['n_pose_out'] = E['n_pose_A'] - E['n_fit_total']
    gains = []
    for r in RECS:
        fit = [l for l in A if M[(l, r)]['pocket']]
        y = np.array([M[(l, r)]['dG'] for l in fit])
        ha = np.array([V2[l]['ha'] for l in fit], float)
        x1 = (ha - ha.mean()) / 10.0
        lp = np.array([V2[l]['logp'] for l in fit])
        cm = np.array([float(V2[l]['chg'] == -1) for l in fit])
        cp = np.array([float(V2[l]['chg'] == 1) for l in fit])
        one = np.ones(len(fit))

        def r2(Xd):
            beta = np.linalg.lstsq(Xd, y, rcond=None)[0]
            e = y - Xd @ beta
            return 1.0 - float(e @ e) / float(((y - y.mean()) ** 2).sum())
        gains.append(r2(np.column_stack([one, x1, x1 ** 2, lp, cm, cp])) - r2(np.column_stack([one, x1, lp, cm, cp])))
    E['quad_gain_min'], E['quad_gain_max'] = min(gains), max(gains)
    # reliability across receptors
    hv, pr = X['halves'], X['pairs']
    E['half_rho_min'], E['half_rho_max'] = min(h['spearman'] for h in hv), max(h['spearman'] for h in hv)
    E['half_sb_min'], E['half_sb_max'] = min(h['spearman_brown_full'] for h in hv), max(h['spearman_brown_full'] for h in hv)
    E['half_n'] = hv[0]['n']
    E['pair_min'], E['pair_max'] = min(v['spearman'] for v in pr.values()), max(v['spearman'] for v in pr.values())
    # random-axis baseline (full run only)
    if X['null'] is not None:
        nu = X['null']
        for n in (50, 100, 200, 500):
            E[f'null_mean_{n}'] = float(np.mean(nu['res'][n]))
            E[f'null_p5_{n}'] = float(np.percentile(nu['res'][n], 5))
            E[f'null_p95_{n}'] = float(np.percentile(nu['res'][n], 95))
            E[f'null_obs_{n}'] = nu['obs'][n]
            E[f'null_frac_{n}'] = float(np.mean(np.array(nu['res'][n]) >= nu['obs'][n]))
        E['null_lim'] = float(np.mean(nu['lim']))
        E['nperm'], E['seed'] = nu['nperm'], nu['seed']
    # sensitivity (full run only)
    if X['VR']:
        VR = X['VR']
        ov = {v: sum(1 for l in A if VR[v][1][l] <= 200 and rk3[l] <= 200) for v in VR}
        ov2 = {v: sum(1 for l in A if VR[v][1][l] <= 200 and v2rk[l] <= 200) for v in VR}
        rho_v = {v: spearman([VR[v][1][l] for l in A], [rk3[l] for l in A]) for v in VR}
        lim_v = {v: float(np.mean([1.0 if VR[v][0][l][3] <= min(V2[l]['pd'], V2[l]['pc'], V2[l]['pg']) + 1e-12 else 0.0 for l in A])) for v in VR}
        G = [v for v in VR if v.startswith('G')]
        Gf = [v for v in G if v not in ('G18', 'G19')]
        E['n_one_change'], E['n_ref'], E['n_fam_var'] = len(G), len(VR) - len(G), len(Gf)
        E['lowest2_rho_fam'] = sorted(sorted(Gf, key=lambda v: rho_v[v])[:2])
        E['leave1_ov_min'] = min(ov[v] for v in ('G10', 'G11', 'G12', 'G13'))
        E['leave1_ov_max'] = max(ov[v] for v in ('G10', 'G11', 'G12', 'G13'))
        E['fam_ov_min'], E['fam_ov_max'] = min(ov[v] for v in Gf), max(ov[v] for v in Gf)
        for k in ('G01', 'G02', 'G03', 'G04', 'G05', 'G06', 'G07', 'G08', 'G09', 'G12', 'G13', 'G15', 'G17', 'G18', 'G19', 'R1', 'R2', 'R3', 'R4'):
            E['ov200_' + k], E['ov200v2_' + k], E['lim_' + k], E['rho_' + k] = ov[k], ov2[k], lim_v[k], rho_v[k]
        for k in ('G02', 'G03', 'G13'):
            E['ndef_' + k] = sum(1 for l in A if VR[k][0][l][0] != VR[k][0][l][0])
    # the six known binders
    ctrlS, ctrlZ, cr = X['ctrlS'], X['ctrlZ'], X['cr']
    cby = {r['ligand']: r for r in cr}
    ic = [float(cby[k]['ic50_nM']) for k in CTRL_ORDER]
    E['ctrl_rho_all'] = spearman([-math.log10(x) for x in ic], [ctrlS[(k, '3.6')][0] for k in CTRL_ORDER])
    E['ctrl_rho_non'] = spearman([-math.log10(x) for x in ic], [ctrlS[(k, '3.6')][1] for k in CTRL_ORDER])
    neu = [k for k in CTRL_ORDER if int(cby[k]['net_charge']) == 0]
    sneu = [ctrlS[(k, '3.6')][0] for k in neu]
    E['ctrl_neutral'] = neu
    E['ctrl_neutral_S'] = sneu
    E['ctrl_neutral_ic'] = [float(cby[k]['ic50_nM']) for k in neu]
    E['ctrl_neutral_ic_text'] = ', '.join(f"{float(cby[k]['ic50_nM']):g}" for k in neu[:-1]) + ' and ' + f"{float(cby[neu[-1]]['ic50_nM']):g}"
    E['ctrl_neutral_reversed'] = all(sneu[i] < sneu[i + 1] for i in range(len(neu) - 1))
    E['ctrl_pall_min'] = min(ctrlS[(k, lp)][2] for k in CTRL_ORDER for lp in LPS)
    E['ctrl_pnon_min'] = min(ctrlS[(k, lp)][3] for k in CTRL_ORDER for lp in LPS)
    E['ctrl_ref_neutral'] = sum(1 for l in Sd if V2[l]['chg'] == int(cby['NVS_c3']['net_charge']))
    E['ctrl_ref_charged'] = sum(1 for l in Sd if V2[l]['chg'] == int(cby['NVS_c11']['net_charge']))
    for k in CTRL_ORDER:
        E['ctrl_S_' + k.replace('NVS_', '')] = ctrlS[(k, '3.6')][0]
    # the 24 re-docked compounds
    ws = X['ws_all']
    E['b_top200_v2'] = sum(1 for l in B if ws[l][0] <= 200)
    E['b_top200_v3'] = sum(1 for l in B if ws[l][1] <= 200)
    E['b_undef'] = sum(1 for l in B if fam[l][0] != fam[l][0])
    E['b_mmgbsa_limits'] = sum(1 for l in B if 'mmgbsa' in w3(l))
    E['b_tier3'] = sum(1 for l in B if R3[l]['tier'].startswith('3'))
    wrong = [l for l in B if R3[l]['tier'].startswith('3') and R3[l]['protonation_likely_wrong'] == 'Yes']
    E['b_tier3_wrong'] = len(wrong)
    E['b_tier3_wrong_text'] = ' and '.join(sorted(wrong))
    E['b_tier2'] = sum(1 for l in B if R3[l]['tier'].startswith('2'))
    # the plan
    plan = X['plan']
    inplan = {r['ligand_id'] for r in plan}
    E['b_in_plan'] = len(B_set & inplan)

    def support(l):
        if l not in A_set and l not in B_set:
            return 'not scored'
        if fam[l][1] < 2:
            return 'undefined'
        p = fam[l][2]
        return 'upper third' if p >= 2 / 3 else ('middle third' if p >= 1 / 3 else 'lower third')
    sup = {r['ligand_id']: support(r['ligand_id']) for r in plan}
    byc = {}
    for r in plan:
        l = r['ligand_id']
        d = byc.setdefault(r['cohort'], dict(n=0, tier1=0, scored=0, lower_third=0, undefined=0, v3_top200=0, v3_top500=0, v2_top200=0))
        d['n'] += 1
        d['tier1'] += int(R3[l]['tier'].startswith('1'))
        d['scored'] += int(l in A_set)
        d['lower_third'] += int(sup[l] == 'lower third')
        d['undefined'] += int(sup[l] == 'undefined')
        d['v3_top200'] += int(l in rk3 and rk3[l] <= 200)
        d['v3_top500'] += int(l in rk3 and rk3[l] <= 500)
        d['v2_top200'] += int(l in v2rk and v2rk[l] <= 200)
    E['_plan_by_cohort'] = byc
    E['plan_n'] = len(plan)
    E['plan_C_n'], E['plan_C_scored'] = byc['C']['n'], byc['C']['scored']
    E['plan_scored'] = sum(d['scored'] for d in byc.values())
    E['plan_not_scored'] = sum(1 for v in sup.values() if v == 'not scored')
    E['plan_lower'] = sum(1 for v in sup.values() if v == 'lower third')
    E['plan_undef'] = sum(1 for v in sup.values() if v == 'undefined')
    E['plan_upper'] = sum(1 for v in sup.values() if v == 'upper third')
    E['plan_middle'] = sum(1 for v in sup.values() if v == 'middle third')
    E['plan_C_lower'] = byc['C']['lower_third']
    E['plan_C_v3_200'], E['plan_C_v3_500'] = byc['C']['v3_top200'], byc['C']['v3_top500']
    E['plan_v3_top100'] = sum(1 for l in A if rk3[l] <= 100 and l in inplan)
    E['plan_v2_top100'] = sum(1 for l in A if v2rk[l] <= 100 and l in inplan)
    E['plan_tier1'] = sum(d['tier1'] for d in byc.values())
    E['top100_not_in_plan'] = sum(1 for l in A if rk3[l] <= 100 and l not in inplan)
    E['top100_aggr'] = sum(1 for l in A if rk3[l] <= 100 and R3[l]['aggregator_risk'] == 'Yes')
    outC = [r['ligand_id'] for r in plan if r['cohort'] == 'C' and r['ligand_id'] in rk3 and rk3[r['ligand_id']] > 200]
    E['plan_C_out'] = len(outC)
    E['plan_C_lower_and_out'] = sum(1 for r in plan if r['cohort'] == 'C' and sup[r['ligand_id']] == 'lower third' and r['ligand_id'] in rk3 and rk3[r['ligand_id']] > 200)
    return E


def stats_expected(X, E):
    """the independent version of every entry of stats.json except the descriptive ones (env, cross_checks): {key: (value, tolerance)}"""
    A, B, V2, v2rk, rk3, fam, R3, M, fits = X['A'], X['B'], X['V2'], X['v2rk'], X['rk3'], X['fam'], X['R3'], X['M'], X['fits']
    EX = {}
    EX['C'] = (X['c'], 1e-12)
    EX['n_scored'] = (len(A), 0)
    EX['n_columns'] = (len(X['cols3']), 0)
    EX['n_undefined_A'] = (E['n_undef'], 0)
    EX['n_undefined_B'] = (sum(1 for l in B if fam[l][0] != fam[l][0]), 0)
    EX['n_receptors_used_A'] = ({str(k): sum(1 for l in A if fam[l][1] == k) for k in range(5) if any(fam[l][1] == k for l in A)}, 0)
    EX['n_receptors_used_B'] = ({str(k): sum(1 for l in B if fam[l][1] == k) for k in range(5) if any(fam[l][1] == k for l in B)}, 0)
    EX['charge_classes_A'] = ({str(k): sum(1 for l in A if V2[l]['chg'] == k) for k in (-1, 0, 1)}, 0)
    EX['charge_classes_A_defined'] = ({str(k): sum(1 for l in A if V2[l]['chg'] == k and fam[l][0] == fam[l][0]) for k in (-1, 0, 1)}, 0)
    EX['overlap'] = ({str(n): E[f'ov_{n}'] for n in TOPS}, 0)
    EX['spearman_v2_v3'] = (E['spearman_v2_v3'], 1e-9)
    EX['n_enter'] = (E['n_enter'], 0)
    EX['top200_v3_v2rank_max'] = (mx(v2rk[l] for l in A if rk3[l] <= 200), 0)
    EX['top200_v3_v2rank_median'] = (E['v3top200_v2_median'], 1e-9)
    EX['gbsa_limits_top200'] = (E['lim3_t200_mmgbsa'], 0)
    EX['gbsa_limits_top50'] = (E['lim3_t50_mmgbsa'], 0)
    EX['distinct_p_cons_V2_scored'] = (E['distinct_v2'], 0)
    EX['distinct_p_cons_V3_scored'] = (E['distinct_v3'], 0)
    EX['cohort_C_in_v3_top200'] = (E['plan_C_v3_200'], 0)
    EX['v2_top100_in_plan'] = (E['plan_v2_top100'], 0)
    EX['v3_top100_in_plan'] = (E['plan_v3_top100'], 0)
    for lab, sub in (('v2_top200', sorted(A, key=lambda l: v2rk[l])[:200]), ('v3_top200', sorted(A, key=lambda l: rk3[l])[:200]), ('scored', A)):
        EX['share_aggregator_' + lab] = (sum(1 for l in sub if R3[l]['aggregator_risk'] == 'Yes') / len(sub), 1e-12)
        EX['share_verdict_' + lab] = (sum(1 for l in sub if R3[l]['adpglo_verdict'] == 'CAUTION') / len(sub), 1e-12)
    w = {}
    for l in A:
        k = '+'.join(weak([V2[l]['pd'], V2[l]['pc'], V2[l]['pg']], NAMES4[:3]))
        w[k] = w.get(k, 0) + 1
    EX['weakest_v2'] = (w, 0)
    w = {}
    for l in A:
        k = '+'.join(weak([V2[l]['pd'], V2[l]['pc'], V2[l]['pg'], fam[l][3]], NAMES4))
        w[k] = w.get(k, 0) + 1
    EX['weakest_v3'] = (w, 0)
    EX['halves'] = (X['halves'], 1e-9)
    EX['receptor_pair_rho_z'] = (X['pairs'], 1e-9)
    EX['sizes'] = ({k: os.path.getsize(os.path.join(X['F'], k)) for k in ('ranking_consensus.csv', 'ranking_consensus_tier1_clean.sdf', 'ranking_consensus_tier2_tier3.sdf')}, 0)
    EX['plan'] = (dict(by_cohort=E['_plan_by_cohort'], n=E['plan_n'], scored=E['plan_scored'], lower_third=E['plan_lower'], undefined=E['plan_undef'], not_scored=E['plan_not_scored']), 0)
    # model fit (rounded to six decimals in stats.json)
    EX['fit'] = ([dict(b0=fits[r][0][0], b1=fits[r][0][1], b2=fits[r][0][2], b3=fits[r][0][3], b4=fits[r][0][4], model='1+HA+logP+charge', n_fit=sum(1 for l in A if M[(l, r)]['pocket']), r2=fits[r][2],
                       resid_sd=fits[r][1], receptor=r) for r in RECS], 2e-6)
    if X['null'] is not None:
        nu = X['null']
        d = {str(n): dict(mean=E[f'null_mean_{n}'], p5=E[f'null_p5_{n}'], p95=E[f'null_p95_{n}'], observed=nu['obs'][n], frac_ge_observed=E[f'null_frac_{n}'], mean_with_V3=float(np.mean(nu['res3'][n])))
             for n in (50, 100, 200, 500)}
        d['limiting_share_random'] = E['null_lim']
        EX['null'] = (d, 1e-9)
    if X['n200'] is not None:
        EX['variants'] = (dict(K=E['K'], M=E['M'], n_robust_top200=E['n_robust'], robust_in_V3_top200=sum(1 for l in A if rk3[l] <= 200 and X['n200'][l] >= E['M'])), 0)
    # the six known binders (rounded to four decimals)
    ctrlS, ctrlZ, cr = X['ctrlS'], X['ctrlZ'], X['cr']
    recs = []
    for r in cr:
        k = r['ligand']
        d = {'ligand': k, 'ic50_nM': float(r['ic50_nM']), 'heavy_atoms': int(r['heavy_atoms']), 'net_charge': int(r['net_charge']), 'own_series_receptors': r['own_series_receptors'],
             'n_reference_same_charge': sum(1 for l in A if fam[l][0] == fam[l][0] and V2[l]['chg'] == int(r['net_charge'])),
             'dG_mean4': float(np.mean([float(r['dG_' + rc]) for rc in RECS]))}
        for rc in RECS:
            d['dG_' + rc] = float(r['dG_' + rc])
            d['z_' + rc] = ctrlZ[(k, '3.6')][rc]
        for lp in LPS:
            d['S_all_logP' + lp], d['S_noncognate_logP' + lp] = ctrlS[(k, lp)][0], ctrlS[(k, lp)][1]
            d['p_within_all_logP' + lp], d['p_within_noncognate_logP' + lp] = ctrlS[(k, lp)][2], ctrlS[(k, lp)][3]
        recs.append(d)
    EX['controls'] = (recs, 1.5e-4)
    # the 24 re-docked compounds (rounded to four decimals), in the order of the file (by V3 position)
    ws = X['ws_all']
    cb = []
    for l in sorted(B, key=lambda l: ws[l][1]):
        q = [V2[l]['pd'], V2[l]['pc'], V2[l]['pg'], fam[l][3]]
        cb.append({'gbsa_dG_mean4': float(np.mean([M[(l, r)]['dG'] for r in RECS])), 'gbsa_n_receptors_used': fam[l][1], 'gbsa_score': fam[l][0], 'ligand_id': l, 'net_charge': V2[l]['chg'],
                   'p_cons_V2': V2[l]['pcons'], 'p_cons_V3': round(min(q), 12), 'p_gbsa': fam[l][3], 'p_gbsa_within_class': fam[l][2], 'tier': R3[l]['tier'],
                   'weakest_V3': '+'.join(weak(q, NAMES4)), 'would_sit_V2': ws[l][0], 'would_sit_V3': ws[l][1]})
    EX['cohort_B'] = (cb, 1.5e-4)
    return EX


# ------------------------------------------------------------------------------------------------ I: the viewer (filter_viewer.html)
INT_RE = re.compile(r'^-?\d+$')
FLT_RE = re.compile(r'^-?\d+\.\d+$')
# Constructs that would load something from outside the page, send something out, or run text as code. They are searched (lower case) in the text of the page outside its data block.
VIEWER_BANNED = ['http:', 'https:', 'ftp:', 'src=', '@import', 'fetch(', 'xmlhttprequest', 'websocket', 'sendbeacon', 'eventsource', '<link', '<img', '<iframe', '<frame', '<embed', '<object',
                 '<audio', '<video', '<source', '<base', '<form', 'http-equiv', 'new image', 'new worker', 'new sharedworker', 'importscripts', 'import(', 'eval(', 'new function',
                 'document.write', 'window.open', 'window.location', 'document.location', 'location.href', 'location.assign', 'location.replace', 'location=', 'cookie', 'localstorage',
                 'sessionstorage', 'indexeddb', 'postmessage', 'navigator.']
VIEWER_BANNER = ['Exploratory. The MM-GBSA family has not been validated', 'could not show that its energies rank the potency of six known binders',
                 'No ranking here has been tested against an assay result']
VIEWER_DERIVED = {'alerts'}         # a column of the page that is computed in the page (the number of alerts of a row), not a column of the table


def js_fixed(v, d):
    """what Number.prototype.toFixed(d) writes: the exact value of the number rounded to d decimals, a tie going to the larger magnitude; -0 is written without a sign"""
    from decimal import Decimal, ROUND_HALF_UP
    if v == 0:
        v = 0.0
    q = Decimal(abs(v)).quantize(Decimal(1).scaleb(-d), rounding=ROUND_HALF_UP)
    return ('-' if v < 0 else '') + format(q, 'f')


def page_text(c, v, yn, dec, rep):
    """the text the page writes for a stored value (cellText of the template), computed here by a second implementation"""
    if v is None:
        return ''
    if c in yn:
        return 'Yes' if v == 1 else 'No'
    if c in dec:
        return js_fixed(v, dec[c])
    if c in rep:
        if float(v).is_integer():
            return js_fixed(v, 1)
        if not 1e-4 <= abs(v) < 1e15:
            return '(outside the range in which String(x) and repr(x) agree)'
        return repr(float(v))
    return str(v)


def run_viewer(F, V2F):
    cols3, rows3 = read_csv(os.path.join(F, 'ranking_consensus.csv'))
    vh = tp = ''
    hd = None
    i0 = j0 = 0
    with guard('I1'):
        with open(os.path.join(F, 'filter_viewer.html'), 'rb') as fh:
            vh = fh.read().decode('utf-8')
        with open(os.path.join(F, 'scripts', 'viewer_template_v3.html'), 'rb') as fh:
            tp = fh.read().decode('utf-8')
        key = 'const DATA = '
        assert vh.count(key) == 1 and tp.count(key + '/*DATA*/null;') == 1, 'the data block is not found exactly once'
        i0 = vh.index(key) + len(key)
        hd, j0 = json.JSONDecoder().raw_decode(vh, i0)
        outside = vh[:i0] + '/*DATA*/null' + vh[j0:]
        first = next((i for i, (x, y) in enumerate(zip(outside, tp)) if x != y), None)
        check('I1 filter_viewer.html is scripts/viewer_template_v3.html with the data block filled in: the text outside the block is identical to the template', outside == tp,
              f'{len(outside)} and {len(tp)} characters; first difference at character {first}')
    with guard('I2'):
        yn, dec, rep = set(hd['yn']), dict(hd['dec']), set(hd['repr'])
        csv_yn = {c for c in cols3 if any(r[c] for r in rows3) and all(r[c] in ('', 'Yes', 'No') for r in rows3)}
        probs = []
        if hd['cols'] != cols3:
            probs.append('column names or order')
        if len(hd['rows']) != len(rows3):
            probs.append(f'{len(hd["rows"])} rows in the page, {len(rows3)} in the CSV')
        if yn != csv_yn:
            probs.append(f'yes/no columns differ: {sorted(yn ^ csv_yn)[:3]}')
        types = {c: set() for c in cols3}
        nbad = 0
        for r, jr in zip(rows3, hd['rows']):
            if len(jr) != len(cols3):
                nbad += 1
                continue
            for c, v in zip(cols3, jr):
                t = r[c]
                if t == '':
                    ok = v is None
                elif c in yn:
                    ok = type(v) is int and v == (1 if t == 'Yes' else 0)
                elif c in dec or c in rep:
                    ok = type(v) is float and v == float(t)
                else:
                    ok = (type(v) is int and str(v) == t) or (type(v) is str and v == t)
                    if v is not None:
                        types[c].add(type(v).__name__)
                if not (ok and page_text(c, v, yn, dec, rep) == t):
                    nbad += 1
                    if nbad <= 3:
                        probs.append(f'{r["ligand_id"]} {c}: page holds {v!r}, CSV has {t!r}')
        mixed = [c for c, ts in types.items() if len(ts) > 1]
        numeric_text = [c for c in cols3 if 'str' in types[c] and c != 'ligand_id' and all(FLT_RE.match(r[c]) or INT_RE.match(r[c]) for r in rows3 if r[c] != '')]
        if mixed:
            probs.append(f'columns of mixed type: {mixed[:3]}')
        if numeric_text:
            probs.append(f'numbers held as text: {numeric_text[:3]}')
        check(f'I2 the table inside the page equals ranking_consensus.csv: {len(rows3)} rows x {len(cols3)} columns, the same names and order, every empty cell empty, Yes/No as 1/0, every number equal to the number of the CSV '
              'and written by the page rules (fixed decimals or the shortest repr) as the CSV text, no column of mixed type, no number held as text', not probs and nbad == 0, f'{nbad} cells differ; {probs[:3]}')
    with guard('I3'):
        with open(os.path.join(F, 'stats.json'), encoding='utf-8') as fh:
            st = json.load(fh)
        d2 = {r['column']: r for r in read_csv(os.path.join(V2F, 'column_dictionary.csv'))[1]}
        m2 = re.search(r'Number of the (\d+) rankings', d2['n_variants_top200']['meaning'])
        exp = {'k3': int(st['variants']['K']), 'm3': int(st['variants']['M']), 'k2': int(m2.group(1)), 'C': float(st['C'])}
        mx3 = max(int(r['n_gbsa_variants_top200']) for r in rows3 if r['n_gbsa_variants_top200'] != '')
        mx2 = max(int(r['n_variants_top200']) for r in rows3 if r['n_variants_top200'] != '')
        check('I3 the figures in the header of the page (rankings of V3 and the threshold, rankings of V2, the constant C) equal stats.json and the V2 dictionary, and the stability columns of the table are consistent with them',
              hd['meta'] == exp and mx3 <= exp['k3'] and mx2 <= exp['k2'], f'page {hd["meta"]}, expected {exp}; largest stability counts {mx3} and {mx2}')
    with guard('I4'):
        outside = vh[:i0] + vh[j0:]
        low = outside.lower()
        found = [b for b in VIEWER_BANNED if b in low]
        if re.search(r'(?<![a-z0-9_.])url\(', low):
            found.append('url(')
        dat = vh[i0:j0]
        check('I4 the page asks for nothing outside itself and runs no text as code: none of the constructs that load, send or evaluate (URLs, link, script source, image, frame, fetch, XMLHttpRequest, eval, ...) '
              'occurs outside the data block; one <script> and one </script>; the data block holds no "<"', not found and vh.count('<script>') == 1 and vh.count('<script') == 1 and vh.count('</script>') == 1
              and '<' not in dat and len(dat) > 1000000, f'found {found}; {vh.count("<script")} script tags; "<" in the data block: {"<" in dat}')
    with guard('I5'):
        pair = r"\['([A-Za-z_][A-Za-z0-9_]*)','([^']*)'\]"
        names = set(re.findall(r'\bix\.([A-Za-z_][A-Za-z0-9_]*)', tp)) | set(re.findall(r"\bk:'([A-Za-z_][A-Za-z0-9_]*)'", tp))
        names -= VIEWER_DERIVED
        need = re.findall(r"'([^']+)'", re.search(r'const NEED = \[([^\]]*)\]', tp).group(1))
        nf = re.findall(r"\['([A-Za-z_][A-Za-z0-9_]*)','(?:ge|le|dn)'\]", tp)
        fl = re.findall(pair, re.search(r'const FLAGS = \[(.*?)\];', tp, re.S).group(1))
        pk = re.findall(pair, re.search(r'const PK = \[(.*?)\]\.concat', tp, re.S).group(1))
        short = re.findall(r'([a-z_0-9]+):\'', re.search(r'const SHORT = \{(.*?)\};', tp, re.S).group(1))
        used = names | set(need) | set(nf) | {a for a, b in fl} | {a for a, b in pk} | set(short)
        miss = sorted(used - set(cols3))
        check('I5 every column the page names (the columns it reads, its filters, flags, pose selectors and sort keys) is a column of ranking_consensus.csv',
              not miss and len(names) >= 55 and len(need) >= 50 and len(nf) >= 20 and len(fl) >= 15 and len(pk) >= 10 and len(short) >= 10, f'missing {miss[:4]}; found {len(names)}, {len(need)}, {len(nf)}, {len(fl)}, {len(pk)}, {len(short)} names')
    with guard('I6'):
        check('I6 the status banner of the page is intact: it says the MM-GBSA family is exploratory and not validated, that Job 5 could not show that the energies rank the potency of six known binders, '
              'that no ranking has been tested against an assay result', all(b in vh[:i0] for b in VIEWER_BANNER), str([b for b in VIEWER_BANNER if b not in vh[:i0]]))


def run(a):
    F, V2F, J5 = a.folder, a.v2_folder, a.job5

    # ---------------------------------------------------------------- A: files and hashes
    man = C.parse_manifest(os.path.join(F, 'MANIFEST.sha256'))
    onfs = []
    for root, dirs, files in os.walk(F):
        dirs[:] = [d for d in dirs if d != '__pycache__']
        for f in files:
            rel = os.path.relpath(os.path.join(root, f), F).replace(os.sep, '/')
            if rel not in ('MANIFEST.sha256', 'FREEZE.txt'):
                onfs.append(rel)
    check('A1 MANIFEST lists exactly the files of the folder', set(onfs) == set(man), f'missing {sorted(set(onfs) - set(man))[:3]}, extra {sorted(set(man) - set(onfs))[:3]}')
    bad = [r for r in onfs if r in man and C.sha256_file(os.path.join(F, *r.split('/'))) != man[r]]
    check('A2 every file equals its SHA-256 in MANIFEST.sha256', not bad, f'differing: {bad[:3]}')
    srcs, src_bytes, src_note = {}, {}, {}
    for line in open(os.path.join(F, 'inputs/SOURCE_FILES_SHA256.txt'), encoding='utf-8'):
        if line.startswith('#') or not line.strip():
            continue
        h, rest = line.rstrip('\n').split('  ', 1)
        parts = rest.split('  ')
        tag = parts[0]
        srcs[tag] = h
        src_bytes[tag] = int(parts[1].split()[0])
        src_note[tag] = parts[2].strip()
    bad = []
    for tag, h in srcs.items():
        src, rel = tag.split(':', 1)
        p = os.path.join(V2F if src == 'V2' else J5, *rel.split('/'))
        if C.sha256_file(p) != h:
            bad.append(tag)
    check('A3 the listed V2 and Job 5 source files still have the recorded SHA-256', not bad and len(srcs) == 14, f'{len(srcs)} sources; differing: {bad}')
    j5man = C.parse_manifest(os.path.join(J5, 'MANIFEST.sha256'))
    bad = [t for t, h in srcs.items() if t.startswith('Job5:') and j5man.get(t.split(':', 1)[1]) != h]
    check('A4 the Job 5 sources equal the entries of the Job 5 MANIFEST.sha256', not bad, str(bad))
    bad = []
    for t in srcs:
        if t.startswith('Job5:'):
            rel = t.split(':', 1)[1]
            cp = os.path.join(F, 'inputs/job5', rel.replace('/', '__'))
            if not os.path.exists(cp) or C.sha256_file(cp) != srcs[t]:
                bad.append(rel)
    check('A5 inputs/job5 holds byte-identical copies of the Job 5 files used', not bad, str(bad))
    with guard('A6'):
        v2man = C.parse_manifest(os.path.join(V2F, 'MANIFEST.sha256'))
        bad = []
        for t, h in srcs.items():
            s_, rel = t.split(':', 1)
            p_ = os.path.join(V2F if s_ == 'V2' else J5, *rel.split('/'))
            if os.path.getsize(p_) != src_bytes[t]:
                bad.append((t, 'bytes'))
            if (v2man if s_ == 'V2' else j5man).get(rel) != h:
                bad.append((t, 'manifest'))
            if src_note[t] != ('matches the V2 MANIFEST.sha256' if s_ == 'V2' else 'matches the Job 5 MANIFEST.sha256'):
                bad.append((t, 'note'))
        check('A6 inputs/SOURCE_FILES_SHA256.txt: the recorded byte counts equal the sizes of the source files, and each source equals the entry of the MANIFEST.sha256 of its own folder, as the line says', not bad and len(srcs) == 14, str(bad[:3]))
    with guard('A7'):
        pairs_ = [('receptor_to_4zloA_transform.json', 'receptor_to_4zloA_transform.json'), ('plan_impact/cohort_assignment_DRAFT_V2_copy.csv', 'inputs/cohort_assignment_DRAFT.csv')]
        bad = [p_ for p_, q_ in pairs_ if C.sha256_file(os.path.join(F, *p_.split('/'))) != C.sha256_file(os.path.join(V2F, *q_.split('/')))]
        check('A7 the V2 files carried unchanged (receptor_to_4zloA_transform.json, the copy of the plan) are byte-identical to the V2 files', not bad, str(bad))

    # ---------------------------------------------------------------- B: the table
    cols3, rows3 = read_csv(os.path.join(F, 'ranking_consensus.csv'))
    cols2, rows2 = read_csv(os.path.join(V2F, 'ranking_consensus.csv'))
    check('B1 6,996 rows, unique ligand_id, 132 columns, no duplicate column names', len(rows3) == 6996 and len({r['ligand_id'] for r in rows3}) == 6996 and len(cols3) == 132 and len(set(cols3)) == 132,
          f'{len(rows3)} rows, {len(cols3)} columns')
    R3 = {r['ligand_id']: r for r in rows3}
    R2 = {r['ligand_id']: r for r in rows2}
    check('B2 same compounds as V2', set(R3) == set(R2))
    bad = [(l, k) for l in R2 for k in cols2 if R3[l][k] != R2[l][k]]
    check('B3 all 103 V2 columns are carried unchanged, cell by cell (6,996 x 103 = 720,588 cells)', not bad and all(k in cols3 for k in cols2), f'differing cells: {bad[:3]}')
    tier1 = [r for r in rows3 if r['tier'].startswith('1')]
    check('B4 tier 1 first, then the others; rank_V3 = file position', all(r['tier'].startswith('1') for r in rows3[:5011]) and not any(r['tier'].startswith('1') for r in rows3[5011:])
          and [int(r['rank_V3']) for r in rows3] == list(range(1, 6997)))
    rk3 = {r['ligand_id']: int(r['rank_consensus_clean_V3']) for r in tier1}
    check('B5 rank_consensus_clean_V3 is 1..5011 in file order and empty outside tier 1', [rk3[r['ligand_id']] for r in tier1] == list(range(1, 5012))
          and all(r['rank_consensus_clean_V3'] == '' and r['top_pct_clean_V3'] == '' and r['rank_band_V3'] == '' and r['rank_change_V3_vs_V2'] == '' for r in rows3[5011:]))
    v2rk = {r['ligand_id']: int(r['rank_consensus_clean']) for r in rows2 if r['rank_consensus_clean'] != ''}
    A = sorted([l for l in v2rk if v2rk[l] <= 1000], key=lambda l: v2rk[l])
    check('B6 V3 ranks 1-1000 are exactly the V2 top 1000; ranks 1001-5011 equal V2', {l for l in rk3 if rk3[l] <= 1000} == set(A) and all(rk3[l] == v2rk[l] for l in rk3 if v2rk[l] > 1000))
    bad = []
    for l, k in rk3.items():
        r = R3[l]
        if r['top_pct_clean_V3'] != C.fx(float(np.round(100 * k / 5011, 2)), 2) or r['rank_band_V3'] != C.band_of(k) or r['rank_change_V3_vs_V2'] != str(v2rk[l] - k):
            bad.append(l)
    check('B7 top_pct_clean_V3, rank_band_V3 and rank_change_V3_vs_V2 follow from the ranks', not bad, str(bad[:3]))
    cdc, cdr = read_csv(os.path.join(F, 'column_dictionary.csv'))
    ok = [r['column'] for r in cdr] == cols3
    cnt_ok = True
    for r in cdr:
        vals = [x[r['column']] for x in rows3]
        ne = sum(1 for v in vals if v != '')
        ny = sum(1 for v in vals if v == 'Yes') if set(v for v in vals if v != '') <= {'Yes', 'No'} and ne else ''
        if int(r['n_nonempty']) != ne or str(r['n_yes']) != str(ny):
            cnt_ok = False
    check('B8 column_dictionary.csv lists the columns in order with correct counts', ok and cnt_ok)
    with guard('B9'):
        d2 = {r['column']: r for r in read_csv(os.path.join(V2F, 'column_dictionary.csv'))[1]}
        bad = []
        for r in cdr:
            k = r['column']
            if not r['group'] or not r['meaning']:
                bad.append((k, 'empty'))
            if k in d2:
                v = d2[k]
                if not r['meaning'].endswith(v['meaning']) or not (r['group'] == v['group'] or (v['group'] == 'ranking' and r['group'] == 'ranking V2')) or (r['meaning'] == v['meaning'] and r['group'] != v['group']):
                    bad.append((k, 'differs from V2'))
        check('B9 column_dictionary.csv: the 103 V2 columns keep the V2 meaning (a note may precede it) and group; every column has a group and a meaning', not bad and all(k in {r['column'] for r in cdr} for k in d2), str(bad[:3]))

    # ---------------------------------------------------------------- C: the family, recomputed
    mrows = list(csv.DictReader(open(os.path.join(J5, '05_analysis/MMGBSA_master_per_pose.csv'), newline='')))
    i5 = {r['ligand_id']: r for r in csv.DictReader(open(os.path.join(J5, '09_igb5_full/MMGBSA_per_compound_igb2_vs_igb5.csv'), newline=''))}
    M = {}
    for r in mrows:
        M[(r['ligand_id'], r['receptor'])] = dict(dG=float(r['GB_delta_TOTAL']), dG5=float(i5[r['ligand_id']]['dG_igb5_' + r['receptor']]), pocket=(r['pose_in_pocket'] == 'Yes'), cohort=r['cohort'], vina=float(r['pose_vina_score']))
    check('C1 4,096 complexes, 1,024 compounds x 4 receptors', len(M) == 4096 and len({k[0] for k in M}) == 1024)
    V2 = {}
    for l, r in R2.items():
        V2[l] = dict(ha=int(r['n_heavy_atoms']), logp=float(r['logP']), chg=int(r['net_charge_docked_state']), pd=float(r['p_dock']), pc=float(r['p_cont']), pg=float(r['p_geo']),
                     pcons=float(r['p_cons']))
    Bset = sorted({k[0] for k in M} - set(A))
    check('C2 the 24 other scored compounds are those with a protonation_v2_update', len(Bset) == 24 and set(Bset) == {l for l, r in R2.items() if r['protonation_v2_update'] != ''})
    c = min(V2[l]['pcons'] for l in A)
    check('C3 C = lowest p_cons of the scored set = 0.503093194971', abs(c - 0.503093194971) < 1e-12, repr(c))
    PRIMARY = dict(igb=2, pocket='in_pocket', min_receptors=2, terms=('HA', 'logP', 'charge'), receptors=tuple(RECS), agg='mean', class_rank=True, scale='map_c', combine='min')
    fam = indep_family(M, V2, A, Bset, PRIMARY, c)
    bad = []
    for l in A + Bset:
        r = R3[l]
        S, n, pw, pgb = fam[l]
        exp = {'gbsa_n_receptors_used': str(n), 'gbsa_score': C.fx(S, 4) if S == S else '', 'p_gbsa_within_class': C.fe(pw), 'p_gbsa': C.fe(pgb)}
        for k, v in exp.items():
            if r[k] != v:
                bad.append((l, k, r[k], v))
    check('C4 n receptors, gbsa_score, p_gbsa_within_class and p_gbsa of all 1,024 compounds equal the independent recomputation', not bad, str(bad[:3]))
    bad = []
    for l in A + Bset:
        for rc in RECS:
            m = M[(l, rc)]
            if R3[l]['gbsa_dG_' + rc] != C.fx(m['dG'], 3) or R3[l]['gbsa_pocket_' + rc] != C.yn(m['pocket']):
                bad.append((l, rc))
        if R3[l]['gbsa_dG_mean4'] != C.fx(np.mean([M[(l, rc)]['dG'] for rc in RECS]), 3) or R3[l]['gbsa_dG_mean4_igb5'] != C.fx(np.mean([M[(l, rc)]['dG5'] for rc in RECS]), 3):
            bad.append((l, 'mean'))
    check('C5 gbsa_dG_*, gbsa_pocket_* and the means equal the Job 5 per-pose table', not bad, str(bad[:3]))
    fam5 = indep_family(M, V2, A, Bset, dict(PRIMARY, igb=5), c)
    bad = [l for l in A + Bset if R3[l]['p_gbsa_igb5'] != C.fe(fam5[l][3])]
    check('C6 p_gbsa_igb5 equals the independent recomputation with the igb=5 energies', not bad, str(bad[:3]))
    # per-receptor z in the CSV
    rkA, scA = indep_rank(V2, fam, A, 'min')
    bad = [l for l in A if rk3[l] != rkA[l]]
    check('C7 the V3 order of the scored set (key p_cons_V3, p_geo, p_cont, p_dock, p_gbsa, ligand_id) equals the independent sort', not bad, str(bad[:3]))
    bad = [l for l in A if R3[l]['p_cons_V3'] != C.fe(scA[l])]
    check('C8 p_cons_V3 = min of the four families for the 1,000 scored compounds', not bad, str(bad[:3]))
    names = ['docking', 'contacts', 'pose', 'mmgbsa']
    bad = []
    for l in A + Bset:
        q = [V2[l]['pd'], V2[l]['pc'], V2[l]['pg'], fam[l][3]]
        w = '+'.join(n for n, v in zip(names, q) if v <= min(q) + 1e-12)
        if R3[l]['weakest_axis_V3'] != w:
            bad.append((l, R3[l]['weakest_axis_V3'], w))
    check('C9 weakest_axis_V3 names the family at the minimum', not bad, str(bad[:3]))
    bad = [l for l in R3 if l not in set(A) | set(Bset) and (R3[l]['p_cons_V3'] != R3[l]['p_cons'] or R3[l]['weakest_axis_V3'] != R3[l]['weakest_axis'] or R3[l]['gbsa_status'] != 'not scored')]
    check('C10 every compound without an MM-GBSA energy keeps its V2 p_cons and weakest_axis', not bad, str(bad[:3]))
    with guard('C10b'):
        full_cols = ['p_gbsa', 'p_gbsa_within_class', 'gbsa_n_receptors_used', 'gbsa_dG_mean4', 'gbsa_dG_mean4_igb5', 'p_gbsa_igb5'] + [f'gbsa_dG_{r_}' for r_ in RECS] + [f'gbsa_pocket_{r_}' for r_ in RECS]
        opt_cols = ['gbsa_score'] + [f'gbsa_z_{r_}' for r_ in RECS]
        bad = []
        for l, r in R3.items():
            exp_status = 'scored' if l in set(A) else ('scored (V2 re-docked state; outside tier 1)' if l in set(Bset) else 'not scored')
            if r['gbsa_status'] != exp_status:
                bad.append((l, 'gbsa_status'))
            if exp_status == 'not scored' and any(r[k] != '' for k in full_cols + opt_cols):
                bad.append((l, 'a gbsa column is not empty'))
            if exp_status != 'not scored' and any(r[k] == '' for k in full_cols):
                bad.append((l, 'a gbsa column is empty'))
        check('C10b gbsa_status is scored / scored (V2 re-docked state; outside tier 1) / not scored exactly for the 1,000 / 24 / other compounds; every gbsa column is empty for the not-scored ones and filled for the scored ones', not bad, str(bad[:3]))
    bad = [l for l in Bset if R3[l]['rank_consensus_clean_V3'] != '' or R3[l]['tier'].startswith('1')]
    check('C11 the 24 re-docked V2 compounds stay outside tier 1', not bad)
    # the p_cons of the 24
    bad = []
    for l in Bset:
        q = [V2[l]['pd'], V2[l]['pc'], V2[l]['pg'], fam[l][3]]
        if R3[l]['p_cons_V3'] != C.fe(round(min(q), 12)):
            bad.append(l)
    check('C12 p_cons_V3 of the 24 re-docked V2 compounds', not bad, str(bad))
    # the per-pose z in mmgbsa/gbsa_per_pose.csv and the model fit
    pc_, pr_ = read_csv(os.path.join(F, 'mmgbsa/gbsa_per_pose.csv'))
    pp = {(r['ligand_id'], r['receptor']): r for r in pr_}
    # recompute z by the same method
    zz = {}
    fits = {}
    for r in RECS:
        fit = [l for l in A if M[(l, r)]['pocket']]
        X = np.array([[1.0, V2[l]['ha'], V2[l]['logp'], float(V2[l]['chg'] == -1), float(V2[l]['chg'] == 1)] for l in fit])
        y = np.array([M[(l, r)]['dG'] for l in fit])
        b = np.linalg.solve(X.T @ X, X.T @ y)
        e = y - X @ b
        sd = math.sqrt(float((e ** 2).mean()))
        fits[r] = (b, sd, 1 - float((e ** 2).mean()) / float(y.var()))
        for l in A + Bset:
            if M[(l, r)]['pocket']:
                zz[(l, r)] = (M[(l, r)]['dG'] - float(np.array([1.0, V2[l]['ha'], V2[l]['logp'], float(V2[l]['chg'] == -1), float(V2[l]['chg'] == 1)]) @ b)) / sd
    bad = []
    for (l, r), z in zz.items():
        if abs(float(pp[(l, r)]['z']) - z) > 6e-6 or R3[l]['gbsa_z_' + r] != C.fx(z, 4):
            bad.append((l, r))
    for k, rr in pp.items():
        if (k not in zz) != (rr['eligible'] == 'No') or (k not in zz and (rr['z'] != '' or R3[k[0]]['gbsa_z_' + k[1]] != '')):
            bad.append(k)
    check('C13 per-receptor z-scores (CSV and mmgbsa/gbsa_per_pose.csv) equal the independent fit; none for poses outside the pocket', not bad and len(pp) == 4096, str(bad[:3]))
    with guard('C13b'):
        bad = []
        if [(r_['ligand_id'], r_['receptor']) for r_ in pr_] != sorted(M, key=lambda k: (M[k]['cohort'], k[0], k[1])):
            bad.append('row order (cohort, ligand_id, receptor)')
        for (l, rc), m in M.items():
            r = pp[(l, rc)]
            x = np.array([1.0, V2[l]['ha'], V2[l]['logp'], float(V2[l]['chg'] == -1), float(V2[l]['chg'] == 1)])
            fitted = float(x @ fits[rc][0])
            yn_ = 'Yes' if m['pocket'] else 'No'
            ok_ = (r['cohort'] == m['cohort'] and r['pose_in_pocket'] == yn_ and r['eligible'] == yn_ and abs(float(r['pose_vina_score']) - m['vina']) < 1e-9
                   and abs(float(r['dG_igb2']) - m['dG']) <= 5.01e-5 and abs(float(r['dG_igb5']) - m['dG5']) <= 5.01e-5 and int(r['n_heavy_atoms']) == V2[l]['ha']
                   and abs(float(r['logP']) - V2[l]['logp']) < 1e-9 and int(r['net_charge']) == V2[l]['chg'] and abs(float(r['fitted_dG']) - fitted) <= 6e-5)
            if not ok_:
                bad.append((l, rc))
        check('C13b mmgbsa/gbsa_per_pose.csv: every column of the 4,096 rows (cohort, pocket flag, Vina score, both energies, heavy atoms, logP, charge, fitted energy, eligibility) equals the Job 5 / V2 value or the independent fit; rows in order',
              not bad and pc_ == ['ligand_id', 'receptor', 'cohort', 'pose_in_pocket', 'pose_vina_score', 'dG_igb2', 'dG_igb5', 'n_heavy_atoms', 'logP', 'net_charge', 'fitted_dG', 'eligible', 'z'], str(bad[:3]))
    fc, fr = read_csv(os.path.join(F, 'mmgbsa/gbsa_model_fit.csv'))
    bad = []
    for r in fr:
        b, sd, r2 = fits[r['receptor']]
        got = [float(r['intercept']), float(r['per_heavy_atom']), float(r['per_logP_unit']), float(r['charge_minus1_offset']), float(r['charge_plus1_offset'])]
        if max(abs(x - y) for x, y in zip(got, b)) > 2e-6 or abs(float(r['resid_sd']) - sd) > 2e-6 or abs(float(r['r2']) - r2) > 2e-6 \
                or int(r['poses_fitted']) != sum(1 for l in A if M[(l, r['receptor'])]['pocket']) or r['model'] != '1+HA+logP+charge':
            bad.append(r['receptor'])
    check('C14 mmgbsa/gbsa_model_fit.csv equals the independent fit (coefficients, residual SD, R^2, number of poses fitted) for the four receptors in order', not bad and [r['receptor'] for r in fr] == RECS, str(bad))
    # the fit summary quoted: eligible-pose counts
    # would-sit positions of the 24
    cb_c, cb_r = read_csv(os.path.join(F, 'V2_vs_V3/cohort_B_24_V2_state.csv'))
    t1ids = [r['ligand_id'] for r in tier1]
    A_set = set(A)

    def key4(t):
        return (V2[t]['pcons'], V2[t]['pg'], V2[t]['pc'], V2[t]['pd'])

    def key5(t):
        return (scA[t], V2[t]['pg'], V2[t]['pc'], V2[t]['pd'], fam[t][3])
    bad = []
    ws_all = {}
    for r in cb_r:
        l = r['ligand_id']
        ws2 = 1 + sum(1 for t in t1ids if key4(t) > key4(l))
        s3 = round(min(V2[l]['pd'], V2[l]['pc'], V2[l]['pg'], fam[l][3]), 12)
        k5 = (s3, V2[l]['pg'], V2[l]['pc'], V2[l]['pd'], fam[l][3])
        # a scored compound is compared on all five keys, a compound without an MM-GBSA energy on its four V2 keys; no ligand_id tie-break (as in V2, section 0.2)
        ahead = sum(1 for t in t1ids if (key5(t) > k5 if t in A_set else key4(t) > k5[:4]))
        ws3 = ahead + 1
        ws_all[l] = (ws2, ws3)
        if int(r['would_sit_V2']) != ws2 or int(r['would_sit_V3']) != ws3 or abs(float(r['p_cons_V3']) - s3) > 1e-12:
            bad.append((l, r['would_sit_V2'], ws2, r['would_sit_V3'], ws3))
    check('C15 would-sit positions of the 24 (V2 and V3) equal the independent count', not bad and len(cb_r) == 24, str(bad[:3]))
    with guard('C15b'):
        bad = []
        for r in cb_r:
            l = r['ligand_id']
            S, n, pw, pgb = fam[l]
            q = [V2[l]['pd'], V2[l]['pc'], V2[l]['pg'], pgb]
            ok_ = (r['tier'] == R2[l]['tier'] and abs(float(r['p_cons_V2']) - V2[l]['pcons']) < 1e-12 and (r['gbsa_score'] == '' if S != S else r['gbsa_score'] != '' and abs(float(r['gbsa_score']) - S) <= 5.01e-5)
                   and int(r['gbsa_n_receptors_used']) == n and int(r['net_charge']) == V2[l]['chg'] and abs(float(r['p_gbsa_within_class']) - pw) < 1e-12 and abs(float(r['p_gbsa']) - pgb) < 1e-12
                   and r['weakest_V3'] == '+'.join(weak(q, NAMES4)) and abs(float(r['gbsa_dG_mean4']) - float(np.mean([M[(l, rc)]['dG'] for rc in RECS]))) <= 5.01e-4)
            if not ok_:
                bad.append(l)
        w3_ = [int(r['would_sit_V3']) for r in cb_r]
        check('C15b V2_vs_V3/cohort_B_24_V2_state.csv: every cell of the 24 rows equals the independent value; the 24 compounds are those re-docked by V2, in the order of their V3 position',
              not bad and {r['ligand_id'] for r in cb_r} == set(Bset) and w3_ == sorted(w3_) and cb_c == ['ligand_id', 'tier', 'p_cons_V2', 'would_sit_V2', 'gbsa_score', 'gbsa_n_receptors_used', 'net_charge', 'p_gbsa_within_class', 'p_gbsa', 'p_cons_V3',
                                                                                                             'weakest_V3', 'would_sit_V3', 'gbsa_dG_mean4'], str(bad[:3]))

    # ---------------------------------------------------------------- D: the SDF files
    s_v2 = {}
    for fn in ('ranking_consensus_tier1_clean.sdf', 'ranking_consensus_tier2_tier3.sdf'):
        for mb, fields in C.read_sdf(os.path.join(V2F, fn)):
            s_v2[mb.split('\n')[0]] = mb
    recs3 = C.read_sdf(os.path.join(F, 'ranking_consensus_tier1_clean.sdf')) + C.read_sdf(os.path.join(F, 'ranking_consensus_tier2_tier3.sdf'))
    check('D1 6,996 SDF records (5,011 + 1,985) in the order of the CSV', len(recs3) == 6996 and [mb.split('\n')[0] for mb, _ in recs3] == [r['ligand_id'] for r in rows3]
          and len(C.read_sdf(os.path.join(F, 'ranking_consensus_tier1_clean.sdf'))) == 5011)
    bad_mb, bad_f, bad_c3 = [], [], []
    for (mb, fields), row in zip(recs3, rows3):
        lid = row['ligand_id']
        l3, l2 = mb.split('\n'), s_v2[lid].split('\n')
        if l3[:2] != l2[:2] or l3[3:] != l2[3:]:
            bad_mb.append(lid)
        if l3[2] != f'consensus rank V3 {row["rank_consensus_clean_V3"] or "-"} {row["tier"][0]} pose {l2[2].split(" pose ")[1]}':
            bad_c3.append(lid)
        if fields != [(k, row[k]) for k in cols3 if row[k] != '']:
            bad_f.append(lid)
    check('D2 atom and bond blocks, charges and coordinates equal those of the V2 SDF record of the same compound (all lines except line 3)', not bad_mb, str(bad_mb[:3]))
    check('D3 line 3 of every record names the V3 rank', not bad_c3, str(bad_c3[:3]))
    check('D4 the data fields of every record equal the non-empty CSV columns, in column order', not bad_f, str(bad_f[:3]))

    # ---------------------------------------------------------------- E: derived tables (every column of every row against the independent values)
    A_set = set(A)
    SC_HEAD = ['ligand_id', 'V2_rank', 'V3_rank', 'p_cons_V2', 'p_cons_V3', 'weakest_V2', 'weakest_V3', 'p_gbsa', 'p_gbsa_within_class', 'gbsa_score', 'gbsa_n_receptors_used', 'net_charge', 'adpglo_verdict',
               'aggregator_risk', 'plan_cohort_DRAFT', 'n_gbsa_variants_top200']
    PI_HEAD = ['pick_no', 'ligand_id', 'cohort', 'tier', 'V2_rank', 'V3_rank', 'gbsa_status', 'gbsa_n_receptors_used', 'p_gbsa_within_class', 'p_cons_V2', 'p_cons_V3', 'weakest_axis_V3', 'adpglo_verdict', 'gbsa_support']
    T100_HEAD = ['ligand_id', 'V3_rank', 'V2_rank', 'p_cons_V3', 'weakest_V3', 'p_gbsa_within_class', 'gbsa_n_receptors_used', 'adpglo_verdict', 'aggregator_risk', 'in_DRAFT_plan']
    p0 = read_csv(os.path.join(V2F, 'inputs/cohort_assignment_DRAFT.csv'))[1]
    plan_v2 = {r['ligand_id']: r['cohort'] for r in p0}
    enter = {l for l in A if rk3[l] <= 200 < v2rk[l]}
    leave = {l for l in A if v2rk[l] <= 200 < rk3[l]}
    ctrlS, ctrlZ = {}, {}
    plan, pi_r, cc, cr = [], [], [], []

    def num_ok(txt, val, tol):
        """a table cell (text) equals the number val within tol; an empty cell stands for nan"""
        if txt == '':
            return val != val
        return val == val and abs(float(txt) - val) <= tol

    def cmp_bad(r, l):
        """the columns of a row of scored_1000_V2_and_V3.csv / top200_changes.csv that differ from the independent values"""
        q = [V2[l]['pd'], V2[l]['pc'], V2[l]['pg'], fam[l][3]]
        S, n, pw, pgb = fam[l]
        exp = [('V2_rank', str(v2rk[l])), ('V3_rank', str(rk3[l])), ('weakest_V2', R2[l]['weakest_axis']), ('weakest_V3', '+'.join(weak(q, NAMES4))), ('gbsa_n_receptors_used', str(n)),
               ('net_charge', str(V2[l]['chg'])), ('adpglo_verdict', R2[l]['adpglo_verdict']), ('aggregator_risk', R2[l]['aggregator_risk']), ('plan_cohort_DRAFT', plan_v2.get(l, '')),
               ('n_gbsa_variants_top200', R3[l]['n_gbsa_variants_top200'])]
        out_ = [k for k, v in exp if r[k] != v]
        out_ += [k for k, v, tol in (('p_cons_V2', V2[l]['pcons'], 1e-12), ('p_cons_V3', scA[l], 1e-12), ('p_gbsa', pgb, 1e-12), ('p_gbsa_within_class', pw, 1e-12), ('gbsa_score', S, 5.01e-5))
                 if not num_ok(r[k], v, tol)]
        return out_

    with guard('E1'):
        sc_c, sc_r = read_csv(os.path.join(F, 'V2_vs_V3/scored_1000_V2_and_V3.csv'))
        bad = []
        for r in sc_r:
            bad += [(r['ligand_id'], k) for k in (cmp_bad(r, r['ligand_id']) if r['ligand_id'] in A_set else ['not a scored compound'])]
        check('E1 V2_vs_V3/scored_1000_V2_and_V3.csv: the 1,000 scored compounds in V3 order; every column of every row equals the independent value',
              not bad and len(sc_r) == 1000 and [int(r['V3_rank']) for r in sc_r] == list(range(1, 1001)) and {r['ligand_id'] for r in sc_r} == A_set and sc_c == SC_HEAD, str(bad[:3]))
    with guard('E2'):
        ch_c, ch_r = read_csv(os.path.join(F, 'V2_vs_V3/top200_changes.csv'))
        bad = []
        for r in ch_r:
            l = r['ligand_id']
            if l not in A_set:
                bad.append((l, 'not a scored compound'))
                continue
            bad += [(l, k) for k in cmp_bad(r, l)]
            if r['change'] != ('enters the top 200' if rk3[l] <= 200 else 'leaves the top 200'):
                bad.append((l, 'change'))
        exp_order = sorted(leave, key=lambda l: rk3[l]) + sorted(enter, key=lambda l: rk3[l])
        check('E2 top200_changes.csv lists exactly the compounds that leave and then enter the top 200 (each group by V3 rank); every column of every row equals the independent value',
              not bad and [r['ligand_id'] for r in ch_r] == exp_order and len(enter) == len(leave) and ch_c == ['ligand_id', 'change'] + SC_HEAD[1:], f'{len(enter)} enter, {len(leave)} leave; {bad[:3]}')
    with guard('E3'):
        pi_c, pi_r = read_csv(os.path.join(F, 'plan_impact/plan_picks_with_V3.csv'))
        plan = read_csv(os.path.join(F, 'plan_impact/cohort_assignment_DRAFT_V2_copy.csv'))[1]
        bad = []
        for r, pl in zip(pi_r, plan):
            l = r['ligand_id']
            if l in fam:
                S, n, pw, pgb = fam[l]
                q = [V2[l]['pd'], V2[l]['pc'], V2[l]['pg'], pgb]
                p3, wk = round(min(q), 12), '+'.join(weak(q, NAMES4))
                status = 'scored' if l in A_set else 'scored (V2 re-docked state; outside tier 1)'
                support = 'undefined (fewer than 2 receptors in the pocket)' if n in (0, 1) else ('upper third' if pw >= 2 / 3 else ('middle third' if pw >= 1 / 3 else 'lower third'))
            else:
                n, pw, p3, wk, status, support = '', float('nan'), V2[l]['pcons'], R2[l]['weakest_axis'], 'not scored', 'not scored'
            exp = [('pick_no', pl['pick_no']), ('ligand_id', pl['ligand_id']), ('cohort', pl['cohort']), ('tier', R2[l]['tier']), ('V2_rank', R2[l]['rank_consensus_clean']), ('V3_rank', str(rk3[l]) if l in rk3 else ''),
                   ('gbsa_status', status), ('gbsa_n_receptors_used', str(n)), ('weakest_axis_V3', wk), ('adpglo_verdict', pl['assay_verdict']), ('gbsa_support', support)]
            bad += [(l, k) for k, v in exp if r[k] != v]
            bad += [(l, k) for k, v in (('p_gbsa_within_class', pw), ('p_cons_V2', V2[l]['pcons']), ('p_cons_V3', p3)) if not num_ok(r[k], v, 1e-12)]
            if pl['assay_verdict'] != R2[l]['adpglo_verdict']:
                bad.append((l, 'plan verdict differs from the table'))
        bad += [(l, 'plan_cohort_DRAFT') for l in R3 if R3[l]['plan_cohort_DRAFT'] != plan_v2.get(l, '')]
        check('E3 plan_impact/plan_picks_with_V3.csv: 200 picks in plan order, every column of every row equals the independent value; the plan copy equals the V2 plan file; plan_cohort_DRAFT of the table equals the plan',
              not bad and len(pi_r) == 200 and plan == p0 and [int(r['pick_no']) for r in pi_r] == list(range(1, 201)) and pi_c == PI_HEAD, str(bad[:3]))
    with guard('E4'):
        t100_c, t100 = read_csv(os.path.join(F, 'plan_impact/V3_top100_and_plan.csv'))
        top100 = sorted(A, key=lambda x: rk3[x])[:100]
        bad = []
        for r, l in zip(t100, top100):
            q = [V2[l]['pd'], V2[l]['pc'], V2[l]['pg'], fam[l][3]]
            exp = [('ligand_id', l), ('V3_rank', str(rk3[l])), ('V2_rank', str(v2rk[l])), ('weakest_V3', '+'.join(weak(q, NAMES4))), ('gbsa_n_receptors_used', str(fam[l][1])),
                   ('adpglo_verdict', R2[l]['adpglo_verdict']), ('aggregator_risk', R2[l]['aggregator_risk']), ('in_DRAFT_plan', ('yes, cohort ' + plan_v2[l]) if l in plan_v2 else 'no')]
            bad += [(l, k) for k, v in exp if r[k] != v]
            bad += [(l, k) for k, v in (('p_cons_V3', scA[l]), ('p_gbsa_within_class', fam[l][2])) if not num_ok(r[k], v, 1e-12)]
        check('E4 plan_impact/V3_top100_and_plan.csv is the V3 top 100; every column of every row equals the independent value (with the plan cohort)', not bad and len(t100) == 100 and t100_c == T100_HEAD, str(bad[:3]))

    # controls: independent computation, and their inputs against the Job 5 and V2 files they came from
    with guard('E5'):
        cc, cr = read_csv(os.path.join(F, 'mmgbsa/controls_six_binders.csv'))
        j5c = {r['ligand_id']: r for r in read_csv(os.path.join(J5, '07_controls/results_controls/deltaG_main.csv'))[1]}
        kb = {r['ligand']: r for r in read_csv(os.path.join(V2F, 'reference/known_binders_would_rank.csv'))[1]}
        stc = {r['ligand_id']: r for r in read_csv(os.path.join(J5, '07_controls/states_v2_novartis6.csv'))[1]}
        refS = {ch: sorted(fam[l][0] for l in A if fam[l][0] == fam[l][0] and V2[l]['chg'] == ch) for ch in (-1, 0, 1)}
        bad = []
        for r in cr:
            nv = r['ligand']
            cid = nv.replace('NVS_', '')
            st = stc['compound_' + cid[1:]]
            ha = len(re.findall(r'\[[^\]]+\]|Cl|Br|[BCNOPSFIcnops]', st['final_smiles']))             # heavy atoms counted from the SMILES of the docked state
            ch = int(r['net_charge'])
            own = r['own_series_receptors'].split('+')
            if not (int(r['heavy_atoms']) == ha == int(kb[cid]['n_heavy']) and ch == int(st['net_charge']) and r['own_series_receptors'] == kb[cid]['own_series_receptors']
                    and abs(float(r['ic50_nM']) - float(kb[cid]['ic50_nM'])) < 1e-9 and int(r['n_reference_same_charge']) == len(refS[ch])
                    and all(abs(float(r['dG_' + rc]) - float(j5c[nv]['dG_GB_' + rc])) <= 5.01e-6 for rc in RECS) and abs(float(r['dG_mean4']) - float(j5c[nv]['dG_GB_mean'])) <= 5.01e-6):
                bad.append((nv, 'inputs'))
            for lp in LPS:
                zs = {}
                for rc in RECS:
                    b, sd, _ = fits[rc]
                    x = np.array([1.0, int(r['heavy_atoms']), float(lp), float(ch == -1), float(ch == 1)])
                    zs[rc] = (float(r['dG_' + rc]) - float(x @ b)) / sd
                ctrlZ[(nv, lp)] = dict(zs)
                s_all = -sum(zs.values()) / 4
                s_non = -sum(v for k, v in zs.items() if k not in own) / (4 - len(own))
                p_all, p_non = share_le(refS[ch], s_all), share_le(refS[ch], s_non)
                ctrlS[(nv, lp)] = (s_all, s_non, p_all, p_non)
                if abs(float(r[f'S_all_logP{lp}']) - s_all) > 2e-5 or abs(float(r[f'p_within_all_logP{lp}']) - p_all) > 2e-5 or abs(float(r[f'S_noncognate_logP{lp}']) - s_non) > 2e-5 \
                        or abs(float(r[f'p_within_noncognate_logP{lp}']) - p_non) > 2e-5:
                    bad.append((nv, lp))
            if any(abs(float(r['z_' + rc]) - ctrlZ[(nv, '3.6')][rc]) > 2e-5 for rc in RECS):
                bad.append((nv, 'z'))
        check('E5 mmgbsa/controls_six_binders.csv (six known binders): inputs equal the Job 5 energies, the V2 potencies and the docked states (heavy atoms counted from the SMILES); scores and percentiles equal the independent computation',
              not bad and [r['ligand'] for r in cr] == CTRL_ORDER, str(bad[:3]))

    # ---------------------------------------------------------------- F: sensitivity
    vc, vr = read_csv(os.path.join(F, 'sensitivity/variants_overview.csv'))
    rbc, rbr = read_csv(os.path.join(F, 'sensitivity/rank_by_variant.csv'))
    rbv = {r['ligand_id']: r for r in rbr}
    check('F1 rank_by_variant.csv: V2 and V3 ranks equal the table; every variant column is a permutation of 1..1000',
          all(int(rbv[l]['V2_rank']) == v2rk[l] and int(rbv[l]['V3_primary']) == rk3[l] for l in A) and all(sorted(int(r[v]) for r in rbr) == list(range(1, 1001)) for v in rbc[3:]) and len(rbr) == 1000)
    VR, n200 = {}, None
    if not a.quick:
        VAR = {'G01': dict(pocket='all'), 'G02': dict(min_receptors=1), 'G03': dict(min_receptors=3), 'G04': dict(terms=('HA', 'charge')), 'G05': dict(terms=('HA',)),
               'G06': dict(terms=('HA', 'HA2', 'logP', 'charge')), 'G07': dict(terms='per_heavy_atom'), 'G08': dict(class_rank=False), 'G09': dict(igb=5),
               'G10': dict(receptors=('4zjiA', '4zjiD', '4zjjA')), 'G11': dict(receptors=('4zloA', '4zjiD', '4zjjA')), 'G12': dict(receptors=('4zloA', '4zjiA', '4zjjA')),
               'G13': dict(receptors=('4zloA', '4zjiA', '4zjiD')), 'G14': dict(agg='median'), 'G15': dict(agg='best'), 'G16': dict(agg='second_best'), 'G17': dict(scale='quantile'),
               'G18': dict(combine='mean'), 'G19': dict(combine='gmean'), 'R1': dict(terms=()), 'R2': dict(scale='none'), 'R3': dict(combine='tiebreak'), 'R4': dict(combine='gbsa_only')}
        bad = []
        VR = {}
        n200 = {l: int(rk3[l] <= 200) for l in A}
        for vid, ov in VAR.items():
            spec = dict(PRIMARY, **ov)
            fv = indep_family(M, V2, A, Bset, spec, c)
            rv, _ = indep_rank(V2, fv, A, spec['combine'])
            VR[vid] = (fv, rv)
            if any(int(rbv[l][vid]) != rv[l] for l in A):
                bad.append(vid)
            if vid.startswith('G'):
                for l in A:
                    n200[l] += int(rv[l] <= 200)
        check('F2 all 23 variants re-run independently give the ranks of rank_by_variant.csv', not bad, str(bad))
        bad = [l for l in A if R3[l]['n_gbsa_variants_top200'] != str(n200[l])]
        check('F3 n_gbsa_variants_top200 equals the count over V3 and its 19 one-change variants', not bad, str(bad[:3]))
        bad = [l for l in A if rbv[l]['V3_n_variants_top200'] != str(n200[l])]
        check('F3b rank_by_variant.csv: V3_n_variants_top200 equals the count, rows in V3 order, columns in order; variants_overview.csv lists the 23 variants in order',
              not bad and [int(r['V3_primary']) for r in rbr] == list(range(1, 1001)) and rbc[:4] == ['ligand_id', 'V2_rank', 'V3_n_variants_top200', 'V3_primary'] and rbc[4:] == list(VAR) and [r['id'] for r in vr] == list(VAR), str(bad[:3]))
        M_ = math.ceil(0.8 * 20)
        bad = [l for l in A if R3[l]['robust_top200_V3'] != C.yn(n200[l] >= M_)]
        check('F4 robust_top200_V3 = at least 16 of 20 rankings', not bad, str(bad[:3]))
        bad = [r['ligand_id'] for r in tier1 if r['ligand_id'] not in A_set and (r['n_gbsa_variants_top200'] != '0' or r['robust_top200_V3'] != 'No')]
        bad += [r['ligand_id'] for r in rows3 if not r['tier'].startswith('1') and (r['n_gbsa_variants_top200'] != '' or r['robust_top200_V3'] != '')]
        check('F5 tier-1 compounds without an MM-GBSA energy: 0 variants in the top 200, not robust; empty outside tier 1', not bad, str(bad[:3]))
        # overview table
        bad = []
        for r in vr:
            vid = r['id']
            fv, rv = VR[vid]
            for n in (50, 100, 200, 500):
                if int(r[f'top{n}_overlap_V3']) != sum(1 for l in A if rv[l] <= n and rk3[l] <= n):
                    bad.append((vid, n))
            if int(r['top200_overlap_V2']) != sum(1 for l in A if rv[l] <= 200 and v2rk[l] <= 200):
                bad.append((vid, 'v2'))
            if abs(float(r['spearman_with_V3']) - spearman([rv[l] for l in A], [rk3[l] for l in A])) > 6e-5:
                bad.append((vid, 'rho'))
            lim = np.mean([1.0 if fv[l][3] <= min(V2[l]['pd'], V2[l]['pc'], V2[l]['pg']) + 1e-12 else 0.0 for l in A])
            if abs(float(r['gbsa_limiting_share']) - lim) > 6e-5:
                bad.append((vid, 'lim'))
            if int(r['n_undefined']) != sum(1 for l in A if fv[l][0] != fv[l][0]):
                bad.append((vid, 'undefined'))
            if r['kind'] != ('one-change' if vid.startswith('G') else 'reference'):
                bad.append((vid, 'kind'))
        check('F6 variants_overview.csv (overlaps, Spearman, limiting share) equals the independent computation', not bad and len(vr) == 23, str(bad[:3]))

    # ---------------------------------------------------------------- G: statistics in stats.json
    stats = json.load(open(os.path.join(F, 'stats.json')))
    ov = {str(n): sum(1 for l in A if v2rk[l] <= n and rk3[l] <= n) for n in (25, 50, 100, 200, 300, 500)}
    check('G1 stats.json overlaps with V2', stats['overlap'] == ov, f'{ov}')
    check('G2 stats.json Spearman V2/V3 and V2 ranks of the V3 top 200', abs(stats['spearman_v2_v3'] - spearman([v2rk[l] for l in A], [rk3[l] for l in A])) < 1e-9
          and stats['top200_v3_v2rank_max'] == max(v2rk[l] for l in A if rk3[l] <= 200) and stats['n_enter'] == len(enter))
    w3 = {}
    for l in A:
        w3[R3[l]['weakest_axis_V3']] = w3.get(R3[l]['weakest_axis_V3'], 0) + 1
    w2 = {}
    for l in A:
        w2[R2[l]['weakest_axis']] = w2.get(R2[l]['weakest_axis'], 0) + 1
    check('G3 stats.json weakest-family counts of V2 and V3', stats['weakest_v3'] == w3 and stats['weakest_v2'] == w2, f'{w2} {w3}')
    check('G4 stats.json counts of undefined scores, receptors used, charge classes', stats['n_undefined_A'] == sum(1 for l in A if fam[l][0] != fam[l][0]) and stats['n_undefined_B'] == sum(1 for l in Bset if fam[l][0] != fam[l][0])
          and stats['n_receptors_used_A'] == {str(k): sum(1 for l in A if fam[l][1] == k) for k in range(5) if any(fam[l][1] == k for l in A)}
          and stats['charge_classes_A'] == {str(k): sum(1 for l in A if V2[l]['chg'] == k) for k in (-1, 0, 1)})
    NULL = None
    if not a.quick:
        # permutation test, independent loop, same seed -> same numbers
        rng = np.random.default_rng(20261016)
        pgb = np.array([fam[l][3] for l in A])
        base3 = np.array([min(V2[l]['pd'], V2[l]['pc'], V2[l]['pg']) for l in A])
        ids = A
        v2t = {n: {l for l in A if v2rk[l] <= n} for n in (50, 100, 200, 500)}
        v3t = {n: {l for l in A if rk3[l] <= n} for n in (50, 100, 200, 500)}
        res = {n: [] for n in v2t}
        res3 = {n: [] for n in v2t}
        limsh = []
        for _ in range(2000):
            q = rng.permutation(pgb)
            qd = dict(zip(ids, q))
            order = sorted(ids, key=lambda l: (-round(min(V2[l]['pd'], V2[l]['pc'], V2[l]['pg'], qd[l]), 12), -V2[l]['pg'], -V2[l]['pc'], -V2[l]['pd'], -qd[l], l))
            for n in v2t:
                top = set(order[:n])
                res[n].append(len(top & v2t[n]))
                res3[n].append(len(top & v3t[n]))
            limsh.append(float(np.mean(q <= base3 + 1e-12)))
        obs = {n: len(v2t[n] & v3t[n]) for n in v2t}
        NULL = dict(res=res, res3=res3, obs=obs, lim=limsh, nperm=2000, seed=20261016)
        ok = all(abs(stats['null'][str(n)]['mean'] - float(np.mean(res[n]))) < 1e-9 and stats['null'][str(n)]['p5'] == float(np.percentile(res[n], 5)) and stats['null'][str(n)]['p95'] == float(np.percentile(res[n], 95))
                 and stats['null'][str(n)]['observed'] == obs[n] and abs(stats['null'][str(n)]['frac_ge_observed'] - float(np.mean(np.array(res[n]) >= obs[n]))) < 1e-12
                 and abs(stats['null'][str(n)]['mean_with_V3'] - float(np.mean(res3[n]))) < 1e-9 for n in res) and abs(stats['null']['limiting_share_random'] - float(np.mean(limsh))) < 1e-9
        check('G5 the random-axis (permutation) baseline is reproduced exactly (2,000 permutations, seed 20261016): means, 5th and 95th percentiles, overlaps, shares, limiting share', ok, str({n: round(float(np.mean(res[n])), 2) for n in res}))
    Zr = {l: {r: zz[(l, r)] for r in RECS if (l, r) in zz} for l in A}
    full4 = [l for l in A if len(Zr[l]) == 4]
    halves_i, pairs_i = [], {}
    for h1, h2 in ((('4zloA', '4zjiA'), ('4zjiD', '4zjjA')), (('4zloA', '4zjiD'), ('4zjiA', '4zjjA')), (('4zloA', '4zjjA'), ('4zjiA', '4zjiD'))):
        r_ = spearman([-(Zr[l][h1[0]] + Zr[l][h1[1]]) / 2 for l in full4], [-(Zr[l][h2[0]] + Zr[l][h2[1]]) / 2 for l in full4])
        halves_i.append(dict(half1='+'.join(h1), half2='+'.join(h2), n=len(full4), spearman=r_, spearman_brown_full=2 * r_ / (1 + r_)))
    for i, r1 in enumerate(RECS):
        for r2 in RECS[i + 1:]:
            both = [l for l in A if r1 in Zr[l] and r2 in Zr[l]]
            pairs_i[f'{r1} vs {r2}'] = dict(n=len(both), spearman=spearman([Zr[l][r1] for l in both], [Zr[l][r2] for l in both]))

    with guard('E6'):
        nc_, nr_ = read_csv(os.path.join(F, 'sensitivity/null_random_axis.csv'))
        ov_ = {n: sum(1 for l in A if v2rk[l] <= n and rk3[l] <= n) for n in (50, 100, 200, 500)}
        bad = []
        for r in nr_:
            n = int(r['top_n'])
            if int(r['v3_overlap_with_v2']) != ov_[n]:
                bad.append((n, 'observed overlap'))
            if NULL is not None:
                res_ = NULL['res'][n]
                if abs(float(r['random_axis_mean']) - float(np.mean(res_))) > 5.01e-3 or float(r['random_axis_p5']) != float(np.percentile(res_, 5)) or float(r['random_axis_p95']) != float(np.percentile(res_, 95)) \
                        or abs(float(r['share_random_ge_observed']) - float(np.mean(np.array(res_) >= ov_[n]))) > 5.01e-5:
                    bad.append((n, 'random axis'))
        check('E6 sensitivity/null_random_axis.csv: the observed overlaps, and (full run) the means, 5th/95th percentiles and shares of the independent permutation test',
              not bad and [int(r['top_n']) for r in nr_] == [50, 100, 200, 500] and nc_ == ['top_n', 'v3_overlap_with_v2', 'random_axis_mean', 'random_axis_p5', 'random_axis_p95', 'share_random_ge_observed'], str(bad[:3]))
    with guard('E7'):
        hc_, hr_ = read_csv(os.path.join(F, 'sensitivity/receptor_halves.csv'))
        bad = []
        for r, h in zip(hr_, halves_i):
            if r['half1'] != h['half1'] or r['half2'] != h['half2'] or int(r['n']) != h['n'] or abs(float(r['spearman']) - h['spearman']) > 5.01e-5 or abs(float(r['spearman_brown_full']) - h['spearman_brown_full']) > 5.01e-5:
                bad.append(r['half1'])
        check('E7 sensitivity/receptor_halves.csv equals the independent split-half correlations (three splits of the four receptors)',
              not bad and len(hr_) == 3 and hc_ == ['half1', 'half2', 'n', 'spearman', 'spearman_brown_full'], str(bad))
    t3 = {r['ligand_id']: r for r in rows3}
    av = lambda l: R3[l]['aggregator_risk'] == 'Yes'                  # noqa: E731
    top2_v2 = [l for l in A if v2rk[l] <= 200]
    top2_v3 = [l for l in A if rk3[l] <= 200]
    check('G6 stats.json aggregator and CAUTION shares of the V2 and V3 top 200', abs(stats['share_aggregator_v2_top200'] - np.mean([av(l) for l in top2_v2])) < 1e-12
          and abs(stats['share_aggregator_v3_top200'] - np.mean([av(l) for l in top2_v3])) < 1e-12 and abs(stats['share_verdict_v3_top200'] - np.mean([R3[l]['adpglo_verdict'] == 'CAUTION' for l in top2_v3])) < 1e-12)
    planc = {}
    for r in pi_r:
        d = planc.setdefault(r['cohort'], dict(n=0, v3_top200=0, v3_top500=0, v2_top200=0, scored=0))
        d['n'] += 1
        d['scored'] += int(r['gbsa_status'] == 'scored')
        d['v3_top200'] += int(r['V3_rank'] != '' and int(r['V3_rank']) <= 200)
        d['v3_top500'] += int(r['V3_rank'] != '' and int(r['V3_rank']) <= 500)
        d['v2_top200'] += int(r['V2_rank'] != '' and int(r['V2_rank']) <= 200)
    check('G7 stats.json plan counts by cohort', all(stats['plan']['by_cohort'][k][m] == v for k, d in planc.items() for m, v in d.items()) and stats['plan']['n'] == 200)

    # ---------------------------------------------------------------- G9: every entry of stats.json, recomputed
    X = dict(F=F, A=A, B=Bset, V2=V2, v2rk=v2rk, rk3=rk3, fam=fam, scA=scA, R3=R3, rows3=rows3, cols3=cols3, tier1=tier1, M=M, fits=fits, c=c, plan=plan, cr=cr, ctrlS=ctrlS, ctrlZ=ctrlZ,
             ws_all=ws_all, halves=halves_i, pairs=pairs_i, VR=VR, n200=n200, null=NULL)
    E = expected_figures(X)
    with guard('G9'):
        EX = stats_expected(X, E)
        bad = []
        for k, (v, tol) in EX.items():
            if k not in stats:
                bad.append(k + ' (missing)')
                continue
            got, exp = stats[k], v
            if k in ('controls', 'cohort_B', 'fit'):
                key = {'controls': 'ligand', 'cohort_B': 'ligand_id', 'fit': 'receptor'}[k]
                got, exp = {r[key]: r for r in got}, {r[key]: r for r in exp}
            bad += deep_close(got, exp, tol, k)
        w3s = [r['would_sit_V3'] for r in stats['cohort_B']]
        if w3s != sorted(w3s):
            bad.append('cohort_B is not in V3 order')
        unc = sorted(set(stats) - set(EX) - {'env', 'cross_checks'})
        check('G9 every entry of stats.json equals the independent recomputation (env and cross_checks only describe the run)', not bad and (a.quick or not unc), f'{len(EX)} entries; differing: {bad[:3]}; not recomputed: {unc[:6]}')

    run_viewer(F, V2F)


def finish(a):
    nfail = sum(1 for _, ok, _ in RESULTS if not ok)
    lines = [f'{"PASS" if ok else "FAIL"}  {n}' + (f'   [{d}]' if d and (not ok or len(d) < 160) else '') for n, ok, d in RESULTS]
    lines.append('')
    lines.append(f'{len(RESULTS) - nfail} of {len(RESULTS)} checks passed' + ('. ALL CHECKS PASSED' if not nfail else f'. {nfail} FAILED'))
    out = '\n'.join(lines)
    print(out)
    if a.out:
        with open(a.out, 'w', encoding='utf-8', newline='\n') as fh:
            fh.write(out + '\n')
    sys.exit(1 if nfail else 0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--folder', required=True)
    ap.add_argument('--v2-folder', required=True)
    ap.add_argument('--job5', required=True)
    ap.add_argument('--out')
    ap.add_argument('--quick', action='store_true', help='skip the variant re-runs and the permutation test')
    a = ap.parse_args()
    try:
        run(a)
    except Exception as e:              # a damaged input can stop the run; that is a failure of the folder, and the report is still written
        tb = traceback.extract_tb(e.__traceback__)[-1]
        last = RESULTS[-1][0][:50] if RESULTS else 'the start'
        check('Z0 the checking code stopped before its end (an input is missing, damaged or has an unexpected shape)', False, f'after "{last}": {type(e).__name__}: {str(e)[:100]} (verify_v3.py line {tb.lineno})')
    finish(a)


if __name__ == '__main__':
    main()
