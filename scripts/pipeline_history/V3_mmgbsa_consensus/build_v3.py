#!/usr/bin/env python3
"""Build the V3 folder: the V2 consensus ranking with the Job 5 MM-GBSA energies as a fourth family of the score.

usage: python3 -I build_v3.py --v2-folder "<job4alternate ranking consensus V2 protonation>" --job5 "<PAK1_JOB5_MMGBSA_top1000_4receptors>" --out NEW_EMPTY_FOLDER

Reads (never writes) the V2 folder and the Job 5 folder; writes only into --out (must not exist). The definition of the MM-GBSA family and of the V3 score is gbsa_core.py.
Every summary figure is written to stats.json by this script.
"""
import argparse
import json
import os
import platform
import shutil
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gbsa_core as G           # noqa: E402
import v3_common as C           # noqa: E402

RECS = G.RECS
V2_FILES = ['ranking_consensus.csv', 'ranking_consensus_tier1_clean.sdf', 'ranking_consensus_tier2_tier3.sdf', 'column_dictionary.csv', 'receptor_to_4zloA_transform.json',
            'inputs/cohort_assignment_DRAFT.csv', 'reference/known_binders_would_rank.csv']
J5_FILES = ['05_analysis/MMGBSA_master_per_pose.csv', '05_analysis/MMGBSA_per_compound_summary.csv', '01_results_main/deltaG_main.csv', '01_results_main/cohort_manifest.csv',
            '09_igb5_full/MMGBSA_per_compound_igb2_vs_igb5.csv', '07_controls/results_controls/deltaG_main.csv', '07_controls/states_v2_novartis6.csv']

# one-change variants of the MM-GBSA family (each changes ONE choice of the primary specification) and references that are not neighbours of it
ONE_CHANGE = [
    ('G01', 'all four receptors', 'mean over all four receptors whatever the pose location (the mean of Job 5)', dict(pocket='all')),
    ('G02', '1 receptor suffices', 'one receptor in the pocket is enough (primary: 2)', dict(min_receptors=1)),
    ('G03', '3 receptors needed', 'three receptors in the pocket are needed (primary: 2)', dict(min_receptors=3)),
    ('G04', 'no logP term', 'size correction on heavy atoms and charge class only', dict(terms=('HA', 'charge'))),
    ('G05', 'heavy atoms only', 'size correction on heavy atoms only', dict(terms=('HA',))),
    ('G06', 'quadratic size term', 'correction on heavy atoms, heavy atoms squared, logP and charge class', dict(terms=('HA', 'HA2', 'logP', 'charge'))),
    ('G07', 'dG per heavy atom', 'dG divided by heavy atoms instead of the fitted correction', dict(terms='per_heavy_atom')),
    ('G08', 'one percentile for all charges', 'percentile over all scored compounds instead of inside the charge class', dict(class_rank=False)),
    ('G09', 'GB-OBC2 (igb=5)', 'the full igb=5 run of Job 5 instead of igb=2', dict(igb=5)),
    ('G10', 'without 4zloA', 'mean over the other three receptors', dict(receptors=('4zjiA', '4zjiD', '4zjjA'))),
    ('G11', 'without 4zjiA', 'mean over the other three receptors', dict(receptors=('4zloA', '4zjiD', '4zjjA'))),
    ('G12', 'without 4zjiD', 'mean over the other three receptors (4zjiD agrees least with the others)', dict(receptors=('4zloA', '4zjiA', '4zjjA'))),
    ('G13', 'without 4zjjA', 'mean over the other three receptors', dict(receptors=('4zloA', '4zjiA', '4zjiD'))),
    ('G14', 'median over receptors', 'median of the receptor z-scores instead of the mean', dict(agg='median')),
    ('G15', 'best receptor', 'the most favourable receptor z instead of the mean (as the docking family does)', dict(agg='best')),
    ('G16', 'second-best receptor', 'the second most favourable receptor z (a compound must score well on two receptors)', dict(agg='second_best')),
    ('G17', 'quantile-matched scale', 'p_gbsa matched to the pooled distribution of the other three families inside the scored set instead of a linear map onto [C, 1]',
     dict(scale='quantile')),
    ('G18', 'mean of four percentiles', 'p_cons = mean(p_dock, p_cont, p_geo, p_gbsa) instead of the minimum (V2: S02)', dict(combine='mean')),
    ('G19', 'geometric mean', 'p_cons = geometric mean of the four percentiles instead of the minimum (V2: S03)', dict(combine='gmean')),
]
REFERENCES = [
    ('R1', 'no size correction', 'per-receptor z of the raw dG, no correction for size, logP or charge (known to be confounded: shown for scale)', dict(terms=())),
    ('R2', 'unmapped percentile', 'p_gbsa = the within-class percentile on [0, 1] (heavier weight: the family is the weakest one for about 60% of the scored compounds)', dict(scale='none')),
    ('R3', 'tie-break only', 'the V2 score; p_gbsa only orders compounds that tie on it', dict(combine='tiebreak')),
    ('R4', 'MM-GBSA alone', 'the scored set ordered by p_gbsa alone', dict(combine='gbsa_only')),
]
TOPS = (25, 50, 100, 200, 300, 500)
NPERM = 2000
SEED = 20261016


def spearman(a, b):
    return float(pd.Series(np.asarray(a, float)).rank().corr(pd.Series(np.asarray(b, float)).rank()))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--v2-folder', required=True)
    ap.add_argument('--job5', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    t0 = time.time()
    V2, J5, OUT = a.v2_folder, a.job5, a.out
    assert not os.path.exists(OUT), 'output folder must not exist: ' + OUT
    stats = {}

    # ---------------------------------------------------------------- inputs and their hashes
    v2man = C.parse_manifest(os.path.join(V2, 'MANIFEST.sha256'))
    j5man = C.parse_manifest(os.path.join(J5, 'MANIFEST.sha256'))
    used = []
    for rel in V2_FILES:
        h = C.sha256_file(os.path.join(V2, *rel.split('/')))
        assert v2man.get(rel) == h, f'V2 file differs from the V2 manifest: {rel}'
        used.append(('V2', rel, os.path.getsize(os.path.join(V2, *rel.split('/'))), h, 'matches the V2 MANIFEST.sha256'))
    for rel in J5_FILES:
        h = C.sha256_file(os.path.join(J5, *rel.split('/')))
        assert j5man.get(rel) == h, f'Job 5 file differs from the Job 5 manifest: {rel}'
        used.append(('Job5', rel, os.path.getsize(os.path.join(J5, *rel.split('/'))), h, 'matches the Job 5 MANIFEST.sha256'))

    # ---------------------------------------------------------------- V2 table
    cols2, rows2 = C.read_csv_text(os.path.join(V2, 'ranking_consensus.csv'))
    assert len(rows2) == 6996 and len(cols2) == 103
    D2 = pd.DataFrame(rows2, columns=cols2)
    assert D2.ligand_id.is_unique

    def num(c):
        return pd.to_numeric(D2[c].replace('', np.nan)).to_numpy(float)
    T = pd.DataFrame({'ligand_id': D2.ligand_id, 'tier': D2.tier, 'v2_pos': num('rank'), 'rank_consensus_clean': num('rank_consensus_clean'), 'p_cons': num('p_cons'),
                      'p_dock': num('p_dock'), 'p_cont': num('p_cont'), 'p_geo': num('p_geo'), 'n_heavy_atoms': num('n_heavy_atoms'), 'logP': num('logP'),
                      'net_charge_docked_state': num('net_charge_docked_state').astype(int), 'weakest_axis': D2.weakest_axis, 'v2update': D2.protonation_v2_update,
                      'verdict': D2.adpglo_verdict, 'aggregator': D2.aggregator_risk, 'plan': D2.plan_cohort_DRAFT, 'robust_top200_v2': D2.robust_top200}).set_index('ligand_id')
    tier1 = T.tier.str.startswith('1')
    assert tier1.sum() == 5011
    # ---------------------------------------------------------------- scored set and the Job 5 tables
    A = T[tier1 & (T.rank_consensus_clean <= G.NSCORED)].sort_values('rank_consensus_clean').index.tolist()
    assert len(A) == 1000 and [int(T.at[i, 'rank_consensus_clean']) for i in A] == list(range(1, 1001))
    cm = pd.read_csv(os.path.join(J5, '01_results_main/cohort_manifest.csv'))
    summ = pd.read_csv(os.path.join(J5, '05_analysis/MMGBSA_per_compound_summary.csv')).set_index('ligand_id')
    dmain = pd.read_csv(os.path.join(J5, '01_results_main/deltaG_main.csv')).set_index('ligand_id')
    master = pd.read_csv(os.path.join(J5, '05_analysis/MMGBSA_master_per_pose.csv'))
    i5 = pd.read_csv(os.path.join(J5, '09_igb5_full/MMGBSA_per_compound_igb2_vs_igb5.csv')).set_index('ligand_id')
    assert set(cm.ligand_id[cm.cohort.str.startswith('A')]) == set(A)
    B = sorted(cm.ligand_id[~cm.cohort.str.startswith('A')])
    assert len(B) == 24 and set(B) == set(T.index[T.v2update != '']) and not (set(B) & set(A))
    # the Job 5 tables describe the compounds of this V2 table
    for i in A + B:
        assert summ.at[i, 'n_heavy_atoms'] == T.at[i, 'n_heavy_atoms'] and summ.at[i, 'net_charge'] == T.at[i, 'net_charge_docked_state']
    assert (summ.loc[A, 'rank_consensus_clean'].to_numpy() == T.loc[A, 'rank_consensus_clean'].to_numpy()).all()
    assert np.allclose(summ.loc[A, 'p_cons'].to_numpy(float), T.loc[A, 'p_cons'].to_numpy(float), atol=1e-9, rtol=0)
    assert master.shape[0] == 4096 and set(master.receptor) == set(RECS) and master.groupby(['ligand_id', 'receptor']).size().max() == 1
    P = master[['ligand_id', 'receptor', 'cohort', 'pose_in_pocket', 'GB_delta_TOTAL', 'pose_vina_score']].rename(columns={'GB_delta_TOTAL': 'dG'}).copy()
    P['dG5'] = [i5.at[l, 'dG_igb5_' + r] for l, r in zip(P.ligand_id, P.receptor)]
    for k, src in (('n_heavy_atoms', 'n_heavy_atoms'), ('logP', 'logP'), ('charge', 'net_charge_docked_state')):
        P[k] = T[src].reindex(P.ligand_id).to_numpy()
    # the three Job 5 copies of dG agree
    for r in RECS:
        s = P[P.receptor == r].set_index('ligand_id').dG
        assert np.abs(summ['dG_GB_' + r].reindex(s.index) - s).max() < 1e-9
        assert np.abs(dmain['dG_GB_' + r].reindex(s.index) - s).max() < 6e-5
    stats['cross_checks'] = 'Job 5 tables agree with the V2 table and with each other'

    # ---------------------------------------------------------------- the MM-GBSA family, primary specification
    c = float(T.loc[A, 'p_cons'].min())
    assert abs(c - 0.503093194971) < 1e-12
    fam, z, fits = G.family(P, T, A, B, G.PRIMARY, c)
    rk3, sc3 = G.rank_scored(T, fam, A, 'min')
    wk3 = G.weakest_axis(T, fam, A)
    famB = fam.loc[B]
    scB = G.combine_score(T, fam, B, 'min')
    wkB = G.weakest_axis(T, fam, B)
    fam5, _, fits5 = G.family(P, T, A, B, dict(G.PRIMARY, igb=5), c)

    # V3 headline rank among the 5,011 tier-1 compounds
    rank3 = pd.Series(np.nan, index=T.index)
    rank3.loc[A] = rk3.to_numpy()
    rest = tier1 & ~T.index.isin(A)
    rank3.loc[rest] = T.loc[rest, 'rank_consensus_clean']
    assert sorted(rank3[tier1].astype(int)) == list(range(1, 5012))
    v2r = T.rank_consensus_clean
    p_cons3 = T.p_cons.copy()
    p_cons3.loc[A] = sc3
    p_cons3.loc[B] = scB
    weak3 = T.weakest_axis.copy()
    weak3.loc[A] = wk3
    weak3.loc[B] = wkB

    # ---------------------------------------------------------------- V2 would-sit positions of the 24 and their V3 counterparts
    def would_sit_v2(i):
        k = (T.at[i, 'p_cons'], T.at[i, 'p_geo'], T.at[i, 'p_cont'], T.at[i, 'p_dock'])
        t1 = T[tier1]
        ahead = ((t1.p_cons > k[0]) | ((t1.p_cons == k[0]) & ((t1.p_geo > k[1]) | ((t1.p_geo == k[1]) & ((t1.p_cont > k[2]) | ((t1.p_cont == k[2]) & (t1.p_dock > k[3]))))))).sum()
        return int(ahead) + 1

    sc_scored = pd.DataFrame({'s': sc3, 'g': T.loc[A, 'p_geo'], 'c': T.loc[A, 'p_cont'], 'd': T.loc[A, 'p_dock'], 'b': fam.loc[A, 'p_gbsa']})
    unsc = T[tier1 & ~T.index.isin(A)]

    def would_sit_v3(i):
        k5 = (scB[i], T.at[i, 'p_geo'], T.at[i, 'p_cont'], T.at[i, 'p_dock'], fam.at[i, 'p_gbsa'])
        s = sc_scored
        ahead_s = ((s.s > k5[0]) | ((s.s == k5[0]) & ((s.g > k5[1]) | ((s.g == k5[1]) & ((s.c > k5[2]) | ((s.c == k5[2]) & ((s.d > k5[3]) | ((s.d == k5[3]) & (s.b > k5[4]))))))))).sum()
        k4 = k5[:4]
        u = unsc
        ahead_u = ((u.p_cons > k4[0]) | ((u.p_cons == k4[0]) & ((u.p_geo > k4[1]) | ((u.p_geo == k4[1]) & ((u.p_cont > k4[2]) | ((u.p_cont == k4[2]) & (u.p_dock > k4[3]))))))).sum()
        return int(ahead_s) + int(ahead_u) + 1

    ws2 = {i: would_sit_v2(i) for i in B}
    ws3 = {i: would_sit_v3(i) for i in B}
    # the positions of these 24 compounds in the V2 ranking: reproduce them
    README_V2_WOULD_SIT = {'F571-0001': 3, 'C800-0017': 8, 'G199-0607': 51, 'C766-0003': 140, 'E200-0101': 142, 'G417-0070': 338, 'P684-3415': 378, 'F269-0049': 535,
                           'G199-0067': 673, 'A0061211': 897, 'C200-7613': 1169, 'P163-0138': 1263, 'C365-0052': 1268, 'C365-0001': 1268, 'E543-0295': 2042, 'E200-0022': 2228,
                           'C200-7454': 2438, 'C200-7655': 2438, 'K284-0520': 2609, 'C766-0071': 3455, 'F092-0153': 3564, 'F092-0376': 4132, 'C202-3661': 4168, 'F092-0419': 4235}
    assert ws2 == README_V2_WOULD_SIT, {k: (ws2[k], README_V2_WOULD_SIT[k]) for k in ws2 if ws2[k] != README_V2_WOULD_SIT[k]}

    # ---------------------------------------------------------------- variants: ranks of the scored set under each specification
    variants = {}
    ranks = pd.DataFrame({'V2_rank': T.loc[A, 'rank_consensus_clean'].astype(int), 'V3_primary': rk3}, index=A)
    famv = {}
    for vid, nm, desc, ov in ONE_CHANGE + REFERENCES:
        spec = dict(G.PRIMARY, **ov)
        fv, _, _ = G.family(P, T, A, B, spec, c)
        rv, scv = G.rank_scored(T, fv, A, spec['combine'])
        ranks[vid] = rv
        famv[vid] = fv
        wv = G.weakest_axis(T, fv, A)
        top = {n: len(set(rv.index[rv <= n]) & set(rk3.index[rk3 <= n])) for n in (50, 100, 200, 500)}
        v2t = len(set(rv.index[rv <= 200]) & set(T.loc[A].index[T.loc[A, 'rank_consensus_clean'] <= 200]))
        variants[vid] = dict(id=vid, name=nm, what=desc, kind='one-change' if (vid, nm, desc, ov) in ONE_CHANGE else 'reference', **{f'top{n}_overlap_V3': top[n] for n in top},
                             top200_overlap_V2=v2t, spearman_with_V3=spearman(rv, rk3), gbsa_limiting_share=float((wv.str.contains('mmgbsa')).mean()),
                             n_undefined=int(fv.loc[A, 'S'].isna().sum()))
    ones = [v for v in variants if variants[v]['kind'] == 'one-change']
    K = 1 + len(ones)
    M = int(np.ceil(0.8 * K))
    n200 = (rk3 <= 200).astype(int)
    for v in ones:
        n200 = n200 + (ranks[v] <= 200).astype(int)
    n200 = n200.reindex(A)
    robust = n200 >= M
    stats['variants'] = dict(K=K, M=M, n_robust_top200=int(robust.sum()), robust_in_V3_top200=int((robust & (rk3 <= 200)).sum()))

    # ---------------------------------------------------------------- null: a random axis with the same distribution
    rng = np.random.default_rng(SEED)
    pgb = fam.loc[A, 'p_gbsa'].to_numpy(float)
    pg_, pc_, pd_ = (T.loc[A, k].to_numpy(float) for k in ('p_geo', 'p_cont', 'p_dock'))
    ids = np.array(A)
    v2top = {n: (T.loc[A, 'rank_consensus_clean'].to_numpy() <= n) for n in (50, 100, 200, 500)}
    v3top = {n: (rk3.to_numpy() <= n) for n in (50, 100, 200, 500)}
    nul = {n: [] for n in v2top}
    nul3 = {n: [] for n in v3top}
    lim = []
    order_ids = np.argsort(ids, kind='stable')
    id_rank = np.empty(len(ids), int)
    id_rank[order_ids] = np.arange(len(ids))
    for _ in range(NPERM):
        q = rng.permutation(pgb)
        sc = np.round(np.minimum.reduce([pd_, pc_, pg_, q]), 12)
        order = np.lexsort((id_rank, -q, -pd_, -pc_, -pg_, -sc))
        rk = np.empty(len(ids), int)
        rk[order] = np.arange(1, len(ids) + 1)
        for n in v2top:
            nul[n].append(int(((rk <= n) & v2top[n]).sum()))
            nul3[n].append(int(((rk <= n) & v3top[n]).sum()))
        lim.append(float((q <= np.minimum.reduce([pd_, pc_, pg_]) + 1e-12).mean()))
    stats['null'] = {str(n): dict(mean=float(np.mean(nul[n])), p5=float(np.percentile(nul[n], 5)), p95=float(np.percentile(nul[n], 95)),
                                  observed=int((v3top[n] & v2top[n]).sum()), frac_ge_observed=float(np.mean(np.array(nul[n]) >= (v3top[n] & v2top[n]).sum())),
                                  mean_with_V3=float(np.mean(nul3[n]))) for n in v2top}
    stats['null']['limiting_share_random'] = float(np.mean(lim))

    # ---------------------------------------------------------------- reliability across receptors (4 eligible receptors)
    Zw = pd.DataFrame({r: z[P.receptor.eq(r)].set_axis(P.ligand_id[P.receptor.eq(r)].to_numpy()) for r in RECS}).loc[A]
    full = Zw.dropna()
    halves = []
    for h1, h2 in ((('4zloA', '4zjiA'), ('4zjiD', '4zjjA')), (('4zloA', '4zjiD'), ('4zjiA', '4zjjA')), (('4zloA', '4zjjA'), ('4zjiA', '4zjiD'))):
        r_ = spearman(-full[list(h1)].mean(axis=1), -full[list(h2)].mean(axis=1))
        halves.append(dict(half1='+'.join(h1), half2='+'.join(h2), n=len(full), spearman=r_, spearman_brown_full=2 * r_ / (1 + r_)))
    pair = {}
    for i, r1 in enumerate(RECS):
        for r2 in RECS[i + 1:]:
            both = Zw[[r1, r2]].dropna()
            pair[f'{r1} vs {r2}'] = dict(n=len(both), spearman=spearman(both[r1], both[r2]))
    stats['halves'] = halves
    stats['receptor_pair_rho_z'] = pair

    # ---------------------------------------------------------------- the six known binders (descriptive)
    states = pd.read_csv(os.path.join(J5, '07_controls/states_v2_novartis6.csv')).set_index('ligand_id')
    cdg = pd.read_csv(os.path.join(J5, '07_controls/results_controls/deltaG_main.csv')).set_index('ligand_id')
    kb = pd.read_csv(os.path.join(V2, 'reference/known_binders_would_rank.csv')).set_index('ligand')
    coef = {r: fits[fits.receptor == r].iloc[0] for r in RECS}
    sys.path.insert(0, HERE)
    import minismiles as ms     # noqa: E402
    ctrl_rows = []
    refS = fam.loc[A, ['S', 'charge']].dropna()
    for cid in ('c3', 'c2', 'c13', 'c11', 'c5', 'c1'):
        lid = 'compound_' + cid[1:]
        nv = 'NVS_' + cid
        ha = ms.parse(states.at[lid, 'final_smiles']).n()
        assert ha == int(kb.at[cid, 'n_heavy']), (cid, ha, kb.at[cid, 'n_heavy'])
        ch = int(states.at[lid, 'net_charge'])
        own = kb.at[cid, 'own_series_receptors'].split('+')
        out = dict(ligand=nv, ic50_nM=float(kb.at[cid, 'ic50_nM']), heavy_atoms=ha, net_charge=ch, own_series_receptors='+'.join(own),
                   **{f'dG_{r}': float(cdg.at[nv, 'dG_GB_' + r]) for r in RECS}, dG_mean4=float(cdg.at[nv, 'dG_GB_mean']))
        ref = refS[refS.charge == ch].S.to_numpy()
        out['n_reference_same_charge'] = len(ref)
        for lp in (2.8, 3.6, 4.4):
            zz = {}
            for r in RECS:
                b = [coef[r]['b0'], coef[r]['b1'], coef[r]['b2'], coef[r]['b3'], coef[r]['b4']]
                x = np.array([1.0, ha, lp, float(ch == -1), float(ch == 1)])
                zz[r] = (float(cdg.at[nv, 'dG_GB_' + r]) - float(x @ np.array(b))) / float(coef[r]['resid_sd'])
            s_all = -np.mean(list(zz.values()))
            s_non = -np.mean([zz[r] for r in RECS if r not in own])
            if lp == 3.6:
                for r in RECS:
                    out[f'z_{r}'] = zz[r]
            out[f'S_all_logP{lp}'] = s_all
            out[f'p_within_all_logP{lp}'] = float(np.searchsorted(np.sort(ref), s_all, side='right') / len(ref))
            out[f'S_noncognate_logP{lp}'] = s_non
            out[f'p_within_noncognate_logP{lp}'] = float(np.searchsorted(np.sort(ref), s_non, side='right') / len(ref))
        ctrl_rows.append(out)
    ctrl = pd.DataFrame(ctrl_rows)

    # ---------------------------------------------------------------- the V3 table
    file_order = rank3[tier1].sort_values().index.tolist() + T.index[~tier1].to_numpy()[np.argsort(T.v2_pos[~tier1].to_numpy())].tolist()
    assert len(file_order) == 6996 and len(set(file_order)) == 6996
    Pk = P.set_index(['ligand_id', 'receptor'])
    zk = z.set_axis(pd.MultiIndex.from_frame(P[['ligand_id', 'receptor']]))
    V3_HEAD = ['rank_V3', 'ligand_id', 'tier', 'exclusion_reason', 'rank_consensus_clean_V3', 'top_pct_clean_V3', 'rank_band_V3', 'p_cons_V3', 'weakest_axis_V3', 'rank_change_V3_vs_V2',
               'n_gbsa_variants_top200', 'robust_top200_V3']
    GB_COLS = ['gbsa_status', 'p_gbsa', 'p_gbsa_within_class', 'gbsa_score', 'gbsa_n_receptors_used'] + [f'gbsa_z_{r}' for r in RECS] + [f'gbsa_dG_{r}' for r in RECS] + \
              [f'gbsa_pocket_{r}' for r in RECS] + ['gbsa_dG_mean4', 'gbsa_dG_mean4_igb5', 'p_gbsa_igb5']
    NEW = V3_HEAD + GB_COLS
    v2cols_rest = [c_ for c_ in cols2 if c_ not in ('ligand_id', 'tier', 'exclusion_reason')]
    COLNAMES = NEW + v2cols_rest
    assert len(COLNAMES) == len(set(COLNAMES))
    D2i = D2.set_index('ligand_id', drop=False)
    out_rows = []
    for pos, lid in enumerate(file_order, start=1):
        r = {k: D2i.at[lid, k] for k in cols2}          # V2 cells, as text
        t1 = bool(tier1[lid])
        in_set = lid in famB.index or lid in set(A)
        rr = {}
        rr['rank_V3'] = str(pos)
        rr['ligand_id'] = lid
        rr['tier'] = r['tier']
        rr['exclusion_reason'] = r['exclusion_reason']
        if t1:
            k3 = int(rank3[lid])
            rr['rank_consensus_clean_V3'] = str(k3)
            rr['top_pct_clean_V3'] = C.fx(float(np.round(100 * k3 / 5011, 2)), 2)
            rr['rank_band_V3'] = C.band_of(k3)
            rr['rank_change_V3_vs_V2'] = str(int(v2r[lid]) - k3)
            rr['n_gbsa_variants_top200'] = str(int(n200[lid])) if lid in n200.index else '0'
            rr['robust_top200_V3'] = C.yn(bool(robust[lid])) if lid in robust.index else 'No'
        else:
            for k in ('rank_consensus_clean_V3', 'top_pct_clean_V3', 'rank_band_V3', 'rank_change_V3_vs_V2', 'n_gbsa_variants_top200', 'robust_top200_V3'):
                rr[k] = ''
        rr['p_cons_V3'] = C.fe(p_cons3[lid]) if in_set else r['p_cons']
        rr['weakest_axis_V3'] = weak3[lid] if in_set else r['weakest_axis']
        if in_set:
            f_ = fam.loc[lid]
            f5 = fam5.loc[lid]
            elig = {rc: Pk.at[(lid, rc), 'pose_in_pocket'] == 'Yes' for rc in RECS}
            rr['gbsa_status'] = 'scored' if lid in set(A) else 'scored (V2 re-docked state; outside tier 1)'
            rr['p_gbsa'] = C.fe(f_.p_gbsa)
            rr['p_gbsa_within_class'] = C.fe(f_.p_within)
            rr['gbsa_score'] = C.fx(f_.S, 4)
            rr['gbsa_n_receptors_used'] = str(int(f_.n_receptors))
            for rc in RECS:
                rr[f'gbsa_z_{rc}'] = C.fx(zk[(lid, rc)], 4) if elig[rc] else ''
                rr[f'gbsa_dG_{rc}'] = C.fx(Pk.at[(lid, rc), 'dG'], 3)
                rr[f'gbsa_pocket_{rc}'] = C.yn(elig[rc])
            rr['gbsa_dG_mean4'] = C.fx(np.mean([Pk.at[(lid, rc), 'dG'] for rc in RECS]), 3)
            rr['gbsa_dG_mean4_igb5'] = C.fx(np.mean([Pk.at[(lid, rc), 'dG5'] for rc in RECS]), 3)
            rr['p_gbsa_igb5'] = C.fe(f5.p_gbsa)
        else:
            rr['gbsa_status'] = 'not scored'
            for k in GB_COLS[1:]:
                rr[k] = ''
        row = {}
        for k in COLNAMES:
            row[k] = rr[k] if k in rr else r[k]
        out_rows.append(row)
    Dn = pd.DataFrame(out_rows, columns=COLNAMES)
    os.makedirs(OUT)
    C.write_csv(os.path.join(OUT, 'ranking_consensus.csv'), COLNAMES, out_rows)

    # ---------------------------------------------------------------- SDF files (V2 records re-ordered; every non-empty CSV column is a field)
    s1 = C.read_sdf(os.path.join(V2, 'ranking_consensus_tier1_clean.sdf'))
    s2 = C.read_sdf(os.path.join(V2, 'ranking_consensus_tier2_tier3.sdf'))
    molb = {}
    for mb, fields in s1 + s2:
        lid = mb.split('\n')[0]
        assert lid not in molb
        molb[lid] = mb
    assert len(molb) == 6996
    parts1, parts2 = [], []
    for row in out_rows:
        lid = row['ligand_id']
        mb = molb[lid].split('\n')
        old3 = mb[2]
        assert old3.startswith('consensus rank ')
        rec_ = old3.split(' pose ')[1]
        mb[2] = f'consensus rank V3 {row["rank_consensus_clean_V3"] or "-"} {row["tier"][0]} pose {rec_}'
        fields = ''.join(f'> <{k}>\n{v}\n\n' for k, v in row.items() if v != '')
        txt = '\n'.join(mb) + '\n' + fields + '$$$$\n'
        (parts1 if row['tier'].startswith('1') else parts2).append(txt)
    for fn, parts in (('ranking_consensus_tier1_clean.sdf', parts1), ('ranking_consensus_tier2_tier3.sdf', parts2)):
        t_ = ''.join(parts)
        with open(os.path.join(OUT, fn), 'w', newline='\n', encoding='utf-8') as fh:
            fh.write(t_)
    shutil.copy(os.path.join(V2, 'receptor_to_4zloA_transform.json'), os.path.join(OUT, 'receptor_to_4zloA_transform.json'))

    # ---------------------------------------------------------------- column dictionary
    cd_cols, cd_rows = C.read_csv_text(os.path.join(V2, 'column_dictionary.csv'))
    cd2 = {r['column']: r for r in cd_rows}
    NEWDEF = {
        'rank_V3': ('ranking V3', 'Position in this file (1 = best): tier 1 in the order of rank_consensus_clean_V3, then tiers 2 and 3 in the order of V2 (rank_consensus_all).'),
        'rank_consensus_clean_V3': ('ranking V3', 'HEADLINE RANK OF V3 among the 5,011 tier-1 compounds. Ranks 1-1000 are the 1,000 compounds that were scored with MM-GBSA (V2 ranks 1-1000), re-ordered by '
                                    'p_cons_V3; ranks 1001-5011 are V2\'s ranks, unchanged (those compounds have no MM-GBSA energy). Ties broken by p_geo, p_cont, p_dock, p_gbsa (descending), then ligand_id. Empty outside tier 1.'),
        'top_pct_clean_V3': ('ranking V3', '100 x rank_consensus_clean_V3 / 5,011. Empty outside tier 1.'),
        'rank_band_V3': ('ranking V3', 'Band of rank_consensus_clean_V3: A 1-50, B 51-200, C 201-500, D 501-1000, E 1001-2500, F 2501+. Exact ranks inside a band carry little information.'),
        'p_cons_V3': ('ranking V3', 'THE V3 SCORE: min(p_dock, p_cont, p_geo, p_gbsa) for the 1,000 scored compounds and the 24 re-docked V2 compounds; for every other compound the V2 p_cons.'),
        'weakest_axis_V3': ('ranking V3', 'Which family sets p_cons_V3: docking, contacts, pose or mmgbsa (joined by + when they tie).'),
        'rank_change_V3_vs_V2': ('ranking V3', 'rank_consensus_clean (V2) minus rank_consensus_clean_V3; positive = the compound moves up in V3. Tier 1 only; 0 for the 4,011 compounds without an MM-GBSA energy.'),
        'n_gbsa_variants_top200': ('stability V3', 'Number of the {K} rankings (V3 and its {V} one-change variants of the MM-GBSA family, sensitivity/variants_overview.csv) that place the compound in the top 200. Tier 1 only; 0 for compounds without an MM-GBSA energy.'),
        'robust_top200_V3': ('stability V3', 'Yes if the compound is in the top 200 of at least {M} of the {K} rankings. A description of sensitivity to the choices of the MM-GBSA family, not a probability of activity. '
                             'The V2 robustness variants (S01-S27) were not re-run with the MM-GBSA family.'),
        'gbsa_status': ('MM-GBSA family', 'scored = one of the 1,000 tier-1 compounds of V2 ranks 1-1000; scored (V2 re-docked state; outside tier 1) = one of the 24 compounds re-docked by V2 (tiers 2 and 3), scored in the V2 state only; not scored = no MM-GBSA energy.'),
        'p_gbsa': ('MM-GBSA family', 'THE FOURTH FAMILY: C + (1 - C) x p_gbsa_within_class with C = 0.503093194971 (the lowest p_cons inside the scored set), so that it lives on the same interval as the other three families inside the scored set; '
                   'C if the score is undefined (fewer than 2 receptors with the pose in the pocket). Empty for compounds that were not scored.'),
        'p_gbsa_within_class': ('MM-GBSA family', 'Percentile of gbsa_score among the scored tier-1 compounds of the same net charge (average rank for ties; 1.0 = best); 0 if the score is undefined.'),
        'gbsa_score': ('MM-GBSA family', 'S = minus the mean of the receptor z-scores gbsa_z_<receptor> over the receptors with the pose in the pocket (higher = more favourable than a compound of the same size, logP and charge class). '
                       'Defined if at least 2 receptors qualify, else empty.'),
        'gbsa_n_receptors_used': ('MM-GBSA family', 'Number of receptors (0-4) with the docked pose in the crystal pocket, i.e. entering gbsa_score.'),
        'gbsa_dG_mean4': ('MM-GBSA family', 'Mean over the four receptors of the Job 5 GB energy dG (igb=2, no entropy term, kcal/mol), whatever the pose location. NOT a binding free energy, and not size-corrected: it correlates with heavy atoms (Spearman -0.66). Not used by the score.'),
        'gbsa_dG_mean4_igb5': ('MM-GBSA family', 'The same for the igb=5 run of Job 5 (sensitivity only).'),
        'p_gbsa_igb5': ('MM-GBSA family', 'p_gbsa computed with the igb=5 energies, otherwise the same procedure (sensitivity only; not used by the score).'),
    }
    for rc in RECS:
        NEWDEF[f'gbsa_z_{rc}'] = ('MM-GBSA family', f'Residual of the Job 5 GB energy on {rc} after the fit on heavy atoms, logP and charge class, divided by the residual SD of that fit (negative = more favourable than expected). Empty if the pose is not in the pocket on {rc}.')
        NEWDEF[f'gbsa_dG_{rc}'] = ('MM-GBSA family', f'Job 5 GB energy ("GB delta TOTAL": complex - receptor - ligand, relaxed single structure, igb=2, no entropy), kcal/mol, on {rc}.')
        NEWDEF[f'gbsa_pocket_{rc}'] = ('MM-GBSA family', f'Yes if the pose on {rc} is in the crystal pocket (the V2 definition); only these receptors enter gbsa_score.')
    V2NOTE = {'rank': 'V2 position in the V2 file. ', 'rank_consensus_clean': 'V2 headline rank (without MM-GBSA). ', 'top_pct_clean': 'V2 (without MM-GBSA). ', 'rank_band': 'V2 (without MM-GBSA). ',
              'p_cons': 'V2 score = min(p_dock, p_cont, p_geo), without MM-GBSA. ', 'weakest_axis': 'V2 (without MM-GBSA). ', 'rank_consensus_balanced_clean': 'V2 (without MM-GBSA). ',
              'rank_consensus_all': 'V2 (without MM-GBSA). '}
    for k in ('robust_top200', 'robust_top500', 'rank_variants_min', 'rank_variants_median', 'rank_variants_max', 'n_variants_top100', 'n_variants_top200', 'n_variants_top500'):
        V2NOTE[k] = 'V2 score (without MM-GBSA); the 28 rankings of V2 were not re-run with the MM-GBSA family. '
    Dstr = Dn.astype(str)
    dict_rows = []
    for name in COLNAMES:
        if name in NEWDEF:
            grp, meaning = NEWDEF[name]
            meaning = meaning.replace('{K}', str(K)).replace('{V}', str(K - 1)).replace('{M}', str(M))
        else:
            grp, meaning = cd2[name]['group'], cd2[name]['meaning']
            if name in V2NOTE:
                grp = 'ranking V2' if grp == 'ranking' else grp
                meaning = V2NOTE[name] + meaning
        col = Dstr[name]
        vals = set(col[col != ''])
        dict_rows.append(dict(column=name, group=grp, n_nonempty=int((col != '').sum()), n_yes=int((col == 'Yes').sum()) if vals and vals <= {'Yes', 'No'} else '', meaning=meaning))
    C.write_csv(os.path.join(OUT, 'column_dictionary.csv'), ['column', 'group', 'n_nonempty', 'n_yes', 'meaning'], dict_rows)

    # ---------------------------------------------------------------- mmgbsa/ tables
    os.makedirs(os.path.join(OUT, 'mmgbsa'))
    pp = P[['ligand_id', 'receptor', 'cohort', 'pose_in_pocket']].copy()
    pp['pose_vina_score'] = P.pose_vina_score
    pp['dG_igb2'] = P.dG.round(4)
    pp['dG_igb5'] = P.dG5.round(4)
    pp['n_heavy_atoms'] = P.n_heavy_atoms.astype(int)
    pp['logP'] = P.logP
    pp['net_charge'] = P.charge
    pp['fitted_dG'] = np.nan
    for r in RECS:
        sub = P[P.receptor == r]
        b = np.array([coef[r]['b0'], coef[r]['b1'], coef[r]['b2'], coef[r]['b3'], coef[r]['b4']])
        pp.loc[sub.index, 'fitted_dG'] = (G.design(sub, G.PRIMARY['terms']) @ b).round(4)
    pp['eligible'] = np.where(P.pose_in_pocket == 'Yes', 'Yes', 'No')
    pp['z'] = z.round(5)
    pp = pp.sort_values(['cohort', 'ligand_id', 'receptor'], kind='mergesort')
    pp.to_csv(os.path.join(OUT, 'mmgbsa/gbsa_per_pose.csv'), index=False, lineterminator='\n')
    fit_out = fits.copy()
    fit_out.insert(1, 'poses_fitted', fit_out.pop('n_fit'))
    fit_out.rename(columns={'b0': 'intercept', 'b1': 'per_heavy_atom', 'b2': 'per_logP_unit', 'b3': 'charge_minus1_offset', 'b4': 'charge_plus1_offset'}, inplace=True)
    fit_out.round(6).to_csv(os.path.join(OUT, 'mmgbsa/gbsa_model_fit.csv'), index=False, lineterminator='\n')
    ctrl.round(5).to_csv(os.path.join(OUT, 'mmgbsa/controls_six_binders.csv'), index=False, lineterminator='\n')

    # ---------------------------------------------------------------- sensitivity/
    os.makedirs(os.path.join(OUT, 'sensitivity'))
    vo = pd.DataFrame(list(variants.values()))
    vo.round(4).to_csv(os.path.join(OUT, 'sensitivity/variants_overview.csv'), index=False, lineterminator='\n')
    rbv = ranks.copy()
    rbv.insert(0, 'ligand_id', rbv.index)
    rbv.insert(2, 'V3_n_variants_top200', n200)
    rbv.sort_values('V3_primary').to_csv(os.path.join(OUT, 'sensitivity/rank_by_variant.csv'), index=False, lineterminator='\n')
    pd.DataFrame(halves).round(4).to_csv(os.path.join(OUT, 'sensitivity/receptor_halves.csv'), index=False, lineterminator='\n')
    nulltab = pd.DataFrame([dict(top_n=n, v3_overlap_with_v2=stats['null'][str(n)]['observed'], random_axis_mean=round(stats['null'][str(n)]['mean'], 2),
                                 random_axis_p5=stats['null'][str(n)]['p5'], random_axis_p95=stats['null'][str(n)]['p95'], share_random_ge_observed=round(stats['null'][str(n)]['frac_ge_observed'], 4))
                            for n in (50, 100, 200, 500)])
    nulltab.to_csv(os.path.join(OUT, 'sensitivity/null_random_axis.csv'), index=False, lineterminator='\n')

    # ---------------------------------------------------------------- V2_vs_V3/
    os.makedirs(os.path.join(OUT, 'V2_vs_V3'))
    cmp_ = pd.DataFrame({'ligand_id': A, 'V2_rank': T.loc[A, 'rank_consensus_clean'].astype(int).to_numpy(), 'V3_rank': rk3.to_numpy().astype(int),
                         'p_cons_V2': T.loc[A, 'p_cons'].to_numpy(), 'p_cons_V3': sc3.to_numpy(), 'weakest_V2': T.loc[A, 'weakest_axis'].to_numpy(), 'weakest_V3': wk3.to_numpy(),
                         'p_gbsa': fam.loc[A, 'p_gbsa'].to_numpy(), 'p_gbsa_within_class': fam.loc[A, 'p_within'].to_numpy(), 'gbsa_score': fam.loc[A, 'S'].round(4).to_numpy(),
                         'gbsa_n_receptors_used': fam.loc[A, 'n_receptors'].astype(int).to_numpy(), 'net_charge': fam.loc[A, 'charge'].to_numpy(),
                         'adpglo_verdict': T.loc[A, 'verdict'].to_numpy(), 'aggregator_risk': T.loc[A, 'aggregator'].to_numpy(), 'plan_cohort_DRAFT': T.loc[A, 'plan'].to_numpy(),
                         'n_gbsa_variants_top200': n200.to_numpy().astype(int)})
    cmp_.sort_values('V3_rank').to_csv(os.path.join(OUT, 'V2_vs_V3/scored_1000_V2_and_V3.csv'), index=False, lineterminator='\n')
    ch = cmp_[((cmp_.V2_rank <= 200) != (cmp_.V3_rank <= 200))].copy()
    ch.insert(1, 'change', np.where(ch.V3_rank <= 200, 'enters the top 200', 'leaves the top 200'))
    ch = ch.sort_values(['change', 'V3_rank'], ascending=[False, True])
    ch.to_csv(os.path.join(OUT, 'V2_vs_V3/top200_changes.csv'), index=False, lineterminator='\n')
    cb = pd.DataFrame({'ligand_id': B, 'tier': T.loc[B, 'tier'].to_numpy(), 'p_cons_V2': T.loc[B, 'p_cons'].to_numpy(), 'would_sit_V2': [ws2[i] for i in B], 'gbsa_score': famB.S.round(4).to_numpy(),
                       'gbsa_n_receptors_used': famB.n_receptors.astype(int).to_numpy(), 'net_charge': famB.charge.to_numpy(), 'p_gbsa_within_class': famB.p_within.to_numpy(), 'p_gbsa': famB.p_gbsa.to_numpy(),
                       'p_cons_V3': scB.to_numpy(), 'weakest_V3': wkB.to_numpy(), 'would_sit_V3': [ws3[i] for i in B], 'gbsa_dG_mean4': [round(float(np.mean([Pk.at[(i, rc), 'dG'] for rc in RECS])), 3) for i in B]})
    cb = cb.sort_values('would_sit_V3')
    cb.to_csv(os.path.join(OUT, 'V2_vs_V3/cohort_B_24_V2_state.csv'), index=False, lineterminator='\n')

    # ---------------------------------------------------------------- plan_impact/ (information only: the plan is not changed)
    os.makedirs(os.path.join(OUT, 'plan_impact'))
    plan = pd.read_csv(os.path.join(V2, 'inputs/cohort_assignment_DRAFT.csv'))
    Dn_i = Dn.set_index('ligand_id')
    pr = pd.DataFrame({'pick_no': plan.pick_no, 'ligand_id': plan.ligand_id, 'cohort': plan.cohort, 'tier': Dn_i.loc[plan.ligand_id, 'tier'].to_numpy(),
                       'V2_rank': Dn_i.loc[plan.ligand_id, 'rank_consensus_clean'].to_numpy(), 'V3_rank': Dn_i.loc[plan.ligand_id, 'rank_consensus_clean_V3'].to_numpy(),
                       'gbsa_status': Dn_i.loc[plan.ligand_id, 'gbsa_status'].to_numpy(), 'gbsa_n_receptors_used': Dn_i.loc[plan.ligand_id, 'gbsa_n_receptors_used'].to_numpy(),
                       'p_gbsa_within_class': Dn_i.loc[plan.ligand_id, 'p_gbsa_within_class'].to_numpy(), 'p_cons_V2': Dn_i.loc[plan.ligand_id, 'p_cons'].to_numpy(),
                       'p_cons_V3': Dn_i.loc[plan.ligand_id, 'p_cons_V3'].to_numpy(), 'weakest_axis_V3': Dn_i.loc[plan.ligand_id, 'weakest_axis_V3'].to_numpy(),
                       'adpglo_verdict': plan.assay_verdict})

    def support(row):
        if row.gbsa_status == 'not scored':
            return 'not scored'
        if row.gbsa_n_receptors_used in ('0', '1'):
            return 'undefined (fewer than 2 receptors in the pocket)'
        p = float(row.p_gbsa_within_class)
        return 'upper third' if p >= 2 / 3 else ('middle third' if p >= 1 / 3 else 'lower third')
    pr['gbsa_support'] = pr.apply(support, axis=1)
    pr.to_csv(os.path.join(OUT, 'plan_impact/plan_picks_with_V3.csv'), index=False, lineterminator='\n')
    inplan = set(plan.ligand_id)
    t100 = cmp_.sort_values('V3_rank').head(100)
    t100 = t100[['ligand_id', 'V3_rank', 'V2_rank', 'p_cons_V3', 'weakest_V3', 'p_gbsa_within_class', 'gbsa_n_receptors_used', 'adpglo_verdict', 'aggregator_risk']].copy()
    t100['in_DRAFT_plan'] = [('yes, cohort ' + plan.set_index('ligand_id').at[i, 'cohort']) if i in inplan else 'no' for i in t100.ligand_id]
    t100.to_csv(os.path.join(OUT, 'plan_impact/V3_top100_and_plan.csv'), index=False, lineterminator='\n')
    shutil.copy(os.path.join(V2, 'inputs/cohort_assignment_DRAFT.csv'), os.path.join(OUT, 'plan_impact/cohort_assignment_DRAFT_V2_copy.csv'))

    # ---------------------------------------------------------------- inputs/ (small copies and hashes)
    os.makedirs(os.path.join(OUT, 'inputs/job5'))
    for rel in J5_FILES:
        shutil.copy(os.path.join(J5, *rel.split('/')), os.path.join(OUT, 'inputs/job5', rel.replace('/', '__')))
    with open(os.path.join(OUT, 'inputs/SOURCE_FILES_SHA256.txt'), 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('# files read by build_v3.py (never written). source, path inside the source folder, bytes, SHA-256, check\n')
        for src, rel, nb, h, note in used:
            fh.write(f'{h}  {src}:{rel}  {nb} bytes  {note}\n')

    # ---------------------------------------------------------------- statistics (stats.json)
    sub = cmp_.set_index('ligand_id')
    stats['n_scored'] = 1000
    stats['C'] = c
    stats['fit'] = fits.round(6).to_dict('records')
    stats['n_undefined_A'] = int(fam.loc[A, 'S'].isna().sum())
    stats['n_undefined_B'] = int(fam.loc[B, 'S'].isna().sum())
    stats['n_receptors_used_A'] = {int(k): int(v) for k, v in fam.loc[A, 'n_receptors'].value_counts().sort_index().items()}
    stats['n_receptors_used_B'] = {int(k): int(v) for k, v in fam.loc[B, 'n_receptors'].value_counts().sort_index().items()}
    stats['charge_classes_A'] = {int(k): int(v) for k, v in fam.loc[A, 'charge'].value_counts().sort_index().items()}
    stats['charge_classes_A_defined'] = {int(k): int(v) for k, v in fam.loc[A][fam.loc[A, 'S'].notna()].charge.value_counts().sort_index().items()}
    stats['overlap'] = {str(n): int(len(set(cmp_.ligand_id[cmp_.V2_rank <= n]) & set(cmp_.ligand_id[cmp_.V3_rank <= n]))) for n in TOPS}
    stats['spearman_v2_v3'] = spearman(cmp_.V2_rank, cmp_.V3_rank)
    stats['top200_v3_v2rank_max'] = int(cmp_[cmp_.V3_rank <= 200].V2_rank.max())
    stats['top200_v3_v2rank_median'] = float(cmp_[cmp_.V3_rank <= 200].V2_rank.median())
    stats['n_enter'] = int(((cmp_.V3_rank <= 200) & (cmp_.V2_rank > 200)).sum())
    stats['weakest_v2'] = {k: int(v) for k, v in cmp_.weakest_V2.value_counts().items()}
    stats['weakest_v3'] = {k: int(v) for k, v in cmp_.weakest_V3.value_counts().items()}
    stats['gbsa_limits_top200'] = int(cmp_[cmp_.V3_rank <= 200].weakest_V3.str.contains('mmgbsa').sum())
    stats['gbsa_limits_top50'] = int(cmp_[cmp_.V3_rank <= 50].weakest_V3.str.contains('mmgbsa').sum())
    for k, lab in (('verdict', 'CAUTION'), ('aggregator', 'Yes')):
        stats[f'share_{k}_v2_top200'] = float((cmp_[cmp_.V2_rank <= 200]['adpglo_verdict' if k == 'verdict' else 'aggregator_risk'] == lab).mean())
        stats[f'share_{k}_v3_top200'] = float((cmp_[cmp_.V3_rank <= 200]['adpglo_verdict' if k == 'verdict' else 'aggregator_risk'] == lab).mean())
        stats[f'share_{k}_scored'] = float((cmp_['adpglo_verdict' if k == 'verdict' else 'aggregator_risk'] == lab).mean())
    stats['plan'] = {}
    stats['plan']['by_cohort'] = {}
    for coh, g in pr.groupby('cohort'):
        stats['plan']['by_cohort'][coh] = dict(n=int(len(g)), tier1=int(g.tier.str.startswith('1').sum()), scored=int((g.gbsa_status == 'scored').sum()),
                                                lower_third=int((g.gbsa_support == 'lower third').sum()), undefined=int(g.gbsa_support.str.startswith('undefined').sum()),
                                                v3_top200=int(((pd.to_numeric(g.V3_rank) <= 200)).sum()), v3_top500=int(((pd.to_numeric(g.V3_rank) <= 500)).sum()),
                                                v2_top200=int(((pd.to_numeric(g.V2_rank) <= 200)).sum()))
    stats['plan']['n'] = int(len(pr))
    stats['plan']['scored'] = int((pr.gbsa_status == 'scored').sum())
    stats['plan']['lower_third'] = int((pr.gbsa_support == 'lower third').sum())
    stats['plan']['undefined'] = int(pr.gbsa_support.str.startswith('undefined').sum())
    stats['plan']['not_scored'] = int((pr.gbsa_support == 'not scored').sum())
    stats['v3_top100_in_plan'] = int(sum(1 for i in cmp_.sort_values('V3_rank').head(100).ligand_id if i in inplan))
    stats['v2_top100_in_plan'] = int(sum(1 for i in cmp_.sort_values('V2_rank').head(100).ligand_id if i in inplan))
    stats['cohort_C_in_v3_top200'] = int(((pr.cohort == 'C') & (pd.to_numeric(pr.V3_rank) <= 200)).sum())
    stats['controls'] = ctrl.round(4).to_dict('records')
    stats['cohort_B'] = cb.round(4).to_dict('records')
    stats['distinct_p_cons_V3_scored'] = int(sc3.nunique())
    stats['distinct_p_cons_V2_scored'] = int(T.loc[A, 'p_cons'].nunique())
    stats['sizes'] = {k: os.path.getsize(os.path.join(OUT, k)) for k in ('ranking_consensus.csv', 'ranking_consensus_tier1_clean.sdf', 'ranking_consensus_tier2_tier3.sdf')}
    stats['n_columns'] = len(COLNAMES)
    stats['env'] = dict(python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__)
    with open(os.path.join(OUT, 'stats.json'), 'w', encoding='utf-8', newline='\n') as fh:
        json.dump(stats, fh, indent=1, sort_keys=True, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
    print(f'built {OUT} in {time.time() - t0:.0f} s; {len(COLNAMES)} columns; sizes', stats['sizes'])


if __name__ == '__main__':
    main()
