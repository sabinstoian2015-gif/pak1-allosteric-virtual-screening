#!/usr/bin/env python3
"""DRAFT cohort assignment for the PAK1 top-200 candidate list (200 compounds).

usage:  python3 build_cohorts.py LIBRARY_CSV OUT_DIR
        LIBRARY_CSV = library_flags_and_pose_metrics_all_6996.csv   (read only)
        OUT_DIR     = a NEW folder; nothing is written anywhere else.

Everything tunable is in the PARAMS block.  Fingerprints are an RDKit-free ECFP-like approximation (tools/fp.py),
good enough for series / near-duplicate control, not for publication-grade similarity numbers.
"""
import sys, os
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'tools'))
import fp as FP

# ----------------------------------------------------------------------------------------------- PARAMS
SEED = 42
SIZES = dict(D=10, C=35, A1=55, A2=30, B=25, R=10, F=15, E=20)      # = 200
SERIES_CAP = 4            # max compounds per vendor-ID prefix (a 3-4 member series also gives you SAR from the primary screen)
CAUTION_CAP = 0.35        # max share of CAUTION compounds inside any one cohort
MAX_MW = 500.0
NEAR_DUP_TC = 0.80        # skip a candidate whose (approximate ECFP) Tanimoto to an earlier pick is >= this
BACKUPS_PER_COHORT = 5
DIV_HEAVY_RANGE = (22, 36)
# -------------------------------------------------------------------------------------------------------

NAMES = dict(D='D scaffold prior', C='C consensus (docking + contacts + pose)', A1='A1 PLIP contact-led (your top-108 list)',
             A2='A2 Glu315-anchor-led', B='B docking-led (size-corrected best-Z)', R='R protonation-flagged: re-dock first',
             F='F diversity (pocket-compatible)', E='E random baseline')


def pct(s, higher_is_better=True):
    r = s.rank(method='average', pct=True)
    return r if higher_is_better else (1.0 - r + 1.0 / len(s))


def pct_vs(ref, val, higher=True):
    ref = np.sort(ref.values)
    r = np.searchsorted(ref, val.values, side='right') / len(ref)
    return pd.Series(r if higher else 1 - r, index=val.index)


class Picker:
    def __init__(self, L, X):
        self.L, self.X = L, X.astype(np.float32)
        self.rows = []                    # (ligand_id, cohort, rank_in_cohort, reason, is_backup)
        self.chosen, self.chosen_idx, self.series = set(), [], {}
        self.backup_used = set()
        self.n_caution = {}

    def tc_to_chosen(self, i):
        if not self.chosen_idx:
            return 0.0
        a = self.X[i]; B = self.X[self.chosen_idx]
        inter = B @ a
        return float((inter / (a.sum() + B.sum(1) - inter + 1e-9)).max())

    def ok(self, i, cap_series=True, dedupe=True):
        r = self.L.iloc[i]
        if r.ligand_id in self.chosen:
            return False
        if cap_series and self.series.get(r.series, 0) >= SERIES_CAP:
            return False
        if dedupe and self.tc_to_chosen(i) >= NEAR_DUP_TC:
            return False
        return True

    def add(self, i, cohort, rank, reason):
        r = self.L.iloc[i]
        self.rows.append((r.ligand_id, cohort, rank, reason, False))
        self.chosen.add(r.ligand_id); self.chosen_idx.append(i)
        self.series[r.series] = self.series.get(r.series, 0) + 1
        self.n_caution[cohort] = self.n_caution.get(cohort, 0) + int(r.assay_verdict == 'CAUTION')

    def take(self, cands, n, cohort, reason_fn, cap_series=True, cap_caution=True, dedupe=True):
        got = 0
        caution_max = int(np.floor(CAUTION_CAP * SIZES[cohort]))
        for i in cands:
            if got >= n:
                break
            r = self.L.iloc[i]
            if not self.ok(i, cap_series, dedupe):
                continue
            if cap_caution and r.assay_verdict == 'CAUTION' and self.n_caution.get(cohort, 0) >= caution_max:
                continue
            got += 1
            self.add(i, cohort, self.rows_in(cohort) + 1, reason_fn(r))
        return got

    def rows_in(self, cohort):
        return sum(1 for x in self.rows if x[1] == cohort and not x[4])

    def backfill(self, cands, cohort, reason_fn, k):
        b = 0
        for i in cands:
            if b >= k:
                break
            r = self.L.iloc[i]
            if r.ligand_id in self.chosen or r.ligand_id in self.backup_used or r.assay_verdict == 'CAUTION':
                continue
            if self.series.get(r.series, 0) >= SERIES_CAP or self.tc_to_chosen(i) >= NEAR_DUP_TC:
                continue
            b += 1; self.backup_used.add(r.ligand_id)
            self.rows.append((r.ligand_id, cohort, b, reason_fn(r), True))


def main(lib_csv, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    L = pd.read_csv(lib_csv)
    L['series'] = L.ligand_id.str.split('-').str[0]
    rng = np.random.default_rng(SEED)

    cache = os.path.join(out_dir, 'fp_cache.npy')
    if os.path.exists(cache):
        X = np.load(cache)
    else:
        X = np.vstack([FP.fingerprint(s) for s in L.parent_neutral_smiles]); np.save(cache, X)

    BASE = (L.assay_verdict != 'HIGH_RISK') & (L.mw <= MAX_MW) & (L.prot_likely_wrong == 0)
    BASE_CLEAN = BASE & (L.prot_any == 0)
    print('BASE', int(BASE.sum()), ' BASE_CLEAN', int(BASE_CLEAN.sum()))

    # ---- percentile scores (inside BASE_CLEAN; protonation-flagged compounds are placed against that same distribution)
    for c in ['p_dock', 'p_cont', 'p_geo', 'p_geo2', 'p_cons']:
        L[c] = np.nan
    pool = L[BASE_CLEAN]
    L.loc[pool.index, 'p_dock'] = pct(pool.bestZ_sizecorrected, higher_is_better=False)
    L.loc[pool.index, 'p_cont'] = pct(pool.plip_contacts_mean8)
    gparts = [pct(pool.geo_mean_cons5), pct(pool.geo_in_pocket_nrec), pct(pool.pose_agree_2A), pct(pool.geo_anchor_nrec)]
    L.loc[pool.index, 'p_geo'] = np.mean(gparts, axis=0)         # pose-trust composite: conserved-5 contacts, in-pocket, cross-receptor agreement, Glu315 anchor
    L.loc[pool.index, 'p_geo2'] = np.mean(gparts[:3], axis=0)    # same, without the anchor term
    fl = L[BASE & (L.prot_any == 1)]
    L.loc[fl.index, 'p_dock'] = pct_vs(pool.bestZ_sizecorrected, fl.bestZ_sizecorrected, higher=False)
    L.loc[fl.index, 'p_cont'] = pct_vs(pool.plip_contacts_mean8, fl.plip_contacts_mean8)
    gp = [pct_vs(pool.geo_mean_cons5, fl.geo_mean_cons5), pct_vs(pool.geo_in_pocket_nrec, fl.geo_in_pocket_nrec),
          pct_vs(pool.pose_agree_2A, fl.pose_agree_2A), pct_vs(pool.geo_anchor_nrec, fl.geo_anchor_nrec)]
    L.loc[fl.index, 'p_geo'] = np.mean(gp, axis=0); L.loc[fl.index, 'p_geo2'] = np.mean(gp[:3], axis=0)
    both = L.index[BASE]
    L.loc[both, 'p_cons'] = np.minimum.reduce([L.loc[both, 'p_dock'], L.loc[both, 'p_cont'], L.loc[both, 'p_geo']])

    P = Picker(L, X)
    ORD, RSN = {}, {}

    # ------------------------------------------------------------------ D  scaffold prior
    loxa = list(L.index[(L.scaffold_loxapine_type == 1) & (L.assay_verdict != 'HIGH_RISK')])
    P.take(loxa, 5, 'D', lambda r: ('loxapine-type dibenzoxazepine-11-amine: same tricycle as the Novartis series, but the piperazine N is '
                                    'acylated/sulfonylated, so no basic amine or urea N-H for Glu315 (structural precedent only)'),
           cap_series=False, cap_caution=False, dedupe=False)
    near = L[BASE_CLEAN & (L.assay_verdict == 'CLEAN') & (L.net_charge >= 0)].sort_values('sim_max_potent3', ascending=False)
    P.take(list(near.index), SIZES['D'] - P.rows_in('D'), 'D',
           lambda r: f'nearest to the potent Novartis compounds (approx. Tc {r.sim_max_potent3:.2f}); shares the urea/carbamate-pyrrolidine end, not the tricycle',
           cap_caution=False)

    # ------------------------------------------------------------------ C  consensus
    cand = L[BASE_CLEAN].sort_values(['p_cons', 'p_geo', 'p_cont'], ascending=False)
    RSN['C'] = lambda r: f'consensus: docking pct {r.p_dock:.0%}, PLIP contacts pct {r.p_cont:.0%}, pose-trust pct {r.p_geo:.0%} (weakest family {r.p_cons:.0%})'
    ORD['C'] = list(cand.index)
    P.take(ORD['C'], SIZES['C'], 'C', RSN['C'])

    # ------------------------------------------------------------------ A1 / R  (your top-108 list, split by protonation flag)
    t108 = L[(L.user_top108_contacts == 1) & BASE].sort_values(['p_geo', 'plip_contacts_mean8', 'plip_contacts_max8'], ascending=False)
    RSN['A1'] = lambda r: (f'PLIP contacts {r.plip_contacts_mean8:.2f}/8 (max {int(r.plip_contacts_max8)}); pose-trust pct {r.p_geo:.0%}; '
                           f'Glu315 anchor in {int(r.geo_anchor_nrec)}/4 receptors; conserved-5 in {int(r.geo_all5_nrec)}/4')
    RSN['R'] = lambda r: (f'protonation flagged ({r.prot_flag}); strong on docking/contacts/pose (weakest family {r.p_cons:.0%}); '
                          f'PLIP {r.plip_contacts_mean8:.2f}/8; re-dock alternative protomers before plating')
    for i in t108.index:
        r = L.loc[i]
        if r.prot_any == 0 and P.rows_in('A1') < SIZES['A1']:
            P.take([i], 1, 'A1', RSN['A1'], cap_caution=False)
        elif r.prot_any == 1 and P.rows_in('R') < SIZES['R']:
            P.take([i], 1, 'R', lambda r: RSN['R'](r).replace('strong on docking/contacts/pose (weakest family ' + f'{r.p_cons:.0%})', 'on your top-108 contact list'), cap_caution=False)
    ORD['A1'] = list(t108[t108.prot_any == 0].index)
    if P.rows_in('R') < SIZES['R']:
        fl_c = L[BASE & (L.prot_any == 1)].sort_values(['p_cons', 'p_geo'], ascending=False)
        P.take(list(fl_c.index), SIZES['R'] - P.rows_in('R'), 'R', RSN['R'], cap_caution=False)
    ORD['R'] = list(L[BASE & (L.prot_any == 1)].sort_values(['p_cons', 'p_geo'], ascending=False).index)

    # ------------------------------------------------------------------ A2  Glu315 anchor-led
    a2 = L[BASE_CLEAN & (L.geo_anchor_nrec >= 2) & (L.anchor_vina_gap <= 1.0) & (L.geo_in_pocket_nrec >= 3)]
    a2 = a2.sort_values(['p_geo2', 'p_cont', 'p_dock'], ascending=False)
    print('A2 pool', len(a2))
    RSN['A2'] = lambda r: (f'Glu315 contact in {int(r.geo_anchor_nrec)}/4 receptors (N-H/O-H donor in {int(r.geo_glu_donor_nrec)}, basic amine in {int(r.geo_glu_amine_nrec)}; anchor pose within {r.anchor_vina_gap:.1f} kcal/mol of the best); '
                           f'conserved-5 in {int(r.geo_all5_nrec)}/4; in pocket {int(r.geo_in_pocket_nrec)}/4; pose agreement {int(r.pose_agree_2A)}')
    ORD['A2'] = list(a2.index)
    P.take(ORD['A2'], SIZES['A2'], 'A2', RSN['A2'])

    # ------------------------------------------------------------------ B  docking-led, size-corrected
    b = L[BASE_CLEAN & (L.bestvina_pose_in_pocket == 1) & (L.geo_in_pocket_nrec >= 2)].sort_values('bestZ_sizecorrected')
    RSN['B'] = lambda r: (f'size-corrected best-Z {r.bestZ_sizecorrected:.2f} (rank {int(r.rank_bestZ_sizecorrected)}); raw best-Z rank {int(r.rank_bestZ)}; '
                          f'best receptor {r.bestvina_receptor}')
    ORD['B'] = list(b.index)
    P.take(ORD['B'], SIZES['B'], 'B', RSN['B'])

    # ------------------------------------------------------------------ F  diversity (farthest-point among pocket-compatible)
    f_mask = (BASE_CLEAN & (L.geo_in_pocket_nrec >= 3) & (L.n_heavy.between(*DIV_HEAVY_RANGE)) & (((L.p_dock + L.p_geo) / 2) >= 0.6))
    fi = np.where(f_mask.values)[0]
    print('F pool', len(fi))
    caution_max_f = int(np.floor(CAUTION_CAP * SIZES['F']))
    Xf = P.X
    while P.rows_in('F') < SIZES['F']:
        Bm = Xf[P.chosen_idx]; A_ = Xf[fi]
        inter = A_ @ Bm.T
        tc = (inter / (A_.sum(1)[:, None] + Bm.sum(1)[None, :] - inter + 1e-9)).max(axis=1)
        picked = False
        for o in np.argsort(tc):
            i = fi[o]; r = L.iloc[i]
            if r.ligand_id in P.chosen or P.series.get(r.series, 0) >= SERIES_CAP:
                continue
            if r.assay_verdict == 'CAUTION' and P.n_caution.get('F', 0) >= caution_max_f:
                continue
            P.add(i, 'F', P.rows_in('F') + 1, f'diversity pick: max Tc to everything chosen so far {tc[o]:.2f}; in pocket {int(r.geo_in_pocket_nrec)}/4 receptors; '
                  f'docking pct {r.p_dock:.0%}, pose-trust pct {r.p_geo:.0%}')
            picked = True; break
        if not picked:
            break

    # ------------------------------------------------------------------ E  random baseline (no filters beyond BASE_CLEAN)
    pool_e = [i for i in np.where(BASE_CLEAN.values)[0] if L.iloc[i].ligand_id not in P.chosen]
    perm = rng.permutation(pool_e)
    k = 0
    for i in perm:
        r = L.iloc[i]
        if P.series.get(r.series, 0) >= SERIES_CAP:
            continue
        k += 1
        P.rows.append((r.ligand_id, 'E', k, f'random draw (seed {SEED}) from the {len(pool_e)} clean, <=500 Da, unflagged compounds left', False))
        P.chosen.add(r.ligand_id); P.chosen_idx.append(i); P.series[r.series] = P.series.get(r.series, 0) + 1
        if k >= SIZES['E']:
            break

    # ------------------------------------------------------------------ backups (after all main picks, so they never collide)
    for c in ['C', 'A1', 'A2', 'B', 'R']:
        P.backfill(ORD[c], c, RSN[c], BACKUPS_PER_COHORT)

    # ------------------------------------------------------------------ outputs
    S = pd.DataFrame(P.rows, columns=['ligand_id', 'cohort', 'rank_in_cohort', 'why_selected', 'is_backup'])
    S['cohort_name'] = S.cohort.map(NAMES)
    cols = ['ligand_id', 'series', 'parent_neutral_smiles', 'final_smiles_protonation_state', 'mw', 'logP', 'net_charge', 'assay_verdict',
            'assay_flag_categories', 'prot_flag', 'rank_bestZ', 'rank_meanZ', 'bestZ', 'bestZ_sizecorrected', 'rank_bestZ_sizecorrected',
            'plip_contacts_mean8', 'plip_contacts_max8', 'geo_anchor_nrec', 'geo_glu_donor_nrec', 'geo_glu_amine_nrec', 'geo_in_pocket_nrec', 'geo_all5_nrec', 'pose_agree_2A',
            'bestvina_receptor', 'gnina_cnn_pose_mean', 'sim_max_novartis6', 'user_top108_contacts', 'prot_any']
    out = S.merge(L[cols], on='ligand_id', how='left')
    order = ['A1', 'A2', 'C', 'B', 'D', 'R', 'F', 'E']
    main_ = out[~out.is_backup].copy()
    main_['o'] = main_.cohort.map({c: k for k, c in enumerate(order)})
    main_ = main_.sort_values(['o', 'rank_in_cohort']).drop(columns=['o', 'is_backup'])
    main_.insert(0, 'pick_no', range(1, len(main_) + 1))
    main_['random_plate_order'] = np.random.default_rng(SEED + 1).permutation(len(main_)) + 1   # lay compounds out in this order, never cohort by cohort
    front = ['pick_no', 'random_plate_order', 'ligand_id', 'cohort', 'rank_in_cohort', 'series', 'parent_neutral_smiles', 'final_smiles_protonation_state',
             'mw', 'logP', 'net_charge', 'assay_verdict', 'assay_flag_categories', 'prot_flag', 'why_selected']
    main_ = main_[front + [c for c in main_.columns if c not in front]]
    main_.drop(columns='prot_any').to_csv(os.path.join(out_dir, 'cohort_assignment_DRAFT.csv'), index=False)
    bk = out[out.is_backup].rename(columns={'rank_in_cohort': 'backup_rank'}).sort_values(['cohort', 'backup_rank']).drop(columns=['is_backup', 'prot_any'])
    bk.to_csv(os.path.join(out_dir, 'backups_DRAFT.csv'), index=False)

    # disposition of each compound in the top-108 subset
    t = L[L.user_top108_contacts == 1][['ligand_id', 'plip_contacts_mean8', 'assay_verdict', 'assay_flag_categories', 'mw', 'prot_flag',
                                         'geo_anchor_nrec', 'geo_in_pocket_nrec', 'geo_all5_nrec', 'pose_agree_2A', 'series']].copy()
    inmain = main_.set_index('ligand_id').cohort; inbk = bk.set_index('ligand_id').cohort
    ser_n = main_.series.value_counts()
    idx_main = [int(L.index[L.ligand_id == l][0]) for l in main_.ligand_id]
    def disp(r):
        if r.ligand_id in inmain.index: return 'SELECTED', f'cohort {inmain[r.ligand_id]}'
        if r.assay_verdict == 'HIGH_RISK': return 'LEFT OUT', 'ADP-Glo interference verdict HIGH_RISK (' + str(r.assay_flag_categories) + ')'
        if r.mw > MAX_MW: return 'LEFT OUT', f'MW {r.mw:.0f} > {MAX_MW:.0f}'
        if r.ligand_id in inbk.index: return 'BACKUP', f'first reserve for cohort {inbk[r.ligand_id]}'
        i = int(L.index[L.ligand_id == r.ligand_id][0])
        a = P.X[i]; B = P.X[idx_main]; inter = B @ a
        tcmax = float((inter / (a.sum() + B.sum(1) - inter + 1e-9)).max())
        if tcmax >= NEAR_DUP_TC: return 'HELD BACK', f'near-duplicate of a selected compound (approx Tc {tcmax:.2f})'
        if ser_n.get(r.series, 0) >= SERIES_CAP: return 'HELD BACK', f'series cap: {int(ser_n[r.series])} compounds of series {r.series} already in the 200'
        return 'HELD BACK', 'ranked below the A1 cut-off on pose-trust (conserved contacts, in-pocket, cross-receptor agreement)'
    dd = t.apply(lambda r: pd.Series(disp(r), index=['status', 'reason']), axis=1)
    t = pd.concat([t, dd], axis=1)
    t['o'] = t.status.map({'SELECTED': 0, 'BACKUP': 1, 'HELD BACK': 2, 'LEFT OUT': 3})
    t.sort_values(['o', 'plip_contacts_mean8'], ascending=[True, False]).drop(columns='o').to_csv(os.path.join(out_dir, 'top108_disposition.csv'), index=False)

    M = main_.merge(L[['ligand_id', 'n_heavy']], on='ligand_id')
    def summ(g):
        return pd.Series(dict(n=len(g), CAUTION=int((g.assay_verdict == 'CAUTION').sum()), prot_flagged=int(g.prot_any.sum()),
                              med_MW=round(g.mw.median()), med_logP=round(g.logP.median(), 2),
                              anchor_ge2=int((g.geo_anchor_nrec >= 2).sum()), in_pocket_ge3=int((g.geo_in_pocket_nrec >= 3).sum()),
                              all5_ge2=int((g.geo_all5_nrec >= 2).sum()), pose_agree_ge2=int((g.pose_agree_2A >= 2).sum()),
                              in_top108=int(g.user_top108_contacts.sum()), med_rank_bestZ=int(g.rank_bestZ.median()), n_series=g.series.nunique()))
    cs = M.groupby('cohort').apply(summ, include_groups=False).reindex(order)
    cs.loc['ALL'] = summ(M)
    cs.to_csv(os.path.join(out_dir, 'cohort_summary.csv'))
    pd.set_option('display.width', 250)
    print(cs.to_string())
    print('\nselected', len(main_), 'unique', main_.ligand_id.nunique(), ' backups', len(bk))
    print('series above the cap in the 200:', {k: int(v) for k, v in main_.series.value_counts().items() if v > SERIES_CAP})
    idx = [int(L.index[L.ligand_id == l][0]) for l in main_.ligand_id]
    Xm = P.X[idx]; inter = Xm @ Xm.T
    tcm = inter / (Xm.sum(1)[:, None] + Xm.sum(1)[None, :] - inter + 1e-9); np.fill_diagonal(tcm, 0)
    print('pairs with approx Tc >= 0.6 among the 200:', int((np.triu(tcm) >= 0.6).sum()), ' max', round(float(tcm.max()), 2))
    print('top-108 disposition:', t.status.value_counts().to_dict())


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
