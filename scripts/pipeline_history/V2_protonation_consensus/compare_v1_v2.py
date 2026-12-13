#!/usr/bin/env python3
"""What changed between the 11-Oct folder (v1, frozen) and this V2 build? Reads both, writes the change log and a report of PASS/FAIL checks.

usage
  python3 -I compare_v1_v2.py --v1 V1_FOLDER --v2 V2_FOLDER --overrides v2_overrides_24.csv --per-receptor v2_redock_per_receptor.csv --out V2_CHANGES_FOLDER

Checks (each printed as [PASS]/[FAIL]; exit status 1 if one fails)
  * the same 6,996 compounds, the same columns plus protonation_v2_update, the same tiers and exclusion reasons;
  * the 5,011 tier-1 rows are identical in every column except five all-library position columns that shift when 24 compounds move, and their SDF records likewise;
  * the headline rank (1-5,011), the plan cohorts, the stability columns and cohort C are identical;
  * the 6,972 rows of the other compounds are identical in every column except those five position columns and the file position of tier-2/3 rows;
  * the shift of every position column of every other compound is exactly the change in the number of the 24 compounds ahead of it (so nothing else moved);
  * the 24 rows: columns that must not change did not; the columns that changed are listed.
Writes  changes_24_compounds.csv, changes_24_columns.csv, compare_v1_v2_report.txt  into --out.
"""
import argparse, os, re, sys
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
for k in ('v1', 'v2', 'overrides', 'per-receptor', 'out'):
    ap.add_argument('--' + k, required=True)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
rep = []
ok_all = True


def say(s=''):
    rep.append(s); print(s)


def report(name, ok, detail=''):
    global ok_all
    ok_all &= bool(ok)
    say(f'[{"PASS" if ok else "FAIL"}] {name} {detail}')


D1 = pd.read_csv(f'{a.v1}/ranking_consensus.csv', dtype=str, keep_default_na=False)
D2 = pd.read_csv(f'{a.v2}/ranking_consensus.csv', dtype=str, keep_default_na=False)
OV = pd.read_csv(a.overrides, dtype=str, keep_default_na=False).set_index('ligand_id')
PR = pd.read_csv(a.per_receptor)
ids24 = list(OV.index)
S24 = set(ids24)
POS = ['rank_consensus_all', 'rank_best_raw_score', 'rank_bestZ_sizecorrected', 'rank_bestZ', 'rank_meanZ']            # all-library positions: they shift when 24 compounds move
NEWCOL = 'protonation_v2_update'

say('1. structure')
report('same 6,996 compounds', set(D1.ligand_id) == set(D2.ligand_id) and len(D1) == len(D2) == 6996 and D1.ligand_id.is_unique and D2.ligand_id.is_unique)
c1, c2 = list(D1.columns), list(D2.columns)
report(f'columns: V2 = v1 plus {NEWCOL} (placed after protonation_likely_wrong), nothing else added, removed or reordered', [c for c in c2 if c != NEWCOL] == c1 and c2.index(NEWCOL) == c1.index('protonation_likely_wrong') + 1)
d1, d2 = D1.set_index('ligand_id'), D2.set_index('ligand_id').loc[D1.ligand_id]
report('tier and exclusion_reason identical for all 6,996 (no compound changed tier)', (d1.tier == d2.tier).all() and (d1.exclusion_reason == d2.exclusion_reason).all())
tier = d1.tier.str[0].astype(int)
T1 = tier == 1
same_cols = [c for c in c1 if c not in POS and c != 'rank']

say('')
say('2. tier 1 (5,011 compounds): nothing but the five all-library position columns may differ')
m = T1.values
x = d1.loc[m, [c for c in c1 if c != 'ligand_id' and c not in POS]]
y = d2.loc[m, x.columns]
report('all columns except the five position columns are identical for every tier-1 compound (cell by cell, as printed)', (x == y).all().all(), f'({x.size:,} cells)')
report('headline rank 1-5,011, rank_band, top_pct_clean, balanced rank, stability columns and plan cohort identical', all((d1.loc[m, c] == d2.loc[m, c]).all() for c in ('rank_consensus_clean', 'rank_band', 'top_pct_clean', 'rank_consensus_balanced_clean', 'robust_top200', 'robust_top500', 'rank_variants_median', 'n_variants_top200', 'plan_cohort_DRAFT')))
report('plan_cohort_DRAFT identical for all 6,996; none of the 24 is in the plan', (d1.plan_cohort_DRAFT == d2.plan_cohort_DRAFT).all() and (d1.loc[ids24, 'plan_cohort_DRAFT'] == '').all())
for c in POS:
    n_ch = int((d1.loc[m, c] != d2.loc[m, c]).sum())
    say(f'      {c:26s} differs for {n_ch:5d} of 5,011 tier-1 compounds (max shift {int((d1.loc[m, c].astype(int) - d2.loc[m, c].astype(int)).abs().max())})')

say('')
say('3. the other 1,961 tier-2/3 compounds')
m2 = (~T1).values & ~d1.index.isin(ids24)
x = d1.loc[m2, same_cols[1:]]
y = d2.loc[m2, x.columns]
report('all columns except the five position columns and the file position `rank` are identical', (x == y).all().all(), f'({x.size:,} cells)')

say('')
say('4. shifts of the position columns of the other 6,972 compounds are exactly explained by the 24 that moved')
oth = ~d1.index.isin(ids24)
for c in POS + ['rank']:
    r1, r2 = d1[c].astype(int), d2[c].astype(int)
    if c == 'rank':                                            # file position: tier blocks are in the order of rank_consensus_all, tier 1 first; the 24 move inside their tier block only
        exp = pd.Series(0, index=d1.index)
        for t in (2, 3):
            mt = (tier == t).values
            q1, q2 = r1[mt], r2[mt]
            s24 = d1.index[mt & d1.index.isin(ids24)]
            for l in d1.index[mt & oth]:
                exp[l] = -int((r1[s24] < r1[l]).sum()) + int((r2[s24] < r2[l]).sum())
    else:
        exp = pd.Series(0, index=d1.index)
        for l in d1.index[oth]:
            exp[l] = -int((r1[ids24] < r1[l]).sum()) + int((r2[ids24] < r2[l]).sum())
    got = (r2 - r1)[oth]
    report(f'{c}: new - old position of every other compound == (24 ahead now) - (24 ahead before)', (got == exp[oth]).all(), f'({int((got != 0).sum()):,} of 6,972 positions changed, max |shift| {int(got.abs().max())})')
for c in ('rank_consensus_all', 'rank_best_raw_score'):
    report(f'{c} is a permutation of 1..6,996 in V2', sorted(d2[c].astype(int)) == list(range(1, 6997)))

say('')
say('5. SDF files')


def sdf_records(path):
    txt = open(path).read()
    recs = txt.split('$$$$\n')
    assert recs[-1] == ''
    return recs[:-1]


def strip_fields(rec, names):
    for n in names:
        rec = re.sub(r'> <' + re.escape(n) + r'>\n[^\n]*\n\n', '', rec)
    return rec


s1 = sdf_records(f'{a.v1}/ranking_consensus_tier1_clean.sdf')
s2 = sdf_records(f'{a.v2}/ranking_consensus_tier1_clean.sdf')
report('tier-1 SDF: same 5,011 records in the same order; each record identical (coordinates, bonds, data fields) except the five position fields',
       len(s1) == len(s2) == 5011 and all(strip_fields(p, POS) == strip_fields(q, POS) for p, q in zip(s1, s2)))
t1 = sdf_records(f'{a.v1}/ranking_consensus_tier2_tier3.sdf')
t2 = sdf_records(f'{a.v2}/ranking_consensus_tier2_tier3.sdf')
n1 = {r.split('\n')[0]: r for r in t1}
n2 = {r.split('\n')[0]: r for r in t2}
same_rec = [l for l in n1 if l not in S24 and strip_fields(n1[l], POS + ['rank']) == strip_fields(n2[l], POS + ['rank'])]
report('tier-2/3 SDF: 1,985 records; the 1,961 others identical except the position fields and `rank`', len(t1) == len(t2) == 1985 and set(n1) == set(n2) and len(same_rec) == 1985 - 24)
report('tier-2/3 SDF: the 24 records are different (new structure and pose)', all(n1[l] != n2[l] for l in ids24))

say('')
say('6. the 24 re-docked compounds')
keep24 = ['ligand_id', 'tier', 'exclusion_reason', 'plan_cohort_DRAFT', 'protonation_issue', 'protonation_detail', 'protonation_likely_wrong', 'pains', 'brenk', 'nih', 'michael_acceptor', 'reactive',
          'thiol_reactive', 'coumarin_chromone', 'luciferase_chemotype', 'redox_cycler', 'chelator', 'dye_like', 'aggregator_risk', 'large_fused_aromatic', 'pains_match', 'brenk_match', 'nih_match',
          'michael_acceptor_match', 'adpglo_verdict', 'adpglo_risk_score', 'mw', 'mw_gt_500', 'n_heavy_atoms', 'logP', 'smiles_parent', 'pose_frame']
report('identity, tier, flags, alerts, MW, heavy atoms, logP and parent structure of the 24 are unchanged', all((d1.loc[ids24, c] == d2.loc[ids24, c]).all() for c in keep24[1:]))
report('column protonation_v2_update is filled for exactly these 24 compounds and empty for all others', set(d2.index[d2[NEWCOL] != '']) == S24)
chg_cols = [c for c in c1 if c != 'ligand_id' and (d1.loc[ids24, c] != d2.loc[ids24, c]).any()]
say('      columns that differ for at least one of the 24: ' + ', '.join(chg_cols))
report('smiles_docked_state and net_charge_docked_state of the 24 changed; net charge rose by one for each', all(d1.at[l, 'smiles_docked_state'] != d2.at[l, 'smiles_docked_state'] and int(d2.at[l, 'net_charge_docked_state']) - int(d1.at[l, 'net_charge_docked_state']) == 1 for l in ids24))

# ----- change table
num = lambda df, c: pd.to_numeric(df[c].replace('', np.nan))
t1m = T1.values
p1 = d1.loc[m, ['p_cons', 'p_geo', 'p_cont', 'p_dock']].astype(float)
keys = sorted(zip(-p1.p_cons, -p1.p_geo, -p1.p_cont, -p1.p_dock, p1.index))


def would_rank(row):
    k = (-float(row.p_cons), -float(row.p_geo), -float(row.p_cont), -float(row.p_dock), row.name)
    return 1 + sum(1 for t in keys if t < k)


rows = []
for l in ids24:
    r1_, r2_ = d1.loc[l], d2.loc[l]
    rows.append(dict(
        ligand_id=l, tier=r2_.tier[0], exclusion_reason=r2_.exclusion_reason, v2_update=r2_[NEWCOL],
        charge_11Oct=int(r1_.net_charge_docked_state), charge_V2=int(r2_.net_charge_docked_state),
        smiles_11Oct=r1_.smiles_docked_state, smiles_V2=r2_.smiles_docked_state,
        bestZ_sizecorrected_11Oct=float(r1_.bestZ_sizecorrected), bestZ_sizecorrected_V2=float(r2_.bestZ_sizecorrected),
        plip_contacts_mean8_11Oct=float(r1_.plip_contacts_mean8), plip_contacts_mean8_V2=float(r2_.plip_contacts_mean8),
        geo_in_pocket_nrec_11Oct=int(r1_.geo_in_pocket_nrec), geo_in_pocket_nrec_V2=int(r2_.geo_in_pocket_nrec),
        geo_anchor_nrec_11Oct=int(r1_.geo_anchor_nrec), geo_anchor_nrec_V2=int(r2_.geo_anchor_nrec),
        pose_agree_2A_11Oct=int(r1_.pose_agree_2A), pose_agree_2A_V2=int(r2_.pose_agree_2A),
        p_dock_11Oct=float(r1_.p_dock), p_dock_V2=float(r2_.p_dock), p_cont_11Oct=float(r1_.p_cont), p_cont_V2=float(r2_.p_cont), p_geo_11Oct=float(r1_.p_geo), p_geo_V2=float(r2_.p_geo),
        p_cons_11Oct=float(r1_.p_cons), p_cons_V2=float(r2_.p_cons), weakest_axis_11Oct=r1_.weakest_axis, weakest_axis_V2=r2_.weakest_axis,
        rank_consensus_all_11Oct=int(r1_.rank_consensus_all), rank_consensus_all_V2=int(r2_.rank_consensus_all),
        position_among_tier1_if_it_were_eligible_11Oct=would_rank(r1_.astype(object) if False else d1.loc[l]), position_among_tier1_if_it_were_eligible_V2=would_rank(d2.loc[l]),
        file_position_11Oct=int(r1_['rank']), file_position_V2=int(r2_['rank']),
        pose_receptor_11Oct=r1_.pose_receptor, pose_receptor_V2=r2_.pose_receptor, pose_vina_score_11Oct=float(r1_.pose_vina_score), pose_vina_score_V2=float(r2_.pose_vina_score),
        best_raw_vina_11Oct=float(r1_.best_raw_vina), best_raw_vina_V2=float(r2_.best_raw_vina),
        plip_key_residues_pose_11Oct=r1_.plip_key_residues_pose, plip_key_residues_pose_V2=r2_.plip_key_residues_pose))
CT = pd.DataFrame(rows)
CT.to_csv(f'{a.out}/changes_24_compounds.csv', index=False, float_format='%.12g')
cc = pd.DataFrame({'column': chg_cols, 'n_of_24_changed': [int((d1.loc[ids24, c] != d2.loc[ids24, c]).sum()) for c in chg_cols]})
cc.to_csv(f'{a.out}/changes_24_columns.csv', index=False)

say('')
say('7. summary of the 24 (V2 against 11 Oct)')
say(f'   bestZ_sizecorrected (lower is better): improved for {(CT.bestZ_sizecorrected_V2 < CT.bestZ_sizecorrected_11Oct).sum()}, worse for {(CT.bestZ_sizecorrected_V2 > CT.bestZ_sizecorrected_11Oct).sum()}; '
    f'median change {np.median(CT.bestZ_sizecorrected_V2 - CT.bestZ_sizecorrected_11Oct):+.3f}, largest improvement {(CT.bestZ_sizecorrected_V2 - CT.bestZ_sizecorrected_11Oct).min():+.3f} ({CT.ligand_id[(CT.bestZ_sizecorrected_V2 - CT.bestZ_sizecorrected_11Oct).idxmin()]}), largest loss {(CT.bestZ_sizecorrected_V2 - CT.bestZ_sizecorrected_11Oct).max():+.3f} ({CT.ligand_id[(CT.bestZ_sizecorrected_V2 - CT.bestZ_sizecorrected_11Oct).idxmax()]})')
say(f'   plip_contacts_mean8: up for {(CT.plip_contacts_mean8_V2 > CT.plip_contacts_mean8_11Oct).sum()}, down for {(CT.plip_contacts_mean8_V2 < CT.plip_contacts_mean8_11Oct).sum()}, equal for {(CT.plip_contacts_mean8_V2 == CT.plip_contacts_mean8_11Oct).sum()}')
say(f'   p_cons: up for {(CT.p_cons_V2 > CT.p_cons_11Oct).sum()}, down for {(CT.p_cons_V2 < CT.p_cons_11Oct).sum()}, equal for {(CT.p_cons_V2 == CT.p_cons_11Oct).sum()}; limiting family changed for {(CT.weakest_axis_V2 != CT.weakest_axis_11Oct).sum()}')
for N in (50, 100, 200, 500):
    n1_ = int((CT.position_among_tier1_if_it_were_eligible_11Oct <= N).sum()); n2_ = int((CT.position_among_tier1_if_it_were_eligible_V2 <= N).sum())
    say(f'   would sit in the tier-1 top {N} (if eligible): 11 Oct {n1_}, V2 {n2_}')
say('   all 24 stay in tier 2 (20) or tier 3 (4): they are not eligible for the headline ranking, and none is in the selection plan.')

open(f'{a.out}/compare_v1_v2_report.txt', 'w').write('\n'.join(rep) + '\n' + ('\nALL CHECKS PASSED\n' if ok_all else '\nSOME CHECKS FAILED\n'))
print('\nALL CHECKS PASSED' if ok_all else '\nSOME CHECKS FAILED')
sys.exit(0 if ok_all else 1)
