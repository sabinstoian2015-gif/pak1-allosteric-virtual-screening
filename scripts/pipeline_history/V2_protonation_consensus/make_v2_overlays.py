#!/usr/bin/env python3
"""V2 update: build the source tables of the V2 build from the 11-Oct sources and the results of the protonation-V2 re-dock of 24 compounds.

usage
  python3 -I make_v2_overlays.py --final-properties FINAL_properties.csv --ensemble-csv full_library_ensemble_ranked.csv --plip full_plip_vina_interactions.csv \
      --poses-dir vina_poses --v2-folder PAK1_JOB4_PROTONATION_V2 --out NEW_FOLDER

What it does (the sources are only read; NEW_FOLDER must not exist)
  The V2 protonation workflow changed the docked protonation state of 24 library compounds (changed_compounds_24.csv of the V2 folder). Those 24 compounds were docked again in the
  four receptors (redock24/v2) and PLIP was run on the new top poses (redock24/plip/plip_v2_interactions.csv, same script and flags as the 11-Oct run; the same install reproduces
  the recorded 11-Oct PLIP table exactly on the old poses). This script replaces, for these 24 compounds only, everything that depends on the docked state:
     FINAL_properties_V2.csv            state SMILES, net charge, Vina scores, PLIP residue lists (and the counts derived from them); GNINA and gate columns of the 24 are left empty
     full_library_ensemble_ranked_V2.csv   Vina scores and Z-scores of the 24, with the mean and SD of each receptor FIXED at their 11-Oct values (the "frozen reference"), ensemble rank recomputed
     full_plip_vina_interactions_V2.csv  the 749 PLIP rows of the 24 replaced by the 772 rows of the new poses
     poses/<receptor>/<id>_out.pdbqt     hard links to the 11-Oct poses, except the 96 new poses of the 24 compounds (copies)
  The functions that turn a PLIP table into residue lists and counts are first checked against all 6,972 unchanged compounds (they must reproduce the 11-Oct columns exactly).
  Everything for the other 6,972 compounds is asserted identical to the 11-Oct source.
Also written: v2_overrides_24.csv (one row per compound), v2_redock_per_receptor.csv (96 rows: 11-Oct, same-state re-dock and V2 numbers side by side), overlay_report.txt.
"""
import argparse, hashlib, json, os, shutil, sys
import numpy as np
import pandas as pd

RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
KEY = [299, 315, 319, 328, 344, 406, 407, 408]
KEYNAME = {299: 'Lys299', 315: 'Glu315', 319: 'Met319', 328: 'Val328', 344: 'Met344', 406: 'Thr406', 407: 'Asp407', 408: 'Phe408'}
PLIP_COLS = ['ligand_id', 'receptor', 'pose_source', 'interaction_type', 'resname', 'resnr_model', 'resnr_real', 'chain', 'distance', 'protisdon', 'ligcoo']

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for k in ('final-properties', 'ensemble-csv', 'plip', 'poses-dir', 'v2-folder', 'out'):
    ap.add_argument('--' + k, required=True)
a = ap.parse_args()
out = os.path.abspath(a.out)
if os.path.exists(out):
    sys.exit(f'{out} exists; give a new folder')
os.makedirs(out)
rep = []


def say(s=''):
    rep.append(s); print(s)


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for blk in iter(lambda: fh.read(1 << 20), b''):
            h.update(blk)
    return h.hexdigest()


f5 = lambda x: np.array([float('%.5f' % v) for v in np.ravel(x)]).reshape(np.shape(x))

# ------------------------------------------------------------------------------------------------------------------------------ read
V2D = a.v2_folder
F = pd.read_csv(a.final_properties, dtype=str, keep_default_na=False)
assert F.ligand_id.is_unique and len(F) == 6996
F = F.set_index('ligand_id')
E = pd.read_csv(a.ensemble_csv)
E_order = list(E.ligand_id)
E = E.set_index('ligand_id')
I = pd.read_csv(a.plip, dtype=str, keep_default_na=False)
assert list(I.columns) == PLIP_COLS, list(I.columns)
CH = pd.read_csv(f'{V2D}/changed_compounds_24.csv', dtype=str, keep_default_na=False).set_index('ligand_id')
ids24 = list(CH.index)
assert len(ids24) == 24 and set(ids24) == set(open(f'{V2D}/redock24/ids24.txt').read().split())
S2 = pd.read_csv(f'{V2D}/states_v2.csv', dtype=str, keep_default_na=False).set_index('ligand_id')
SB = pd.read_csv(f'{V2D}/states_baseline_job4_reproduced.csv', dtype=str, keep_default_na=False).set_index('ligand_id')
assert set(S2.index) == set(F.index) == set(SB.index)
say('1. the V2 state tables against the 11-Oct library table')
d_base = (F.final_smiles_protonation_state != SB.loc[F.index, 'final_smiles'])
d_v2 = (F.final_smiles_protonation_state != S2.loc[F.index, 'final_smiles'])
assert int(d_base.sum()) == 0 and set(F.index[d_v2]) == set(ids24)
assert (F.loc[ids24, 'final_smiles_protonation_state'] == CH.final_smiles).all() and (F.loc[ids24, 'net_charge'] == CH.net_charge).all()
assert (S2.loc[ids24, 'final_smiles'] == CH.final_smiles_v2).all() and (S2.loc[ids24, 'net_charge'] == CH.net_charge_v2).all()
assert ((F.net_charge.astype(int) - S2.loc[F.index, 'net_charge'].astype(int)).loc[ids24] == -(CH.net_charge_v2.astype(int) - CH.net_charge.astype(int))).all()
dq = (CH.net_charge_v2.astype(int) - CH.net_charge.astype(int))
assert (dq == 1).all()
say(f'   state SMILES of the 11-Oct table == baseline states reproduced by the V2 workflow for all 6,996; == V2 states for {6996 - len(ids24):,}; the {len(ids24)} that differ are exactly changed_compounds_24.csv')
say(f'   every one of the 24 gains one positive unit of net charge (loses one negative charge): net charge {dict(pd.Series(CH.net_charge.astype(int)).value_counts())} -> {dict(pd.Series(CH.net_charge_v2.astype(int)).value_counts())}')

# ------------------------------------------------------------------------------------------------------------------------------ PLIP -> residue lists (function validated on the unchanged compounds)
def pair_tables(P):
    P = P.copy()
    P['rr'] = P.resnr_real.astype(int)
    keys = {}
    nint = {}
    for (l, r), g in P.groupby(['ligand_id', 'receptor']):
        nint[(l, r)] = len(g)
        keys[(l, r)] = sorted(set(g.rr[g.rr.isin(KEY)]))
    return keys, nint


def lists_to_columns(keys, nint, lig):
    row = {}
    sizes = []
    for r in RECS:
        k = keys.get((lig, r), [])
        row['plipVINA_novartis_res_' + r] = ','.join(str(x) for x in k)
        row['plipVINA_n_interactions_' + r] = str(nint.get((lig, r), 0))
        sizes.append(len(k))
    for num, nm in KEYNAME.items():
        row[f'plipVINA_{nm}_nreceptors'] = str(sum(num in keys.get((lig, r), []) for r in RECS))
    row['plipVINA_mean_n_novartis_res'] = repr(float(np.mean(sizes)))
    return row


keys_all, nint_all = pair_tables(I)
say('')
say('2. PLIP residue lists and counts derived from the recorded 11-Oct PLIP table must reproduce the 11-Oct columns of FINAL_properties for the unchanged compounds')
chk_cols = ['plipVINA_novartis_res_' + r for r in RECS] + ['plipVINA_n_interactions_' + r for r in RECS] + [f'plipVINA_{nm}_nreceptors' for nm in KEYNAME.values()] + ['plipVINA_mean_n_novartis_res']
others = [l for l in F.index if l not in set(ids24)]
bad = {c: 0 for c in chk_cols}
for l in others:
    row = lists_to_columns(keys_all, nint_all, l)
    for c in chk_cols:
        v, w = row[c], F.at[l, c]
        if c == 'plipVINA_mean_n_novartis_res':
            if abs(float(v) - float(w)) > 1e-12:
                bad[c] += 1
        elif v != w:
            bad[c] += 1
for c in chk_cols:
    say(f'   {c:36s} differs from FINAL_properties in {bad[c]} of {len(others):,} unchanged compounds')
assert all(v == 0 for v in bad.values()), 'PLIP -> columns derivation does not reproduce FINAL_properties'

# ------------------------------------------------------------------------------------------------------------------------------ re-dock results of the 24
SC = pd.read_csv(f'{V2D}/redock24/redock24_scores_long.csv')
assert len(SC) == 192 and SC.inbox.all() and set(SC.set) == {'base', 'v2'}
sc = {(s, r, i): v for s, r, i, v in zip(SC.set, SC.rec, SC.id, SC.score)}
nm = {(s, r, i): v for s, r, i, v in zip(SC.set, SC.rec, SC.id, SC.nmodes)}
assert len(sc) == 192 and all((s, r, i) in sc for s in ('base', 'v2') for r in RECS for i in ids24)


def top_score(path):
    for l in open(path):
        if l.startswith('REMARK VINA RESULT'):
            return float(l.split()[3])
    raise ValueError(path)


say('')
say('3. the new poses against the score table')
mism = 0
for s in ('base', 'v2'):
    for r in RECS:
        for i in ids24:
            p = f'{V2D}/redock24/{s}/dock/{r}/{i}_out.pdbqt'
            if abs(top_score(p) - sc[(s, r, i)]) > 5e-4:
                mism += 1
assert mism == 0
say('   top-model score in each of the 192 pdbqt files == redock24_scores_long.csv (3 decimals); all 192 docked inside the box')

P1 = pd.read_csv(f'{V2D}/redock24/plip/plip_v2_interactions.csv', dtype=str, keep_default_na=False)
PB = pd.read_csv(f'{V2D}/redock24/plip/plip_base_interactions.csv', dtype=str, keep_default_na=False)
PO = pd.read_csv(f'{V2D}/redock24/plip/plip_orig_interactions.csv', dtype=str, keep_default_na=False)
for nme, T_ in (('v2', P1), ('base', PB), ('orig', PO)):
    assert list(T_.columns) == PLIP_COLS and set(T_.ligand_id) == set(ids24) and set(T_.receptor) == set(RECS) and set(T_.pose_source) == {'vina'}, nme
    st = pd.read_csv(f'{V2D}/redock24/plip/plip_{nme}_status.csv')
    assert len(st) == 96 and (st.status == 'OK').all() and (st.n_sites > 0).all()
say('')
say('4. PLIP run of the 24 (redock24/plip)')
rec24 = I[I.ligand_id.isin(ids24)]
norm = lambda d: d.sort_values(['ligand_id', 'receptor', 'interaction_type', 'resnr_real', 'distance']).reset_index(drop=True)
same_orig = norm(PO).equals(norm(rec24))
say(f'   PLIP on the ORIGINAL 11-Oct poses of the 24 compounds vs the recorded 11-Oct table: {len(PO)} vs {len(rec24)} rows, all {len(PLIP_COLS)} columns identical: {same_orig}')
assert same_orig
keys_new, nint_new = pair_tables(P1)
keys_b, nint_b = pair_tables(PB)
for l in ids24:
    for r in RECS:
        assert (l, r) in nint_new and (l, r) in nint_b
# atom count check (ligand atoms of the complex == atoms of the pdbqt top model), done by the PLIP script's own report; repeated here from the status files
for nme in ('base', 'v2'):
    st = pd.read_csv(f'{V2D}/redock24/plip/plip_{nme}_status.csv')
    for _, x in st.iterrows():
        c = 0
        for l in open(f'{V2D}/redock24/{nme}/dock/{x.receptor}/{x.ligand_id}_out.pdbqt'):
            if l.startswith('ENDMDL'):
                break
            if l.startswith(('ATOM', 'HETATM')):
                c += 1
        assert c == x.n_atoms, (nme, x.receptor, x.ligand_id, c, x.n_atoms)
say('   ligand atoms in each of the 192 PLIP complexes == atoms of the top model of the pdbqt file it was built from')

# ------------------------------------------------------------------------------------------------------------------------------ the frozen reference and the new tables
Vref = F[['vina_' + r for r in RECS]].astype(float)
mu, sd = Vref.mean(), Vref.std(ddof=0)
V2 = Vref.copy()
for r in RECS:
    for i in ids24:
        V2.at[i, 'vina_' + r] = sc[('v2', r, i)]
Zu = (V2 - mu) / sd
Z5 = pd.DataFrame(f5(Zu.values), index=Zu.index, columns=Zu.columns)
Zref = pd.DataFrame(f5(((Vref - mu) / sd).values), index=Vref.index, columns=Vref.columns)
assert (Zref.values == E.loc[Vref.index, ['z_' + r for r in RECS]].values).all(), 'the 11-Oct Z-scores are not reproduced from the 11-Oct Vina scores'
unch = [l for l in F.index if l not in set(ids24)]
assert (Z5.loc[unch].values == Zref.loc[unch].values).all()
ens5 = pd.Series(f5(Zu.mean(axis=1).values), index=Zu.index)
assert (f5(((Vref - mu) / sd).mean(axis=1).values) == E.loc[Vref.index, 'ensemble_zscore'].values).all()

# ensemble rank: validate the method on the 11-Oct table, then apply
def ens_rank(z, order):
    s = pd.Series(z.loc[order].values, index=order)
    r = s.rank(method='first').astype(int)
    return r


rk_old = ens_rank(E.ensemble_zscore, E_order)
assert (rk_old.loc[E.index] == E.ensemble_rank).all(), 'ensemble_rank method not reproduced'
say('')
say('5. frozen reference')
say('   per-receptor mean and population SD of the 11-Oct Vina scores of all 6,996 compounds (fixed for V2):')
for r in RECS:
    say(f'     {r}: mean {mu["vina_" + r]:.6f}  SD {sd["vina_" + r]:.6f}')
say('   the Z-scores of the other 6,972 compounds are unchanged by construction; the 24 are placed on the same scale')

# ---- FINAL_properties_V2.csv
F2 = F.copy()
blank_cols = [c for c in F.columns if c.startswith(('gnina_', 'plipGNINA_', 'plipVINA_job3gate')) or c in ('selected_for_gnina', 'rank_vina_mean')]
for l in ids24:
    for r in RECS:
        F2.at[l, 'vina_' + r] = f'{sc[("v2", r, l)]:.3f}'
    F2.at[l, 'vina_mean_4receptors'] = f'{np.mean([sc[("v2", r, l)] for r in RECS]):.3f}'
    for k, v in lists_to_columns(keys_new, nint_new, l).items():
        F2.at[l, k] = v
    F2.at[l, 'final_smiles_protonation_state'] = CH.at[l, 'final_smiles_v2']
    F2.at[l, 'net_charge'] = CH.at[l, 'net_charge_v2']
    for c in blank_cols:
        F2.at[l, c] = ''
    F2.at[l, 'run_settings'] = 'UniDock1.1.0 vina exh16 nm9 seed42; V2 protonation state re-docked 14 Oct 2026 (PAK1_JOB4_PROTONATION_V2/redock24/v2); PLIP 3.0.1 same flags as 11 Oct'
# the vina_mean_4receptors format of the 11-Oct table is reproduced by the same formatting
fm = (Vref.mean(axis=1).map(lambda x: f'{x:.3f}')).loc[unch]
assert (fm == F.loc[unch, 'vina_mean_4receptors']).mean() > 0.999, (fm == F.loc[unch, 'vina_mean_4receptors']).mean()
assert (F2.loc[unch] == F.loc[unch]).all().all()
changed_cols = [c for c in F.columns if (F2.loc[ids24, c] != F.loc[ids24, c]).any()]
say('')
say('6. FINAL_properties_V2.csv: columns that differ from the 11-Oct table (24 rows only): ' + ', '.join(changed_cols))
say(f'   ({len(blank_cols)} columns that describe the 11-Oct poses (GNINA rescoring, gate counts, ranks) are left empty for the 24; the score does not use them)')
F2.reset_index().to_csv(f'{out}/FINAL_properties_V2.csv', index=False)

# ---- ensemble csv
E2 = E.copy()
for r in RECS:
    E2.loc[ids24, 'vina_' + r] = [sc[('v2', r, l)] for l in ids24]
    E2['z_' + r] = Z5['vina_' + r].loc[E2.index].values
E2['ensemble_zscore'] = ens5.loc[E2.index].values
rk_new = ens_rank(E2.ensemble_zscore, E_order)
E2['ensemble_rank'] = rk_new.loc[E2.index].values
E2 = E2.loc[rk_new.sort_values().index]
E2.index.name = 'ligand_id'
assert (E2.drop(index=ids24).sort_index().drop(columns=['ensemble_rank']) == E.drop(index=ids24).sort_index().drop(columns=['ensemble_rank'])).all().all()
E2.reset_index()[['ensemble_rank', 'ligand_id'] + [c for c in E.columns if c != 'ensemble_rank']].to_csv(f'{out}/full_library_ensemble_ranked_V2.csv', index=False)
say(f'7. full_library_ensemble_ranked_V2.csv: Vina scores, Z-scores and ensemble z-score of the 24 replaced (frozen reference), ensemble_rank recomputed ({int((E2.ensemble_rank != E.loc[E2.index, "ensemble_rank"]).sum()):,} compounds change position); the other columns of the other 6,972 are identical')

# ---- PLIP table
I2 = pd.concat([I[~I.ligand_id.isin(ids24)], P1], ignore_index=True)
assert len(I2) == len(I) - len(rec24) + len(P1)
I2.to_csv(f'{out}/full_plip_vina_interactions_V2.csv', index=False)
say(f'8. full_plip_vina_interactions_V2.csv: {len(rec24)} rows of the 24 replaced by {len(P1)} rows ({len(I2):,} rows in all)')

# ---- poses
os.makedirs(f'{out}/poses')
n_link = n_copy = 0
for r in RECS:
    os.makedirs(f'{out}/poses/{r}')
    for fn in os.listdir(f'{a.poses_dir}/{r}'):
        if not fn.endswith('_out.pdbqt'):
            continue
        lid = fn[:-len('_out.pdbqt')]
        dst = f'{out}/poses/{r}/{fn}'
        if lid in set(ids24):
            shutil.copyfile(f'{V2D}/redock24/v2/dock/{r}/{fn}', dst); n_copy += 1
        else:
            try:
                os.link(f'{a.poses_dir}/{r}/{fn}', dst)
            except OSError:
                shutil.copyfile(f'{a.poses_dir}/{r}/{fn}', dst)
            n_link += 1
assert n_copy == 96 and n_link == 4 * 6996 - 96
say(f'9. poses/: {n_link:,} poses of the unchanged compounds (links/copies of the 11-Oct files) and {n_copy} new poses')

# ---- per-compound and per-receptor change tables
B = {(s, r, i): sc[(s, r, i)] for s in ('base', 'v2') for r in RECS for i in ids24}
orig_vina = {(r, i): float(F.at[i, 'vina_' + r]) for r in RECS for i in ids24}
rows = []
for i in ids24:
    for r in RECS:
        kv, kb, ko = keys_new.get((i, r), []), keys_b.get((i, r), []), keys_all.get((i, r), [])
        rows.append(dict(ligand_id=i, receptor=r, vina_11Oct=orig_vina[(r, i)], vina_redock_same_state=B[('base', r, i)], vina_V2=B[('v2', r, i)],
                         change_V2_vs_11Oct=round(B[('v2', r, i)] - orig_vina[(r, i)], 3), search_noise_same_state_redock_vs_11Oct=round(B[('base', r, i)] - orig_vina[(r, i)], 3),
                         change_V2_vs_same_state_redock=round(B[('v2', r, i)] - B[('base', r, i)], 3),
                         z_11Oct=Zref.at[i, 'vina_' + r], z_V2=Z5.at[i, 'vina_' + r],
                         key_residues_11Oct=' '.join(map(str, ko)), key_residues_redock_same_state=' '.join(map(str, kb)), key_residues_V2=' '.join(map(str, kv)),
                         n_key_11Oct=len(ko), n_key_redock_same_state=len(kb), n_key_V2=len(kv),
                         pose_V2_sha256=sha(f'{out}/poses/{r}/{i}_out.pdbqt')))
pr = pd.DataFrame(rows)
pr.to_csv(f'{out}/v2_redock_per_receptor.csv', index=False)
ov = []
for i in ids24:
    g = pr[pr.ligand_id == i]
    ov.append(dict(ligand_id=i, state_11Oct=CH.at[i, 'final_smiles'], charge_11Oct=int(CH.at[i, 'net_charge']), state_V2=CH.at[i, 'final_smiles_v2'], charge_V2=int(CH.at[i, 'net_charge_v2']),
                   v2_rule=CH.at[i, 'why'], v2_site_evidence=CH.at[i, 'vetoes_json'],
                   mean_vina_11Oct=round(g.vina_11Oct.mean(), 3), mean_vina_redock_same_state=round(g.vina_redock_same_state.mean(), 3), mean_vina_V2=round(g.vina_V2.mean(), 3),
                   mean_key_residues_11Oct=g.n_key_11Oct.mean(), mean_key_residues_redock_same_state=g.n_key_redock_same_state.mean(), mean_key_residues_V2=g.n_key_V2.mean()))
pd.DataFrame(ov).to_csv(f'{out}/v2_overrides_24.csv', index=False)
say('')
say('10. noise floor and effect, over the 96 compound-receptor pairs (kcal/mol)')
say(f'   same-state re-dock minus 11-Oct (search noise only): mean {pr.search_noise_same_state_redock_vs_11Oct.mean():+.3f}, SD {pr.search_noise_same_state_redock_vs_11Oct.std():.3f}, max |.| {pr.search_noise_same_state_redock_vs_11Oct.abs().max():.3f}')
say(f'   V2 minus same-state re-dock (protonation effect + search noise): mean {pr.change_V2_vs_same_state_redock.mean():+.3f}, SD {pr.change_V2_vs_same_state_redock.std():.3f}, max |.| {pr.change_V2_vs_same_state_redock.abs().max():.3f}')
say(f'   V2 minus 11-Oct (what changes in the table): mean {pr.change_V2_vs_11Oct.mean():+.3f}, SD {pr.change_V2_vs_11Oct.std():.3f}, max |.| {pr.change_V2_vs_11Oct.abs().max():.3f}')
open(f'{out}/overlay_report.txt', 'w').write('\n'.join(rep) + '\n')
print('done ->', out)
