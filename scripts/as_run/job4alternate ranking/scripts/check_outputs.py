#!/usr/bin/env python3
"""Independent checks of ranking_best_score.sdf / .csv against the source tables. Reads only; prints a report (redirect it to a file).

usage: python3 -I check_outputs.py OUT_FOLDER FINAL_properties.csv ASSAY_FLAGS_all_compounds.csv protonation_flags.csv full_plip_vina_interactions.csv \
           POSES_DIR RAW_CRYSTAL_DIR [anchor_all.csv] [library_ranking_master.csv]
The SDF is parsed here with its own small reader (no code shared with the builder except the atomic weights).
"""
import sys, os, json
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import minismiles as ms

out, fp, af, lf, plip, poses, raw = sys.argv[1:8]
anchor = sys.argv[8] if len(sys.argv) > 8 and sys.argv[8] != '-' else None
master = sys.argv[9] if len(sys.argv) > 9 else None
RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
AW = {'H': 1.008, 'B': 10.811, 'C': 12.011, 'N': 14.007, 'O': 15.999, 'F': 18.998, 'Si': 28.086, 'P': 30.974, 'S': 32.065, 'Cl': 35.453, 'Se': 78.96, 'Br': 79.904, 'I': 126.904}
V0 = {'B': 3, 'C': 4, 'N': 3, 'O': 2, 'P': 3, 'S': 2, 'F': 1, 'Cl': 1, 'Br': 1, 'I': 1, 'Si': 4, 'Se': 2}
HIGHER = {'N': (3, 5), 'P': (3, 5), 'S': (2, 4, 6), 'Se': (2, 4, 6)}
ok_all = True


def report(name, ok, detail=''):
    global ok_all
    ok_all &= bool(ok)
    print(f'[{"PASS" if ok else "FAIL"}] {name} {detail}')


# ---------------------------------------------------------------- own SDF reader
def read_sdf(path):
    recs = []
    txt = open(path).read()
    for rec in txt.split('$$$$\n'):
        if not rec.strip():
            continue
        L = rec.split('\n')
        name = L[0]
        na, nb = int(L[3][0:3]), int(L[3][3:6])
        el, X = [], []
        for l in L[4:4 + na]:
            X.append((float(l[0:10]), float(l[10:20]), float(l[20:30]))); el.append(l[31:34].strip())
        bonds = [(int(l[0:3]) - 1, int(l[3:6]) - 1, int(l[6:9])) for l in L[4 + na:4 + na + nb]]
        chg = {}
        k = 4 + na + nb
        while not L[k].startswith('M  END'):
            if L[k].startswith('M  CHG'):
                n = int(L[k][6:9]); toks = L[k][9:].split()
                for q in range(n):
                    chg[int(toks[2 * q]) - 1] = int(toks[2 * q + 1])
            k += 1
        fields = {}
        k += 1
        while k < len(L):
            if L[k].startswith('> <'):
                key = L[k][3:L[k].index('>', 3)]
                fields[key] = L[k + 1]
                k += 2
            else:
                k += 1
        recs.append(dict(name=name, el=el, X=np.array(X), bonds=bonds, chg=chg, fields=fields))
    return recs


S = read_sdf(f'{out}/ranking_best_score.sdf')
D = pd.read_csv(f'{out}/ranking_best_score.csv', dtype=str, keep_default_na=False)
F = pd.read_csv(fp, dtype=str, keep_default_na=False).set_index('ligand_id')
AF = pd.read_csv(af, dtype=str, keep_default_na=False).set_index('ligand_id')
LF = pd.read_csv(lf, dtype=str, keep_default_na=False).set_index('ligand_id')

report('SDF records == CSV rows == 6996', len(S) == len(D) == 6996, f'({len(S)}, {len(D)})')
report('SDF order and names == CSV order', [s['name'] for s in S] == list(D.ligand_id))
report('ligand_id unique', D.ligand_id.is_unique and D.ligand_id.isin(F.index).all() and len(set(D.ligand_id) ^ set(F.index)) == 0)

# ---------------------------------------------------------------- chemistry of every SDF record
bad_h, bad_mass, bad_len, bad_el = [], [], [], []
mass_dev = []
for s, r in zip(S, D.itertuples()):
    n = len(s['el'])
    bsum = np.zeros(n)
    for i, j, o in s['bonds']:
        bsum[i] += o; bsum[j] += o
    H = np.zeros(n, int)
    for i in range(n):
        e = s['el'][i]; q = s['chg'].get(i, 0)
        tv = V0[e] + (q if e in ('N', 'O', 'S', 'P', 'F', 'Cl', 'Br', 'I', 'Se') else (-q if e == 'B' else -abs(q)))
        cand = [tv] if e not in HIGHER or q != 0 else [v for v in HIGHER[e] if v >= bsum[i]] or [tv]
        tgt = next((v for v in cand if v >= bsum[i]), None)
        if tgt is None:
            bad_h.append((r.ligand_id, i, e)); break
        H[i] = int(round(tgt - bsum[i]))
    mass = sum(AW[e] for e in s['el']) + H.sum() * AW['H']
    qsum = sum(s['chg'].values())
    pq = sum(ms.parse(F.loc[r.ligand_id, 'parent_neutral_smiles']).chg)       # 3 library parents carry a permanent charge (already in the parent)
    dev = mass - (qsum - pq) * AW['H'] - float(F.loc[r.ligand_id, 'mw_parent'])
    mass_dev.append(dev)
    if abs(dev) > 0.03:
        bad_mass.append((r.ligand_id, round(dev, 3), qsum))
    if qsum != int(F.loc[r.ligand_id, 'net_charge']):
        bad_el.append((r.ligand_id, qsum, F.loc[r.ligand_id, 'net_charge']))
    d = np.array([np.linalg.norm(s['X'][i] - s['X'][j]) for i, j, o in s['bonds']])
    if len(d) and (d.min() < 0.95 or d.max() > 2.2):
        bad_len.append((r.ligand_id, round(d.min(), 2), round(d.max(), 2)))
report('no atom with impossible valence (bond orders + charge)', not bad_h, str(bad_h[:5]))
report('formal charge sum == net_charge of the docked state', not bad_el, str(bad_el[:5]))
report('mass from the SDF bonds/charges (H count by valence), corrected for the H gained/lost on ionisation, == mw_parent within 0.03', not bad_mass,
       f'(max |dev| {np.abs(mass_dev).max():.3f}; outliers {bad_mass[:6]})')
report('all bond lengths in 0.95-2.2 A', not bad_len, str(bad_len[:5]))

# ---------------------------------------------------------------- coordinates: rigid copy of the pose, 4zloA frame
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import molgraph as mg
rng = np.random.default_rng(0)
sample = rng.choice(len(S), 600, replace=False)
worst = 0.0; bad_el_ms = 0
for k in sample:
    s, r = S[k], D.iloc[k]
    sc, el, X = mg.read_pose(f'{poses}/{r.best_receptor}/{r.ligand_id}_out.pdbqt')
    if sorted(el) != sorted(s['el']):
        bad_el_ms += 1; continue
    d0 = np.sort(np.linalg.norm(X[:, None] - X[None], axis=2)[np.triu_indices(len(X), 1)])
    d1 = np.sort(np.linalg.norm(s['X'][:, None] - s['X'][None], axis=2)[np.triu_indices(len(X), 1)])
    worst = max(worst, np.abs(d0 - d1).max())
report('600 random SDF poses: element multiset and all inter-atomic distances equal the pdbqt pose', bad_el_ms == 0 and worst < 2e-3, f'(max deviation {worst:.4f} A)')
cen = np.array([s['X'].mean(0) for s in S])
ref = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(f'{raw}/4zloA_ligand_crystal.pdb') if l.startswith(('ATOM', 'HETATM'))]).mean(0)
dist = np.linalg.norm(cen - ref, axis=1)
report('pose centroids in the 4zloA frame sit near the 4zloA pocket', dist.max() < 20, f'(median {np.median(dist):.1f}, 95th pct {np.percentile(dist, 95):.1f}, max {dist.max():.1f} A from the 4zloA crystal-ligand centroid)')
tr = json.load(open(f'{out}/receptor_to_4zloA_transform.json'))
for r_ in RECS:
    c = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(f'{raw}/{r_}_ligand_crystal.pdb') if l.startswith(('ATOM', 'HETATM'))]).mean(0)
    c2 = np.array(tr[r_]['rotation']) @ c + np.array(tr[r_]['translation'])
    report(f'crystal ligand of {r_} moved to the 4zloA frame lands near the 4zloA crystal ligand', np.linalg.norm(c2 - ref) < 3.0, f'({np.linalg.norm(c2 - ref):.2f} A centroid distance, Calpha core RMSD {tr[r_]["rmsd_core_A"]} A on {tr[r_]["n_ca_core"]} atoms)')

# ---------------------------------------------------------------- scores and rank
V = F.loc[D.ligand_id, ['vina_' + r for r in RECS]].astype(float).values
bs = V.min(1)
report('best_score == min of the four Vina scores (3 decimals)', np.allclose(D.best_score.astype(float).values, bs, atol=5e-4))
report('best_receptor has that score', all(abs(V[i, RECS.index(D.best_receptor[i])] - bs[i]) < 1e-9 for i in range(len(D))))
rk = D['rank'].astype(int).values
srt = list(zip(D.best_score.astype(float), D.ligand_id))
report('rank is 1..6996 in order of (best score, ligand_id)', (rk == np.arange(1, len(D) + 1)).all() and srt == sorted(srt))
report('only one receptor listed per compound (no per-receptor score columns in the CSV)', not any(c.startswith('vina_') for c in D.columns))

# ---------------------------------------------------------------- PLIP
res_from_final = [set(int(x) for x in F.loc[l, 'plipVINA_novartis_res_' + rec].split(',') if x) for l, rec in zip(D.ligand_id, D.best_receptor)]
mine = [set(int(x) for x in v.split(',') if x) for v in D.plip_key_residues_best_pose]
report('PLIP key residues of the best pose == plipVINA_novartis_res_<best receptor> of FINAL_properties', mine == res_from_final)
for col, num in (('glu315_plip', 315), ('lys299_plip', 299), ('thr406_plip', 406)):
    report(f'{col} == residue {num} in that list', all((num in s) == (v == 'Yes') for s, v in zip(res_from_final, D[col])))
report('plip_n_key_residues_best_pose == size of that list', all(len(s) == int(n) for s, n in zip(res_from_final, D.plip_n_key_residues_best_pose)))
I = pd.read_csv(plip, usecols=['ligand_id', 'receptor', 'interaction_type', 'resname', 'resnr_real'], dtype=str, keep_default_na=False)
I = I[(I.resnr_real == '315') & I.interaction_type.isin(['hydrogen_bond', 'salt_bridge'])]
polset = set(zip(I.ligand_id, I.receptor))
report('glu315_hbond_or_saltbridge_plip == PLIP hydrogen_bond/salt_bridge to residue 315 in the best receptor', all(((l, r) in polset) == (v == 'Yes') for l, r, v in zip(D.ligand_id, D.best_receptor, D.glu315_hbond_or_saltbridge_plip)))
yes108 = set(D.ligand_id[D.plip_score_ge_3_5 == 'Yes'])
report('plip_score_ge_3_5 is Yes for exactly 108 compounds, those with plipVINA_mean_n_novartis_res >= 3.5', len(yes108) == 108 and yes108 == set(F.index[F.plipVINA_mean_n_novartis_res.astype(float) >= 3.5]))
if master:
    M = pd.read_csv(master, dtype=str, keep_default_na=False).set_index('ligand_id')
    report('... and they are the compounds of your top-108 list (on_user_top108_contacts of library_ranking_master.csv)', yes108 == set(M.index[M.on_user_top108_contacts == '1']))
report('plip_score_4receptor_mean == plipVINA_mean_n_novartis_res', np.allclose(D.plip_score_4receptor_mean.astype(float).values, F.loc[D.ligand_id, 'plipVINA_mean_n_novartis_res'].astype(float).values))

# ---------------------------------------------------------------- 4 A contacts against the earlier anchor table
if anchor:
    A = pd.read_csv(anchor).set_index(['ligand_id', 'receptor'])
    idx = list(zip(D.ligand_id, D.best_receptor))
    for col, acol in (('glu315_within_4A', 'res_Glu315'), ('lys299_within_4A', 'res_Lys299'), ('thr406_within_4A', 'res_Thr406')):
        a_ = A.loc[idx, acol].values
        report(f'{col} == {acol} of the earlier anchor table (same 4.0 A definition)', ((a_ == 1) == (D[col] == 'Yes').values).all())

# ---------------------------------------------------------------- flags
rows_bad = 0
for r in D.itertuples():
    a_ = AF.loc[r.ligand_id]; l_ = LF.loc[r.ligand_id]
    exp = {'pains': a_.pains != '', 'brenk': a_.brenk != '', 'nih': a_.nih != '', 'michael_acceptor': a_.michael_acceptor != '', 'reactive': a_.reactive != '',
           'thiol_reactive': a_.thiol_reactive != '', 'coumarin_chromone': a_.coumarin != '', 'luciferase_chemotype': a_.luciferase_chemotype != '',
           'redox_cycler': a_.redox_cycler != '', 'chelator': a_.chelator != '', 'dye_like': a_.dye_like != '', 'aggregator_risk': a_.aggregator_risk == '1',
           'large_fused_aromatic': a_.large_fused_aromatic_ge4 == '1', 'protonation_issue': l_.prot_any == '1', 'protonation_likely_wrong': l_.prot_likely_wrong == '1',
           'mw_gt_500': float(F.loc[r.ligand_id, 'mw_parent']) > 500}
    if any((getattr(r, k) == 'Yes') != v for k, v in exp.items()) or r.adpglo_verdict != a_.adpglo_verdict:
        rows_bad += 1
report('alert, verdict, protonation and MW flags re-derived from the source tables for every row', rows_bad == 0, f'({rows_bad} rows differ)')

# ---------------------------------------------------------------- SDF fields == CSV
mism = 0
for s, (_, r) in zip(S, D.iterrows()):
    for k, v in r.items():
        if v != '' and s['fields'].get(k) != v:
            mism += 1
        if v == '' and k in s['fields']:
            mism += 1
report('every non-empty CSV value is in the SDF record with the same text (empty values are omitted)', mism == 0, f'({mism} differences)')
print('\nALL CHECKS PASSED' if ok_all else '\nSOME CHECKS FAILED')
