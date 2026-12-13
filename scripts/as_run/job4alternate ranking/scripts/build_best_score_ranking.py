#!/usr/bin/env python3
"""PAK1 library ranked by BEST docking score only (one receptor per compound), with pocket yes/no checks and alert / protonation flags.

Rank key: the most negative Uni-Dock (Vina scoring) top-pose score over the four receptors 4zloA, 4zjiA, 4zjiD, 4zjjA. Nothing else enters the rank
(no Z-score, no size correction, no PLIP, no GNINA). Only the best receptor of each compound is listed; the other three scores are not written.

usage
  python3 -I build_best_score_ranking.py --final-properties FINAL_properties.csv --assay-flags ASSAY_FLAGS_all_compounds.csv \
      --plip full_plip_vina_interactions.csv --protonation-flags protonation_flags.csv \
      --poses-dir POSES_DIR --raw-crystal-dir RAW_CRYSTAL_DIR --out OUT_FOLDER

  POSES_DIR/<receptor>/<ligand_id>_out.pdbqt     your extracted vina_poses.tar.gz
  RAW_CRYSTAL_DIR/<receptor>_protein.pdb         vinaxb_six_raw/raw_crystal
  --protonation-flags                            CSV with ligand_id, prot_flag, prot_any, prot_likely_wrong (the earlier protonation audit; inputs/protonation_flags.csv)
Inputs are only read. Output goes to --out (must not exist yet). Needs numpy, pandas. No RDKit.
"""
import argparse, csv, json, os, sys, time
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import minismiles as ms
import molgraph as mg

RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
REF = '4zloA'
KEYRES = {299: 'Lys299', 315: 'Glu315', 319: 'Met319', 328: 'Val328', 344: 'Met344', 406: 'Thr406', 407: 'Asp407', 408: 'Phe408'}
POLAR = ('hydrogen_bond', 'salt_bridge')
PLIP_CUT = 3.5          # the 108-compound list: mean number of the 8 reference residues touched over the 4 receptors >= 3.5
CONTACT_A = 4.0         # heavy-atom distance for the geometric check
ALERTS = [  # (output name, ASSAY_FLAGS column, kind)  kind 'text' = non-empty string means flagged, 'one' = value 1
    ('pains', 'pains', 'text'), ('brenk', 'brenk', 'text'), ('nih', 'nih', 'text'), ('michael_acceptor', 'michael_acceptor', 'text'),
    ('reactive', 'reactive', 'text'), ('thiol_reactive', 'thiol_reactive', 'text'), ('coumarin_chromone', 'coumarin', 'text'),
    ('luciferase_chemotype', 'luciferase_chemotype', 'text'), ('redox_cycler', 'redox_cycler', 'text'), ('chelator', 'chelator', 'text'),
    ('dye_like', 'dye_like', 'text'), ('aggregator_risk', 'aggregator_risk', 'one'), ('large_fused_aromatic', 'large_fused_aromatic_ge4', 'one'),
]


# ------------------------------------------------------------------ receptor superposition (same method as pose_agreement.py of the pose-tools zip)
def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, qc - R @ pc


def iter_fit(P, Q, cutoff=2.0, cycles=6):
    keep = np.ones(len(P), bool)
    for _ in range(cycles):
        R, t = kabsch(P[keep], Q[keep])
        new = np.linalg.norm((P @ R.T + t) - Q, axis=1) < cutoff
        if new.sum() < 20 or (new == keep).all():
            keep = new if new.sum() >= 20 else keep
            break
        keep = new
    R, t = kabsch(P[keep], Q[keep])
    d = np.linalg.norm((P @ R.T + t) - Q, axis=1)
    return R, t, int(keep.sum()), float(np.sqrt((d[keep] ** 2).mean()))


def read_pdb_atoms(path):
    atoms = []
    for l in open(path):
        if l.startswith(('ATOM', 'HETATM')):
            el = (l[76:78].strip() or l[12:16].strip()[0]).capitalize()
            atoms.append((int(l[22:26]), l[12:16].strip(), el, float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return atoms


def load_receptors(raw):
    ca = {}
    res = {}
    for r in RECS:
        atoms = read_pdb_atoms(f'{raw}/{r}_protein.pdb')
        ca[r] = {a[0]: np.array(a[3:]) for a in atoms if a[1] == 'CA'}
        res[r] = {num: np.array([a[3:] for a in atoms if a[0] == num and a[2] != 'H']) for num in (299, 315, 406)}
    T = {}
    for r in RECS:
        com = sorted(set(ca[r]) & set(ca[REF]))
        R, t, ncore, rms = iter_fit(np.array([ca[r][k] for k in com]), np.array([ca[REF][k] for k in com]))
        T[r] = dict(R=R, t=t, n_common=len(com), n_core=ncore, rms_core=rms)
    return res, T


# ------------------------------------------------------------------ helpers
def yn(b):
    return 'Yes' if b else 'No'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ('final-properties', 'assay-flags', 'plip', 'protonation-flags', 'poses-dir', 'raw-crystal-dir', 'out'):
        ap.add_argument('--' + k, required=True)
    a = ap.parse_args()
    out = os.path.abspath(a.out)
    if os.path.exists(out):
        sys.exit(f'{out} exists already; give a new folder')
    os.makedirs(out)
    t0 = time.time()

    F = pd.read_csv(a.final_properties, dtype=str, keep_default_na=False)
    AF = pd.read_csv(a.assay_flags, dtype=str, keep_default_na=False).set_index('ligand_id')
    LF = pd.read_csv(a.protonation_flags, dtype=str, keep_default_na=False).set_index('ligand_id')
    assert F.ligand_id.is_unique and len(F) == 6996 and set(AF.index) == set(F.ligand_id) == set(LF.index)

    # ---- best score only
    V = F[['vina_' + r for r in RECS]].astype(float).values
    best = V.min(1)
    ibest = V.argmin(1)                                   # first receptor in RECS order on an exact tie
    F['best_score'] = best
    F['best_receptor'] = [RECS[i] for i in ibest]
    F['tied_receptors'] = [','.join(r for r, v in zip(RECS, row) if abs(v - b) < 1e-9 and r != RECS[i]) for row, b, i in zip(V, best, ibest)]
    F = F.sort_values(['best_score', 'ligand_id'], kind='mergesort').reset_index(drop=True)
    F['rank'] = np.arange(1, len(F) + 1)

    # ---- PLIP of the best pose
    I = pd.read_csv(a.plip, usecols=['ligand_id', 'receptor', 'interaction_type', 'resname', 'resnr_real'], dtype=str, keep_default_na=False)
    I['rr'] = I.resnr_real.astype(int)
    I = I[I.rr.isin(KEYRES)]
    pairs = pd.MultiIndex.from_arrays([F.ligand_id, F.best_receptor])
    I = I[pd.MultiIndex.from_arrays([I.ligand_id, I.receptor]).isin(pairs)]
    for rr, nm in ((299, 'LYS'), (315, 'GLU'), (406, 'THR')):
        assert (I[I.rr == rr].resname == nm).all()
    allres = I.groupby(['ligand_id', 'receptor']).rr.apply(lambda s: sorted(set(s))).to_dict()
    pol315 = set(map(tuple, I[(I.rr == 315) & I.interaction_type.isin(POLAR)][['ligand_id', 'receptor']].drop_duplicates().values))

    # ---- receptors, transforms, poses
    resatoms, T = load_receptors(a.raw_crystal_dir)

    recs_out, sdf_parts, fail = [], [], []
    dtypes = {}
    for r in F.itertuples():
        lid, rec = r.ligand_id, r.best_receptor
        sc, el, X = mg.read_pose(f'{a.poses_dir}/{rec}/{lid}_out.pdbqt')
        assert abs(sc - r.best_score) < 6e-4, (lid, sc, r.best_score)
        m = ms.parse(r.final_smiles_protonation_state)
        kek = mg.kekulize(m)
        if kek is None or m.n() != len(el):
            fail.append((lid, 'kekulize/atom count')); continue
        order, nH = kek
        mp = mg.find_isomorphism([list(x.keys()) for x in m.adj], m.el, [list(x) for x in mg.pose_adjacency(el, X)], el)
        if mp is None:
            fail.append((lid, 'atom mapping')); continue
        # geometric contacts in the native receptor frame
        def near(num):
            return bool((np.linalg.norm(X[:, None] - resatoms[rec][num][None], axis=2) <= CONTACT_A).any())
        g315, g299, g406 = near(315), near(299), near(406)
        # coordinates in the 4zloA frame, atoms in SMILES order
        Xt = X @ T[rec]['R'].T + T[rec]['t']
        XS = Xt[mp]
        bonds = [(i, j, o) for (i, j), o in sorted(order.items())]
        mb = mg.molblock(lid, f'rank {r.rank} best {rec} {r.best_score:.3f}', m.el, XS, bonds, {i: q for i, q in enumerate(m.chg) if q})
        resl = allres.get((lid, rec), [])
        a_ = AF.loc[lid]; l_ = LF.loc[lid]
        rowd = {
            'rank': int(r.rank), 'ligand_id': lid, 'best_score': f'{float(r.best_score):.3f}', 'best_receptor': rec, 'tied_receptors': r.tied_receptors,
            'glu315_plip': yn(315 in resl), 'glu315_hbond_or_saltbridge_plip': yn((lid, rec) in pol315), 'lys299_plip': yn(299 in resl), 'thr406_plip': yn(406 in resl),
            'glu315_within_4A': yn(g315), 'lys299_within_4A': yn(g299), 'thr406_within_4A': yn(g406),
            'plip_n_key_residues_best_pose': len(resl), 'plip_key_residues_best_pose': ','.join(str(x) for x in resl),
            'plip_score_4receptor_mean': f'{float(r.plipVINA_mean_n_novartis_res):.2f}', 'plip_score_ge_3_5': yn(float(r.plipVINA_mean_n_novartis_res) >= PLIP_CUT),
            'protonation_issue': yn(l_.prot_any == '1'), 'protonation_detail': l_.prot_flag, 'protonation_likely_wrong': yn(l_.prot_likely_wrong == '1'),
            'adpglo_verdict': a_.adpglo_verdict, 'adpglo_risk_score': int(a_.adpglo_risk_score),
        }
        for name, col, kind in ALERTS:
            v = a_[col]
            rowd[name] = yn(v not in ('', '0')) if kind == 'text' else yn(v == '1')
            if name in ('pains', 'brenk', 'nih', 'michael_acceptor'):
                rowd[name + '_match'] = v
        rowd.update({'mw': f'{float(r.mw_parent):.2f}', 'mw_gt_500': yn(float(r.mw_parent) > 500), 'n_heavy_atoms': len(el), 'net_charge_docked_state': int(r.net_charge),
                     'smiles_docked_state': r.final_smiles_protonation_state, 'smiles_parent': r.parent_neutral_smiles, 'pose_frame': REF})
        recs_out.append(rowd)
        fields = ''.join(f'> <{k}>\n{v}\n\n' for k, v in rowd.items() if str(v) != '')       # empty values are left out of the SDF record
        sdf_parts.append(mb + '\n' + fields + '$$$$\n')
    if fail:
        print('FAILED', len(fail), fail[:10])
    print(f'{len(recs_out)} structures built in {time.time() - t0:.0f} s')

    cols = list(recs_out[0])
    with open(f'{out}/ranking_best_score.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(recs_out)
    with open(f'{out}/ranking_best_score.sdf', 'w', newline='\n') as fh:
        fh.write(''.join(sdf_parts))
    json.dump({r: dict(rotation=T[r]['R'].tolist(), translation=T[r]['t'].tolist(), n_ca_common=T[r]['n_common'], n_ca_core=T[r]['n_core'],
                       rmsd_core_A=round(T[r]['rms_core'], 3)) for r in RECS}, open(f'{out}/receptor_to_4zloA_transform.json', 'w'), indent=1)
    print('wrote CSV, SDF, transform ->', out, f'({time.time() - t0:.0f} s)')


if __name__ == '__main__':
    main()
