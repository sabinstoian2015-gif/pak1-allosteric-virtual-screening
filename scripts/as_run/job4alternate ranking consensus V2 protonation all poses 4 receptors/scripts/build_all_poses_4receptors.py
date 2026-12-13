#!/usr/bin/env python3
"""PAK1 library, V2 consensus ranking, with the top Uni-Dock pose of EVERY receptor: 4 poses per compound, 27,984 poses in all.

What is written (all in --out, which must not exist yet)
  ranking_consensus_V2_all_poses_tier1_clean.sdf   tier-1 compounds (5,011) in the order of ranking_consensus.csv, 4 records each (receptor order 4zloA, 4zjiA, 4zjiD, 4zjjA)
  ranking_consensus_V2_all_poses_tier2_tier3.sdf   tiers 2 and 3 (1,985 compounds), same layout        (cat the two files for the order of the CSV)
  ranking_consensus_V2_all_poses.csv               the same 27,984 records as a table (no coordinates)
  column_dictionary_all_poses.csv, receptor_to_4zloA_transform.json, inputs/pose_files_sha256.csv

Pose = the top model (model 1) of the Uni-Dock output of that compound on that receptor, heavy atoms only, moved into the 4zloA frame with the same
rotation/translation as ranking_consensus_tier1_clean.sdf (receptor_to_4zloA_transform.json). The 24 compounds that were docked again for V2 use the V2 pose files
(redock24/v2/dock); all others use vina_poses.tar.gz (Job 4, 11 Oct). The table ranking_consensus.csv is read, never changed.

usage
  python3 -I build_all_poses_4receptors.py --table ranking_consensus.csv --anchor anchor.csv --poses-v1 DIR/full_out --poses-v2 DIR/redock24/v2/dock \
      --ids24 ids24.txt --transform receptor_to_4zloA_transform.json --out NEW_FOLDER
Needs numpy, pandas. No RDKit. Deterministic (no dates, no random numbers).
"""
import argparse, csv, hashlib, json, os, sys, time
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import minismiles as ms
import molgraph as mg

RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
CONS5 = ['res_Glu315', 'res_Met319', 'res_Val328', 'res_Thr406', 'res_Asp407']
RES8 = ['res_Lys299', 'res_Glu315', 'res_Met319', 'res_Val328', 'res_Met344', 'res_Thr406', 'res_Asp407', 'res_Phe408']

# (name, group, meaning)
COLUMNS = [
    ('pose_no', 'position', 'Position of this record in the combined order (tier-1 file first, then the tier-2/3 file); 1..27,984.'),
    ('rank', 'compound', 'Position of the compound in ranking_consensus.csv (1 = best; tier 1 first by rank_consensus_clean, then tier 2, then tier 3). The 4 records of a compound share it.'),
    ('ligand_id', 'compound', 'Library compound.'),
    ('tier', 'compound', '"1 clean" / "2 protonation-flagged (re-dock before plating)" / "3 excluded", as in ranking_consensus.csv.'),
    ('rank_consensus_clean', 'compound', 'HEADLINE RANK among the tier-1 compounds (empty outside tier 1).'),
    ('rank_consensus_all', 'compound', 'The same score ranked over all 6,996 compounds (tiers 2 and 3 included).'),
    ('p_cons', 'compound', 'Consensus score = min(p_dock, p_cont, p_geo).'),
    ('weakest_axis', 'compound', 'Which of docking / contacts / pose trust sets p_cons.'),
    ('p_dock', 'compound', 'Docking family percentile.'),
    ('p_cont', 'compound', 'Contacts family percentile.'),
    ('p_geo', 'compound', 'Pose-trust family percentile.'),
    ('plan_cohort_DRAFT', 'compound', 'Cohort in the DRAFT 200-compound plan (empty if not in the plan).'),
    ('adpglo_verdict', 'compound', 'ADP-Glo interference verdict from ASSAY_FLAGS_all_compounds.csv.'),
    ('protonation_issue', 'compound', 'Protonation audit flag (borderline pKa, forced protonation, veto or implausible acid).'),
    ('protonation_likely_wrong', 'compound', 'Protonation judged chemically implausible (tier 3).'),
    ('net_charge_docked_state', 'compound', 'Net charge of the state that was docked.'),
    ('mw', 'compound', 'Molecular weight of the parent compound.'),
    ('n_heavy_atoms', 'compound', 'Heavy atoms of the docked state.'),
    ('receptor', 'this pose', 'Receptor this record was docked on: 4zloA, 4zjiA, 4zjiD or 4zjjA.'),
    ('pose_vina_score', 'this pose', 'Uni-Dock (Vina scoring) score of model 1, kcal/mol, read from the pose file.'),
    ('pose_z', 'this pose', 'Z-score of this compound on this receptor (the z_<receptor> column of ranking_consensus.csv).'),
    ('is_consensus_pose', 'this pose', 'Yes if this is the pose shown in ranking_consensus_tier*.sdf (the receptor that gives the compound its lowest Z).'),
    ('is_best_raw_vina', 'this pose', 'Yes if this receptor gives the compound its most negative raw Vina score (first receptor in the order above on an exact tie).'),
    ('pose_in_pocket', 'this pose', 'Yes if the pose centroid is within 3.5 A of the crystal-ligand centroid and at least half of the crystal-ligand atoms have a docked atom within 2.0 A (anchor.csv).'),
    ('pose_centroid_dist_A', 'this pose', 'Distance between the pose centroid and the crystal-ligand centroid in that receptor, A.'),
    ('pose_crystal_ligand_coverage', 'this pose', 'Fraction of crystal-ligand heavy atoms with a docked atom within 2.0 A.'),
    ('pose_glu_anchor', 'this pose', 'Yes if the pose makes the Glu315 anchor contact (definition as in ranking_consensus.csv).'),
    ('pose_n_conserved5', 'this pose', 'How many of the five conserved residues (Glu315, Met319, Val328, Thr406, Asp407) have a protein heavy atom within 4.0 A of a ligand heavy atom (geometry, not PLIP).'),
    ('pose_n_key8_within_4A', 'this pose', 'The same count for the eight reference residues (Lys299, Glu315, Met319, Val328, Met344, Thr406, Asp407, Phe408).'),
    ('pose_source', 'this pose', 'Job4_11Oct = vina_poses.tar.gz (11 Oct state); V2_redock24 = the 24 compounds docked again in their V2 state (14 Oct).'),
    ('vina_4zloA', 'compound', 'Top-model Vina score of the compound on 4zloA.'),
    ('vina_4zjiA', 'compound', 'On 4zjiA.'),
    ('vina_4zjiD', 'compound', 'On 4zjiD (Gln413Ala).'),
    ('vina_4zjjA', 'compound', 'On 4zjjA.'),
    ('smiles_docked_state', 'compound', 'SMILES of the docked (protonated) state; the SDF bonds and charges come from it.'),
    ('protonation_v2_update', 'compound', 'For the 24 compounds whose state V2 changed: what changed (empty otherwise).'),
    ('pose_frame', 'this pose', 'Coordinate frame of the SDF: 4zloA crystal frame.'),
]
COLNAMES = [c[0] for c in COLUMNS]


def yn(b):
    return 'Yes' if b else 'No'


def fx(v, nd):
    return f'{round(float(v), nd) + 0.0:.{nd}f}'


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, 'rb') as fh:
        for blk in iter(lambda: fh.read(1 << 20), b''):
            h.update(blk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ('table', 'anchor', 'poses-v1', 'poses-v2', 'ids24', 'transform', 'out'):
        ap.add_argument('--' + k, required=True)
    a = ap.parse_args()
    out = os.path.abspath(a.out)
    if os.path.exists(out):
        sys.exit(f'{out} exists already; give a new folder')
    os.makedirs(out + '/inputs')
    t0 = time.time()

    T = pd.read_csv(a.table, dtype=str, keep_default_na=False)
    assert len(T) == 6996 and T.ligand_id.is_unique
    ids24 = set(open(a.ids24).read().split())
    assert len(ids24) == 24 and ids24 <= set(T.ligand_id)
    A = pd.read_csv(a.anchor)
    assert len(A) == 4 * 6996
    A['in_pocket'] = ((A.d_cent <= 3.5) & (A['cov'] >= 0.5)).astype(int)
    A['n_cons5'] = A[CONS5].sum(axis=1)
    A['n_res8'] = A[RES8].sum(axis=1)
    assert (A.n_res8 == A.n_res8_geo).all()
    A = A.set_index(['ligand_id', 'receptor'])
    TRJ = json.load(open(a.transform))
    Rm = {r: np.array(TRJ[r]['rotation'], float) for r in RECS}
    tv = {r: np.array(TRJ[r]['translation'], float) for r in RECS}
    for r in RECS:
        assert np.allclose(Rm[r] @ Rm[r].T, np.eye(3), atol=1e-9) and abs(np.linalg.det(Rm[r]) - 1) < 1e-9

    records, blocks, prov = [], [], []
    pose_no = 0
    for rank_in_file, row in enumerate(T.to_dict('records'), start=1):
        lid = row['ligand_id']
        assert int(row['rank']) == rank_in_file, (lid, row['rank'], rank_in_file)
        smi = row['smiles_docked_state']
        m = ms.parse(smi)
        kek = mg.kekulize(m)
        assert kek is not None, (lid, 'kekulize')
        order, nH = kek
        bonds = [(p, q, o) for (p, q), o in sorted(order.items())]
        chg = {k_: q for k_, q in enumerate(m.chg) if q}
        assert sum(m.chg) == int(row['net_charge_docked_state']), (lid, 'net charge')
        vtab = {r: float(row['vina_' + r]) for r in RECS}
        vmin = min(vtab.values())
        best_raw = next(r for r in RECS if vtab[r] == vmin)
        assert best_raw == row['best_raw_vina_receptor'], (lid, best_raw, row['best_raw_vina_receptor'])
        src_dir, src_tag = (a.poses_v2, 'V2_redock24') if lid in ids24 else (a.poses_v1, 'Job4_11Oct')
        for rec in RECS:
            path = f'{src_dir}/{rec}/{lid}_out.pdbqt'
            sc, el, X = mg.read_pose(path)
            assert abs(sc - vtab[rec]) < 6e-4, (lid, rec, sc, vtab[rec])                      # table
            assert abs(sc - float(A.at[(lid, rec), 'vina_top'])) < 6e-4, (lid, rec, 'anchor.csv')  # second source
            assert m.n() == len(el) == int(row['n_heavy_atoms']), (lid, rec, 'atom count')
            mp = mg.find_isomorphism([list(x.keys()) for x in m.adj], m.el, [list(x) for x in mg.pose_adjacency(el, X)], el)
            assert mp is not None, (lid, rec, 'atom mapping')
            XS = (X @ Rm[rec].T + tv[rec])[mp]                                               # 4zloA frame, atoms in SMILES order
            for (p, q, o) in bonds:                                                           # every SMILES bond must be a real bond in the pose
                d = float(np.linalg.norm(XS[p] - XS[q]))
                assert 0.9 < d < 2.4, (lid, rec, 'bond length', p, q, d)
            ar = A.loc[(lid, rec)]
            pose_no += 1
            rd = {
                'pose_no': pose_no, 'rank': rank_in_file, 'ligand_id': lid, 'tier': row['tier'],
                'rank_consensus_clean': row['rank_consensus_clean'], 'rank_consensus_all': row['rank_consensus_all'], 'p_cons': row['p_cons'],
                'weakest_axis': row['weakest_axis'], 'p_dock': row['p_dock'], 'p_cont': row['p_cont'], 'p_geo': row['p_geo'],
                'plan_cohort_DRAFT': row['plan_cohort_DRAFT'], 'adpglo_verdict': row['adpglo_verdict'],
                'protonation_issue': row['protonation_issue'], 'protonation_likely_wrong': row['protonation_likely_wrong'],
                'net_charge_docked_state': row['net_charge_docked_state'], 'mw': row['mw'], 'n_heavy_atoms': row['n_heavy_atoms'],
                'receptor': rec, 'pose_vina_score': fx(sc, 3), 'pose_z': row['z_' + rec],
                'is_consensus_pose': yn(rec == row['pose_receptor']), 'is_best_raw_vina': yn(rec == best_raw),
                'pose_in_pocket': yn(int(ar.in_pocket) == 1), 'pose_centroid_dist_A': fx(ar.d_cent, 2), 'pose_crystal_ligand_coverage': fx(ar['cov'], 2),
                'pose_glu_anchor': yn(int(ar.glu_anchor) == 1), 'pose_n_conserved5': int(ar.n_cons5), 'pose_n_key8_within_4A': int(ar.n_res8),
                'pose_source': src_tag,
                'vina_4zloA': row['vina_4zloA'], 'vina_4zjiA': row['vina_4zjiA'], 'vina_4zjiD': row['vina_4zjiD'], 'vina_4zjjA': row['vina_4zjjA'],
                'smiles_docked_state': smi, 'protonation_v2_update': row['protonation_v2_update'], 'pose_frame': '4zloA',
            }
            assert list(rd) == COLNAMES
            rc = row['rank_consensus_clean'] or '-'
            comment = f'consensus rank {rc} {row["tier"][0]} pose {rec}'
            mb = mg.molblock(lid, comment, m.el, XS, bonds, chg, tag='PAK1 docked pose')
            fields = ''.join(f'> <{k_}>\n{v}\n\n' for k_, v in rd.items() if str(v) != '')
            records.append(rd)
            blocks.append((row['tier'][0] == '1', mb + '\n' + fields + '$$$$\n'))
            prov.append((lid, rec, src_tag, sha256_file(path)))
        if rank_in_file % 1000 == 0:
            print(rank_in_file, 'compounds', f'{time.time() - t0:.0f} s', flush=True)

    assert len(records) == 4 * 6996 == pose_no
    is1 = [b[0] for b in blocks]
    n1 = sum(is1)
    assert n1 == 4 * 5011 and all(is1[:n1]) and not any(is1[n1:]), 'tier 1 must come first'
    for fn, want in (('ranking_consensus_V2_all_poses_tier1_clean.sdf', True), ('ranking_consensus_V2_all_poses_tier2_tier3.sdf', False)):
        with open(f'{out}/{fn}', 'w', newline='\n') as fh:
            fh.write(''.join(t for (w, t) in blocks if w == want))
    with open(f'{out}/ranking_consensus_V2_all_poses.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=COLNAMES, lineterminator='\n')
        w.writeheader()
        w.writerows(records)
    D = pd.DataFrame(records, columns=COLNAMES).astype(str)
    rows = []
    for name, group, meaning in COLUMNS:
        col = D[name]
        vals = set(col[col != ''])
        rows.append(dict(column=name, group=group, n_nonempty=int((col != '').sum()),
                         n_yes=int((col == 'Yes').sum()) if vals and vals <= {'Yes', 'No'} else '', meaning=meaning))
    with open(f'{out}/column_dictionary_all_poses.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=['column', 'group', 'n_nonempty', 'n_yes', 'meaning'], lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    with open(f'{out}/inputs/pose_files_sha256.csv', 'w', newline='') as fh:
        w = csv.writer(fh, lineterminator='\n')
        w.writerow(['ligand_id', 'receptor', 'pose_source', 'sha256_of_pdbqt_used'])
        w.writerows(prov)
    json.dump(TRJ, open(f'{out}/receptor_to_4zloA_transform.json', 'w'), indent=1)
    print(f'{len(records)} poses written -> {out} ({time.time() - t0:.0f} s)')


if __name__ == '__main__':
    main()
