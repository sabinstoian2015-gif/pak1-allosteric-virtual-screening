#!/usr/bin/env python3
"""Step 1: ligand preparation (RDKit).

Reads the 4,096 docked poses (heavy atoms only, 4zloA frame), returns each pose to the native frame of its
receptor (X = R^T (X' - t), receptor_to_4zloA_transform.json), checks identity/charge/formula against the
docked-state SMILES of the ranking table, adds hydrogens (RDKit AddHs, geometric placement from the formal
charges that the ranking used - no protonation is re-decided here) and writes one SDF per ligand and pose.
Every gate prints PASS/FAIL; any FAIL makes the script exit non-zero.

usage: prepare_ligands.py INPUT_DIR WORKDIR [ligand_id,ligand_id,...]
INPUT_DIR holds subset_poses.sdf, cohort_manifest.csv and receptor_to_4zloA_transform.json.
"""
import sys, os, json, csv, collections
import numpy as np
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

inp, out = sys.argv[1], sys.argv[2]
only = set(sys.argv[3].split(',')) if len(sys.argv) > 3 else None
RECS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
T = json.load(open(f'{inp}/receptor_to_4zloA_transform.json'))
man = {r['ligand_id']: r for r in csv.DictReader(open(f'{inp}/cohort_manifest.csv'))}
fails = []
def gate(ok, msg):
    print(('PASS ' if ok else 'FAIL ') + msg, flush=True)
    if not ok: fails.append(msg)

suppl = Chem.SDMolSupplier(f'{inp}/subset_poses.sdf', removeHs=False, sanitize=True)
poses = collections.defaultdict(dict)
n = 0
for m in suppl:
    if m is None:
        gate(False, 'SDF record failed RDKit sanitisation'); continue
    n += 1
    lid, rc = m.GetProp('ligand_id'), m.GetProp('receptor')
    if only and lid not in only: continue
    assert rc not in poses[lid], (lid, rc)
    poses[lid][rc] = m
gate(n == 4 * len(man), f'SDF records parsed: {n} (expected {4 * len(man)} = 4 receptors x {len(man)} manifest ligands)')
if not only:
    gate(len(poses) == len(man) and all(sorted(v) == sorted(RECS) for v in poses.values()), f'every ligand has exactly the 4 receptor poses ({len(man)} ligands)')

os.makedirs(f'{out}/ligands', exist_ok=True)
rows = []
for lid, d in poses.items():
    mf = man[lid]
    ref = Chem.MolFromSmiles(mf['smiles_docked_state'])
    q_exp = int(mf['net_charge_docked_state'])
    ok_id = ref is not None
    gate(ok_id, f'{lid}: docked-state SMILES parses')
    base_sig = None
    outdir = f'{out}/ligands/{lid}'; os.makedirs(outdir, exist_ok=True)
    for rc in RECS:
        m = d[rc]
        q = sum(a.GetFormalCharge() for a in m.GetAtoms())
        gate(q == q_exp, f'{lid}/{rc}: formal charge {q} == net_charge_docked_state {q_exp}')
        mh = Chem.AddHs(m, addCoords=True)
        f_pose = CalcMolFormula(mh); f_ref = CalcMolFormula(Chem.AddHs(ref))
        gate(f_pose == f_ref, f'{lid}/{rc}: formula after AddHs {f_pose} == SMILES formula {f_ref}')
        sig = ([a.GetSymbol() for a in mh.GetAtoms()], sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), str(b.GetBondType())) for b in mh.GetBonds()))
        if base_sig is None: base_sig = sig
        gate(sig == base_sig, f'{lid}/{rc}: atom order and bonds identical to the 4zloA pose')
        # return pose to the native receptor frame
        R = np.array(T[rc]['rotation']); t = np.array(T[rc]['translation'])
        conf = mh.GetConformer()
        X = np.array(conf.GetPositions())
        heavy = [a.GetIdx() for a in mh.GetAtoms() if a.GetAtomicNum() > 1]
        # H were placed in the 4zloA frame; rotate everything (rigid) so H stay attached
        Xn = (X - t) @ R   # = R^T (X - t) per row
        for i, p in enumerate(Xn): conf.SetAtomPosition(i, p.tolist())
        # rigid-motion check: all pairwise distances unchanged
        d0 = np.linalg.norm(X[:, None] - X[None], axis=-1); d1 = np.linalg.norm(Xn[:, None] - Xn[None], axis=-1)
        gate(float(np.abs(d0 - d1).max()) < 1e-6, f'{lid}/{rc}: back-transform is rigid (max pair-distance change {np.abs(d0-d1).max():.2e})')
        mh.SetProp('_Name', f'{lid}_{rc}')
        mh.SetProp('ligand_id', lid); mh.SetProp('receptor', rc)
        w = Chem.SDWriter(f'{outdir}/{lid}_{rc}.sdf'); w.write(mh); w.close()
        rows.append((lid, rc, mh.GetNumAtoms(), len(heavy), q))
    json.dump({'ligand_id': lid, 'net_charge': q_exp, 'cohort': mf['cohort'], 'n_atoms': rows[-1][2]}, open(f'{outdir}/info.json', 'w'))
w = csv.writer(open(f'{out}/ligand_prep_table.csv', 'w', newline=''))
w.writerow(['ligand_id', 'receptor', 'n_atoms_with_H', 'n_heavy', 'net_charge']); w.writerows(rows)
print(f'\nSUMMARY: {len(poses)} ligands, {len(rows)} poses, {len(fails)} FAIL')
sys.exit(1 if fails else 0)
