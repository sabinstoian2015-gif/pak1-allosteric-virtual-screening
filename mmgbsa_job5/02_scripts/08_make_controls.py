#!/usr/bin/env python
"""Positive-control inputs: the six Novartis binders (Karpov 2015; compounds 1,5,11,13,2,3) in their V2 protonation states,
docked on the four receptors with the Job 4 settings (PAK1_JOB4_PROTONATION_V2/nvs_redock/v2).
Pose heavy atoms are mapped onto the V2 SMILES by graph isomorphism (bond orders, charges and stereo come from the SMILES;
only coordinates come from the pdbqt model 1), then moved to the 4zloA frame so the library pipeline runs unchanged."""
import sys, csv, json, os
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
src, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
T = json.load(open(f'{src}/receptor_to_4zloA_transform.json'))
states = {r['ligand_id']: r for r in csv.DictReader(open(f'{src}/states_v2_novartis6.csv'))}
ad2el = {'A': 'C', 'C': 'C', 'N': 'N', 'NA': 'N', 'OA': 'O', 'SA': 'S', 'F': 'F', 'Cl': 'Cl', 'CL': 'Cl', 'Br': 'Br', 'BR': 'Br', 'I': 'I', 'S': 'S', 'O': 'O'}
rad = {'C': 0.76, 'N': 0.71, 'O': 0.66, 'F': 0.57, 'Cl': 1.02, 'Br': 1.20, 'I': 1.39, 'S': 1.05}
def pose_graph(f):
    el, xyz = [], []
    for l in open(f):
        if l.startswith('ENDMDL'): break
        if l.startswith(('ATOM', 'HETATM')):
            t = l[77:79].strip()
            if t in ('HD', 'H'): continue
            el.append(ad2el[t]); xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    xyz = np.array(xyz); m = Chem.RWMol()
    for e in el: m.AddAtom(Chem.Atom(e))
    for i in range(len(el)):
        for j in range(i + 1, len(el)):
            if np.linalg.norm(xyz[i] - xyz[j]) < rad[el[i]] + rad[el[j]] + 0.45: m.AddBond(i, j, Chem.BondType.SINGLE)
    return m.GetMol(), xyz
def skeleton(m):
    s = Chem.RWMol()
    for a in m.GetAtoms(): s.AddAtom(Chem.Atom(a.GetAtomicNum()))
    for b in m.GetBonds(): s.AddBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), Chem.BondType.SINGLE)
    return s.GetMol()
sdf = Chem.SDWriter(f'{out}/subset_poses.sdf'); man = csv.writer(open(f'{out}/cohort_manifest.csv', 'w', newline=''))
man.writerow(['ligand_id', 'cohort', 'rank_consensus_clean', 'rank', 'tier', 'p_cons', 'net_charge_docked_state', 'smiles_docked_state'])
fails = 0
for cid, st in states.items():
    lid = 'NVS_' + cid.replace('compound_', 'c')
    mol = Chem.MolFromSmiles(st['final_smiles']); q = sum(a.GetFormalCharge() for a in mol.GetAtoms())
    assert q == int(st['net_charge']), (cid, q, st['net_charge'])
    man.writerow([lid, 'C_novartis_controls', '', '', 'control', '', q, st['final_smiles']])
    for rc in ['4zloA', '4zjiA', '4zjiD', '4zjjA']:
        pg, xyz = pose_graph(f'{src}/dock/{rc}/{cid}_out.pdbqt')
        ok = pg.GetNumAtoms() == mol.GetNumAtoms()
        matches = pg.GetSubstructMatches(skeleton(mol), uniquify=False, maxMatches=5000) if ok else []
        good = None
        for mt in matches:                                   # mt[i] = pose atom for SMILES atom i
            m2 = Chem.Mol(mol); conf = Chem.Conformer(m2.GetNumAtoms())
            R = np.array(T[rc]['rotation']); t = np.array(T[rc]['translation'])
            for i, pi in enumerate(mt): conf.SetAtomPosition(i, (R @ xyz[pi] + t).tolist())
            conf.Set3D(True); m2.RemoveAllConformers(); m2.AddConformer(conf)
            ref = [(a.GetIdx(), str(a.GetChiralTag())) for a in mol.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
            m3 = Chem.Mol(m2); Chem.AssignStereochemistryFrom3D(m3)
            c1 = Chem.FindMolChiralCenters(mol, useLegacyImplementation=False); c3 = Chem.FindMolChiralCenters(m3, useLegacyImplementation=False)
            if sorted(c1) == sorted(c3): good = m2; break
        print(('PASS ' if good is not None else 'FAIL ') + f'{lid}/{rc}: pose heavy atoms {pg.GetNumAtoms()} == SMILES heavy atoms {mol.GetNumAtoms()}; isomorphisms {len(matches)}; stereo from 3D equals SMILES')
        if good is None: fails += 1; continue
        good.SetProp('_Name', f'{lid}_{rc}'); good.SetProp('ligand_id', lid); good.SetProp('receptor', rc)
        sdf.write(good)
sdf.close(); print('FAILS', fails); sys.exit(1 if fails else 0)
