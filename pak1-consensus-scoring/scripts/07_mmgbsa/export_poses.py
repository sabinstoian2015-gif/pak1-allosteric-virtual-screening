#!/usr/bin/env python3
"""Write the poses that go into MM-GBSA: top Uni-Dock model, heavy atoms, moved into the 4zloA frame.

usage
  python export_poses.py --manifest cohort_manifest.csv --poses POSE_DIR --transform receptor_to_4zloA_transform.json --out subset_poses.sdf

The manifest needs ligand_id, smiles_docked_state and net_charge_docked_state. POSE_DIR holds
<receptor>/<ligand_id>_out.pdbqt. A PDBQT file has no bond orders, so the heavy-atom skeleton is
connected by distance and the bond orders and formal charges are taken from the docked-state SMILES.
Atom order is the order of the PDBQT file, which is the same for the four receptors.
"""
import argparse
import csv
import json

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from rdkit.Geometry import Point3D

RDLogger.DisableLog('rdApp.*')      # symmetric molecules give 'more than one matching pattern' warnings; any match is equivalent
RECEPTORS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']
ELEMENT = {'A': 'C', 'NA': 'N', 'OA': 'O', 'SA': 'S', 'HD': 'H', 'HS': 'H', 'NS': 'N', 'OS': 'O', 'CL': 'Cl', 'BR': 'Br'}
BOND_TOLERANCE = 0.45      # A added to the sum of covalent radii


def read_top_model(path):
    atoms = []
    for line in open(path):
        if line.startswith('ENDMDL'):
            break
        if line.startswith(('ATOM', 'HETATM')):
            t = line[77:79].strip()
            el = ELEMENT.get(t, ELEMENT.get(t.upper(), t))
            if el != 'H':
                atoms.append((el, np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])))
    return atoms


def skeleton(atoms):
    """molecule with single bonds between atoms closer than the sum of their covalent radii + tolerance"""
    pt = Chem.GetPeriodicTable()
    m = Chem.RWMol()
    for el, _ in atoms:
        m.AddAtom(Chem.Atom(el))
    xyz = np.array([x for _, x in atoms])
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            cutoff = pt.GetRcovalent(atoms[i][0]) + pt.GetRcovalent(atoms[j][0]) + BOND_TOLERANCE
            if np.linalg.norm(xyz[i] - xyz[j]) < cutoff:
                m.AddBond(i, j, Chem.BondType.SINGLE)
    return m.GetMol()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ('manifest', 'poses', 'transform', 'out'):
        ap.add_argument('--' + k, required=True)
    a = ap.parse_args()
    T = json.load(open(a.transform))
    writer = Chem.SDWriter(a.out)
    n = 0
    for row in csv.DictReader(open(a.manifest)):
        lig = row['ligand_id']
        template = Chem.MolFromSmiles(row['smiles_docked_state'])
        for rec in RECEPTORS:
            atoms = read_top_model(f'{a.poses}/{rec}/{lig}_out.pdbqt')
            assert len(atoms) == template.GetNumAtoms(), f'{lig} {rec}: {len(atoms)} pose atoms, {template.GetNumAtoms()} in the SMILES'
            m = AllChem.AssignBondOrdersFromTemplate(template, skeleton(atoms))
            R, t = np.array(T[rec]['rotation']), np.array(T[rec]['translation'])
            conf = Chem.Conformer(len(atoms))
            for i, (_, x) in enumerate(atoms):
                conf.SetAtomPosition(i, Point3D(*(R @ x + t)))
            m.RemoveAllConformers()
            m.AddConformer(conf)
            assert sum(a_.GetFormalCharge() for a_ in m.GetAtoms()) == int(row['net_charge_docked_state']), f'{lig}: charge'
            m.SetProp('_Name', lig)
            m.SetProp('ligand_id', lig)
            m.SetProp('receptor', rec)
            writer.write(m)
            n += 1
    writer.close()
    print(f'{n} poses written to {a.out}')


if __name__ == '__main__':
    main()
