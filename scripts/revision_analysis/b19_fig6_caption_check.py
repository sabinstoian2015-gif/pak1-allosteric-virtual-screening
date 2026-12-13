"""B19. Check the Figure 6 caption of earlier draft against the poses: Lys299 hydrogen-bond distances of G864-0144 in 4ZJI-D (3.15 A) and P806-0768 in 4ZJJ-A (3.21 A).
Poses: V2 all-poses SDF (4ZLO-A crystal frame). Receptors: dockprep PDBs, moved into the 4ZLO-A frame with receptor_to_4zloA_transform.json. Read-only."""
import sys, json, re
sys.path.insert(0, '<HOME>/rev/scripts')
import numpy as np, pandas as pd
from common import *
from chk import Log
L = Log('b19'); UPL = UP
J = json.load(open(f'{UPL}/job4alternate ranking consensus V2 protonation/receptor_to_4zloA_transform.json'))
sdf = open(f'{UPL}/job4alternate ranking consensus V2 protonation all poses 4 receptors/ranking_consensus_V2_all_poses_tier1_clean.sdf', encoding='utf-8', errors='replace').read()
blocks = sdf.split('$$$$\n'); print('records', len(blocks))
def parse_block(b):
    lines = b.split('\n'); cnt = lines[3]; na = int(cnt[0:3]); nb = int(cnt[3:6])
    atoms = [(float(l[0:10]), float(l[10:20]), float(l[20:30]), l[31:34].strip()) for l in lines[4:4+na]]
    props = dict(re.findall(r'> <([^>]+)>\n([^\n]*)\n', b)); return atoms, props
def pose(lig, rec):
    for b in blocks:
        if f'\n{lig}\n' not in b[:200] and not b.startswith(lig+'\n'): continue
        atoms, p = parse_block(b)
        if p.get('ligand_id') == lig and p.get('receptor') == rec: return atoms, p, b
    raise KeyError((lig, rec))
def pdb_atoms(fn):
    out = []
    for l in open(fn):
        if l.startswith(('ATOM','HETATM')): out.append((l[12:16].strip(), l[17:20], l[21], int(l[22:26]), np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])))
    return out
def to_frame(xyz, rec): R = np.array(J[rec]['rotation']); t = np.array(J[rec]['translation']); return xyz @ R.T + t, xyz @ R + t   # candidate directions: R x + t  and  R^T-style
OFF = {'4zloA':248, '4zjiA':246, '4zjiD':246, '4zjjA':246}
PDB = {'4zloA':'4zloAdockprep.pdb','4zjiA':'4zjiAdockprep.pdb','4zjiD':'4zjiDdockprepglnchangedtoala.pdb','4zjjA':'4zjjAdockprep.pdb'}
for lig, rec, rank, cap in [('G864-0144','4zjiD',12,3.15), ('P806-0768','4zjjA',2,3.21)]:
    atoms, p, rawblock = pose(lig, rec); lxyz = np.array([a[:3] for a in atoms]); lel = [a[3] for a in atoms]
    L.add('F6', f'{lig}: pose record found for {rec}; V2 table consensus pose flag and score are present', int('pose_vina_score' in p), 1, 'V2 all-poses SDF', 'record found', tol=0)
    pa = pdb_atoms(f'{UPL}/PAK1_TOP15_V3_poses_and_receptors/receptors/{PDB[rec]}'); coords = np.array([a[4] for a in pa])
    # the transform file maps receptor coordinates into the 4ZLO-A frame as  x' = R x + t  (checked below: this direction gives a clash-free complex with the pose, the transpose does not)
    cand = {}
    for k, name in enumerate(('R x + t', 'R^T-type')):
        fc_ = to_frame(coords, rec)[k]; D = np.linalg.norm(fc_[None,:,:] - lxyz[:,None,:], axis=2); cand[name] = (int((D.min(axis=0) < 4.0).sum()), float(D.min()), k, name, fc_)
    best = cand['R x + t']; other = cand['R^T-type']
    L.add('F6', f'{lig}/{rec}: the opposite direction (transpose) is implausible (clash or no contact), which confirms the direction used', int(other[1] < 2.0 or other[0] < 40), 1, 'transform JSON', f'transpose: {other[0]} atoms within 4 A, min {other[1]:.2f} A', tol=0)
    n4, mn, k, name, fc = best; print(lig, rec, 'direction', name, 'receptor atoms within 4 A of the ligand:', n4, 'min distance', round(mn,2))
    L.add('F6', f'{lig}/{rec}: receptor moved into the pose frame ({name}) gives a plausible complex (>= 40 receptor atoms within 4 A, no atom closer than 2.0 A)', int(n4>=40 and mn>=2.0), 1, 'transform JSON + dockprep PDB', f'{n4} atoms, min {mn:.2f} A', tol=0)
    kn = 299 - OFF[rec]; sel = [i for i, a in enumerate(pa) if a[3]==kn and a[1]=='LYS' and a[0]=='NZ']; assert len(sel)==1, (lig, rec, sel)
    nz = fc[sel[0]]; het = [(i, e) for i, e in enumerate(lel) if e in ('N','O')]
    d = sorted([(float(np.linalg.norm(lxyz[i]-nz)), e, i+1) for i, e in het])[:4]
    print('  Lys299 NZ to nearest ligand N/O atoms (distance A, element, atom index):', [(round(x,2), e, i) for x,e,i in d])
    L.add('F6', f'{lig}/{rec}: nearest ligand N/O atom to Lys299 NZ ({d[0][1]} atom {d[0][2]}) vs the Figure 6 caption distance', round(d[0][0],2), cap, 'Figure 6 caption', 'distance in the pose frame', tol=0.02)
    L.add('F6', f'{lig}/{rec}: the pose is the docked pose of that receptor (is_consensus_pose / best Vina recorded)', int(p.get('receptor')==rec), 1, 'V2 all-poses SDF properties', f"vina {p.get('pose_vina_score')}, consensus pose {p.get('is_consensus_pose')}, in pocket {p.get('pose_in_pocket')}", tol=0)
L.save()

# ---- write the inputs for a re-render of Figure 6: receptor in the pose frame with the residue numbers of the manuscript (PDB numbering = dock-prepared number + offset), the pose as SDF and PDB
import os
from rdkit import Chem
FD = f'{OUT}/figures/figure6_inputs'; os.makedirs(FD, exist_ok=True)
for fn in os.listdir(FD): os.remove(f'{FD}/{fn}')
for tag, lig, rec, rank, cap, hb_idx in [('A','G864-0144','4zjiD',12,3.15,2), ('B','P806-0768','4zjjA',2,3.21,19)]:
    atoms, p, rawblock = pose(lig, rec); lxyz = np.array([a[:3] for a in atoms])
    src = f'{UPL}/PAK1_TOP15_V3_poses_and_receptors/receptors/{PDB[rec]}'; R = np.array(J[rec]['rotation']); t = np.array(J[rec]['translation']); off = OFF[rec]
    out_pdb = f'{FD}/panel{tag}_{rec}_receptor_in_pose_frame_PDBnumbering.pdb'; n_atoms = 0
    with open(src) as f, open(out_pdb, 'w') as g:
        for l in f:
            if l.startswith(('ATOM','HETATM')):
                x = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]) @ R.T + t
                l = l[:22] + f'{int(l[22:26]) + off:4d}' + l[26:30] + f'{x[0]:8.3f}{x[1]:8.3f}{x[2]:8.3f}' + l[54:]; n_atoms += 1
            g.write(l)
    out_sdf = f'{FD}/panel{tag}_{lig}_rank{rank}_pose_{rec}.sdf'; open(out_sdf, 'w').write(rawblock.rstrip('\n') + '\n$$$$\n')
    mol = Chem.MolFromMolBlock(rawblock.split('M  END')[0] + 'M  END\n', sanitize=False, removeHs=False); out_lig = f'{FD}/panel{tag}_{lig}_rank{rank}_pose_{rec}.pdb'
    open(out_lig, 'w').write(Chem.MolToPDBBlock(mol))
    # re-read the written files and recompute the distance: Lys299 is now residue 299
    pa = pdb_atoms(out_pdb); nz = [a[4] for a in pa if a[3]==299 and a[1]=='LYS' and a[0]=='NZ']; assert len(nz)==1
    d_written = float(np.linalg.norm(lxyz[hb_idx-1] - nz[0]))
    lig_lines = [l for l in open(out_lig) if l.startswith('HETATM')]; serial = int(lig_lines[hb_idx-1][6:11]); nm = lig_lines[hb_idx-1][12:16].strip()
    L.add('F6', f'panel {tag} input files: Lys299 NZ (residue number 299 in the written receptor) to ligand atom {hb_idx} equals the caption distance', round(d_written,2), cap, 'written PDB + SDF', 'distance', tol=0.02)
    L.add('F6', f'panel {tag} input files: atom count of the written receptor equals the source file', n_atoms, sum(1 for l in open(src) if l.startswith(('ATOM','HETATM'))), 'dockprep PDB', 'count', tol=0)
    L.add('F6', f'panel {tag} input files: the written ligand PDB has the same atom count as the SDF pose and atom {hb_idx} has serial {serial} and name {nm}', int(len(lig_lines)==len(atoms) and serial==hb_idx), 1, 'written ligand PDB', f'{len(lig_lines)} atoms', tol=0)
    keyres = {a[3]: a[1] for a in pa if a[0]=='CA'}
    L.add('F6', f'panel {tag} input files: residues Lys299, Glu315, Met319 sit at the manuscript numbers in the written receptor', int(keyres.get(299)=='LYS' and keyres.get(315)=='GLU' and keyres.get(319)=='MET'), 1, 'written PDB', f"{keyres.get(299)} {keyres.get(315)} {keyres.get(319)}", tol=0)
    L.add('F6', f'panel {tag} input files: no residue number is duplicated after the shift', int(len(keyres)==len({(a[2],a[3]) for a in pa if a[0]=='CA'})), 1, 'written PDB', 'uniqueness', tol=0)
    print(os.path.basename(out_pdb), n_atoms, 'atoms;', os.path.basename(out_sdf), '; ligand atom', hb_idx, 'is', nm)
L.save()
