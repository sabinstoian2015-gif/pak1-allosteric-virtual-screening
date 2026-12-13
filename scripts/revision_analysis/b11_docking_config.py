"""B11. T12 - docking protocol, receptor files and hashes, receptor superposition ('prepared receptor coordinates, docking configurations')."""
import sys, json, hashlib, re
sys.path.insert(0, '<HOME>/rev/scripts')
import numpy as np, pandas as pd
from common import *
from chk import Log
L = Log('b11'); TB = f'{OUT}/tables'
PK = f"{UP}/PAK1_TOP15_V3_poses_and_receptors"; DP = f"{UP}/dockprep"
sha = lambda p: hashlib.sha256(open(p,'rb').read()).hexdigest()
# --- the release configuration as written (config.py) -> parsed, not retyped
src = open(f'{REL}/scripts/config.py').read(); ns = {}; exec(compile(src.split('# The models are numbered')[0], 'config_head', 'exec'), {}, ns)
BC, BS, EX, NM, SEED = ns['BOX_CENTRES'], ns['BOX_SIZE'], ns['EXHAUSTIVENESS'], ns['NUM_MODES'], ns['SEED']
RP, RQ = ns['RECEPTOR_PDB'], ns['RECEPTOR_PDBQT']
off = {'4zloA':248,'4zjiA':246,'4zjiD':246,'4zjjA':246}
L.add('T12','release config.py: box size / exhaustiveness / modes / seed equal the manuscript (25 A, 16, 9, 42)', int((BS, EX, NM, SEED)==(25.0,16,9,42)), 1, 'manuscript Section 2.3', 'config.py parsed', tol=0)
# --- receptor files: hash on this side, compare with the MANIFEST of the top-15 package and with the hashes taken on the laptop
man = {}
for line in open(f'{PK}/MANIFEST.sha256'):
    h, f = line.split(None,1); man[f.strip().lstrip('./')] = h
laptop = {  # sha256sum run on the laptop with device_bash (dockprep and its pdbqt_H) - copied from that output
 '4zloAdockprep.pdb':'ba7b5fc2a351ccd236d3da4a0e70aa76d6fbadcb72c2cde580dca4ab0a78b6b4', '4zjiAdockprep.pdb':'95f1abd30bf0e712f381c877eca934300887e6ab1ca84db6521ef64061765bb2',
 '4zjiDdockprepglnchangedtoala.pdb':'0f16514788e76d390dd0df075d9b6b6a2e7c327152d58bb8a1e33d4d5d56bbc4', '4zjjAdockprep.pdb':'443e95fa9f7add35ef4d958f7b7e6dda46366aa9f31382360495eae07dd1df76',
 '4zloA_receptor_H.pdbqt':'3f41953ea3decf5244251f68725a982772ed49ddf7f2f18dc12ce36498a7baa5', '4zjiA_receptor_H.pdbqt':'813e6001cab1be4e718c859ce929d35ec01a5684c2bd3f8eee4e7fffeaf1c9da',
 '4zjiD_Gln413Ala_receptor_H.pdbqt':'9f0359742ba5857ba736344f9b7520b563dcffd9412a4aa97319dd1e8ad60477', '4zjjA_receptor_H.pdbqt':'2e9306d90d958fef828ab14a4239e815b9355f8318b20d0af1801b036793dff5',
 '4zjiDdockprep.pdb':'ad5fa9a1829df91b795ada07c42bca3b422702d5fd18a6a30902bd79cdfc705e', '4zjiD_receptor_H.pdbqt':'30bf327ad8e5dba42092aed8961f031d4f2c22439caf1a35d7d2303c2dc16083'}
info = {'4zloA':('4ZLO','A','4PV'), '4zjiA':('4ZJI','B','4OQ'), '4zjiD':('4ZJI','D','4OQ'), '4zjjA':('4ZJJ','A','4OR')}
tj = json.load(open(f'{PK}/../job4alternate ranking consensus V2 protonation/receptor_to_4zloA_transform.json')) if False else json.load(open(f"{V2}/receptor_to_4zloA_transform.json"))
L.add('T12','receptor_to_4zloA_transform.json hash equals the package MANIFEST', int(sha(f"{V2}/receptor_to_4zloA_transform.json")==man['receptor_to_4zloA_transform.json']), 1, 'MANIFEST.sha256', 'SHA-256', tol=0)
rows=[]; nbad=0
for r in ('4zloA','4zjiA','4zjiD','4zjjA'):
    pdb, pdbqt = RP[r], RQ[r]
    h1, h2 = sha(f'{PK}/receptors/{pdb}'), sha(f'{PK}/receptors/{pdbqt}')
    ok = (h1==man[f'receptors/{pdb}'] and h2==man[f'receptors/{pdbqt}'] and h1==laptop[pdb] and h2==laptop[pdbqt]); nbad += (not ok)
    n_atoms_pdb = sum(1 for l in open(f'{PK}/receptors/{pdb}') if l.startswith(('ATOM','HETATM'))); n_atoms_q = sum(1 for l in open(f'{PK}/receptors/{pdbqt}') if l.startswith(('ATOM','HETATM')))
    t = tj[r]
    rows.append(dict(receptor_label=r, source_structure=f'PDB {info[r][0]} chain {info[r][1]}', crystal_ligand_defining_box=info[r][2], gln413_treatment=('Gln413 modeled as Ala (no side-chain density; predicted rotamer overlapped the ligand site)' if r=='4zjiD' else 'unchanged'),
        prepared_receptor_pdb=pdb, pdb_sha256=h1, pdb_bytes=len(open(f'{PK}/receptors/{pdb}','rb').read()), pdb_atoms=n_atoms_pdb, docked_receptor_pdbqt=pdbqt, pdbqt_sha256=h2, pdbqt_bytes=len(open(f'{PK}/receptors/{pdbqt}','rb').read()), pdbqt_atoms=n_atoms_q,
        hashes_equal_in_MANIFEST_and_on_laptop=ok, box_centre_x=BC[r][0], box_centre_y=BC[r][1], box_centre_z=BC[r][2], box_edge_A=BS, exhaustiveness=EX, num_modes=NM, seed=SEED, scoring='vina (Uni-Dock 1.1.0, --gpu_batch)',
        residue_offset_to_4ZLO_numbering=off[r], n_CA_common_with_4zloA=t['n_ca_common'], n_CA_core=t['n_ca_core'], core_CA_rmsd_to_4zloA_A=t['rmsd_core_A']))
T = pd.DataFrame(rows); T.to_csv(f'{TB}/T12a_receptors_docking_box_and_file_hashes.csv', index=False)
L.add('T12','receptor files whose SHA-256 differs between the package, the MANIFEST and the laptop dockprep copy (of 8 files)', nbad, 0, 'MANIFEST.sha256 + sha256sum on laptop', 'three-way comparison', tol=0)
L.add('T12','package MANIFEST lists 29 files and every receptor/transform entry is present', len(man), 29, 'MANIFEST.sha256', 'count', tol=0)
# the alternative (unmodified Gln413) receptor kept on disk but not used for screening
alt = pd.DataFrame([dict(file='4zjiDdockprep.pdb (Gln413 kept)', sha256=sha(f'{DP}/4zjiDdockprep.pdb'), expected_from_laptop=laptop['4zjiDdockprep.pdb'], used_for_screening='no'),
                    dict(file='4zjiD_receptor_H.pdbqt (Gln413 kept)', sha256=sha(f'{DP}/pdbqt_H/4zjiD_receptor_H.pdbqt'), expected_from_laptop=laptop['4zjiD_receptor_H.pdbqt'], used_for_screening='no')])
alt['equal'] = alt.sha256==alt.expected_from_laptop; alt.to_csv(f'{TB}/T12b_unmodified_Gln413_receptor_files_not_used_for_screening.csv', index=False)
L.add('T12','staged copies of the two unmodified-Gln413 files equal the laptop hashes', int(alt.equal.sum()), 2, 'sha256sum on laptop', 'comparison', tol=0)
# --- the transform
rows=[]
for r, t in tj.items():
    R = np.array(t['rotation']); rows.append(dict(receptor=r, **{f'R{i+1}{j+1}':round(float(R[i,j]),10) for i in range(3) for j in range(3)}, t_x=round(t['translation'][0],6), t_y=round(t['translation'][1],6), t_z=round(t['translation'][2],6),
        n_CA_common=t['n_ca_common'], n_CA_core=t['n_ca_core'], core_CA_rmsd_A=t['rmsd_core_A'], det_R=round(float(np.linalg.det(R)),9)))
TT = pd.DataFrame(rows); TT.to_csv(f'{TB}/T12c_receptor_superposition_onto_4zloA.csv', index=False)
L.add('T12','all four superposition rotations are proper rotations (determinant 1)', int(np.allclose(TT.det_R, 1.0, atol=1e-6)), 1, 'transform JSON', 'determinant', tol=0)
# --- docking validation numbers of Table 2 against the cross-docking matrix file
cm = open('/mnt/user-data/uploads/PAK1_manuscript_package/cross_docking_matrix.txt').read()
blk = cm.split('TABLE 2.')[1].split('TABLE 3.')[0]
vals = {}
for line in blk.splitlines():
    m = re.match(r'(4PV|4OQ|4OR) \((.*?)\)\s+(.*)$', line.strip())
    if m: vals[(m.group(1), m.group(2))] = [float(x.rstrip('*')) for x in m.group(3).split()]
manu = {('4PV','4ZLO chain A'):[0.18,3.14,0.53,1.19], ('4OQ','4ZJI chain B'):[6.16,0.28,10.59,0.44], ('4OQ','4ZJI chain D'):[0.68,3.22,0.29,0.96], ('4OR','4ZJJ chain A'):[5.82,0.91,5.13,0.25]}
d = max(abs(a-b) for k in manu for a,b in zip(vals[k], manu[k])); L.add('T12','Table 2 (cross-docking RMSD) in the manuscript equals the raw matrix file: max abs diff', d, 0.0, 'cross_docking_matrix.txt', '16 values', tol=0.005)
allv = [v for k in vals for v in vals[k]]; L.add('T12','cross-docking: poses within 2 A (of 16)', sum(1 for v in allv if v<=2.0), 10, 'manuscript: 10 (62.5%)', 'count', tol=0)
diag = [vals[('4PV','4ZLO chain A')][0], vals[('4OQ','4ZJI chain B')][1], vals[('4OQ','4ZJI chain D')][2], vals[('4OR','4ZJJ chain A')][3]]
L.add('T12','cross-docking: cognate (diagonal) poses within 2 A (of 4)', sum(1 for v in diag if v<=2.0), 4, 'manuscript', 'count', tol=0)
L.add('T12','cross-docking: non-cognate poses within 2 A (of 12; manuscript 6 = 50.0%)', sum(1 for v in allv if v<=2.0)-sum(1 for v in diag if v<=2.0), 6, 'manuscript', 'count', tol=0)
cdt = pd.DataFrame(vals, index=['4zloA','4zjiA','4zjiD','4zjjA']).T; cdt.index = [f'{a} ({b})' for a,b in cdt.index]; cdt.to_csv(f'{TB}/T12d_cross_docking_RMSD_matrix_table2.csv')
L.save(); print(T.T.to_string())
