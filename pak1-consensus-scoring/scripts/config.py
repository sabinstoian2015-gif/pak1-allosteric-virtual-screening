"""Settings shared by the docking and PLIP scripts."""

RECEPTORS = ['4zloA', '4zjiA', '4zjiD', '4zjjA']

# Uni-Dock box centres (A), in the frame of each prepared receptor. The box is a cube.
BOX_CENTRES = {
    '4zloA': (42.569, 4.944, -16.727),
    '4zjiA': (-31.938, 47.232, 14.324),
    '4zjiD': (21.239, 9.624, 39.401),     # chain D of 4ZJI, Gln413 changed to Ala
    '4zjjA': (12.890, 45.403, 43.635),
}
BOX_SIZE = 25.0
EXHAUSTIVENESS = 16
NUM_MODES = 9
SEED = 42

# prepared receptors: docking input (hydrogenated PDBQT) and PLIP input (PDB with the same hydrogens)
RECEPTOR_PDBQT = {
    '4zloA': '4zloA_receptor_H.pdbqt',
    '4zjiA': '4zjiA_receptor_H.pdbqt',
    '4zjiD': '4zjiD_Gln413Ala_receptor_H.pdbqt',
    '4zjjA': '4zjjA_receptor_H.pdbqt',
}
RECEPTOR_PDB = {
    '4zloA': '4zloAdockprep.pdb',
    '4zjiA': '4zjiAdockprep.pdb',
    '4zjiD': '4zjiDdockprepglnchangedtoala.pdb',
    '4zjjA': '4zjjAdockprep.pdb',
}

# The models are numbered from 1; real (4ZLO) residue number = model number + offset
RESIDUE_OFFSET = {'4zloA': 248, '4zjiA': 246, '4zjiD': 246, '4zjjA': 246}

# Reference contact residues of the dibenzodiazepine pocket (Karpov et al. 2015), 4ZLO numbering
REFERENCE_RESIDUES = {299: 'LYS', 315: 'GLU', 319: 'MET', 328: 'VAL', 344: 'MET', 406: 'THR', 407: 'ASP', 408: 'PHE'}
